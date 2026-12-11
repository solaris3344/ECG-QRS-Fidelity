"""Evaluate PTB-XL corrections with existing checkpoints and validation constants."""
from common import *
from time import perf_counter
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import scipy.linalg as la
from scipy.signal import butter, sosfiltfilt
from experiment_common import corrected, spec_arrays
from gating import make_gate
import stage1_ptbxl as old
from measure_ptb import KEEP, LABELS, extract_peaks, measures, cohort_for
import aipw

SPECTRAL_OFFSETS=np.arange(-rv.C2_PRE,rv.C2_POST+1)
BASELINE_OFFSETS=np.arange(-round(.02*FS),0)
ST_INDEX=rv.C2_POST+round(.06*FS)
SOS=butter(4,(5,40),fs=FS,btype="bandpass",output="sos")
LENGTH=3600
METRICS=("k","abs_1_minus_k","normalized_qrs_energy","amplitude_energy","orthogonal_energy",
         "qrs_peak_to_peak_error_mv","st_proxy_error_mv","ssd","prd","outside_qrs_5_40_energy")


def phase(noisy, stack, noisy_r):
    S,E,_,_=aipw.build_operators(noisy_r,LENGTH,FS)
    matrix=(noisy-stack).reshape(-1,LENGTH).T
    smooth=aipw.solve_fast(LENGTH,aipw.lam_from_cutoff(rv.FC,FS),rv.MU,rv.GAM,S,E,matrix)
    return noisy-smooth.T.reshape(stack.shape)


def waveform(clean,pred,peaks):
    lead=[LABELS.index("II"),LABELS.index("V5")]
    clean=clean[lead]
    pred=pred[:,lead]
    ix=peaks[:,None]+SPECTRAL_OFFSETS
    iso=ix[:,0,None]+BASELINE_OFFSETS
    xs=clean[:,ix]
    ys=pred[:,:,ix]
    x=xs-clean[:,iso].mean(axis=-1,keepdims=True)
    y=ys-pred[:,:,iso].mean(axis=-1,keepdims=True)
    en=(x*x).sum(-1)
    keep=en>0
    k=(x*y).sum(-1)/np.where(keep,en,np.nan)
    amp=(k-1)**2
    orth=((y-k[...,None]*x)**2).sum(-1)/np.where(keep,en,np.nan)
    total=((y-x)**2).sum(-1)/np.where(keep,en,np.nan)
    np.testing.assert_allclose(total,amp+orth,rtol=1e-10,atol=1e-12)
    peak_error=abs(np.ptp(ys,axis=-1)-np.ptp(xs,axis=-1))
    valid_st=peaks+ST_INDEX<LENGTH-1
    st_idx=peaks[valid_st,None]+ST_INDEX+np.arange(-1,2)
    if len(st_idx):
        relative=pred[:,:,st_idx].mean(-1)-clean[:,st_idx].mean(-1)
        relative=relative-(pred[:,:,iso[:, :]].mean(-1)-clean[:,iso[:, :]].mean(-1))[:,:,valid_st]
        st=np.mean(abs(relative))
    else:
        st=np.nan
    error=pred-clean
    sq=(error**2).sum(-1)
    energy=((clean-clean.mean(-1,keepdims=True))**2).sum(-1)
    prd=100*np.sqrt(sq/np.where(energy>0,energy,np.nan))
    mask=np.ones(LENGTH,bool)
    mask[ix]=False
    out=(sosfiltfilt(SOS,error,axis=-1)[...,mask]**2).sum(-1)
    values=np.array([np.nanmean(k),np.nanmean(abs(1-k)),np.nanmean(total),np.nanmean(amp),np.nanmean(orth),
                     peak_error.mean(),st,sq.mean(),np.nanmean(prd),out.mean()])
    cross,ref,power=spec_arrays(xs[None,...],ys)
    co=cross.mean(axis=0).sum(axis=(0,1))
    den=ref[0].sum(axis=(0,1))
    pow_=power.mean(axis=0).sum(axis=(0,1))
    return values,co,den,pow_


def evaluate_record(payload):
    (ecg_id,clean,peaks,noises,_), batched=payload
    rows={}
    for lev_idx,(level,(noisy,offset)) in enumerate(zip(old.LEVELS,noises)):
        bases=batched[lev_idx]
        noisy_r=aipw.detect_r_peaks(noisy[LABELS.index("II")],FS)
        phased=phase(noisy,np.stack(bases),noisy_r)
        out={( "Noisy","Noisy"):noisy[None],
             (old.FIR,"Uncorrected"):np.stack([rv.fir067(lead) for lead in noisy])[None]}
        for number,(model,base) in enumerate(zip(old.DEEP,bases)):
            meta=FILTER["methods"][model]
            scalar=base/meta["validation"]["k"]
            gates=np.stack([make_gate((seed[LABELS.index("II")],0,LENGTH))[0] for seed in base])[:,None,:]
            out[model,"Uncorrected"]=base
            out[model,"Scalar"]=scalar
            out[model,"Scalar-gated"]=base+gates*(scalar-base)
            out[model,"Phase-locked"]=phased[number]
            if meta["selected"]:
                glob=corrected(base,meta["selected"]["coeff"])
                out[model,"Global"]=glob
                out[model,"QRS-gated"]=base+gates*(glob-base)
        rows[level]={"voltage":{key:np.mean([measures(p,peaks) for p in value],axis=0) for key,value in out.items()},
                     "wave":{key:waveform(clean,value,peaks) for key,value in out.items()},
                     "offset":offset}

    return ecg_id,rows


def evaluate(block,models,pool=None):
    signals=np.concatenate([noisy for _,_,_,cases_,_ in block for noisy,_ in cases_])
    predicted={name:np.stack([old.batch_ola(m,signals) for m in group]) for name,group in models.items()}
    batch=[]
    for j,item in enumerate(block):
        indices=[(j*len(old.LEVELS)+lv)*len(KEEP) for lv in range(len(old.LEVELS))]
        batch.append((item,[[predicted[m][:,i:i+len(KEEP)] for m in old.DEEP] for i in indices]))
    mapped=map(evaluate_record,batch) if pool is None else pool.map(evaluate_record,batch)
    return dict(mapped)

def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort",choices=["LVH","Non-LVH"])
    opt=parser.parse_args()
    sys.path.insert(0,str(old.WORK/"deps"))
    import neurokit2 as nk
    pool=ThreadPoolExecutor(max_workers=4)
    models={m:[rv.load_model(m,s) for s in rv.SEEDS] for m in old.DEEP}
    noise=pilot.noise_halves()["test"]
    for label in ([opt.cohort] if opt.cohort else ["LVH","Non-LVH"]):
        cohort=cohort_for(label).set_index("ecg_id")
        for start in range(0,len(cohort),60):
            target=WORK/f"ptb_new_{label}_{start:04d}.pkl"
            if target.exists():
                continue
            tick=perf_counter()
            archive,_,_=load(ARCH/"work"/f"ptb_{label}_{start:04d}.pkl")
            ids=[i for i,_ in archive]
            expected={i:data for i,data in archive}
            result={}
            for offset in range(0,len(ids),10):
                block=[]
                for i in ids[offset:offset+10]:
                    x=old.read_signal(cohort.loc[i,"filename_hr"])
                    assert x is not None
                    _,peaks=extract_peaks(x,nk)
                    x=x[KEEP]
                    treatments=old.make_noise(x,i,noise)
                    assert len(peaks)>=3 and all(off==expected[i][a][0] for a,(_,off) in zip(old.LEVELS,treatments))
                    block.append((i,x,peaks,treatments,expected[i]))
                result.update(evaluate(block,models,pool))
            for i,data in result.items():
                for a,row in data.items():
                    for key,pair in expected[i][a][1].items():
                        if key in row["voltage"]:
                            np.testing.assert_allclose(row["voltage"][key],pair[0],atol=5e-5,rtol=2e-5)
            with target.with_suffix(".part").open("wb") as stream:
                pickle.dump(result,stream,pickle.HIGHEST_PROTOCOL)
            target.with_suffix(".part").replace(target)
            print(label,start,len(result),round(perf_counter()-tick,1),"s",flush=True)

if __name__=="__main__":
    main()
