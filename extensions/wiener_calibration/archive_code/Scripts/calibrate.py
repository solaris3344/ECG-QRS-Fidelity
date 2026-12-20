"""Lock spectral designs using calibration data only."""
import os
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parents[1]
PREVIOUS = Path(os.environ.get("Q1_PREVIOUS", OUT.parent/"BW_QRS_Final_Enhancement"))
sys.path.insert(0, str(PREVIOUS/"Scripts"))

from common import ARCH, ROOT, DEEP, FILTER, FS, nseeds, load, rv
from experiment_common import F, spec_arrays, corrected, filter_target, selected_filters
from sklearn.model_selection import train_test_split

import argparse
import json
import numpy as np
from scipy.signal import firwin2, freqz

WORK=OUT/"Work"
GRID=(0., .003, .01, .03, .1)
DESIGN=("Wiener zero-phase","Wiener phase-containing")
FREQ=np.unique(np.r_[F,3,5,45,60])
EPS_REL=1e-12
TAPER=np.zeros(len(FREQ))
TAPER[(FREQ>=5)&(FREQ<=45)]=1
low=(FREQ>3)&(FREQ<5)
high=(FREQ>45)&(FREQ<60)
TAPER[low]=(1-np.cos(np.pi*(FREQ[low]-3)/2))/2
TAPER[high]=(1+np.cos(np.pi*(FREQ[high]-45)/15))/2


def save(path,data):
    tmp=path.with_suffix(".part")
    tmp.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    tmp.replace(path)


def raw_target(cross, xx, zz, lam):
    """Cross array contains Z X*. Estimate X from Z via its conjugate."""
    floor=max(float(np.max(xx)),float(np.max(zz)),np.finfo(float).tiny)*EPS_REL
    supported=(xx>floor)&(zz>floor)
    out=np.ones(len(F),dtype=complex)
    out[supported]=cross[supported].conj()/np.maximum(zz[supported]+lam*xx[supported],floor)
    alternate=cross[supported].conj()/xx[supported]/(zz[supported]/xx[supported]+lam)
    np.testing.assert_allclose(out[supported],alternate,rtol=2e-13,atol=1e-13)
    assert np.isfinite(out).all()
    return out,supported


def design(raw, cap, taps, phase):
    ideal=(np.interp(FREQ,F,raw.real)+1j*np.interp(FREQ,F,raw.imag))
    if phase:
        ideal *= np.minimum(1,cap/np.maximum(abs(ideal),np.finfo(float).tiny))
    else:
        ideal=np.clip(ideal.real,0,cap)
    target=1+TAPER*(ideal-1)
    if phase:
        # Match firwin2's default grid, centred support and symmetric Hann truncation.
        nfreqs=1+2**int(np.ceil(np.log2(taps)))
        samples=np.linspace(0,FS/2,nfreqs)
        transfer=np.interp(samples,FREQ,target.real)+1j*np.interp(samples,FREQ,target.imag)
        p=taps//2
        shifted=transfer*np.exp(-2j*np.pi*samples*p/FS)
        coeff=np.fft.irfft(shifted)[:taps]*np.hanning(taps)
        # Independent check that this construction reduces to firwin2 for a real target.
        reference=firwin2(taps,FREQ,target.real,fs=FS,window="hann")
        reduction=(np.interp(samples,FREQ,target.real)*np.exp(-2j*np.pi*samples*p/FS))
        np.testing.assert_allclose(np.fft.irfft(reduction)[:taps]*np.hanning(taps),reference,atol=1e-13)
    else:
        coeff=firwin2(taps,FREQ,target,fs=FS,window="hann")
        np.testing.assert_allclose(coeff,coeff[::-1],atol=1e-13)
    coeff=coeff/coeff.sum()
    assert len(coeff)==taps and abs(coeff.sum()-1)<1e-12 and np.isfinite(coeff).all()
    realized=freqz(coeff,worN=F,fs=FS)[1]*np.exp(2j*np.pi*F*(taps//2)/FS)
    return coeff,realized,target


def accumulated(ref,outputs):
    c,d,z=(np.stack(v).sum(axis=(0,1)) for v in zip(*(spec_arrays(ref,p) for p in outputs)))
    assert np.all(abs(c)**2 <= d*z + np.maximum(d*z,1)*1e-12)
    return c,d,z


def bank(spectra, cap, taps, original, criterion):
    ssds=original["ssd"]
    result={}
    c,d,z=spectra
    for name in DESIGN:
        rows=[]
        for lam in GRID:
            raw,supported=raw_target(c,d,z,lam)
            h,realized,target=design(raw,cap,taps,name==DESIGN[1])
            score=criterion(h)
            rows.append(dict(**score,lam=lam,eligible=bool(score["ssd"]<=1.1*ssds),
                             ideal_max=float(abs(target).max()),realized_max=float(abs(realized).max()),coeff=h.tolist()))
        eligible=[r for r in rows if r["eligible"]]
        pick=min(eligible,key=lambda r:(abs(r["k"]-1),r["ssd"],r["lam"])) if eligible else None
        result[name]=dict(selected=pick,candidates=[{k:v for k,v in r.items() if k!="coeff"} for r in rows])
    return result


def qt_inputs():
    from stage2_train import WORK as STAGE2
    x,y,_,_=load(ROOT/"data/dataset_nv1.pkl")
    _,valid=train_test_split(np.arange(len(y)),test_size=.3,shuffle=True,random_state=1)
    annotation=load(STAGE2/"validation_annotations.pkl")
    chosen=[(i,*annotation[ix]) for i,ix in enumerate(valid) if ix in annotation]
    assert len(valid)==21601 and len(chosen)==619 and {r for _,r,b in chosen}==set(FILTER["records"])
    ids=np.array([i for i,_,_ in chosen])
    sl=np.array([b["r"] for _,_,b in chosen])[:,None]+np.arange(-rv.C2_PRE,rv.C2_POST+1)
    assert sl.min()>=0 and sl.max()<y.shape[1]
    return y[valid,:,0].astype(float),chosen,ids,sl


def fit_qt(models):
    assert FILTER==selected_filters()
    y,rows,ids,sl=qt_inputs()
    out={}
    for m in models:
        preds=[np.load(ARCH/"work"/f"val_{rv.ptag(m)}_s{s}.npy",mmap_mode="r") for s in nseeds(m)]
        assert all(p.shape==y.shape for p in preds)
        spectra=accumulated(y[ids[:,None],sl],[p[ids[:,None],sl].astype(float) for p in preds])
        c,d,z=spectra
        old=FILTER["methods"][m]
        np.testing.assert_allclose(abs(c)/np.maximum(d,1e-20),old["H"],rtol=1e-9,atol=1e-11)
        selection=old["selected"]
        assert selection is not None

        def criterion(h):
            gains=[]
            ssds=[]
            for p in preds:
                x=np.asarray(p,dtype=float) if h is None else corrected(np.asarray(p,dtype=float),h)
                ssds.append(np.square(x-y).sum(axis=1).mean())
                gains.append([rv.kfac(x[i],y[i],b)[0] for i,_,b in rows])
            return dict(ssd=float(np.mean(ssds)),k=float(np.median(np.mean(gains,axis=0))))

        base=criterion(None)
        for k in ("k","ssd"):
            np.testing.assert_allclose(base[k],old["validation"][k],rtol=1e-10,atol=1e-11)
        existing=criterion(selection["coeff"])
        for k in ("k","ssd"):
            np.testing.assert_allclose(existing[k],selection[k],rtol=1e-10,atol=1e-11)
        out[m]=dict(cap=selection["cap"],taps=selection["taps"],calibration=base,inverse=existing,
                    wiener=bank(spectra,selection["cap"],selection["taps"],base,criterion))
        print(m,[(k,v["selected"]["lam"] if v["selected"] else None) for k,v in out[m]["wiener"].items()],flush=True)
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot",action="store_true")
    args=parser.parse_args()
    models=["Multibranch LANLD","Multibranch LANL"] if args.pilot else DEEP
    save(WORK/("calibration_qt_pilot.json" if args.pilot else "calibration_qt.json"),
         {"protocol":{"grid":GRID,"criterion":"validation SSD <= 1.10 original, minimum absolute median gain deviation, SSD and lambda as ties",
          "band_hz":[3,5,45,60],"floor_relative":EPS_REL,"data":"21601 archived validation windows, 619 annotated QRS, 80 development records"},
          "models":fit_qt(models)})



