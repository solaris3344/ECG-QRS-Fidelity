"""QT waveform metrics and log-free record-cluster intervals."""
from common import *
import pandas as pd
from scipy.signal import butter, sosfiltfilt
from experiment_common import spec_arrays

B = 4000
SEED = 20261211
NFFT = rv.C2_NFFT
F = np.fft.rfftfreq(NFFT,1/FS)
BANDS = ((5,25),(7,25),(25,40))
WINDOW = np.arange(-rv.C2_PRE,rv.C2_POST+1)
ISO_LENGTH = round(.02 * FS)
SOS = butter(4,(5,40),fs=FS,btype="bandpass",output="sos")

class Clusters:
    def __init__(self, labels):
        self.keys, self.ids = np.unique(labels,return_inverse=True)
        rng = np.random.default_rng(SEED)
        n = len(self.keys)
        self.w = np.vstack([np.ones(n),rng.multinomial(n,np.full(n,1/n),B)]).astype(float)

    def mean(self, x, groups):
        x = np.asarray(x)
        ok = np.isfinite(x)
        c = np.bincount(groups[ok], minlength=len(self.keys))
        s = np.bincount(groups[ok], weights=x[ok],minlength=len(self.keys))
        num,den = self.w @ s,self.w @ c
        return np.divide(num,den,out=np.full_like(num,np.nan),where=den>0)

    def median(self, x, groups):
        order = np.argsort(x)
        order = order[np.isfinite(x[order])]
        x = x[order]
        groups = groups[order]
        out = np.full(len(self.w),np.nan)
        for start in range(0,len(self.w),256):
            cp = self.w[start:start+256,groups].cumsum(axis=1)
            n = cp[:,-1]
            indexes = [np.argmax(cp >= target[:,None],axis=1) for target in ((n+1)//2,(n+2)//2)]
            out[start:start+len(n)] = np.where(n,(x[indexes[0]]+x[indexes[1]])/2,np.nan)
        return out

    def spectra(self, obs, groups):
        curves = []
        for signal in obs:
            aggregated = np.zeros((len(self.keys),signal.shape[1]),dtype=signal.dtype)
            np.add.at(aggregated,groups,signal)
            curves.append(self.w @ aggregated)
        cross,ref,out = curves
        ref = np.maximum(ref,1e-20)
        return abs(cross)/ref, np.sqrt(np.maximum(out,0)/ref)


def estimate(draw):
    good = np.isfinite(draw[1:])
    lo,hi = np.quantile(draw[1:][good],[.025,.975]) if good.any() else (np.nan,np.nan)
    return dict(value=draw[0],lo=lo,hi=hi)


def decomposition(x,y):
    den = x @ x
    if den <= 0:
        return [np.nan]*6
    k = (x @ y)/den
    orth = y-k*x
    amp = (k-1)**2
    res = (orth @ orth)/den
    delta = y-x
    total = (delta @ delta)/den
    np.testing.assert_allclose(x @ orth,0.,atol=5e-13*(1+np.linalg.norm(x)*np.linalg.norm(y)))
    np.testing.assert_allclose(total,amp+res,atol=1e-13,rtol=1e-12)
    return k,abs(1-k),total,amp,res,amp/total if total>0 else np.nan


METRICS = ("k","abs_1_minus_k","normalized_qrs_energy","amplitude_energy","orthogonal_energy",
           "amplitude_fraction","qrs_peak_to_peak_error_mv","st_error_mv")
SEGMENTS = ("ssd","prd","whole_rmse","dc_mean_error_mv","baseline_band_mse","supported_rmse",
            "boundary_rmse","interior_rmse","outside_qrs_5_40_energy")


def waveform(seed,clean,supports,beats,spectral=True):
    seed,clean = np.asarray(seed,dtype=float),np.asarray(clean,dtype=float)
    error = seed-clean
    st = []
    for i,b in beats:
        sl = slice(b["qrs_on"],b["qrs_off"]+1)
        x,y=clean[i,sl],seed[i,sl]
        comp = decomposition(x-pilot.iso_level(clean[i],b),y-pilot.iso_level(seed[i],b))
        st.append([*comp,abs(np.ptp(y)-np.ptp(x)),abs(pilot.st_value(seed[i],b)-pilot.st_value(clean[i],b))])
    ssd = np.sum(error**2,axis=1)
    den = ((clean-clean.mean(axis=1,keepdims=True))**2).sum(axis=1)
    prd = 100*np.sqrt(np.divide(ssd,den,out=np.full_like(ssd,np.nan),where=den>0))
    freq = np.fft.rfftfreq(clean.shape[1],1/FS)
    spec = abs(np.fft.rfft(error,axis=1))**2
    spec[:,1:-1] *= 2
    baseline = spec[:,freq<.5].sum(axis=1)/clean.shape[1]**2
    support,edge,interior = [np.full(len(seed),np.nan) for _ in range(3)]
    for i,(a,z) in enumerate(supports):
        e = error[i,a:z]
        k = min(72,len(e)//3)
        support[i] = np.sqrt(np.mean(e**2))
        if k:
            edge[i] = np.sqrt(np.mean(np.r_[e[:k],e[-k:]]**2))
            interior[i] = np.sqrt(np.mean(e[k:-k]**2))
    outside = np.full(len(seed), np.nan)
    cases = np.unique([i for i,_ in beats])
    mask = np.zeros((len(cases),clean.shape[-1]),bool)
    inv = {i:j for j,i in enumerate(cases)}
    for i in cases:
        a,z=supports[i]
        mask[inv[i],a:z]=True
    for i,b in beats:
        mask[inv[i],max(0,b["r"]+WINDOW[0]):b["r"]+WINDOW[-1]+1] = False
    outside[cases] = np.sum(mask*sosfiltfilt(SOS,error[cases],axis=1)**2,axis=1)
    seg = np.column_stack([ssd,prd,np.sqrt(ssd/seed.shape[1]),np.abs(error.mean(axis=1)),
                           baseline,support,edge,interior,outside])
    ids = np.array([i for i,b in beats])
    ix = np.array([b["r"] for i,b in beats])[:,None]+WINDOW
    valid = (ix[:,0]>=0)&(ix[:,-1]<seed.shape[-1])
    spectral_obs = spec_arrays(clean[ids[valid,None],ix[valid]],seed[ids[valid,None],ix[valid]]) if spectral else None
    return np.asarray(st),seg,spectral_obs,ids,valid


def summarize(predictions,clean,records,supports,beats,curve=False):
    all_metric = [waveform(y,clean,supports,beats) for y in predictions]
    beat = np.mean([r[0] for r in all_metric],axis=0)
    seg = np.mean([r[1] for r in all_metric],axis=0)
    ids, valid = all_metric[0][3:]
    cl = Clusters(records)
    results = {key:(cl.median if key=="k" else cl.mean)(beat[:,j],cl.ids[ids]) for j,key in enumerate(METRICS) if key!="amplitude_fraction"}
    for j,key in enumerate(SEGMENTS):
        results[key]=cl.mean(seg[:,j],cl.ids)
    results["amplitude_fraction"] = np.divide(results["amplitude_energy"],results["normalized_qrs_energy"],
                    out=np.full(B+1,np.nan),where=results["normalized_qrs_energy"]>0)
    np.testing.assert_allclose(results["normalized_qrs_energy"],results["amplitude_energy"]+results["orthogonal_energy"],atol=1e-13,rtol=1e-12)
    spectral = tuple(np.mean([r[2][i] for r in all_metric],axis=0) for i in range(3))
    h,g = cl.spectra(spectral,cl.ids[ids[valid]])
    for name,array in (("H",h),("G",g)):
        for lo,hi in BANDS:
            results[f"{name}_{lo}_{hi}"] = array[:,(F>=lo)&(F<hi)].mean(axis=1)
    curves = [(float(f), metric, *estimate(a[:,i]).values()) for i,f in enumerate(F) if f<=60
              for metric,a in (("H",h),("G",g))] if curve else []
    return results,curves,all_metric


def rows_for(res,key,n_window,n_record,n_beat,n_seed):
    return [dict(**key,n_windows=n_window,n_records=n_record,n_beats=n_beat,n_seeds=n_seed,metric=name,**estimate(values))
            for name,values in res.items()]
