"""QT paired method comparisons and common-support integer-lag oracle."""
import argparse
import json
from hashlib import file_digest
from pathlib import Path

import numpy as np

from calibrate import OUT, WORK, PREVIOUS, DEEP, DESIGN, FILTER, ROOT, rv, nseeds, corrected
from common import archived, CONT, CLASSIC, LABEL, cases, pilot
from qt_metrics import summarize, Clusters
from paired import WAVE, interval, losses, summarize_variants, csv

LAG=10
LAGS=np.array(sorted(range(-LAG,LAG+1), key=lambda lag:(abs(lag), lag)))
MODEL_QT={"Native":DEEP,"Continuous":CONT}
STAT_FIELDS=("amplitude_energy","orthogonal_energy","normalized_qrs_energy","lag_samples","abs_lag_samples","nonzero_lag")


def summarize_one(data, pred):
    clean,_,records,_,supports,beats=data
    draws,_,_=summarize(pred,clean,records,supports,beats)
    subset=losses(draws)
    return {k:subset[k] for k in WAVE}


def qt_comparison():
    designs=json.loads((WORK/"calibration_qt.json").read_text(encoding="utf8"))["models"]
    independent=json.loads((WORK/"calibration_independent.json").read_text(encoding="utf8"))["models"]
    results=[]; pairs=[]
    previous=json.loads((PREVIOUS/"EXPERIMENT_MANIFEST.json").read_text(encoding="utf8"))
    for s,d in MODEL_QT.items():
        data=cases(s)
        clean,_,recs,_,_,beats=data
        fir=summarize_one(data,[archived(CLASSIC[2],1,s)])
        for model in d:
            base=[]
            for seed in nseeds(model):
                path=Path(rv.wpath(model,seed)) if model!="DeScoD-ECG" else ROOT/"models/stageC/DeScoD_s1/model.pth"
                h=next(r["weights_sha256"] for r in previous["checkpoint_seeds"][model] if r["seed"]==seed)
                with path.open("rb") as f:
                    assert file_digest(f,"sha256").hexdigest()==h
                base.append(archived(model,seed,s))
            meta=FILTER["methods"][model]
            filt={"Original":base,"Scalar":[p*(1/meta["validation"]["k"]) for p in base],
                  "Inverse":[corrected(p,meta["selected"]["coeff"]) for p in base]}
            for v in DESIGN:
                selected=designs[model]["wiener"][v]["selected"]
                if selected:
                    filt[v]=[corrected(p,selected["coeff"]) for p in base]
            if model in independent:
                ind=independent[model]
                filt["Independent scalar"]=[p*ind["scalar"] for p in base]
                filt["Independent inverse"]=[corrected(p,ind["inverse"]["coeff"]) for p in base]
                w=ind["wiener"][DESIGN[0]]["selected"]
                if w:
                    filt["Independent Wiener zero-phase"]=[corrected(p,w["coeff"]) for p in base]
            draws={"Zero-phase FIR":fir}
            for v,p in filt.items():
                draws[v]=summarize_one(data,p)
            key=dict(dataset="QTDB",setting=s,noise="original mix",model=LABEL.get(model,model),criterion="",
                     n_records=len(set(recs)),n_patients=None,n_windows=len(clean),n_beats=len(beats),
                     gain_unit="median of beat gains after seed averaging")
            r,p=summarize_variants(key,draws,"waveform")
            results.extend(r);pairs.extend(p)
            print("QT waveform",s,model,flush=True)
    csv(WORK/"qt_wiener.csv",results)
    csv(WORK/"qt_paired.csv",pairs)


def energies(x,z):
    den=x@x
    k=z@x/den
    scale=(k-1)**2
    orth=np.sum((z-k[:,None]*x)**2,axis=1)/den
    total=np.sum((z-x)**2,axis=1)/den
    np.testing.assert_allclose(scale+orth,total,rtol=1e-11,atol=1e-13)
    return np.column_stack((scale,orth,total))


def compare_lags(x,z):
    e=energies(x,z)
    i=int(np.argmin(e[:,2]))
    assert e[i,2]<=e[0,2]+1e-12 and LAGS[0]==0
    pre=np.r_[e[0],0.,0.,0.]
    lag=LAGS[i]
    post=np.r_[e[i],lag,abs(lag),float(lag!=0)]
    return pre,post


def align_seed(clean,pred,supports,beats):
    pre=[];post=[];indices=[];lengths=[];removed=0
    for i,b in beats:
        a,z=supports[i]
        lo=max(a+LAG,b["qrs_on"])
        hi=min(z-LAG,b["qrs_off"]+1)
        if hi-lo<3:
            removed+=1; continue
        ix=np.arange(lo,hi)
        x=clean[i,ix]-pilot.iso_level(clean[i],b)
        if not np.isfinite(x).all() or float(x@x)<=0:
            removed+=1;continue
        # The same reference indices and unshifted isoelectric displacement are
        # used for every candidate and lag 0. Positive lag samples later output.
        cand=pred[i,ix[None,:]+LAGS[:,None]]-pilot.iso_level(pred[i],b)
        a0,a1=compare_lags(x,cand)
        pre.append(a0);post.append(a1);indices.append(i);lengths.append(hi-lo)
    return np.array(pre),np.array(post),np.array(indices,int),np.array(lengths),removed


def align():
    rows=[]; lag_dist=[]; beat_rows=[]
    for s,d in MODEL_QT.items():
        clean,_,recs,_,support,beats=cases(s)
        cl=Clusters(recs)
        for model in [*d,CLASSIC[2]]:
            observations=[align_seed(clean,np.asarray(archived(model,seed,s),dtype=float),support,beats)
                          for seed in nseeds(model)]
            ids,sizes,removed=observations[0][2:]
            assert all(np.array_equal(o[2],ids) and np.array_equal(o[3],sizes) and o[4]==removed for o in observations)
            assert removed+len(ids)==len(beats)
            a0=np.mean([o[0] for o in observations],axis=0)
            a1=np.mean([o[1] for o in observations],axis=0)
            labs=cl.ids[ids]
            key=dict(dataset="QTDB",setting=s,model=LABEL.get(model,model),n_records=len(set(recs[ids])),
                     n_beats=len(ids),n_excluded=removed,n_seeds=len(observations),min_common_samples=int(sizes.min()))
            for j,k in enumerate(STAT_FIELDS):
                before=cl.mean(a0[:,j],labs)
                after=cl.mean(a1[:,j],labs)
                delta=after-before
                rows.append(dict(**key,metric=k,stage="lag 0",**interval(before),p=None))
                rows.append(dict(**key,metric=k,stage="oracle ±10",**interval(after),p=None))
                rows.append(dict(**key,metric=k,stage="oracle minus lag 0",**interval(delta),p=None))
                if j<3:
                    ratio=np.divide(-delta,before,out=np.full_like(before,np.nan),where=before>0)
                    rows.append(dict(**key,metric=k,stage="relative reduction",**interval(ratio),p=None))
            for seed,o in zip(nseeds(model),observations):
                for beat_index,(i,a,b,n) in enumerate(zip(ids,o[0],o[1],sizes)):
                    beat_rows.append(dict(setting=s,model=LABEL.get(model,model),seed=seed,ordinal=beat_index,
                         window_index=int(i),n_common_samples=int(n),lag_samples=int(b[3]),
                         lag0_scaling=a[0],lag0_orthogonal=a[1],lag0_total=a[2],
                         aligned_scaling=b[0],aligned_orthogonal=b[1],aligned_total=b[2]))
            lags=np.concatenate([o[1][:,3] for o in observations])
            lag_dist.extend(dict(**key,lag=int(k),count=int((lags==k).sum())) for k in LAGS)
            print("QT alignment",s,model,len(ids),flush=True)
    csv(OUT/"Orthogonal_Residual_Analysis.csv",rows)
    csv(WORK/"Orthogonal_Residual_Beat_Level.csv",beat_rows)
    csv(WORK/"Lag_distribution.csv",lag_dist)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("comparison","oracle"))
    if parser.parse_args().mode=="comparison":
        qt_comparison()
    else:
        align()

