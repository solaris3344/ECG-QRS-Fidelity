"""Combine new PTB-XL Wiener measurements with matched archived comparators."""
import json
import numpy as np

from calibrate import OUT, WORK, PREVIOUS, F, load, DESIGN
from common import LABEL, FILTER
from ptb_infer import METRICS
from patient import cohort_data, Resampling, point_metrics, divide
import stage1_ptbxl as old

from paired import WAVE, losses, summarize_variants, csv

ARCH_VARIANTS={"Original":"Uncorrected","Scalar":"Scalar","Inverse":"Global","Zero-phase FIR":"Uncorrected"}
BAND=(F>=5)&(F<40)
SCOPES=("LVH","Non-LVH")


def read_chunks(mask):
    data={}
    for p in sorted(mask):
        chunk=load(p)
        assert not set(chunk)&data.keys()
        data.update(chunk)
    return data


def metric_draws(measurements,sampling,den=None):
    values,c,ref,_=zip(*measurements)
    z=np.asarray(values,dtype=float)
    valid=np.isfinite(z)
    keys=[j for j,k in enumerate(METRICS) if k in WAVE or k=="st_proxy_error_mv"]
    z=z[:,keys]
    valid=valid[:,keys]
    t=sampling.totals(np.concatenate([np.where(valid,z,0),valid],axis=1))
    means=divide(t[:,:len(keys)],t[:,len(keys):])
    draws={METRICS[key].replace("st_proxy_error_mv","st_error_mv"):means[:,i] for i,key in enumerate(keys)}
    cross=np.asarray(c)[:,BAND]
    reference=np.asarray(ref)[:,BAND]
    if den is None:
        den=(reference,sampling.totals(reference))
    else:
        np.testing.assert_allclose(reference,den[0],rtol=1e-13,atol=1e-12)
    sum_xy=sampling.totals(np.column_stack([cross.real,cross.imag]))
    xy,x2=np.split(sum_xy,2,axis=1)
    h=divide(np.hypot(xy,x2),den[1])
    for lo,hi in ((5,25),(25,40)):
        draws[f"H_{lo}_{hi}"]=h[:,(F[BAND]>=lo)&(F[BAND]<hi)].mean(axis=1)
    return losses(draws),den


def stack_variants(ids, l, findings, base, model, kind):
    out={}
    for v,former in ARCH_VARIANTS.items():
        name=old.FIR if v=="Zero-phase FIR" else model
        source=kind
        out[v]=[base[i][l][source][name,former] for i in ids]
    attr=0 if kind=="wave" else 1
    new_keys=findings[ids[0]][l][model].keys()
    for v in new_keys:
        out[v]=[findings[i][l][model][v][attr] for i in ids]
    return out


def main():
    estimates=[];paired=[]
    for cohort in SCOPES:
        meta,earlier=cohort_data(cohort)
        ids=list(meta.index)
        cached=read_chunks(WORK.glob(f"ptb_wiener_{cohort}_*.pkl"))
        original=read_chunks((PREVIOUS/"Work").glob(f"ptb_new_{cohort}_*.pkl"))
        assert set(ids)==set(cached)==set(original)
        old_by_id=dict(earlier)
        earlier_results={}
        # Historic decision rows use the archived voltage values whenever available.
        for i in ids:
            earlier_results[i]={}
            for l in old.LEVELS:
                prior=old_by_id[i][l][1]
                voltage={k:v[0] for k,v in prior.items()}
                for m in old.DEEP:
                    voltage[m,"Scalar"]=voltage[m,"Uncorrected"]*(1/FILTER["methods"][m]["validation"]["k"])
                earlier_results[i][l]=dict(wave=original[i][l]["wave"],voltage=voltage)
        pids=meta.patient_id.to_numpy()
        res=Resampling(pids)
        den=None
        for l in old.LEVELS:
            common=dict(dataset="PTB-XL",setting=cohort,noise=l,n_windows=len(ids),
                        gain_unit="mean of seed and beat metrics across leads II/V5 and ECGs")
            for m in old.DEEP:
                wave=stack_variants(ids,l,cached,earlier_results,m,"wave")
                draws={}
                for v,measurements in wave.items():
                    draws[v],den=metric_draws(measurements,res,den)
                key=dict(**common,model=LABEL.get(m,m),criterion="",n_records=len(ids),n_patients=len(res.patients),n_beats=None)
                frame,paired_rows=summarize_variants(key,draws,"waveform")
                estimates.extend(frame);paired.extend(paired_rows)
                a=stack_variants(ids,l,cached,earlier_results,m,"voltage")
                for c in old.CRITERIA:
                    valid=meta.sex.isin([0,1]).to_numpy() if c=="Cornell" else np.ones(len(ids),bool)
                    sex=meta.sex.to_numpy()[valid]
                    cluster=Resampling(pids[valid]) if not valid.all() else res
                    ref=old.clinically_positive(np.stack([earlier_results[i][l]["voltage"][old.CLEAN,"Uncorrected"] for i in ids])[valid,:8],c,sex)
                    variants={}
                    for v,voltage in a.items():
                        p=old.clinically_positive(np.asarray(voltage)[valid,:8],c,sex)
                        counts,assay=point_metrics(ref,p,cluster)
                        variants[v]={"total_disagreement":assay["total_disagreement"]}
                    key=dict(**common,model=LABEL.get(m,m),criterion=c,n_records=int(valid.sum()),n_patients=len(cluster.patients),n_beats=None)
                    frame,paired_rows=summarize_variants(key,variants,"voltage")
                    estimates.extend(frame);paired.extend(paired_rows)
                print(cohort,l,m,"patient-cluster summaries",flush=True)
    csv(WORK/"ptb_wiener.csv",estimates)
    csv(WORK/"ptb_paired.csv",paired)


if __name__=="__main__":
    main()

