"""Paired bootstrap contrasts from frozen metric draws."""
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

DOES_NOT_MEAN_BETTER=("k","H_5_25","H_25_40","lag_samples")
WAVE=("k","gain_deviation","abs_1_minus_k","H_5_25","H_25_40","loss_H_5_25","loss_H_25_40",
      "amplitude_energy","orthogonal_energy","normalized_qrs_energy","ssd","prd","st_error_mv","outside_qrs_5_40_energy")
METHODS=("Original","Scalar","Inverse","Zero-phase FIR","Wiener zero-phase","Wiener phase-containing",
         "Independent scalar","Independent inverse","Independent Wiener zero-phase")


def interval(d):
    d=np.asarray(d)
    d1=d[1:][np.isfinite(d[1:])]
    if not np.isfinite(d[0]) or len(d1)==0:
        return dict(value=np.nan,lo=np.nan,hi=np.nan,valid_draws=len(d1))
    lo,hi=np.quantile(d1,[.025,.975])
    return dict(value=float(d[0]),lo=float(lo),hi=float(hi),valid_draws=len(d1))


def p_bootstrap(d):
    d=np.asarray(d)
    observed=d[0]
    fin=d[1:][np.isfinite(d[1:])]
    if not np.isfinite(observed) or len(fin)==0:
        return np.nan
    center=np.abs(fin-observed)
    return (1+np.count_nonzero(center>=abs(observed)-1e-14))/(1+len(fin))


def losses(metrics):
    result=dict(metrics)
    result["gain_deviation"]=abs(1-metrics["k"])
    for k in ("H_5_25","H_25_40"):
        result[f"loss_{k}"]=abs(1-metrics[k])
    return result


def summarize_variants(key, variants, domain):
    rows=[]; contrasts=[]
    available=[v for v in METHODS if v in variants]
    for v in available:
        rows.extend(dict(**key,domain=domain,variant=v,metric=m,**interval(z)) for m,z in variants[v].items())
    # Comparisons against fixed methods and the separate independently calibrated design set.
    primary=[v for v in available if not v.startswith("Independent")]
    pairlist=list(itertools.combinations(primary,2))
    independent=[v for v in available if v.startswith("Independent")]
    pairlist.extend(itertools.combinations(independent,2))
    for ind in independent:
        paired_name=ind.removeprefix("Independent ").replace("scalar","Scalar").replace("inverse","Inverse")
        pairlist.extend((v,ind) for v in ("Original",paired_name) if v in available)
    for first,second in pairlist:
        for k in sorted(variants[first].keys()&variants[second].keys()):
            a,b=variants[second][k],variants[first][k]
            delta=a-b
            family=f"{key['dataset']} | {domain} | {second} vs {first}"
            contrasts.append(dict(**key,domain=domain,variant=second,comparator=first,metric=k,
                                  estimate_direction="variant minus comparator",holm_family=family,
                                  smaller_preferred=k not in DOES_NOT_MEAN_BETTER,
                                  **interval(delta),p=p_bootstrap(delta)))
    return rows,contrasts


def adjust(rows):
    frame=pd.DataFrame(rows)
    frame["p_holm"]=np.nan
    frame["holm_n"]=0
    for _,family in frame.groupby("holm_family",sort=False):
        p=family.p.dropna().sort_values(kind="stable")
        adjusted=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(len(p),0,-1)))
        frame.loc[p.index,"p_holm"]=adjusted
        frame.loc[family.index,"holm_n"]=len(p)
    return frame


def csv(path, rows):
    pd.DataFrame(rows).to_csv(path,index=False,encoding="utf-8")


def contrasts_csv(path, rows):
    adjust(rows).to_csv(path,index=False,encoding="utf-8")


