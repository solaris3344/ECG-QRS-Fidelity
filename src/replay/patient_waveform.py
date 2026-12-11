"""Recompute archived PTB-XL waveform intervals, preserving shared patients."""
from patient import *
from qt_metrics import F

LABELS=("LVH","Non-LVH")
BANDS={"5–15":(5,15),"15–25":(15,25),"25–40":(25,40),"5–25":(5,25),"7–25":(7,25)}


def weights(n):
    return np.vstack([np.ones(n),np.random.default_rng(SEED).multinomial(n,np.full(n,1/n),B)]).astype(np.int16)


def medians(z,groups,w):
    order=np.argsort(z)
    x=z[order]
    groups=groups[order]
    result=np.full(B+1,np.nan)
    for j in range(0,B+1,96):
        c=w[j:j+96,groups].cumsum(axis=1,dtype=np.int32)
        n=c[:,-1]
        a=(c<=((n-1)//2)[:,None]).sum(axis=1)
        b=(c<=(n//2)[:,None]).sum(axis=1)
        yes=n>0
        result[j:j+len(n)][yes]=(x[a[yes]]+x[b[yes]])*.5
    return result


def compute(rows,keys,lead,levels,ids,w):
    gains,parts=[],[]
    for _,row in rows:
        cell=[row[a][1][keys][1][lead] for a in levels]
        gains.append(np.concatenate([v[0] for v in cell]))
        parts.append(np.stack([v[1] for v in cell]).sum(axis=0))
    gains_draw=medians(np.concatenate(gains),np.repeat(ids,[len(z) for z in gains]),w)
    arr=np.asarray(parts)
    use=(F>=5)&(F<=40)
    co,ref,power=arr[:,:,use].transpose(1,0,2)
    g=np.zeros((w.shape[1],use.sum()*4))
    np.add.at(g,ids,np.column_stack((co.real,co.imag,ref.real,power.real)))
    cres=w.astype(float) @ g
    re,im,den,p=np.split(cres,4,axis=1)
    h=divide(np.hypot(re,im),den)
    ratio=np.sqrt(divide(p,den))
    estimates={"k":gains_draw}
    for name,(lo,hi) in BANDS.items():
        keep=(F[use]>=lo)&(F[use]<=hi)
        for label,kind in (("H",h),("G",ratio)):
            estimates[f"{label} {name}"]=kind[:,keep].mean(axis=1)
    return estimates


def main():
    data={label:cohort_data(label) for label in LABELS}
    patients=np.unique(np.concatenate([v[0].patient_id.to_numpy() for v in data.values()]))
    combined=weights(len(patients))
    details,contrasts=[],[]
    results={}
    for label,(meta,rows) in data.items():
        previous=json.loads((ARCH/f"ptbxl_{label.lower()}_results.json").read_text(encoding="utf-8"))["waveform"]
        local,inv=np.unique(meta.patient_id,return_inverse=True)
        both=np.searchsorted(patients,meta.patient_id)
        ww=weights(len(local))
        active=combined[:,np.searchsorted(patients,local)]
        modes=list(rows[0][1][original.LEVELS[0]][1])
        for level in ("Pooled",*original.LEVELS):
            levels=original.LEVELS if level=="Pooled" else (level,)
            for lead in ("II","V5"):
                for model,variant in modes:
                    pair=model,variant
                    # Use the same patient likelihood for all measurements of this cohort.
                    est=compute(rows,pair,lead,levels,inv,ww)
                    union=compute(rows,pair,lead,levels,inv,active)
                    results[label,level,lead,model,variant]=union
                    for metric,draw in est.items():
                        available=previous[str(level)][lead][model][variant]
                        old=available.get(metric,[np.nan]*3)
                        if np.isfinite(old[0]):
                            np.testing.assert_allclose(draw[0],old[0],atol=1e-12,rtol=1e-12)
                        info=interval(draw)
                        details.append(dict(cohort=label,noise=level,lead=lead,model=LABEL.get(model,model),variant=variant,metric=metric,
                            record_value=old[0],record_lo=old[1],record_hi=old[2],patient_value=info["value"],
                            patient_lo=info["lo"],patient_hi=info["hi"],n_patients=len(local)))
                print(label,level,lead,"patient waveform",flush=True)
    old=json.loads((ARCH/"ptbxl_cohort_differences.json").read_text(encoding="utf-8"))
    for (label,level,lead,model,variant), values in results.items():
        if label!="LVH":
            continue
        other=results["Non-LVH",level,lead,model,variant]
        for metric,draw in values.items():
            legacy=old[str(level)][lead][model][variant].get(metric,[np.nan]*3)
            contrasts.append(dict(noise=level,lead=lead,model=LABEL.get(model,model),variant=variant,metric=metric,
                record_value=legacy[0],record_lo=legacy[1],record_hi=legacy[2],**interval(other[metric]-draw)))
    pd.DataFrame(details).to_csv(TABLE/"A4_waveform_old_vs_new.csv",index=False)
    pd.DataFrame(contrasts).to_csv(TABLE/"A4_shared_patient_cohort_contrasts.csv",index=False)

if __name__=="__main__":
    main()
