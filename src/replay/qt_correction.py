"""Compare frozen correction methods on the original QT test signals."""
from concurrent.futures import ProcessPoolExecutor
from qt_metrics import *
from experiment_common import corrected
from gating import make_gate

VARIANTS = ("B1","B2","B2-gated","B3","B4","B5")


def masks(prediction,supports,pool):
    return np.stack([w for w,_ in pool.map(make_gate,((p,a,b) for p,(a,b) in zip(prediction,supports)),chunksize=96)])


def compare(setting,name,data,pool):
    clean,noisy,records,_,supports,beats=data
    if name=="Noisy":
        predictions={"B0":[noisy]}
    elif name in CLASSIC:
        predictions={"B6" if name==CLASSIC[2] else "Classical":[archived(name,1,setting)]}
    else:
        seeds=nseeds(name)
        base=[archived(name,seed,setting) for seed in seeds]
        method=FILTER["methods"][name]
        scale=1/method["validation"]["k"]
        scal=[p*scale for p in base]
        g=[masks(p,supports,pool) for p in base]
        predictions={"B1":base,"B2":scal,
                     "B2-gated":[p+w*(s-p) for p,w,s in zip(base,g,scal)]}
        chosen=method["selected"]
        if chosen:
            glob=[corrected(p,chosen["coeff"]) for p in base]
            predictions["B3"]=glob
            predictions["B4"]=[p+w*(c-p) for p,w,c in zip(base,g,glob)]
        if setting=="Native":
            path=PRED/f"{rv.ptag(name)}_b3win.npz"
            with np.load(path) as item:
                predictions["B5"]=[item[k] for k in item.files]
        else:
            predictions["B5"]=rv.with_b3({name:base})[f"{name}+B3"]
    stats, frames, paired, energies = {},[],[],[]
    for variant, pred in predictions.items():
        estimates,_,observations=summarize(pred,clean,records,supports,beats)
        key=dict(dataset="QTDB",setting=setting,method=LABEL.get(name,name),variant=variant)
        stats[variant]=estimates
        frames.extend(rows_for(estimates,key,len(clean),len(np.unique(records)),len(beats),len(pred)))
        if variant not in VARIANTS:
            continue
        for metric in ("normalized_qrs_energy","amplitude_energy","orthogonal_energy","amplitude_fraction"):
            energies.append(dict(**key,seed="metric-average",metric=metric,**estimate(estimates[metric])))
            if metric=="amplitude_fraction":
                for seed,(qr,*_) in zip(nseeds(name),observations):
                    amp,total=np.nanmean(qr[:,3]),np.nanmean(qr[:,2])
                    energies.append(dict(**key,seed=seed,metric=metric,value=amp/total,lo=np.nan,hi=np.nan))
            else:
                column=METRICS.index(metric)
                for seed,(qr,*_) in zip(nseeds(name),observations):
                    energies.append(dict(**key,seed=seed,metric=metric,value=np.nanmean(qr[:,column]),lo=np.nan,hi=np.nan))
    for variant, comparator in (("B2","B1"),("B3","B1"),("B4","B1"),("B5","B1"),("B3","B2"),("B4","B2-gated")):
        if variant not in stats or comparator not in stats:
            continue
        for metric in stats[variant]:
            a,b=stats[variant][metric],stats[comparator][metric]
            paired.append(dict(dataset="QTDB",setting=setting,method=LABEL.get(name,name),
                variant=variant,comparator=comparator,metric=metric,**estimate(a-b)))
            if metric.startswith(("H_","G_")):
                paired.append(dict(dataset="QTDB",setting=setting,method=LABEL.get(name,name),
                    variant=variant,comparator=comparator,metric=f"loss_{metric}",**estimate(abs(1-a)-abs(1-b))))
    return (frames,energies,paired)


def main():
    frames, energies, paired = [],[],[]
    with ProcessPoolExecutor(max_workers=8) as pool:
        for setting,names in (("Native",[*DEEP,*CLASSIC]),("Continuous",[*CONT,*CLASSIC])):
            data=cases(setting)
            for name in ["Noisy",*CLASSIC,*[n for n in names if n not in CLASSIC]]:
                path=WORK/f"qt_metrics_{setting}_{rv.ptag(name)}.pkl"
                if path.exists():
                    f,e,p=load(path)
                else:
                    f,e,p=compare(setting,name,data,pool)
                    with path.with_suffix(".part").open("wb") as stream:
                        pickle.dump((f,e,p),stream,pickle.HIGHEST_PROTOCOL)
                    path.with_suffix(".part").replace(path)
                frames.extend(f)
                energies.extend(e)
                paired.extend(p)
                print(setting,name,"QT correction metrics done",flush=True)
    df=pd.DataFrame(frames)
    df.to_csv(TABLE/"A3_QT_correction.csv",index=False)
    pd.DataFrame(paired).to_csv(TABLE/"A3_QT_paired.csv",index=False)
    pd.DataFrame(energies).to_csv(TABLE/"A2_error_decomposition.csv",index=False)
    df[df.metric.isin(["baseline_band_mse","abs_1_minus_k","ssd","dc_mean_error_mv","whole_rmse","supported_rmse",
                       "boundary_rmse","interior_rmse"])].to_csv(TABLE/"A6_filter_diagnostics.csv",index=False)


if __name__=="__main__":
    main()
