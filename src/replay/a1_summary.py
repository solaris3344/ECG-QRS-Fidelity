"""Run the common QT low-noise analysis from checkpoint predictions."""
from qt_metrics import *


def main():
    results,curves,native_full=[],[],[]
    for setting,names in (("Native",[*DEEP,*CLASSIC]),("Continuous",[*CONT,*CLASSIC])):
        x,y,record,a,support,beats=cases(setting)
        if setting=="Native":
            keep=np.array([i for i,_ in beats])
        else:
            keep=np.flatnonzero(a==.5)
        mapping={i:j for j,i in enumerate(keep)}
        fixed_beats=[(mapping[i],b) for i,b in beats if i in mapping]
        fixed_support=[support[i] for i in keep]
        x0,y0,r0=x[keep],y[keep],record[keep]
        reference_noise=(y0.astype(float)-x0)/a[keep,None]
        baseline={}
        for model in ["Noisy",*names]:
            nseed=nseeds(model) if model!="Noisy" else [1]
            for level in LEVELS:
                paths=[WORK/f"a1_{setting}_{rv.ptag(model)}_s{s}_{level:g}.npz" for s in nseed]
                full=None
                if model=="Noisy":
                    pred=[x0+level*reference_noise]
                elif all(path.exists() for path in paths):
                    full=[np.load(path)["prediction"] for path in paths]
                    pred=[p[keep] for p in full] if setting=="Native" else full
                elif setting=="Native" and model=="DeScoD-ECG":
                    path=WORK/f"a1_Native_DeScoD-ECG_s1_{level:g}_annotated.npz"
                    if not path.exists():
                        print("Pending",setting,model,level,flush=True)
                        continue
                    with np.load(path) as f:
                        np.testing.assert_array_equal(f["indices"],keep)
                        pred=[f["prediction"]]
                else:
                    print("Pending",setting,model,level,flush=True)
                    continue
                res,curve,_=summarize(pred,x0,r0,fixed_support,fixed_beats,curve=True)
                for label in ("H","G"):
                    res[label+"_5_25_minus_7_25"]=res[label+"_5_25"]-res[label+"_7_25"]
                if level>0:
                    qrs=res["qrs_peak_to_peak_error_mv"]
                    if model=="Noisy":
                        baseline[level]=qrs
                    den=baseline[level]
                    res["qrs_amplitude_error_to_input_ratio"]=np.divide(qrs,den,out=np.full_like(qrs,np.nan),where=den>0)
                key=dict(setting=setting,method=LABEL.get(model,model),noise=level,
                         window_coverage="common annotated windows" if setting=="Native" else "all selected continuous segments")
                results.extend(rows_for(res,key,len(x0),len(set(r0)),len(fixed_beats),len(nseed)))
                curves.extend(dict(**key,frequency=f,metric=m,value=v,lo=lo,hi=hi) for f,m,v,lo,hi in curve)
                if setting=="Native" and full is not None:
                    cl=Clusters(record)
                    e=np.mean([np.sum((p.astype(float)-x)**2,axis=1) for p in full],axis=0)
                    native_full.append(dict(method=LABEL.get(model,model),noise=level,n_windows=len(x),
                                            n_records=len(set(record)),n_seeds=len(nseed),metric="ssd",**estimate(cl.mean(e,cl.ids))))
            print("A1 summarized",setting,model,flush=True)
    pd.DataFrame(results).to_csv(TABLE/"A1_clean_input_results.csv",index=False)
    pd.DataFrame(curves).to_csv(TABLE/"A1_frequency_curves.csv",index=False)
    pd.DataFrame(native_full).to_csv(TABLE/"A1_native_full_SSD_context.csv",index=False)

if __name__=="__main__":
    main()
