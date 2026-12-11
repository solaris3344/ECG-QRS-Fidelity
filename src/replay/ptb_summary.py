"""Read PTB-XL per-record metrics and retain patient blocks for all contrasts."""
from patient import *
from ptb_infer import METRICS
from qt_metrics import F,BANDS
from scipy.stats import norm

VARIANT={"Noisy":"B0","Uncorrected":"B1","Scalar":"B2","Scalar-gated":"B2-gated",
         "Global":"B3","QRS-gated":"B4","Phase-locked":"B5"}
BAND_MASK=(F>=5)&(F<40)


def waveform(meta, all_rows, level, cohort):
    res=Resampling(meta.patient_id)
    rows=[all_rows[i][level]["wave"] for i in meta.index]
    values={}
    for name,method in rows[0]:
        metrics,cross,power,out=zip(*(row[name,method] for row in rows))
        vals=np.array(metrics)
        n=np.isfinite(vals)
        weighted=res.totals(np.column_stack([np.where(n,vals,0),n]))
        mean=divide(weighted[:,:len(METRICS)],weighted[:,len(METRICS):])
        stats={key:mean[:,j] for j,key in enumerate(METRICS)}
        stats["amplitude_fraction"]=divide(stats["amplitude_energy"],stats["normalized_qrs_energy"])
        spectra=np.column_stack([np.real(np.array(cross))[:,BAND_MASK],np.imag(np.array(cross))[:,BAND_MASK],
                                np.array(power)[:,BAND_MASK],np.array(out)[:,BAND_MASK]])
        m=BAND_MASK.sum()
        spectra_draw=res.totals(spectra)
        cross=spectra_draw[:,:m]+1j*spectra_draw[:,m:2*m]
        den=spectra_draw[:,2*m:3*m]
        h=divide(abs(cross),den)
        g=np.sqrt(divide(spectra_draw[:,3*m:],den))
        for lo,hi in BANDS:
            select=(F[BAND_MASK]>=lo)&(F[BAND_MASK]<hi)
            stats[f"H_{lo}_{hi}"]=h[:,select].mean(axis=1)
            stats[f"G_{lo}_{hi}"]=g[:,select].mean(axis=1)
        key=(LABEL.get(name,name),"B6" if name==original.FIR else VARIANT[method])
        values[key]=stats
    frames, paired=[],[]
    for (name,v), stats in values.items():
        key=dict(dataset="PTB-XL",setting=cohort,noise=level,method=name,variant=v,
                 n_records=len(meta),n_patients=len(res.patients),n_seeds=1 if v in ("B0","B6") else 3,
                 gain_unit="mean over beats, leads II/V5, seeds and ECG records")
        frames.extend(dict(**key,metric=m,**interval(d)) for m,d in stats.items())
        comparator={"B2":"B1","B2-gated":"B2","B3":"B2","B4":"B2-gated","B5":"B1"}.get(v)
        if comparator is None:
            continue
        ref=values[name,comparator]
        for m,d in stats.items():
            paired.append(dict(**key,metric=m,comparator=comparator,**interval(d-ref[m])))
            if m.startswith(("H_","G_")):
                paired.append(dict(**key,metric="loss_"+m,comparator=comparator,
                    **interval(abs(1-d)-abs(1-ref[m]))))
    return frames,paired


def main():
    measures,pairs=[],[]
    for label in ("LVH","Non-LVH"):
        meta,_=cohort_data(label)
        enhanced={}
        for f in sorted(WORK.glob(f"ptb_new_{label}_*.pkl")):
            newest=load(f)
            assert not newest.keys() & enhanced.keys()
            enhanced.update(newest)
        if set(enhanced)!=set(meta.index):
            raise ValueError((label,len(enhanced),len(meta)))
        for level in original.LEVELS:
            t,p=waveform(meta,enhanced,level,label)
            measures.extend(t)
            pairs.extend(p)
            print("PTB enhanced",label,level,flush=True)
    pd.DataFrame(measures).to_csv(TABLE/"A3_PTB_correction.csv",index=False)
    pd.DataFrame(pairs).to_csv(TABLE/"A3_PTB_paired.csv",index=False)
    for inputs,output in ((["A3_QT_correction.csv","A3_PTB_correction.csv"],"A3_correction_comparison.csv"),
                           (["A3_QT_paired.csv","A3_PTB_paired.csv"],"A3_paired_differences.csv")):
        pd.concat([pd.read_csv(TABLE/n) for n in inputs],ignore_index=True).to_csv(TABLE/output,index=False)

if __name__=="__main__":
    main()
