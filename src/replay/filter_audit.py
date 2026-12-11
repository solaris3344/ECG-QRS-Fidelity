"""Audit fixed classical filter implementation and measured QRS alignment."""
from qt_metrics import *
from scipy.signal import kaiserord

def main():
    taps,beta=kaiserord(61/4.5,.07/(FS/2))
    rows=[]
    for setting,width in (("Native",512),("Continuous",3600)):
        clean,noisy,record,a,support,beats=cases(setting)
        for name in [*CLASSIC,"Multibranch LANLD"]:
            pred=archived(name,1,setting)
            cl=Clusters(record)
            win=np.array([i for i,_ in beats])
            delta=np.array([rv._lag(pred[i],clean[i],b["r"]) for i,b in beats])*(1000/FS)
            meta=dict(dataset="QTDB",setting=setting,method=LABEL.get(name,name),n_records=len(cl.keys),n_beats=len(beats),
                      n_samples=width)
            for metric,values in figures(cl,win,delta):
                rows.append(dict(**meta,metric=metric,**estimate(values)))
    pd.DataFrame(rows).to_csv(TABLE/"A6_classical_alignment.csv",index=False)
    note={"repository_fir_taps_at_both_stages":taps,"repository_fir_kaiser_beta":beta,
          "repository_fir_cutoffs_hz":[.67,150.],"repository_iir_order_at_both_stages":4,
          "repository_iir_cutoffs_hz":[.67,150.],"zero_phase_fir_taps":1441,
          "zero_phase_fir_cutoff_hz":.67,"zero_phase_fir_padding":"reflect 1441 before forward and backward passes",
          "repository_fir_padding":"reverse prefix and constant suffix before SciPy odd filtfilt extension if length < 3*taps",
          "same_reference_per_setting":True,"native_vs_continuous_reference_note":"Different archived segments and noise realizations; all methods share clean reference and input per setting.",
          "native_fft_delta_hz":FS/512,"continuous_fft_delta_hz":FS/3600,
          "native_baseline_below_point_five_hz_is_dc_only":True,
          "comparison_ssd":"sum of radians-free squared mV errors over the full selected signal; counts differ between settings",
          "alignment_used_for_diagnostics_only":True}
    (TABLE/"A6_filter_implementation.json").write_text(json.dumps(note,indent=2),encoding="utf-8")
    print("FIR taps",taps,flush=True)

def figures(cl,windows,delta):
    groups=cl.ids[windows]
    return [("median_lag_ms",cl.median(delta,groups)),
            ("mean_absolute_lag_ms",cl.mean(abs(delta),groups)),
            ("fraction_nonzero_lag",cl.mean(delta!=0,groups))]

if __name__=="__main__":
    main()
