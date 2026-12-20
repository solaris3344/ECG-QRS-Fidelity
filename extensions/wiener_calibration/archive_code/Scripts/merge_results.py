"""Merge the QT and PTB-XL outputs, apply Holm adjustment and check archived comparator values."""
import numpy as np
import pandas as pd

from calibrate import OUT, WORK, PREVIOUS
from paired import adjust


def read(path):
    return pd.read_csv(path,encoding="utf-8")


def prepare():
    e=pd.concat([read(WORK/"qt_wiener.csv"),read(WORK/"ptb_wiener.csv")],ignore_index=True)
    p0=pd.concat([read(WORK/"qt_paired.csv"),read(WORK/"ptb_paired.csv")],ignore_index=True)
    p=adjust(p0.to_dict("records"))
    for frame in (e,p):
        frame["variant_calibration"]=np.where(frame.variant.str.startswith("Independent"),"PTB-XL disjoint, a=0",
                np.where(frame.variant.isin(("Original","Zero-phase FIR")),"none","marked QT validation"))
    p["comparator_calibration"]=np.where(p.comparator.str.startswith("Independent"),"PTB-XL disjoint, a=0",
                np.where(p.comparator.isin(("Original","Zero-phase FIR")),"none","marked QT validation"))
    a=read(OUT/"Orthogonal_Residual_Analysis.csv")
    assert not e.duplicated(["dataset","setting","noise","model","domain","criterion","variant","metric"]).any()
    assert not p.duplicated(["dataset","setting","noise","model","domain","criterion","variant","comparator","metric"]).any()
    assert (p.p_holm.dropna()>=p.loc[p.p_holm.notna(),"p"]-1e-12).all()
    assert (e.valid_draws==4000).all()
    primary=p[(p.variant=="Wiener zero-phase")&(p.comparator=="Inverse")]
    spectrum=primary[primary.metric=="loss_H_25_40"]
    assert len(spectrum.query('dataset=="QTDB"'))==12 and len(spectrum.query('dataset=="PTB-XL"'))==16
    assert len(primary[primary.metric=="total_disagreement"])==48
    # Check numerical consistency with the preceding fixed-comparator results.
    old=read(PREVIOUS/"Tables/A5_total_disagreement.csv")
    key={"Original":"Uncorrected","Scalar":"Scalar","Inverse":"Global","Zero-phase FIR":"Uncorrected"}
    old_map={(r.cohort,str(r.noise),r.criterion,r.model,r.variant):r.total_disagreement_value
             for r in old.itertuples()}
    n_checked=0
    for r in e[(e.metric=="total_disagreement")&e.variant.isin(key)].itertuples():
        model="Zero-phase FIR (0.67 Hz)" if r.variant=="Zero-phase FIR" else r.model
        v=old_map[(r.setting,str(r.noise),r.criterion,model,key[r.variant])]
        np.testing.assert_allclose(r.value,v,rtol=1e-12,atol=1e-12)
        n_checked+=1
    assert n_checked==192
    e.to_csv(OUT/"Wiener_Comparison.csv",index=False,encoding="utf-8")
    p.to_csv(OUT/"Paired_Statistical_Results.csv",index=False,encoding="utf-8")
    return e,p,a,n_checked


if __name__=="__main__":
    e,p,a,count=prepare()
    print(f"Verified {len(e)} estimates, {len(p)} paired contrasts and {count} archived voltage points.")
