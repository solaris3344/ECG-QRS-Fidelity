"""PTB-XL Wiener inference and evaluation on the archived patient cohorts."""
import argparse
import json
from hashlib import file_digest, sha256
from time import perf_counter
from concurrent.futures import ThreadPoolExecutor
from collections import Counter

import numpy as np

from calibrate import (WORK, PREVIOUS, ROOT, FILTER, DESIGN, accumulated, bank,
                       corrected, filter_target, load, rv, save)
from common import pilot
from patient import cohort_data
from ptb_infer import waveform, SPECTRAL_OFFSETS, BASELINE_OFFSETS
from measure_ptb import KEEP, LABELS, extract_peaks, measures, cohort_for
import stage1_ptbxl as old
import pandas as pd

MODEL_NAMES=old.DEEP
TRAINING_MANIFEST=PREVIOUS/"EXPERIMENT_MANIFEST.json"
CAP_N=80
CAP_SEED=20261212
INDEPENDENT_METHODS=("Independent scalar","Independent inverse","Independent Wiener zero-phase")


def model_weights():
    manifest=json.loads(TRAINING_MANIFEST.read_text(encoding="utf-8"))
    chosen={m:manifest["checkpoint_seeds"][m] for m in MODEL_NAMES}
    assert all([r["seed"] for r in chosen[m]]==rv.SEEDS for m in MODEL_NAMES)
    for m,rows in chosen.items():
        for r in rows:
            path=Path(rv.wpath(m,r["seed"]))
            with path.open("rb") as f:
                assert file_digest(f,"sha256").hexdigest()==r["weights_sha256"]
    return {m:[rv.load_model(m,s) for s in rv.SEEDS] for m in MODEL_NAMES}


def fit_independent(models,nk):
    manifest=json.loads(TRAINING_MANIFEST.read_text(encoding="utf-8"))
    fitted,validation,test,prior=map(lambda k:set(manifest[k]),("fitting_records","validation_records","test_records","inverse_design_records"))
    assert len(fitted)==len(validation)==90 and len(test)==14 and not (fitted|validation)&test
    assert prior<=fitted and len(prior)==80
    qt_files={p.stem for p in (ROOT/"data/qt-database-1.0.0").rglob("*.dat")}
    qt_reference=set(load(ROOT/"data/QTDatabase.pkl"))
    assert fitted|test <= qt_files

    metadata=pd.read_csv(ROOT/"data/ptb-xl/ptbxl_database.csv")
    evaluated=pd.concat([cohort_for(label) for label in ("LVH","Non-LVH")])
    excluded=set(evaluated.patient_id.dropna().astype(int))
    quality_fields=("baseline_drift","static_noise","burst_noise","electrodes_problems")
    quality=metadata[list(quality_fields)].fillna("").apply(lambda x:x.str.strip().eq("")).all(axis=1)
    eligible=metadata.loc[quality & metadata.patient_id.notna() & ~metadata.patient_id.isin(excluded)].copy()
    assert not set(eligible.patient_id.astype(int))&excluded
    eligible["rank"]=eligible.ecg_id.map(lambda z:sha256(f"{CAP_SEED}:{z}".encode()).hexdigest())
    eligible=eligible.sort_values("rank").drop_duplicates("patient_id")
    calibration=[]
    rejected=Counter()
    for row in eligible.itertuples(index=False):
        if not (ROOT/"data/ptb-xl"/(row.filename_hr+".dat")).exists():
            rejected["missing local waveform"]+=1
            continue
        signal=old.read_signal(row.filename_hr)
        if signal is None:
            rejected["nonfinite signal"]+=1
            continue
        _,r=extract_peaks(signal,nk)
        if len(r)<3:
            rejected["insufficient R peaks"]+=1
            continue
        calibration.append((int(row.patient_id),int(row.ecg_id),signal[KEEP],r))
        if len(calibration)==CAP_N:
            break
    assert len(calibration)==CAP_N and len({x[0] for x in calibration})==CAP_N
    assert not {x[0] for x in calibration}&excluded
    assert not {x[1] for x in calibration}&set(evaluated.ecg_id)
    # Calibration uses a=0. Neither the evaluation noise recordings nor the evaluation subjects are reused.
    clean=np.stack([x[2] for x in calibration])
    lead=(LABELS.index("II"),LABELS.index("V5"))
    windows=[(i,r[:,None]+SPECTRAL_OFFSETS) for i,(_,_,_,r) in enumerate(calibration)]
    reference=np.concatenate([clean[i,list(lead)][:,sl].reshape(-1,len(SPECTRAL_OFFSETS)) for i,sl in windows])
    iso_ix=[sl[:,0,None]+BASELINE_OFFSETS for _,sl in windows]

    def windows_of(x):
        return np.concatenate([x[i,list(lead)][:,sl].reshape(-1,len(SPECTRAL_OFFSETS)) for i,sl in windows])

    def remove_baseline(x):
        return np.concatenate([(x[i,list(lead)][:,sl]-x[i,list(lead)][:,iso_ix[j]].mean(-1,keepdims=True)).reshape(-1,len(SPECTRAL_OFFSETS))
                              for j,(i,sl) in enumerate(windows)])
    x_baseline=remove_baseline(clean)
    energy=(x_baseline*x_baseline).sum(-1)
    assert (energy>0).all()
    out={}
    for m,group in models.items():
        obs=[old.batch_ola(model,clean.reshape(-1,3600)).reshape(clean.shape) for model in group]
        spectra=accumulated(reference,[windows_of(z) for z in obs])
        cross,px,pz=spectra
        cap,taps=[FILTER["methods"][m]["selected"][k] for k in ("cap","taps")]

        def criterion(coeff):
            losses=[]; gains=[]
            for obs_seed in obs:
                x=obs_seed if coeff is None else corrected(obs_seed,coeff)
                losses.append(float(np.square(x[:,list(lead)]-clean[:,list(lead)]).sum(-1).mean()))
                gains.append((x_baseline*remove_baseline(x)).sum(-1)/energy)
            return dict(ssd=float(np.mean(losses)),k=float(np.median(np.mean(gains,axis=0))))

        base=criterion(None)
        inverse,_,_=filter_target(abs(cross)/np.maximum(px,1e-20),cap,taps)
        inv=criterion(inverse)
        out[m]=dict(calibration=base,cap=cap,taps=taps,scalar=1/base["k"],
                    inverse=dict(**inv,eligible=inv["ssd"]<=1.10*base["ssd"],coeff=inverse.tolist()),
                    wiener=bank(spectra,cap,taps,base,criterion))
        print("Independent calibration",m,flush=True)
    return dict(models=out,sample=dict(source="PTB-XL v1.0.3, quality-eligible outside both evaluation selections",
       n_patients=CAP_N,exclusion_union_patients=len(excluded),eligible_unique_patients=len(eligible),seed=CAP_SEED,
       excluded_quality_before_selection=int((~quality).sum()),rejected_during_selection=dict(rejected),
       n_records=CAP_N,n_r_peaks=sum(len(p) for _,_,_,p in calibration),
       noise_amplitude=0,qt_files=len(qt_files),qt_unrepresented=sorted(qt_files-(fitted|validation|test)),
       qt_reference_export=len(qt_reference),calibration_evaluation_patient_overlap=0,
       qc_partition_fitting_overlap=80,
       design_note="Shared acquisition dataset with PTB-XL evaluation, patient disjoint and no shared added noise. Native QT training used no PTB-XL."))


def regenerate_base(meta,items,models,qt,independent,noise,nk,pool):
    blocks=[]
    for i,archive in items:
        patient=meta.loc[i]
        x=old.read_signal(patient.filename_hr)
        assert x is not None
        _,r=extract_peaks(x,nk)
        x=x[KEEP]
        no=old.make_noise(x,i,noise)
        assert len(r)>=3 and all(a[1]==archive[k][0] for k,a in zip(old.LEVELS,no))
        blocks.append((i,x,r,no))
    signals=np.concatenate([v[0] for _,_,_,no in blocks for v in no])
    all_model={m:np.stack([old.batch_ola(nn,signals) for nn in group]) for m,group in models.items()}

    def measure(payload):
        j,(i,clean,r,_) = payload
        results={}
        for k,level in enumerate(old.LEVELS):
            off=(j*len(old.LEVELS)+k)*len(KEEP)
            results[level]={}
            for model in MODEL_NAMES:
                base=all_model[model][:,off:off+len(KEEP)]
                filt={}
                for mode in DESIGN:
                    sel=qt[model]["wiener"][mode]["selected"]
                    if sel:
                        filt[mode]=corrected(base,sel["coeff"])
                if model in independent:
                    ind=independent[model]
                    filt[INDEPENDENT_METHODS[0]]=base*ind["scalar"]
                    # Record the fixed independent inverse as a sensitivity even if the validation
                    # ceiling flags it. The flag accompanies its result and never changes on test.
                    filt[INDEPENDENT_METHODS[1]]=corrected(base,ind["inverse"]["coeff"])
                    sel=ind["wiener"][DESIGN[0]]["selected"]
                    if sel:
                        filt[INDEPENDENT_METHODS[2]]=corrected(base,sel["coeff"])
                z={k:(waveform(clean,p,r),np.mean([measures(v,r) for v in p],axis=0)) for k,p in filt.items()}
                # Run one small base comparison per chunk to verify archive reproducibility.
                if j==0:
                    z["audit_reference"]=np.mean([measures(v,r) for v in base],axis=0)
                results[level][model]=z
        return i,results
    return dict(pool.map(measure,enumerate(blocks)))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cohort",choices=["LVH","Non-LVH"])
    p.add_argument("--calibration-only",action="store_true")
    args=p.parse_args()
    sys.path.insert(0,str(old.WORK/"deps"))
    import neurokit2 as nk
    models=model_weights()
    ind=WORK/"calibration_independent.json"
    if not ind.exists():
        save(ind,fit_independent(models,nk))
    if args.calibration_only:
        return
    independent=json.loads(ind.read_text(encoding="utf8"))["models"]
    qt=json.loads((WORK/"calibration_qt.json").read_text(encoding="utf8"))["models"]
    noise=pilot.noise_halves()["test"]
    with ThreadPoolExecutor(max_workers=6) as pool:
        for cohort in ([args.cohort] if args.cohort else ("LVH","Non-LVH")):
            meta,old_rows=cohort_data(cohort)
            for idx in range(0,len(old_rows),60):
                out=WORK/f"ptb_wiener_{cohort}_{idx:04d}.pkl"
                if out.exists():
                    continue
                clock=perf_counter()
                chunk=old_rows[idx:idx+60]
                reference=dict(chunk)
                data={}
                max_diff=0.
                for start in range(0,len(chunk),10):
                    result=regenerate_base(meta,chunk[start:start+10],models,qt,independent,noise,nk,pool)
                    for i,res in result.items():
                        for level,frame in res.items():
                            for m,d in frame.items():
                                if "audit_reference" in d:
                                    audit=d.pop("audit_reference")
                                    expected=reference[i][level][1][m,"Uncorrected"][0]
                                    err=float(np.max(abs(audit-expected)))
                                    max_diff=max(max_diff,err)
                                    np.testing.assert_allclose(audit,expected,atol=6e-5,rtol=2e-5)
                    data.update(result)
                import pickle
                temporary=out.with_suffix(".part")
                with temporary.open("wb") as f:
                    pickle.dump(data,f,pickle.HIGHEST_PROTOCOL)
                temporary.replace(out)
                print(cohort,idx,len(data),round(perf_counter()-clock,1),"s","max audit mV",max_diff,flush=True)


if __name__=="__main__":
    main()

