"""Patient-cluster analysis of archived, frozen PTB-XL measurements."""
from common import *
from measure_ptb import cohort_for, BASELINE, GLOBAL
import stage1_ptbxl as original
import pandas as pd

B = 4000
SEED = 20261211
DIRECTIONS = ("positive_to_negative", "negative_to_positive")


def cohort_data(label):
    source = cohort_for(label).set_index("ecg_id")
    metadata = pd.read_csv(ROOT/"data/ptb-xl/ptbxl_database.csv").set_index("ecg_id")
    rows, excluded = [], []
    for start in range(0, len(source), 60):
        done, bad, _ = load(ARCH/"work"/f"ptb_{label}_{start:04d}.pkl")
        ids = [int(i) for i,_ in [*done,*bad]]
        assert len(ids) == len(set(ids)) and set(ids) == set(source.iloc[start:start+60].index)
        rows.extend(done)
        excluded.extend(bad)
    ids = [i for i,_ in rows]
    assert len(ids) == {"LVH":1720,"Non-LVH":997}[label]
    meta = source.loc[ids].copy()
    for field in ("patient_id","sex","filename_hr"):
        np.testing.assert_array_equal(meta[field], metadata.loc[ids,field])
    assert meta.patient_id.notna().all()
    return meta, rows


def divide(num, den):
    return np.divide(num, den, out=np.full_like(num, np.nan, dtype=float), where=den!=0)


class Resampling:
    def __init__(self, patient_ids):
        patient_ids = np.asarray(patient_ids)
        self.patients, self.ids = np.unique(patient_ids, return_inverse=True)
        n = len(self.patients)
        rng = np.random.default_rng(SEED)
        self.weights = np.vstack([np.ones(n), rng.multinomial(n, np.full(n,1/n), B)]).astype(float)
        self.signs = rng.integers(0,2,(B,n),dtype=np.int8).astype(float)*2-1

    def sums(self, data):
        return np.column_stack([np.bincount(self.ids, weights=x, minlength=len(self.patients)) for x in np.asarray(data).T])

    def totals(self, data):
        return self.weights @ self.sums(data)

    def sign_p(self, diff):
        counts = self.sums(diff[:,None])[:,0]
        active = counts != 0
        if active.sum() == 0:
            return 1.0
        simulated = self.signs[:,active] @ counts[active]
        return (1 + np.count_nonzero(abs(simulated) >= abs(counts.sum()))) / (B+1)


def interval(draw):
    if not np.isfinite(draw[0]):
        return dict(value=np.nan, lo=np.nan, hi=np.nan)
    lo,hi = np.nanquantile(draw[1:],[.025,.975])
    return dict(value=float(draw[0]),lo=float(lo),hi=float(hi))


def point_metrics(old, new, res):
    lose, gain = old & ~new, ~old & new
    totals = res.totals(np.column_stack((old, ~old, lose, gain)))
    pos,neg,pn,np_ = totals.T
    n = pos+neg
    return (int(pos[0]),int(neg[0]),int(pn[0]),int(np_[0])), {
        DIRECTIONS[0]: divide(pn,pos), DIRECTIONS[1]: divide(np_,neg),
        "total_disagreement": divide(pn+np_,n), "net_positivity_change": divide(np_-pn,n)}


def add_holm(frame):
    for _,rows in frame.groupby("holm_family",sort=False):
        order = rows.sort_values("p_patient").index
        p = frame.loc[order,"p_patient"].to_numpy()
        frame.loc[order,"p_holm"] = np.minimum(1,np.maximum.accumulate(p*np.arange(len(p),0,-1)))
    return frame


def main():
    evidence = {label:cohort_data(label) for label in ("LVH","Non-LVH")}
    overlaps = set(evidence["LVH"][0].patient_id) & set(evidence["Non-LVH"][0].patient_id)
    inventory, summaries, transitions, comparisons, legacy = [], [], [], [], []
    equivalence=[]
    for label,(meta,rows) in evidence.items():
        counts = meta.patient_id.value_counts()
        inventory.extend(dict(cohort=label,ecg_id=ix,patient_id=int(row.patient_id),
            records_in_cohort=int(counts[row.patient_id]), appears_in_both=row.patient_id in overlaps)
            for ix,row in meta.iterrows())
        old = json.loads((ARCH/f"ptbxl_{label.lower()}_results.json").read_text(encoding="utf-8"))
        old_mcnemar = {(float(x["a"]),x["criterion"],x["direction"],x["method"],x["variant"]):x for x in old["mcnemar"]}
        optional = {}
        for f in sorted(WORK.glob(f"ptb_new_{label}_*.pkl")):
            optional.update(load(f))
        exists = set(optional)
        if exists and exists != set(meta.index):
            print(label, "partial new PTB outputs ignored",len(exists),flush=True)
            optional = {}
        for level in original.LEVELS:
            methods = list(rows[0][1][level][1])
            data = {key:np.stack([record[level][1][key][0] for _,record in rows]) for key in methods}
            for model in original.DEEP:
                scale = 1 / FILTER["methods"][model]["validation"]["k"]
                data[model,"Scalar"] = scale * data[model,BASELINE]
            if optional:
                for key in optional[rows[0][0]][level]["voltage"]:
                    values = np.stack([optional[i][level]["voltage"][key] for i,_ in rows])
                    if key in data:
                        np.testing.assert_allclose(data[key],values,atol=6e-5,rtol=2e-5)
                        abs_diff=np.abs(data[key]-values)
                        max_difference=float(abs_diff.max())
                        state_changes=0
                        for criterion in original.CRITERIA:
                            keep=meta.sex.isin([0,1]).to_numpy() if criterion=="Cornell" else np.ones(len(meta),bool)
                            sex=meta.sex.to_numpy()[keep]
                            archived_flag=original.clinically_positive(data[key][keep,:8],criterion,sex)
                            fresh_flag=original.clinically_positive(values[keep,:8],criterion,sex)
                            state_changes+=np.count_nonzero(archived_flag!=fresh_flag)
                        equivalence.append(dict(cohort=label,noise=level,model=LABEL.get(key[0],key[0]),
                            variant=key[1],records=len(meta),max_abs_voltage_difference_mv=max_difference,
                            voltage_threshold_changes=int(state_changes),source_for_reused_states="archived"))
                    else:
                        data[key] = values
            for criterion in original.CRITERIA:
                valid = meta.sex.isin([0,1]).to_numpy() if criterion=="Cornell" else np.ones(len(meta),bool)
                sex = meta.sex.to_numpy()[valid]
                res = Resampling(meta.patient_id.to_numpy()[valid])
                flags = {key:original.clinically_positive(voltage[valid,:8],criterion,sex) for key,voltage in data.items()}
                ref = flags.pop((original.CLEAN,BASELINE))
                fir = flags[original.FIR,BASELINE]
                old_block = old["clinical"][str(level)][criterion]
                for (model,variant), prediction in flags.items():
                    key = dict(cohort=label,noise=level,criterion=criterion,model=LABEL.get(model,model),variant=variant)
                    (n_pos,n_neg,n_pn,n_np), stats = point_metrics(ref,prediction,res)
                    base = flags.get((model,BASELINE))
                    fixed = added = 0
                    paired = np.zeros(B+1)
                    if base is not None:
                        bad0 = base != ref
                        bad1 = prediction != ref
                        fixed,added = int((bad0 & ~bad1).sum()), int((~bad0 & bad1).sum())
                        changed = res.totals(np.column_stack((bad1.astype(float)-bad0, np.ones(len(ref)))))
                        paired = divide(*changed.T)
                    transitions.append(dict(**key,n_records=len(ref),patients=len(res.patients),
                        n_reference_positive=n_pos,n_reference_negative=n_neg,n_positive_to_negative=n_pn,
                        n_negative_to_positive=n_np,n_total=n_pn+n_np,net_positive=n_np-n_pn,
                        corrected_disagreements=fixed,new_disagreements=added))
                    summaries.append(dict(**key,n_records=len(ref),patients=len(res.patients),
                        **{f"{name}_{stat}":v for name,draw in stats.items() for stat,v in interval(draw).items()},
                        **{f"change_vs_original_{stat}":v for stat,v in interval(paired).items()}))
                    if model not in original.DEEP:
                        continue
                    comparisons_to_make = [("FIR",fir)]
                    if variant != BASELINE and base is not None:
                        comparisons_to_make.append(("original",base))
                    if variant == GLOBAL and (model,"Scalar") in flags:
                        comparisons_to_make.append(("scalar", flags[model,"Scalar"]))
                    if variant == "QRS-gated" and (model,"Scalar-gated") in flags:
                        comparisons_to_make.append(("gated_scalar", flags[model,"Scalar-gated"]))
                    for comparator,other in comparisons_to_make:
                        _, cstats = point_metrics(ref,other,res)
                        for name in (*DIRECTIONS,"total_disagreement"):
                            event = (prediction != ref) & (ref if name==DIRECTIONS[0] else ~ref if name==DIRECTIONS[1] else True)
                            cmp = (other != ref) & (ref if name==DIRECTIONS[0] else ~ref if name==DIRECTIONS[1] else True)
                            old_key = (level,criterion,"+→−" if name==DIRECTIONS[0] else "−→+",model,variant)
                            earlier = old_mcnemar.get(old_key,{}) if name in DIRECTIONS and comparator=="FIR" else {}
                            comparisons.append(dict(**key,metric=name,comparator=comparator,
                                holm_family=f"{label}|{name}|{comparator}",
                                **interval(stats[name]-cstats[name]),p_patient=res.sign_p(event.astype(float)-cmp),
                                p_record=earlier.get("p"),p_holm_record=earlier.get("p_holm")))
                    hist = old_block.get(model,{}).get(variant,{})
                    if hist:
                        for name in DIRECTIONS:
                            v = hist[name]
                            est = interval(stats[name])
                            if v["rate"] is not None:
                                np.testing.assert_allclose(v["rate"],est["value"],atol=1e-14)
                            legacy.append(dict(**key,metric=name,record_value=v["rate"],
                                record_lo=v["ci"][0] if v["ci"] else None,record_hi=v["ci"][1] if v["ci"] else None,
                                patient_value=est["value"],patient_lo=est["lo"],patient_hi=est["hi"]))
        print(label,len(meta),len(counts),"multi",int((counts>1).sum()),"overlap",len(overlaps),flush=True)
    if equivalence:
        pd.DataFrame(equivalence).to_csv(TABLE/"A0_archived_voltage_check.csv",index=False)
    pd.DataFrame(inventory).to_csv(TABLE/"A4_patient_inventory.csv",index=False)
    pd.DataFrame(legacy).to_csv(TABLE/"A4_old_vs_new_statistics.csv",index=False)
    results=add_holm(pd.DataFrame(comparisons))
    archived=results[results.p_record.notna()].copy()
    archived=add_holm(archived)
    results.loc[archived.index,"p_holm_patient_archive_family"]=archived.p_holm
    for _,subset in archived.groupby("holm_family"):
        ordered=subset.sort_values("p_record")
        expected=np.minimum(1,np.maximum.accumulate(ordered.p_record.to_numpy()*np.arange(len(ordered),0,-1)))
        np.testing.assert_allclose(expected,ordered.p_holm_record,atol=1e-14,rtol=1e-12)
    results.to_csv(TABLE/"A4_patient_bootstrap_results.csv",index=False)
    pd.DataFrame(summaries).to_csv(TABLE/"A5_total_disagreement.csv",index=False)
    pd.DataFrame(transitions).to_csv(TABLE/"A5_transition_counts.csv",index=False)


if __name__ == "__main__":
    main()
