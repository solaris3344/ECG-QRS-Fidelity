"""Tasks 1 and 2: paired contrasts versus the FIR (and x_lp versus inverse / phase-locked), Holm families, K1."""
import json

from s3common import *  # noqa: F403
import pandas as pd  # noqa: E402
from patient import Resampling  # noqa: E402
from measure_ptb import cohort_for  # noqa: E402

B = 4000
VARIANTS_T1 = ("Uncorrected", "Inverse", "Phase-locked")
QT_LEVELS = (0.2, 0.5, 1.0, 1.5, 2.0)
PTB_LEVELS = (0.5, 1.0, 1.5, 2.0)
MODELS_QT = [LABEL.get(m, m) for m in QT_MODELS]
MODELS_PTB = [LABEL.get(m, m) for m in PTB_MODELS]
CONT_METRICS = ("baseline_mse", "st_error_mv", "abs_1_minus_k", "band_loss_25_40")


def ci(draw):
    lo, hi = np.nanquantile(draw[1:], [.025, .975])
    return float(draw[0]), float(lo), float(hi)


def centered_p(draw):
    d0, rest = draw[0], draw[1:]
    rest = rest[np.isfinite(rest)]
    if d0 == 0 or not np.isfinite(d0):
        return 1.0
    return float((1 + np.count_nonzero(abs(rest - d0) >= abs(d0))) / (len(rest) + 1))


def holm(frame, family_cols, p_col="p", out_col="p_holm"):
    frame[out_col] = np.nan
    for _, rows in frame.groupby(family_cols, sort=False):
        order = rows.sort_values(p_col).index
        p = frame.loc[order, p_col].to_numpy()
        frame.loc[order, out_col] = np.minimum(1, np.maximum.accumulate(p * np.arange(len(p), 0, -1)))
    return frame


def verdict(row):
    if row.p_holm < 0.05 and row.hi < 0:
        return "better"
    if row.p_holm < 0.05 and row.lo > 0:
        return "worse"
    return "n.s."


# ---------------------------------------------------------------- QT
def qt_tables():
    res = load(WORK / "qt_draws.pkl")
    levels, contrasts = [], []
    for a in QT_LEVELS:
        draws = res[a]["draws"]
        for (model, variant), d in draws.items():
            for metric in (*CONT_METRICS, "median_k", "H_25_40"):
                v, lo, hi = ci(d[metric])
                levels.append(dict(dataset="QT", level=a, model=model, variant=variant, metric=metric,
                                   value=v, lo=lo, hi=hi, n_instances=res[a]["n_instances"],
                                   n_records=res[a]["n_records"], n_beats=res[a]["n_beats"]))
            if model in ("Noisy", "FIR"):
                continue
            comparators = [("FIR", draws["FIR", "FIR"])]
            if variant == "x_lp":
                comparators += [(f"{model} Inverse", draws[model, "Inverse"]),
                                (f"{model} Phase-locked", draws[model, "Phase-locked"])]
            for cname, cd in comparators:
                for metric in CONT_METRICS:
                    diff = d[metric] - cd[metric]
                    v, lo, hi = ci(diff)
                    contrasts.append(dict(dataset="QT", cohort="QT continuous", level=a, model=model, variant=variant,
                                          comparator="FIR" if cname == "FIR" else cname.rsplit(" ", 1)[1],
                                          metric=metric, diff=v, lo=lo, hi=hi, p=centered_p(diff)))
    return pd.DataFrame(levels), pd.DataFrame(contrasts)


# ---------------------------------------------------------------- PTB-XL
def positive(v, criterion, sex):
    if criterion == "Sokolow-Lyon":
        return v[:, 0] >= 3.5
    return v[:, 1] > np.where(sex == 0, 2.8, 2.0)


def ptb_cohort(label):
    meta = cohort_for(label).set_index("ecg_id")
    data = {}
    for start in range(0, len(meta), 60):
        data.update(load(WORK / f"ptb_{label}_{start:04d}.pkl"))
    ids = sorted(data)
    assert len(ids) == {"LVH": 1720, "Non-LVH": 997}[label], len(ids)
    return meta.loc[ids], ids, data


def ptb_tables():
    levels, contrasts = [], []
    for label in ("LVH", "Non-LVH"):
        meta, ids, data = ptb_cohort(label)
        sex = meta.sex.to_numpy()
        res = Resampling(meta.patient_id.to_numpy())
        band = (qt_metrics.F >= 25) & (qt_metrics.F < 40)
        assert len(qt_metrics.F) == len(data[ids[0]][0.5]["wave"]["FIR", "FIR"][1][0])
        for a in PTB_LEVELS:
            keys = list(data[ids[0]][a]["voltage"])
            volt = {k: np.stack([data[i][a]["voltage"][k] for i in ids]) for k in keys}
            draws, per_ecg = {}, {}
            for key in keys:
                if key == ("Clean", "Clean"):
                    continue
                d = {}
                wave = [data[i][a]["wave"][key] for i in ids]
                for metric in ("baseline_mse", "st_error_mv", "abs_1_minus_k"):
                    x = np.array([w[0][metric] for w in wave], float)
                    ok = np.isfinite(x)
                    t = res.totals(np.column_stack([np.where(ok, x, 0), ok.astype(float)]))
                    d[metric] = t[:, 0] / t[:, 1]
                    per_ecg[key, metric] = np.where(ok, x, 0.0), ok
                cross = np.stack([w[1][0] for w in wave])
                ref = np.stack([w[1][1] for w in wave])
                tc = res.totals(cross.real) + 1j * res.totals(cross.imag)
                tr = res.totals(ref)
                h = (abs(tc) / np.maximum(tr, 1e-20))[:, band].mean(axis=1)
                d["H_25_40"], d["band_loss_25_40"] = h, abs(1 - h)
                for criterion in ("Cornell", "Sokolow-Lyon"):
                    valid = np.isin(sex, [0, 1]) if criterion == "Cornell" else np.ones(len(ids), bool)
                    r = positive(volt["Clean", "Clean"], criterion, sex)
                    p = positive(volt[key], criterion, sex)
                    dis = ((r != p) & valid).astype(float)
                    t = res.totals(np.column_stack([dis, valid.astype(float)]))
                    d[f"D_{criterion}"] = 100 * t[:, 0] / t[:, 1]
                    per_ecg[key, f"D_{criterion}"] = dis, valid
                draws[key] = d
                for metric, x in d.items():
                    v, lo, hi = ci(x)
                    levels.append(dict(dataset="PTB-XL", cohort=label, level=a, model=key[0], variant=key[1],
                                       metric=metric, value=v, lo=lo, hi=hi, n_ecgs=len(ids),
                                       n_patients=len(res.patients)))
            for key, d in draws.items():
                if key[0] in ("Noisy", "FIR"):
                    continue
                comparators = [(("FIR", "FIR"), "FIR")]
                if key[1] == "x_lp":
                    comparators += [((key[0], "Inverse"), "Inverse"), ((key[0], "Phase-locked"), "Phase-locked")]
                for ckey, cname in comparators:
                    for metric in (*CONT_METRICS, "D_Cornell", "D_Sokolow-Lyon"):
                        diff = d[metric] - draws[ckey][metric]
                        v, lo, hi = ci(diff)
                        if metric.startswith("D_"):
                            x1, valid = per_ecg[key, metric]
                            x0, _ = per_ecg[ckey, metric]
                            p = res.sign_p(np.where(valid, x1 - x0, 0.0))
                        else:
                            p = centered_p(diff)
                        contrasts.append(dict(dataset="PTB-XL", cohort=label, level=a, model=key[0], variant=key[1],
                                              comparator=cname, metric=metric, diff=v, lo=lo, hi=hi, p=p))
        print("PTB", label, "done", flush=True)
    return pd.DataFrame(levels), pd.DataFrame(contrasts)


def finalize(contrasts):
    t1 = contrasts[(contrasts.comparator == "FIR") & contrasts.variant.isin(VARIANTS_T1)].copy()
    t1 = holm(t1, ["dataset", "cohort", "metric"])
    t1["verdict"] = t1.apply(verdict, axis=1)
    t1["family"] = "Task 1 (vs FIR, without x_lp)"
    ext = contrasts[contrasts.comparator == "FIR"].copy()
    ext = holm(ext, ["dataset", "cohort", "metric"])
    ext["verdict"] = ext.apply(verdict, axis=1)
    ext["family"] = "Task 2 extended (vs FIR, with x_lp)"
    xlp_vs = contrasts[contrasts.comparator != "FIR"].copy()
    xlp_vs = holm(xlp_vs, ["dataset", "cohort", "metric", "comparator"])
    xlp_vs["verdict"] = xlp_vs.apply(verdict, axis=1)
    xlp_vs["family"] = "Task 2 (x_lp vs inverse / phase-locked)"
    return t1, ext, xlp_vs


def k1(ext, xlp_vs):
    ptb = ext[(ext.dataset == "PTB-XL") & (ext.cohort == "LVH") & (ext.level == 0.5) & (ext.model == "DeepFilter")
              & (ext.variant == "x_lp") & (ext.metric == "D_Cornell")]
    qt = ext[(ext.dataset == "QT") & (ext.level == 0.5) & (ext.model == "DeepFilter") & (ext.variant == "x_lp")
             & ext.metric.isin(["baseline_mse", "st_error_mv"])].copy()
    if ptb.empty or len(qt) != 2:
        return dict(status="not evaluable", reason="x_lp missing for DeepFilter")
    p = qt.sort_values("p").p.to_numpy()
    adj = np.minimum(1, np.maximum.accumulate(p * np.arange(len(p), 0, -1)))
    qt = qt.sort_values("p").assign(p_holm_k1=adj)
    part1 = bool(ptb.hi.iloc[0] < 1.0)
    part2_rows = qt[(qt.p_holm_k1 < 0.05) & (qt.hi < 0)]
    part2 = bool(len(part2_rows))
    return dict(
        met=part1 and part2,
        part1=dict(rule="PTB-XL LVH a=0.5, DeepFilter x_lp minus FIR, Cornell D: upper 95% CI < 1 pp",
                   diff_pp=float(ptb["diff"].iloc[0]), lo=float(ptb.lo.iloc[0]), hi=float(ptb.hi.iloc[0]), met=part1),
        part2=dict(rule="QT continuous a=0.5: baseline MSE or ST error of x_lp significantly below FIR (Holm over 2)",
                   rows=qt[["metric", "diff", "lo", "hi", "p", "p_holm_k1"]].to_dict("records"), met=part2))


def main():
    qt_levels, qt_contrasts = qt_tables()
    ptb_levels, ptb_contrasts = ptb_tables()
    levels = pd.concat([qt_levels, ptb_levels], ignore_index=True)
    contrasts = pd.concat([qt_contrasts, ptb_contrasts], ignore_index=True)
    contrasts["cohort"] = contrasts["cohort"].fillna("QT continuous")
    t1, ext, xlp_vs = finalize(contrasts)
    levels.to_csv(TABLES / "task12_method_values.csv", index=False)
    t1.to_csv(TABLES / "task1_contrasts_vs_fir.csv", index=False)
    ext.to_csv(TABLES / "task2_contrasts_vs_fir_extended.csv", index=False)
    xlp_vs.to_csv(TABLES / "task2_xlp_vs_inverse_phaselocked.csv", index=False)
    for name, frame in (("better", t1[t1.verdict == "better"]), ("worse", t1[t1.verdict == "worse"])):
        frame.to_csv(TABLES / f"task1_deep_{name}_than_fir.csv", index=False)
    decision = k1(ext, xlp_vs)
    (HERE / "task2_K1.json").write_text(json.dumps(decision, indent=1), encoding="utf-8")
    print(json.dumps(decision, indent=1))
    print(t1.groupby(["dataset", "cohort", "metric", "verdict"]).size().unstack(fill_value=0))


if __name__ == "__main__":
    main()
