"""Post hoc checks added after seeing Task 1/2 results (not in the protocol).

1. Is the <0.5 Hz error of each method residual wander, or removal of the reference's own low-frequency content?
   Compare it with the <0.5 Hz error on the clean input (a = 0), with and without the DC bin.
2. Pooled QT contrast behind the manuscript's 0.00288 versus 0.00421 comparison.
3. Sensitivity of PTB-XL |1 - k| to one ECG with near-zero reference QRS energy (ECG 8241).
"""
import json
from s3common import *  # noqa: F403
import pandas as pd
from patient import Resampling
from measure_ptb import cohort_for
from task12_stats import ci, centered_p, holm, verdict, PTB_LEVELS
from task12_qt import base_cases, LEVELS


def low(err, dc=True):
    f = np.fft.rfftfreq(err.shape[-1], 1 / FS)
    s = abs(np.fft.rfft(err, axis=-1)) ** 2
    s[..., 1:-1] *= 2
    return s[..., (f < .5) & (dc | (f > 0))].sum(-1) / err.shape[-1] ** 2


data = base_cases()
rows = np.flatnonzero(np.isclose(data["levels"], .5))
x = data["clean"][rows]
clean_out = {"FIR": [np.stack([rv.fir067(s) for s in x])]}
for m in QT_MODELS:
    clean_out[LABEL.get(m, m)] = [np.load(FINAL / "Work" / f"a1_Continuous_{rv.ptag(m)}_s{s}_0.npz")["prediction"]
                                  for s in seeds_of(m)]
out = []
for dc in (True, False):
    for name, outs in clean_out.items():
        out.append(dict(method=name, a=0., dc_included=dc, mse=float(np.mean([low(o - x, dc).mean() for o in outs]))))
    out.append(dict(method="reference content itself", a=0., dc_included=dc, mse=float(low(x, dc).mean())))
for a in LEVELS:
    p = load(WORK / f"qt_pred_{a:g}.pkl")
    c = data["clean"][p["rows"]]
    methods = {"FIR": [p["FIR"]], "Noisy": [p["noisy"]],
               **{LABEL.get(m, m): v["Uncorrected"] for m, v in p["models"].items()}}
    for dc in (True, False):
        for name, outs in methods.items():
            out.append(dict(method=name, a=a, dc_included=dc, mse=float(np.mean([low(o - c, dc).mean() for o in outs]))))
t = pd.DataFrame(out)
t.to_csv(TABLES / "check_lowfreq_error_origin.csv", index=False)
print(t.pivot_table(index=["dc_included", "method"], columns="a", values="mse").round(5).to_string())

cl = qt_metrics.Clusters(data["records"])
fir = low(np.stack([rv.fir067(s) for s in data["noisy"]]) - data["clean"])
pooled = []
for m in QT_MODELS:
    e = np.mean([low(archived(m, s, "Continuous") - data["clean"]) for s in seeds_of(m)], axis=0)
    d = cl.mean(e, cl.ids) - cl.mean(fir, cl.ids)
    v, lo, hi = ci(d)
    pooled.append(dict(model=LABEL.get(m, m), diff=v, lo=lo, hi=hi, p=centered_p(d)))
pooled = pd.DataFrame(pooled)
pooled.to_csv(TABLES / "check_qt_pooled_lowfreq_mse_vs_fir.csv", index=False)
print(pooled.round(5).to_string())

sens = []
for label in ("LVH", "Non-LVH"):
    meta = cohort_for(label).set_index("ecg_id")
    d = {}
    for s in range(0, len(meta), 60):
        d.update(load(WORK / f"ptb_{label}_{s:04d}.pkl"))
    ids = [i for i in sorted(d) if i != 8241]
    res = Resampling(meta.loc[ids].patient_id.to_numpy())
    for a in PTB_LEVELS:
        val = {k: np.array([d[i][a]["wave"][k][0]["abs_1_minus_k"] for i in ids]) for k in d[ids[0]][a]["wave"]}
        def mean(v):
            q = res.totals(np.column_stack([v, np.ones(len(v))]))
            return q[:, 0] / q[:, 1]
        base = mean(val["FIR", "FIR"])
        for k, v in val.items():
            if k[0] in ("Clean", "FIR", "Noisy"):
                continue
            e = mean(v)
            q, lo, hi = ci(e - base)
            sens.append(dict(cohort=label, level=a, model=k[0], variant=k[1], mean=e[0], fir=base[0],
                             diff=q, lo=lo, hi=hi, p=centered_p(e - base)))
sens = holm(pd.DataFrame(sens), ["cohort"])
sens["verdict"] = sens.apply(verdict, axis=1)
sens.to_csv(TABLES / "check_ptb_gain_error_without_ecg8241.csv", index=False)
print(sens.groupby(["cohort", "variant", "verdict"]).size().unstack(fill_value=0))
print(sens[(sens.cohort == "LVH") & (sens.level == .5)].round(4).to_string())
