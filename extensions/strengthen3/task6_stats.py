"""Addendum 6 statistics, report and figure."""
from s3common import *  # noqa: F403
import pandas as pd  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from patient import Resampling  # noqa: E402
from measure_ptb import cohort_for  # noqa: E402
from task12_stats import centered_p, ci, holm, positive, verdict  # noqa: E402

LEV, CLS = (.5, 1., 1.5, 2.), ("Median", "FIR 0.67 Hz")
CRIT = ("Cornell", "Sokolow-Lyon")
vals, cons, desc = [], [], []


def add(data, a, draws, per=None, res=None):
    """draws: {method: {outcome: draws}}; method names 'X + PL' are phase-locked."""
    for m, o in draws.items():
        vals.extend(dict(data=data, level=a, method=m, outcome=q, **dict(zip(("value", "lo", "hi"), ci(d)))) for q, d in o.items())
    if not a:
        return
    pairs = [("DeepFilter + PL", f"{c} + PL", cons) for c in CLS]
    pairs += [(f"{c} + PL", k, desc) for c in CLS for k in (c, "Median + LP 1 Hz") if k in draws]
    for x, y, where in pairs:
        for q in draws[x]:
            d = draws[x][q] - draws[y][q]
            p = res.sign_p(per[x][q] - per[y][q]) if q.startswith("D_") else centered_p(d)
            where.append(dict(data=data, level=a, method=x, comparator=y, outcome=q, **dict(zip(("diff", "lo", "hi"), ci(d))), p=p))


q6, q2 = load(WORK / "task6_qt.pkl"), load(WORK / "qt2b_draws.pkl")
for a in (0., *LEV):
    d = {f"{n} + PL": {"st": x} for n, x in q6[a].items()}
    d.update({c: {"st": q2[a][c, "plain"]["st"]} for c in CLS})
    d["Median + LP 1 Hz"] = {"st": q2[a]["Median", "LP1"]["st"]}
    add("QT", a, d)
for label in ("LVH", "Non-LVH"):
    meta, old, new = cohort_for(label).set_index("ecg_id"), {}, load(WORK / f"task6_{label}.pkl")
    for s in range(0, len(meta), 60):
        old.update(load(WORK / f"ptb2b_{label}_{s:04d}.pkl"))
    ids = sorted(old)
    assert set(new) == set(ids) and len(ids) == {"LVH": 1720, "Non-LVH": 997}[label]
    meta = meta.loc[ids]
    sex, res = meta.sex.to_numpy(), Resampling(meta.patient_id.to_numpy())
    for a in (0., *LEV):
        ref = np.stack([old[i][a]["reference"] for i in ids])
        src = {f"{c} + PL": [new[i][a][c] for i in ids] for c in CLS}
        src.update({n: [old[i][a]["methods"][k] for i in ids] for n, k in {"DeepFilter + PL": ("DeepFilter", "Phase-locked"), "Median": ("Median", "plain"),
                    "FIR 0.67 Hz": ("FIR 0.67 Hz", "plain"), "Median + LP 1 Hz": ("Median", "LP1")}.items()})
        per = {}
        for m, r in src.items():
            v = np.stack([x["voltage"] for x in r])
            per[m] = {"st": np.array([x["st"].mean() for x in r]), **{f"D_{c}": 100. * (positive(v, c, sex) != positive(ref, c, sex)) for c in CRIT}}
        def mean(x):
            ok = np.isfinite(x)
            t = res.totals(np.column_stack([np.where(ok, x, 0.), ok.astype(float)]))
            return t[:, 0] / t[:, 1]
        add(label, a, {m: {q: mean(x) for q, x in o.items()} for m, o in per.items()}, per, res)
vals, cons, desc = pd.DataFrame(vals), holm(pd.DataFrame(cons), ["data", "outcome"]), pd.DataFrame(desc)
assert (cons.groupby(["data", "outcome"]).size() == 8).all()
cons["verdict"] = cons.apply(verdict, axis=1)
cons["within_0p01_mV"] = np.where(cons.outcome == "st", (cons.lo > -.01) & (cons.hi < .01), None)
for n, t in (("method_values", vals), ("contrasts", cons), ("descriptive", desc)):
    t.to_csv(TABLES / f"task6_{n}.csv", index=False)
pd.set_option("display.width", 220); pd.set_option("display.max_rows", 300)
print(vals.pivot_table(index=["data", "outcome", "method"], columns="level", values="value", sort=False).round(4).to_string())
print(cons.round(4).to_string())
print(desc.round(4).to_string())

S = {"DeepFilter + PL": ("#e7298a", "-", "DeepFilter, phase-locked"), "Median + PL": ("#1f77b4", "-", "Median filter, phase-locked"), "FIR 0.67 Hz + PL": ("black", "-", "FIR 0.67 Hz, phase-locked"),
     "Median": ("#1f77b4", ":", "Median filter"), "FIR 0.67 Hz": ("black", ":", "FIR 0.67 Hz")}
fig, axes = plt.subplots(1, 3, figsize=(10, 3.8), sharey=True, layout="constrained")
for ax, (d, t) in zip(axes, (("QT", "QT continuous"), ("LVH", "PTB-XL, LVH statement"), ("Non-LVH", "PTB-XL, no LVH statement"))):
    for m, (c, ls, lab) in S.items():
        q = vals[(vals.data == d) & (vals.outcome == "st") & (vals.method == m)].sort_values("level")
        ax.errorbar(q.level, q.value, yerr=[q.value - q.lo, q.hi - q.value], color=c, ls=ls, marker="o", ms=3.5, lw=1.4, elinewidth=.7, capsize=2, label=lab)
    ax.set_title(t, fontsize=9); ax.grid(alpha=.3, lw=.5); ax.tick_params(labelsize=8); ax.set_ylim(bottom=0)
axes[0].set_ylabel("Absolute ST error (mV)", fontsize=9)
fig.supxlabel("Added wander amplitude a", fontsize=9)
fig.legend(*axes[0].get_legend_handles_labels(), loc="outside upper center", ncols=3, fontsize=8, frameon=False)
fig.savefig(FIGS / "task6_phase_locked_classical.png", dpi=300)
