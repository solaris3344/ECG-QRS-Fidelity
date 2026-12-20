"""Addendum 2b statistics: distortion floor, contrasts A to C, K2 and the DeepFilter diagnostic."""
import json

from s3common import *  # noqa: F403
import pandas as pd  # noqa: E402
from patient import Resampling  # noqa: E402
from measure_ptb import LABELS as LEADS, cohort_for  # noqa: E402
from task12_stats import centered_p, ci, holm, positive, verdict  # noqa: E402

SEL = json.loads((HERE / "task2b_selection.json").read_text(encoding="utf-8"))
FC = {LABEL.get(m, m): s["selected_fc"] for m, s in
      json.loads((HERE / "task2_selection.json").read_text(encoding="utf-8"))["selection"].items()}
MODELS = [LABEL.get(m, m) for m in PTB_MODELS]
CLASSICAL = ["FIR 0.67 Hz", "FIR 0.5 Hz", "Median", "Spline"]
BEST = tuple(SEL["best_classical"].split(" | "))
BEST_LP = tuple(SEL["best_classical_with_lp"].split(" | "))
COMP = ["SV1", "RV5", "RV6", "RaVL", "SV3"]


def role(key):
    m, v = key
    if m in FC and v.startswith("LP"):
        return "x_lp" if v == f"LP{FC[m]:g}" else "x_lp, other fc"
    return v


def contrast_list(keys, models):
    out = []
    for m in models:
        own = f"LP{FC[m]:g}"
        for v in ("Raw", "Phase-locked", own):
            out += [("A", (m, v), BEST), ("A2", (m, v), BEST_LP)]
        out += [("B", (m, own), (c, own)) for c in CLASSICAL]
    out += [("C", k, ("FIR 0.67 Hz", "plain")) for k in keys if k[0] in CLASSICAL and k != ("FIR 0.67 Hz", "plain")]
    return out


def collect(levels, name, models, outcomes, per_ecg=None, res=None):
    vals, cons = [], []
    for a, d in levels.items():
        for key, o in d.items():
            for k, draw in o.items():
                v, lo, hi = ci(draw)
                vals.append(dict(data=name, level=a, method=key[0], variant=key[1], role=role(key), outcome=k,
                                 value=v, lo=lo, hi=hi))
        if a == 0:
            continue
        for fam, x, y in contrast_list(list(d), models):
            for k in outcomes:
                diff = d[x][k] - d[y][k]
                v, lo, hi = ci(diff)
                p = res.sign_p(per_ecg[a][x][k] - per_ecg[a][y][k]) if k.startswith("D_") else centered_p(diff)
                cons.append(dict(data=name, level=a, family=fam, method=x[0], variant=x[1], role=role(x),
                                 comparator=" | ".join(y), outcome=k, diff=v, lo=lo, hi=hi, p=p))
    return vals, cons


def ptb(label):
    meta = cohort_for(label).set_index("ecg_id")
    data = {}
    for s in range(0, len(meta), 60):
        data.update(load(WORK / f"ptb2b_{label}_{s:04d}.pkl"))
    ids = sorted(data)
    assert len(ids) == {"LVH": 1720, "Non-LVH": 997}[label]
    meta = meta.loc[ids]
    sex = meta.sex.to_numpy()
    res = Resampling(meta.patient_id.to_numpy())
    assert np.isin(sex, [0, 1]).all()

    def mean(x):
        ok = np.isfinite(x)
        t = res.totals(np.column_stack([np.where(ok, x, 0.), ok.astype(float)]))
        return t[:, 0] / t[:, 1]

    levels, raw, lf, comp = {}, {}, [], []
    for a in data[ids[0]]:
        levels[a], raw[a] = {}, {}
        ref = np.stack([data[i][a]["reference"] for i in ids])
        for key in data[ids[0]][a]["methods"]:
            rows = [data[i][a]["methods"][key] for i in ids]
            volt = np.stack([r["voltage"] for r in rows])
            o = {"st": np.array([r["st"].mean() for r in rows]), "st_wander": np.array([r["st_wander"].mean() for r in rows])}
            for c in ("Cornell", "Sokolow-Lyon"):
                o[f"D_{c}"] = 100. * (positive(volt, c, sex) != positive(ref, c, sex))
            raw[a][key] = o
            levels[a][key] = {k: mean(v) for k, v in o.items()}
            if key[0] in MODELS or key == ("Noisy", "Noisy"):
                err = volt[:, 8:13] - ref[:, 8:13]
                comp += [dict(data=label, level=a, method=key[0], variant=key[1], role=role(key), component=c,
                              mean_error_mv=float(err[:, j].mean()), mean_abs_error_mv=float(abs(err[:, j]).mean()))
                         for j, c in enumerate(COMP)]
        for m, fc in data[ids[0]][a]["lf"]:
            e = np.stack([data[i][a]["lf"][m, fc] for i in ids])
            for j, lead in enumerate(LEADS):
                v, lo, hi = ci(mean(e[:, j]))
                lf.append(dict(data=label, level=a, method=m, fc=fc, lead=lead, rms_mv=v, lo=lo, hi=hi))
        print(label, a, "done", flush=True)
    v, c = collect(levels, label, MODELS, ("st", "st_wander", "D_Cornell", "D_Sokolow-Lyon"), raw, res)
    return v, c, lf, comp


def main():
    qt = load(WORK / "qt2b_draws.pkl")
    vals, cons = collect(qt, "QT", MODELS + ["DeScoD-ECG"], ("st", "st_wander"))
    lf, comp = [], []
    for label in ("LVH", "Non-LVH"):
        v, c, l, k = ptb(label)
        vals += v; cons += c; lf += l; comp += k
    vals, cons = pd.DataFrame(vals), holm(pd.DataFrame(cons), ["data", "family", "outcome"])
    cons["verdict"] = cons.apply(verdict, axis=1)
    vals.to_csv(TABLES / "task2b_method_values.csv", index=False)
    cons.to_csv(TABLES / "task2b_contrasts.csv", index=False)
    pd.DataFrame(lf).to_csv(TABLES / "task2b_lowfreq_error_by_lead.csv", index=False)
    pd.DataFrame(comp).to_csv(TABLES / "task2b_voltage_component_error.csv", index=False)
    k2 = {}
    for fam, title in (("A", "primary: " + " | ".join(BEST)), ("A2", "secondary: " + " | ".join(BEST_LP))):
        for label in ("LVH", "Non-LVH"):
            s = cons[(cons.data == label) & (cons.family == fam) & (cons.level == 1.) & (cons.outcome == "st")
                     & (cons.role == "x_lp")][["method", "variant", "diff", "lo", "hi", "p"]].copy()
            assert len(s) == 4
            s["one"] = 1
            s = holm(s, ["one"], "p", "p_holm").drop(columns="one")
            s["met"] = (s.p_holm < .05) & (s.hi < 0)
            k2[f"{label}, {title}"] = dict(all_four=bool(s.met.all()), models=s.to_dict("records"))
    (HERE / "task2b_K2.json").write_text(json.dumps(k2, indent=1), encoding="utf-8")
    print(json.dumps(k2, indent=1))


if __name__ == "__main__":
    main()
