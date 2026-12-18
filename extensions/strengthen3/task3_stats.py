"""Addendum 3 statistics. `validate` must be run and recorded before `natural`."""
import argparse
import json

from s3common import *  # noqa: F403
import pandas as pd  # noqa: E402
from patient import Resampling  # noqa: E402
from task12_stats import centered_p, ci, holm, verdict  # noqa: E402
from task3_run import FC, LEADS, record_sets  # noqa: E402

BAND = (qt_metrics.F >= 25) & (qt_metrics.F < 40)
FIRK = ("FIR 0.67 Hz", "plain")
MODELS = [LABEL.get(m, m) for m in PTB_MODELS]


def read(kind):
    data, excluded = {}, []
    for p in sorted(WORK.glob(f"t3_{kind}_*.pkl")):
        d, e = load(p)
        data.update(d)
        excluded += e
    return data, excluded


def wmedian(x, ids, weights):
    """Weighted median over observations x whose patient index is ids, for every bootstrap row."""
    ok = np.isfinite(x)
    order = np.argsort(x[ok])
    v, g = x[ok][order], ids[ok][order]
    out = np.empty(len(weights))
    for s in range(0, len(weights), 200):
        c = weights[s:s + 200][:, g].cumsum(1)
        lo = (c >= ((c[:, -1:] + 1) // 2)).argmax(1)
        hi = (c >= ((c[:, -1:] + 2) // 2)).argmax(1)
        out[s:s + 200] = (v[lo] + v[hi]) / 2
    return out


def validate():
    data, excluded = read("synthetic")
    rows = []
    for a in sorted({k[1] for k in data}):
        d = [v for k, v in data.items() if k[1] == a]
        for key in d[0]["rows"]:
            for leads, name in (([1, 10], "II, V5"), (list(range(12)), "all 12")):
                g = {k: np.median(np.concatenate([r["rows"][key][k][leads] for r in d])) for k in ("k_raw", "k_clean")}
                rows.append(dict(level=a, leads=name, method=key[0], variant=key[1], **g, bias=g["k_raw"] - g["k_clean"], n_ecgs=len(d)))
    t = pd.DataFrame(rows)
    t["accepted"] = t.bias.abs() <= .01
    t.to_csv(TABLES / "task3_validation_bias.csv", index=False)
    worst = t.groupby(["leads", "method", "variant"]).bias.agg(lambda b: b.abs().max()).reset_index()
    print(t.groupby(["leads", "level"]).agg(max_abs_bias=("bias", lambda b: b.abs().max()), rejected=("accepted", lambda s: int((~s).sum()))))
    print(t[~t.accepted].round(4).to_string())
    print(worst.sort_values("bias", ascending=False).head(8).round(4).to_string(), "\nexcluded", excluded)
    (HERE / "task3_validation.json").write_text(json.dumps(dict(
        all_accepted=bool(t.accepted.all()), n_ecgs=len({k[0] for k in data}), excluded=len(excluded),
        max_abs_bias={f"{r.leads} | {r.method} | {r.variant}": float(r.bias) for r in worst.itertuples()}), indent=1), encoding="utf-8")


def natural():
    val = json.loads((HERE / "task3_validation.json").read_text(encoding="utf-8"))["max_abs_bias"]
    meta, _ = record_sets()
    data, excluded = read("natural")
    ids = sorted(data)
    assert len(ids) + len(excluded) == len(meta), (len(ids), len(excluded), len(meta))
    meta2 = meta.loc[ids]
    flow = dict(labelled=len(meta), patients=int(meta.patient_id.nunique()), analysed=len(ids), analysed_patients=int(meta2.patient_id.nunique()),
                excluded=pd.Series([e[1] for e in excluded], dtype=object).value_counts().to_dict(),
                patients_also_in_lvh=int(meta[meta.in_lvh].patient_id.nunique()), patients_also_in_non_lvh=int(meta[meta.in_non_lvh].patient_id.nunique()),
                unparsed_labels=int(meta.leads.isna().sum()))
    sev = np.stack([data[i]["severity"] for i in ids])
    masks = {"II, V5": np.zeros(sev.shape, bool), "labelled leads": np.zeros(sev.shape, bool)}
    masks["II, V5"][:, [1, 10]] = True
    for r, leads in enumerate(meta2.leads):
        if isinstance(leads, tuple):
            masks["labelled leads"][r, [LEADS.index(x) for x in leads]] = True
    for name in list(masks):
        cut = np.quantile(sev[masks[name]], 2 / 3)
        masks[f"{name}, upper third"] = masks[name] & (sev > cut)
        flow[f"{name}: pairs"], flow[f"{name}: median severity"], flow[f"{name}: upper-third cut"] = int(masks[name].sum()), float(np.median(sev[masks[name]])), float(cut)
    masks["II, V5, no cohort overlap"] = masks["II, V5"] & ~(meta2.in_lvh | meta2.in_non_lvh).to_numpy()[:, None]
    res = Resampling(meta2.patient_id.to_numpy())
    keys = list(data[ids[0]]["rows"])
    arr = {k: {q: np.stack([data[i]["rows"][k][q] for i in ids]) for q in ("k_raw", "cross", "ref", "low", "low_no_dc")} for k in keys}
    vals, cons = [], []
    for name, mask in masks.items():
        r, l = np.nonzero(mask)
        g = res.ids[r]
        size = len(res.patients)
        S = lambda x: res.weights @ np.stack([np.bincount(g, weights=c, minlength=size) for c in x.reshape(len(g), -1).T], 1)
        n = S(np.ones(len(g)))[:, 0]
        draws = {}
        for k in keys:
            a = arr[k]
            x = a["k_raw"][r, l]
            c, den = a["cross"][r, l][:, BAND], a["ref"][r, l][:, BAND]
            H = (np.hypot(S(c.real), S(c.imag)) / np.maximum(S(den), 1e-20)).mean(1)
            draws[k] = dict(median_k_raw=wmedian(x, g, res.weights), median_abs_1_minus_k=wmedian(abs(1 - x), g, res.weights), H_25_40=H,
                            loss_25_40=abs(1 - H), power_below_05=S(a["low"][r, l])[:, 0] / n, power_below_05_no_mean=S(a["low_no_dc"][r, l])[:, 0] / n)
            vals += [dict(leads=name, method=k[0], variant=k[1], outcome=o, pairs=len(g), ecgs=len(set(r)), **dict(zip(("value", "lo", "hi"), ci(d))))
                     for o, d in draws[k].items()]
        for k in keys:
            if k in (FIRK, ("Recorded", "Recorded")):
                continue
            for o in ("median_abs_1_minus_k", "loss_25_40", "power_below_05", "power_below_05_no_mean"):
                d = draws[k][o] - draws[FIRK][o]
                cons.append(dict(leads=name, method=k[0], variant=k[1], outcome=o, **dict(zip(("diff", "lo", "hi"), ci(d))), p=centered_p(d)))
        print(name, len(g), "pairs", flush=True)
    vals, cons = pd.DataFrame(vals), holm(pd.DataFrame(cons), ["leads", "outcome"])
    cons["verdict"] = cons.apply(verdict, axis=1).replace({"better": "lower", "worse": "higher"})
    vals.to_csv(TABLES / "task3_method_values.csv", index=False)
    cons.to_csv(TABLES / "task3_contrasts_vs_fir.csv", index=False)
    rep = []
    for name in masks:
        for m in MODELS:
            v = vals[(vals.leads == name) & (vals.method == m) & (vals.variant == "Raw") & (vals.outcome == "median_k_raw")].iloc[0]
            c = cons[(cons.leads == name) & (cons.method == m) & (cons.variant == "Raw") & (cons.outcome == "loss_25_40")].iloc[0]
            b = val[f"{'II, V5' if name.startswith('II') else 'all 12'} | {m} | Raw"]
            rep.append(dict(leads=name, model=m, median_k=v.value, hi=v.hi, bias=b, loss_verdict=c.verdict,
                            reproduced=bool(v.hi < 1 - b and c.verdict == "higher")))
    rep = pd.DataFrame(rep)
    rep.to_csv(TABLES / "task3_reproduction.csv", index=False)
    (HERE / "task3_flow.json").write_text(json.dumps(flow, indent=1), encoding="utf-8")
    print(json.dumps(flow, indent=1)); print(rep.round(4).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["validate", "natural"])
    {"validate": validate, "natural": natural}[ap.parse_args().stage]()
