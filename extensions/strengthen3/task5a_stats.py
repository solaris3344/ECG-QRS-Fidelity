"""Protocol 5a statistics: H1, H2, H3 per model for Georgia, Chapman + Ningbo and the combined set."""
import argparse
import json

from s3common import *  # noqa: F403
import pandas as pd  # noqa: E402
from task12_stats import positive  # noqa: E402

B, SEED = 4000, 20261211
OWN = {"Vanilla L": "LP1", "Vanilla NL": "LP1", "LANL": "LP1", "DeepFilter": "LP2"}
FIR, MED = ("FIR 0.67 Hz", "plain"), ("Median", "LP1")
BAND = (qt_metrics.F >= 25) & (qt_metrics.F < 40)


class Records:
    """Record-level bootstrap, stratified by source; the first row holds the observed weights."""
    def __init__(self, strata):
        rng = np.random.default_rng(SEED)
        n = len(strata)
        self.w = np.ones((B + 1, n), "float32")
        for s in sorted(set(strata)):
            ix = np.flatnonzero(strata == s)
            self.w[1:, ix] = rng.multinomial(len(ix), np.full(len(ix), 1 / len(ix)), B)
        self.signs = rng.integers(0, 2, (B, n), dtype=np.int8) * 2 - 1

    def mean(self, x):
        ok = np.isfinite(x)
        return (self.w @ np.where(ok, x, 0.)) / (self.w @ ok.astype(float))

    def median(self, x):
        o = np.argsort(x)
        o = o[np.isfinite(x[o])]
        c = self.w[:, o].cumsum(1)
        lo, hi = (c >= (c[:, -1:] + 1) // 2).argmax(1), (c >= (c[:, -1:] + 2) // 2).argmax(1)
        return (x[o][lo] + x[o][hi]) / 2

    def sign_p(self, d):
        return (1 + np.count_nonzero(abs(self.signs @ d) >= abs(d.sum()) - 1e-9)) / (B + 1)


def ci(d, level=.95):
    lo, hi = np.quantile(d[1:], [(1 - level) / 2, (1 + level) / 2])
    return dict(diff=float(d[0]), lo=float(lo), hi=float(hi))


def two_sided(d):
    return (1 + np.count_nonzero(abs(d[1:] - d[0]) >= abs(d[0]))) / (B + 1)


def below(d, bound):
    """One-sided p-value for H0: difference >= bound."""
    return (1 + np.count_nonzero(d[1:] - d[0] <= d[0] - bound)) / (B + 1)


def holm4(rows, alpha, col="p"):
    order = sorted(rows, key=lambda r: r[col])
    top = 0.
    for k, r in enumerate(order):
        top = max(top, min(1., (len(order) - k) * r[col]))
        r["p_holm"], r["alpha"] = top, alpha
    return rows


def analyse(name, meta, data):
    ids = list(meta.record)
    sex = meta.sex.to_numpy()
    R = Records(meta.group.to_numpy())
    vals, arr, hyp = [], {}, []
    for a in (.5, 1.):
        ref = np.stack([data[i][a]["reference"] for i in ids])
        for key in data[ids[0]][a]["methods"]:
            m = [data[i][a]["methods"][key] for i in ids]
            volt = np.stack([r["voltage"] for r in m])
            o = dict(st=np.array([r["st"] for r in m]), k=np.array([r["k"] for r in m]))
            for c in ("Cornell", "Sokolow-Lyon"):
                o[f"D_{c}"] = 100. * (positive(volt, c, sex) != positive(ref, c, sex))
            d = {q: R.mean(o[q]) for q in ("st", "D_Cornell", "D_Sokolow-Lyon")}
            d["median_k"] = R.median(o["k"])
            cr = np.stack([r["spec"][0][BAND] for r in m])
            den = np.stack([r["spec"][1][BAND] for r in m])
            H = (np.hypot(R.w @ cr.real, R.w @ cr.imag) / np.maximum(R.w @ den, 1e-20)).mean(1)
            d["H_25_40"], d["loss_25_40"] = H, abs(1 - H)
            arr[a, key] = o, d
            vals += [dict(set=name, level=a, method=key[0], variant=key[1], outcome=q, n=len(ids), value=x["diff"], lo=x["lo"], hi=x["hi"])
                     for q, x in ((q, ci(v)) for q, v in d.items())]
        pos = {c: int(positive(ref, c, sex).sum()) for c in ("Cornell", "Sokolow-Lyon")}
    h1, h2, h3, sec = [], [], [], []
    for n, lp in OWN.items():
        (o, d), (of, df) = arr[.5, (n, "Raw")], arr[.5, FIR]
        c, l = d["D_Cornell"] - df["D_Cornell"], d["loss_25_40"] - df["loss_25_40"]
        pc, pl = R.sign_p(o["D_Cornell"] - of["D_Cornell"]), two_sided(l)
        h1.append(dict(set=name, hypothesis="H1", model=n, variant="Raw", **{f"cornell_{k}": v for k, v in ci(c).items()}, **{f"loss_{k}": v for k, v in ci(l).items()},
                       p_cornell=pc, p_loss=pl, p=max(pc, pl)))
        o, d = arr[.5, (n, lp)]
        c = d["D_Cornell"] - df["D_Cornell"]
        h2.append(dict(set=name, hypothesis="H2", model=n, variant=lp, **ci(c), p=below(c, 1.)))
        s = arr[1., (n, lp)][1]["st"] - arr[1., MED][1]["st"]
        x90 = ci(s, .90)
        h3.append(dict(set=name, hypothesis="H3", model=n, variant=lp, **ci(s), lo90=x90["lo"], hi90=x90["hi"], p=max(below(s, .01), below(-s, .01))))
    holm4(h1, .05), holm4(h2, .025), holm4(h3, .05)
    for r in h1:
        r["supported"] = bool(r["p_holm"] < .05 and r["cornell_diff"] > 0 and r["loss_diff"] > 0)
    for r in h2:
        r["supported"] = bool(r["p_holm"] < .025)
    for r in h3:
        r["supported"] = bool(r["p_holm"] < .05)
    desc = [(n, v) for n, lp in OWN.items() for v in ("Raw", lp)] + [("DeepFilter", "LP1")]
    for key in desc:
        for a in (.5, 1.):
            for q in ("D_Cornell", "D_Sokolow-Lyon", "median_k", "st"):
                for cmp_ in (FIR, MED) if q == "st" else (FIR,):
                    sec.append(dict(set=name, level=a, method=key[0], variant=key[1], comparator=" | ".join(cmp_), outcome=q, **ci(arr[a, key][1][q] - arr[a, cmp_][1][q])))
    for a in (.5, 1.):
        sec.append(dict(set=name, level=a, method="Median", variant="LP1", comparator="FIR 0.67 Hz | plain", outcome="st", **ci(arr[a, MED][1]["st"] - arr[a, FIR][1]["st"])))
    return vals, h1, h2, h3, sec, dict(set=name, n=len(ids), reference_positive=pos)


def main():
    t = pd.read_csv(TABLES / "task5a_records.csv")
    t = t[t.included].sort_values("record")
    data = {}
    for p in sorted(WORK.glob("ext_*.pkl")):
        data.update(load(p))
    assert set(data) == set(t.record), (len(data), len(t))
    sets = {"Georgia": t[t.group == "Georgia"], "Chapman + Ningbo": t[t.group == "Chapman + Ningbo"], "Combined": t}
    sets["Combined, reference without strong wander"] = t[~t.strong_own_wander]
    out = [[] for _ in range(5)]
    info = []
    for name, meta in sets.items():
        *parts, i = analyse(name, meta, data)
        for x, y in zip(out, parts):
            x += y
        info.append(i)
        print(name, i, flush=True)
    for x, f in zip(out, ("values", "H1", "H2", "H3", "secondary")):
        pd.DataFrame(x).to_csv(TABLES / f"task5a_{f}.csv", index=False)
    (HERE / "task5a_sets.json").write_text(json.dumps(info, indent=1))
    pd.set_option("display.width", 230); pd.set_option("display.max_columns", 30)
    for x in out[1:4]:
        print(pd.DataFrame(x).round(4).to_string())


if __name__ == "__main__":
    main()
