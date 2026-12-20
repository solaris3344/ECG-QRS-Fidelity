"""Rebuild Table 10 and Tables S9-S12 from the aggregate results and calibration manifests."""
import argparse
import csv
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
NAME = {"DRNN (b)": "DRNN", "Multibranch LANL": "LANL", "Multibranch LANLD": "DeepFilter"}
DESIGNS = ("Wiener zero-phase", "Wiener phase-containing")


def interval(r, scale=1, digits=1):
    return f"{scale * r.value:.{digits}f} [{scale * r.lo:.{digits}f}, {scale * r.hi:.{digits}f}]"


def counts(x):
    """Point and Holm counts; positive differences favour the comparator (first count)."""
    up, down = int((x.value > 0).sum()), int((x.value < 0).sum())
    sig = [int(((x.lo > 0) & (x.p_holm < .05)).sum()), int(((x.hi < 0) & (x.p_holm < .05)).sum())]
    return f"{up}/{down}/{len(x) - up - down}", f"{sig[0]}/{sig[1]}"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, default=ROOT / "build" / "tables")
    out = ap.parse_args().output
    out.mkdir(parents=True, exist_ok=True)
    e, p, a = (pd.read_csv(ROOT / "results" / f"{n}.csv") for n in ("Wiener_Comparison", "Paired_Statistical_Results", "Orthogonal_Residual_Analysis"))
    qt, ind = (json.loads((ROOT / "manifests" / f"calibration_{n}.json").read_text(encoding="utf-8")) for n in ("qt", "independent"))

    def write(name, header, rows):
        with open(out / f"{name}.csv", "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(header)
            w.writerows(rows)

    def versus(variant, comparator, dataset, metric):
        return p[(p.variant == variant) & (p.comparator == comparator) & (p.dataset == dataset) & (p.metric == metric)]

    rows = []
    for label, m in (("5-25 Hz loss", "loss_H_5_25"), ("25-40 Hz loss", "loss_H_25_40"), ("Mean absolute gain error", "abs_1_minus_k"),
                     ("Orthogonal residual energy", "orthogonal_energy"), ("Absolute ST error", "st_error_mv"), ("Total voltage disagreement", "total_disagreement")):
        q, t = versus(DESIGNS[0], "Inverse", "QTDB", m), versus(DESIGNS[0], "Inverse", "PTB-XL", m)
        rows.append([label, *(counts(q) if len(q) else ("n/a", "n/a")), *counts(t)])
    write("Table_10", ["Outcome", "QT point estimates Inv/W/tie", "QT Holm Inv/W", "PTB-XL point estimates Inv/W/tie", "PTB-XL Holm Inv/W"], rows)

    rows = []
    for model, d in qt["models"].items():
        for k, label in zip(DESIGNS, ("Symmetric", "Phase-containing")):
            s = d["wiener"][k]["selected"]
            rows.append([model, label, f"{d['cap']} / {d['taps']}", f"{s['lam']:.3f}", f"{s['k']:.3f}", f"{100 * (s['ssd'] / d['calibration']['ssd'] - 1):.2f}", f"{s['realized_max']:.3f}"])
    write("Supplementary_Table_9_A", ["Model", "FIR design", "Cap / taps", "lambda", "Median k", "SSD change (%)", "Peak realised gain"], rows)
    rows = []
    for model, d in ind["models"].items():
        s = d["wiener"][DESIGNS[0]]["selected"]
        rows.append([model, f"{d['calibration']['k']:.3f}", f"{d['scalar']:.3f}", f"{100 * (d['inverse']['ssd'] / d['calibration']['ssd'] - 1):.2f}", f"{s['lam']:.3f}", f"{s['k']:.3f}"])
    write("Supplementary_Table_9_B", ["Model", "Original median k", "Scalar multiplier", "Inverse SSD change (%)", "Wiener lambda", "Wiener median k"], rows)

    rows = []
    for (setting, model), g in a.groupby(["setting", "model"], sort=False):
        rel = g[g.stage == "relative reduction"].set_index("metric")
        lag = g[g.stage.str.startswith("oracle ") & ~g.stage.str.contains("minus")].set_index("metric").value
        rows.append([setting, model, int(g.n_beats.iloc[0]), *(interval(rel.loc[m], 100) for m in ("amplitude_energy", "orthogonal_energy", "normalized_qrs_energy")),
                     f"{lag['abs_lag_samples']:.2f}", f"{100 * lag['nonzero_lag']:.1f}"])
    rows.sort(key=lambda r: r[0] != "Native")
    write("Supplementary_Table_10", ["Setting", "Model", "Beats", "Scaling (%)", "Orthogonal (%)", "Total error (%)", "Mean absolute lag (samples)", "Lag not 0 (%)"], rows)

    rows = []
    for ds in ("QTDB", "PTB-XL"):
        for label, m in (("Gain deviation", "gain_deviation"), ("5-25 Hz loss", "loss_H_5_25"), ("25-40 Hz loss", "loss_H_25_40"), ("Scaling energy", "amplitude_energy"),
                         ("Orthogonal energy", "orthogonal_energy"), ("Total QRS error", "normalized_qrs_energy"), ("SSD", "ssd"), ("PRD", "prd"), ("ST error", "st_error_mv"),
                         ("Outside-QRS energy", "outside_qrs_5_40_energy"), ("Voltage disagreement", "total_disagreement")):
            c = [versus(d, "Inverse", ds, m) for d in DESIGNS]
            if len(c[0]):
                rows.append([ds, label, *counts(c[0]), *counts(c[1])])
    write("Supplementary_Table_11_A", ["Data set", "Endpoint", "Symmetric point Inv/W/tie", "Symmetric Holm Inv/W", "Phase-containing point Inv/W/tie", "Phase-containing Holm Inv/W"], rows)
    d = e[(e.dataset == "PTB-XL") & (e.metric == "total_disagreement")].assign(noise=lambda x: x.noise.astype(str)).set_index(["criterion", "setting", "noise", "model", "variant"]).value
    for panel, criterion in zip("BCD", ("Sokolow-Lyon", "Cornell", "Low limb-lead voltage")):
        z = [versus(v, "Inverse", "PTB-XL", "total_disagreement").query("criterion == @criterion").assign(noise=lambda x: x.noise.astype(str)).set_index(["setting", "noise", "model"]) for v in DESIGNS]
        rows = []
        for key in z[0].index:
            s, h = z[0].loc[key], z[1].loc[key]
            rows.append([f"{key[0]} / {key[1]}", key[2], f"{100 * d[(criterion, *key, 'Inverse')]:.2f}", f"{100 * d[(criterion, *key, DESIGNS[0])]:.2f}", interval(s, 100, 2), f"{s.p_holm:.3f}", interval(h, 100, 2)])
        write(f"Supplementary_Table_11_{panel}", ["Cohort / a", "Model", "Inv (%)", "Sym. W (%)", "Sym. W - Inv (pp)", "Sym. Holm p", "Phase W - Inv (pp)"], rows)

    rows = []
    for method, variant in (("Scalar", "Independent scalar"), ("Inverse", "Independent inverse"), ("Wiener zero-phase", "Independent Wiener zero-phase")):
        for ds, label, m in (("QTDB", "25-40 Hz loss", "loss_H_25_40"), ("PTB-XL", "25-40 Hz loss", "loss_H_25_40"), ("PTB-XL", "Voltage disagreement", "total_disagreement")):
            rows.append([method, ds, label, *counts(versus(variant, method, ds, m))])
    write("Supplementary_Table_12", ["Method", "Data set", "Outcome", "Point counts QT/independent/tie", "Holm QT/independent"], rows)
    print(f"Wrote {len(list(out.glob('*.csv')))} tables to {out}")


if __name__ == "__main__":
    main()
