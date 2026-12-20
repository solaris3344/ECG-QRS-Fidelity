"""Redraw figures 2b, 3 and 5a from the aggregate tables only (no signals, models or record-level data)."""
import argparse
import json
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
T = HERE / "tables"
MODELS = M = ["Vanilla L", "Vanilla NL", "LANL", "DeepFilter"]
SETS = ["Georgia", "Chapman + Ningbo", "Combined"]


def st_error(out):
    v = pd.read_csv(T / "task2b_method_values.csv")
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.9), sharey=True, layout="constrained")
    LINES = [(("Noisy", "Noisy"), "0.6", "--", "Unfiltered"), (("FIR 0.67 Hz", "plain"), "black", "-", "FIR, 0.67 Hz"),
             (("Median", "LP1"), "#1f77b4", "-", "Median + low-pass, 1 Hz"), (("LANL", "LP1"), "#2ca02c", "-", "LANL + low-pass, 1 Hz"),
             (("DeepFilter", "LP2"), "#e7298a", "-", "DeepFilter + low-pass, 2 Hz"), (("DeepFilter", "Raw"), "#e7298a", ":", "DeepFilter, raw output")]
    for ax, (d, title) in zip(axes, (("QT", "QT continuous"), ("LVH", "PTB-XL, LVH statement"), ("Non-LVH", "PTB-XL, no LVH statement"))):
        for key, col, ls, lab in LINES:
            q = v[(v.data == d) & (v.outcome == "st") & (v.method == key[0]) & (v.variant == key[1])].sort_values("level")
            ax.errorbar(q.level, q.value, yerr=[q.value - q.lo, q.hi - q.value], color=col, ls=ls, marker="o", ms=3.5, lw=1.4, elinewidth=.7, capsize=2, label=lab)
        ax.set_title(title, fontsize=9); ax.grid(alpha=.3, lw=.5); ax.tick_params(labelsize=8); ax.set_ylim(0, .29)
    axes[0].set_ylabel("Absolute ST error (mV)", fontsize=9)
    fig.supxlabel("Added wander amplitude a", fontsize=9)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside upper center", ncols=3, fontsize=8, frameon=False)
    fig.savefig(out / "task2b_st_error.png", dpi=300)


def natural_wander(out):
    v = pd.read_csv(T / "task3_method_values.csv")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), layout="constrained")
    for ax, o, lab in zip(axes, ("median_k_raw", "H_25_40"), ("Median QRS gain k", "|H|, 25-40 Hz")):
        for i, (s, col, name) in enumerate((("II, V5", "#1f77b4", "Leads II and V5"), ("labelled leads", "#ff7f0e", "Leads labeled with drift"),
                                            ("labelled leads, upper third", "#d62728", "Labeled leads, strongest third"))):
            q = v[(v.leads == s) & (v.variant == "Raw") & (v.outcome == o)].set_index("method").loc[MODELS]
            ax.errorbar([j + .2 * (i - 1) for j in range(4)], q.value, yerr=[q.value - q.lo, q.hi - q.value], fmt="o", ms=4.5, capsize=2, lw=1, color=col, label=name)
        ax.axhline(1, color="black", lw=.8, ls="--"); ax.set_xticks(range(4), MODELS, fontsize=8); ax.set_ylabel(lab, fontsize=9); ax.grid(axis="y", alpha=.3, lw=.5); ax.tick_params(labelsize=8)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside upper center", ncols=3, fontsize=8, frameon=False)
    fig.savefig(out / "task3_natural_wander.png", dpi=300)


def external(out):
    h1, h2, h3 = (pd.read_csv(T / f"task5a_{n}.csv") for n in ("H1", "H2", "H3"))
    N = {s["set"]: s["n"] for s in json.loads((HERE / "task5a_sets.json").read_text(encoding="utf-8"))}
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.7), sharey=True, layout="constrained")
    COL = {"Georgia": "#1f77b4", "Chapman + Ningbo": "#ff7f0e", "Combined": "black"}
    for ax, t, (a, lo, hi), title, xl in ((axes[0], h1, ("cornell_diff", "cornell_lo", "cornell_hi"), "Raw output vs FIR", "Cornell disagreement difference (pp)"),
                                          (axes[1], h2, ("diff", "lo", "hi"), "Low-frequency subtraction vs FIR", "Cornell disagreement difference (pp)"),
                                          (axes[2], h3, ("diff", "lo90", "hi90"), "Low-frequency subtraction vs median", "ST error difference (mV), 90% CI")):
        for i, g in enumerate(SETS):
            q = t[t.set == g].set_index("model").loc[M]
            ax.errorbar(q[a], [-j - .22 * (i - 1) for j in range(4)], xerr=[q[a] - q[lo], q[hi] - q[a]], fmt="o", ms=4, capsize=2, lw=1.1, color=COL[g], label=f"{g} (n = {N[g]})")
        ax.axvline(0, color="0.5", lw=.8)
        ax.set_title(title, fontsize=9); ax.set_xlabel(xl, fontsize=8); ax.tick_params(labelsize=8); ax.grid(axis="x", alpha=.3, lw=.5)
    axes[1].axvline(1, color="#d62728", ls="--", lw=1)
    for x in (-.01, .01):
        axes[2].axvline(x, color="#d62728", ls="--", lw=1)
    axes[0].set_yticks([-j for j in range(4)], M, fontsize=8); axes[0].set_xlim(left=0)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h + [plt.Line2D([], [], color="#d62728", ls="--", lw=1)], l + ["Margin"], loc="outside upper center", ncols=4, fontsize=8, frameon=False)
    fig.savefig(out / "task5a_external.png", dpi=300)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=HERE / "build")
    out = ap.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    for draw in (st_error, natural_wander, external):
        draw(out)
