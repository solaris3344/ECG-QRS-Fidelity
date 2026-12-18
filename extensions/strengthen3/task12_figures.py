"""Figures for Tasks 1 and 2 (English labels, 300 dpi)."""
from s3common import *  # noqa: F403
import pandas as pd  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

COLORS = {"Vanilla L": "#1b9e77", "Vanilla NL": "#d95f02", "LANL": "#7570b3", "DeepFilter": "#e7298a"}
MARKERS = {"Uncorrected": "o", "Inverse": "s", "Phase-locked": "^", "x_lp": "D"}
NAMES = {"Uncorrected": "Raw output", "Inverse": "Inverse response", "Phase-locked": "Phase-locked",
         "x_lp": "Low-frequency subtraction"}
V = pd.read_csv(TABLES / "task12_method_values.csv")


def tradeoff(criterion, cohort):
    v = V[(V.dataset == "PTB-XL") & (V.cohort == cohort)]
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6), sharex=True, sharey=True, layout="constrained")
    for ax, a in zip(axes.flat, sorted(v.level.unique())):
        s = v[v.level == a].pivot_table(index=["model", "variant"], columns="metric", values="value")
        for (model, variant), row in s.iterrows():
            x, y = 1000 * row.baseline_mse, row[f"D_{criterion}"]
            if model == "Noisy":
                ax.axhline(y, color="0.5", ls="--", lw=1)
            elif model == "FIR":
                ax.scatter(x, y, marker="*", s=110, c="black", zorder=3)
            else:
                ax.scatter(x, y, marker=MARKERS[variant], s=30, edgecolors=COLORS[model],
                           facecolors="none" if variant == "Uncorrected" else COLORS[model])
        ax.set_title(f"a = {a:g}", fontsize=9)
        ax.tick_params(labelsize=8)
        ax.set_ylim(bottom=0)
        ax.grid(alpha=.3, lw=.5)
    fig.supxlabel("Error below 0.5 Hz (10$^{-3}$ mV²)", fontsize=9)
    fig.supylabel(f"{criterion} disagreement (%)", fontsize=9)
    L = plt.Line2D
    handles = [L([], [], ls="", marker="*", c="black", ms=10, label="FIR, 0.67 Hz"),
               L([], [], ls="--", c="0.5", lw=1, label="Unfiltered noisy ECG")]
    handles += [L([], [], ls="", marker="o", mfc=c, mec=c, ms=5, label=m) for m, c in COLORS.items()]
    handles += [L([], [], ls="", marker=mk, mfc="none" if k == "Uncorrected" else "0.4", mec="0.4", ms=5, label=NAMES[k])
                for k, mk in MARKERS.items()]
    fig.legend(handles=handles, loc="outside right center", fontsize=8, frameon=False)
    fig.savefig(FIGS / f"task1_tradeoff_{criterion.replace('-', '').lower()}_{cohort.replace('-', '').lower()}.png", dpi=300)
    plt.close(fig)


def st_figure():
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.4), sharex=True, sharey=True, layout="constrained")
    panels = [("QT", None, "DeepFilter"), ("QT", None, "LANL"), ("PTB-XL", "LVH", "DeepFilter"), ("PTB-XL", "LVH", "LANL")]
    styles = {"Uncorrected": "#e7298a", "Phase-locked": "#7570b3", "x_lp": "#1b9e77"}
    for ax, (ds, cohort, model) in zip(axes.flat, panels):
        v = V[(V.dataset == ds) & (V.metric == "st_error_mv")]
        v = v[v.cohort == cohort] if cohort else v
        for key, color, label in [(("FIR", "FIR"), "black", "FIR, 0.67 Hz"),
                                  *[((model, k), c, NAMES[k]) for k, c in styles.items()]]:
            s = v[(v.model == key[0]) & (v.variant == key[1])].sort_values("level")
            ax.errorbar(s.level, s.value, yerr=[s.value - s.lo, s.hi - s.value], marker="o", ms=4, lw=1.3,
                        elinewidth=.8, capsize=2, color=color, label=label)
        ax.set_title(f"{'QT continuous' if ds == 'QT' else 'PTB-XL, LVH statement'}: {model}", fontsize=9)
        ax.tick_params(labelsize=8)
        ax.set_ylim(bottom=0)
        ax.grid(alpha=.3, lw=.5)
    fig.supxlabel("Added wander amplitude a", fontsize=9)
    fig.supylabel("Absolute ST error (mV)", fontsize=9)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="outside upper center", ncols=4, fontsize=8, frameon=False)
    fig.savefig(FIGS / "task12_st_error_by_noise.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    for c in ("Cornell", "Sokolow-Lyon"):
        for k in ("LVH", "Non-LVH"):
            tradeoff(c, k)
    st_figure()
