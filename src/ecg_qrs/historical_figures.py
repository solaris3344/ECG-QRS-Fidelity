"""Render archived figures from aggregate data, without ECG samples."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

from . import followup_figures as style

def render_plot(figure, output, name):
    for ext in ("png", "tiff", "pdf"):
        options = {"pil_kwargs": {"compression": "tiff_lzw"}} if ext == "tiff" else {}
        figure.savefig(output / f"{name}.{ext}", dpi=600, bbox_inches="tight", **options)
    plt.close(figure)


def responses(figure_dir, inputs):
    def oname(f, name):
        render_plot(f, figure_dir, name)

    data = inputs("qt_response")
    fig, axes = plt.subplots(1, 2, figsize=(7.7, 3.15), layout="constrained", sharey=True)
    for ax, (setting, methods) in zip(axes, data["H"].items(), strict=True):
        for label, y in methods.items():
            ax.plot(data["frequency"], y, lw=.85, color=style.COLOR[label], label=label)
        response_axes(ax, (4, 48), (0, 1.3), setting)
    axes[0].set_ylabel("Effective response magnitude |H|")
    axes[1].legend(ncols=2, loc="lower left", frameon=False)
    oname(fig, "Figure_04")

    data = inputs("qt_lag_adjustment")
    fig, axes = plt.subplots(2, 4, figsize=(8, 4.1), sharex=True, sharey=True, layout="constrained")
    for ax, (name, values) in zip(axes.flat, data["methods"].items()):
        for k, ls, label in (("G", "-", "G"), ("H", "--", "|H|"), ("Hlag", ":", "Lag-adjusted |H|")):
            ax.plot(data["frequency"], values[k], ls, lw=.8, color=style.COLOR[name], label=label)
        response_axes(ax, (4, 45), (0, 1.3), name)
        ax.set_xlabel("")
    axes.flat[-1].axis("off")
    axes.flat[0].legend(loc="lower left", frameon=False, fontsize=6)
    fig.supxlabel("Frequency (Hz)")
    oname(fig, "Figure_S01")

    frequency = np.fft.rfftfreq(512, 1 / 360)
    fig, axes = plt.subplots(1, 2, figsize=(7.3, 3), sharey=True, layout="constrained")
    for ax, (setting, models) in zip(axes, inputs("qt_loss_archive").items(), strict=True):
        for name, trace in models.items():
            ax.plot(frequency, trace, label=name, lw=1,
                    color=style.VC["B3"] if "weighted" in name else style.COLOR["DeepFilter"])
        response_axes(ax, (4, 48), None, setting)
    axes[0].set_ylabel("Effective magnitude |H|")
    axes[1].legend(loc="lower left", frameon=False)
    oname(fig, "Figure_S03")

    data = inputs("qt_correction_plot_data")
    fig, axes = plt.subplots(1, 3, figsize=(7.7, 3.1), sharey=True, layout="constrained")
    for ax, method in zip(axes, ("DeepFilter", "LANL", "Vanilla L"), strict=True):
        for setting, ls in (("Native", "-"), ("Continuous", "--")):
            for variant, trace in data[setting][method]["curves"].items():
                color = style.VC[{"Uncorrected": "B1", "Global": "B3", "QRS-gated": "B4"}[variant]]
                ax.plot(frequency, trace, ls, lw=.8, color=color, label=f"{setting}, {variant}")
        response_axes(ax, (4, 50), (.35, 1.24), method)
    axes[0].set_ylabel("Effective response magnitude |H|")
    axes[2].legend(loc="lower left", frameon=False, fontsize=6.6)
    oname(fig, "Figure_S07")


def response_axes(ax, limits, ylimits, title):
    ax.axhline(1, color=".3", lw=.45)
    ax.axvspan(4, 7, color=".92", zorder=0)
    ax.set(xlim=limits, title=title, xlabel="Frequency (Hz)")
    if ylimits:
        ax.set_ylim(ylimits)


def qt_and_ptb_boxes(output, inputs):
    fig, axes = plt.subplots(1, 2, figsize=(13, 6), layout="constrained")
    for ax, (setting, values) in zip(axes, inputs("qt_gain_boxes").items(), strict=True):
        ax.bxp(values, orientation="horizontal", showfliers=False)
        ax.tick_params(axis="y", labelsize=7)
        ax.invert_yaxis()
        ax.axvline(1, color="k", lw=.8)
        ax.axvline(.95, color="#a2272e", lw=.6, ls=":")
        ax.set(title=setting, xlabel="QRS amplitude gain k")
    render_plot(fig, output, "Figure_03")

    data = inputs("qt_ssd_bands")
    fig, ax = plt.subplots(figsize=(7.4, 3.5), layout="constrained")
    left = np.zeros(len(data))
    for band, color in zip(next(iter(data.values())), ("#545a66","#3c7198","#4b9d9c","#79b2ac","#d59665","#804547"), strict=True):
        heights = np.array([100 * d[band] for d in data.values()])
        ax.barh(list(data), heights, left=left, label=band, color=color)
        left += heights
    ax.invert_yaxis()
    ax.set_xlabel("Share of native SSD (%)")
    ax.legend(frameon=False, ncols=3, loc="lower right")
    render_plot(fig, output, "Figure_S02")

    data = inputs("ptb_gain_boxes")
    fig, axes = plt.subplots(1, 2, figsize=(7.3, 3.22), sharey=True, layout="constrained")
    for ax, (lead, methods) in zip(axes, data.items(), strict=True):
        boxes = ax.bxp([dict(label=m, **q) for m, q in methods.items()], showfliers=False, patch_artist=True)
        for name, b in zip(methods, boxes["boxes"], strict=True):
            b.set_facecolor(style.COLOR.get(name, style.COLOR["Zero-phase FIR"]))
            b.set_alpha(.65)
        ax.axhline(1, color=".32", lw=.55)
        ax.tick_params(axis="x", labelrotation=28)
        ax.set_title(f"Lead {lead}")
    axes[0].set_ylabel("QRS amplitude gain k")
    render_plot(fig, output, "Figure_S04")

    data = inputs("qt_correction_plot_data")
    fig, axes = plt.subplots(1, 2, figsize=(7.7, 3.75), layout="constrained", sharex=True)
    legend = []
    for ax, (setting, methods) in zip(axes, data.items(), strict=True):
        for k, (variant, color_key) in enumerate((("Uncorrected","B1"),("Global","B3"),("QRS-gated","B4"))):
            present = [(i + (k-1)*.22, m["boxes"][variant])
                       for i, m in enumerate(methods.values()) if variant in m["boxes"]]
            if not present:
                continue
            positions, boxes = zip(*present)
            plot = ax.bxp(boxes, positions=positions, widths=.18, orientation="horizontal", showfliers=False,
                          patch_artist=True, manage_ticks=False)
            for b in plot["boxes"]:
                b.set(facecolor=style.VC[color_key], edgecolor=style.VC[color_key], alpha=.7)
            if ax is axes[0]:
                legend.append(Patch(facecolor=style.VC[color_key], alpha=.7, label=variant))
        ax.set(yticks=range(len(methods)), yticklabels=list(methods), title=setting, xlabel="QRS amplitude gain k")
        ax.axvline(1, color=".32", lw=.55)
        ax.invert_yaxis()
    axes[0].legend(handles=legend, frameon=False, loc="lower left")
    render_plot(fig, output, "Figure_S06")


def transitions(output, inputs):
    directions = (("positive_to_negative", "Reference positive to negative (%)"),
                  ("negative_to_positive", "Reference negative to positive (%)"))
    original = inputs("ptb_transition_reference")
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5), layout="constrained")
    for i, (key, label) in enumerate(directions):
        for j, (criterion, values) in enumerate(original.items()):
            ax = axes[i, j]
            for k, (name, stats) in enumerate(values.items()):
                point, lo, hi = stats[key]
                if point is not None:
                    ax.errorbar(k, 100*point, yerr=[[100*(point-lo)], [100*(hi-point)]],
                                fmt="o", color=style.COLOR.get(name, style.COLOR["Zero-phase FIR"]), markersize=3, lw=.7)
            ax.set_xticks(range(len(values)), labels=list(values) if i else [""]*len(values), rotation=28, ha="right")
            ax.set_title(criterion if not i else "")
            if not j:
                ax.set_ylabel(label)
    render_plot(fig, output, "Figure_S05")

    comparison = inputs("ptb_transition_inverse_legacy")
    for (cohort, criteria), name in zip(comparison.items(), ("Figure_S08", "Figure_S09"), strict=True):
        fig, axes = plt.subplots(2, len(criteria), figsize=(4.6*len(criteria), 6.9),
                                 sharey="row", squeeze=False, layout="constrained")
        variants = (("Uncorrected", style.VC["B1"]), ("Global", style.VC["B3"]))
        for i, (key, axis_label) in enumerate(directions):
            for j, (criterion, models) in enumerate(criteria.items()):
                ax = axes[i, j]
                for v, (variant, color) in enumerate(variants):
                    for k, values in enumerate(models.values()):
                        block = values.get(variant)
                        if not block or block[key][0] is None:
                            continue
                        value, lo, hi = block[key]
                        x = k+(v-.5)*.32 if len(values)>1 else k
                        ax.bar(x, 100*value, .29, color=color)
                        ax.vlines(x, 100*lo, 100*hi, color=".2", linewidth=.9)
                ax.set_xticks(range(len(models)), labels=list(models), rotation=25, ha="right")
                if not i:
                    ax.set_title(criterion)
                if not j:
                    ax.set_ylabel(axis_label)
        axes[0, 0].legend(handles=[Patch(color=c, label=k) for k,c in variants], frameon=False)
        fig.suptitle(f"PTB-XL · {cohort} · a = 0.5 (historical record-cluster intervals)")
        render_plot(fig, output, name)


def render(plot_data: Path, output: Path):
    output.mkdir(parents=True, exist_ok=True)
    def inputs(name):
        return json.loads((plot_data / f"{name}.json").read_text(encoding="utf-8"))
    responses(output, inputs)
    qt_and_ptb_boxes(output, inputs)
    transitions(output, inputs)



def workflow_schematic(output: Path):
    fig, ax = plt.subplots(figsize=(8.3, 2.3), layout="constrained")
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    nodes = [
        (.10, .69, "QT Database\nClean ECG", "#e6eff7"),
        (.10, .30, "MIT-BIH NSTDB\nBaseline wander", "#e6eff7"),
        (.29, .50, "Add recorded\nnoise", "#f8ebd8"),
        (.49, .50, "Denoise\n7 neural + 3 classical", "#e9efdf"),
        (.70, .72, "Native setting\n512-sample windows", "#ece7f3"),
        (.70, .28, "Continuous setting\n10-second segments", "#ece7f3"),
        (.90, .50, "QRS gain and fidelity\nSpectral and SSD metrics", "#f7efdd"),
    ]
    for x, y, label, fill in nodes:
        ax.text(x, y, label, ha="center", va="center", fontsize=8,
                bbox={"boxstyle":"round,pad=.52","fc":fill,"ec":"#56616a","lw":.65})
    for start, end in [((.18,.69),(.23,.54)),((.18,.30),(.23,.46)),((.35,.50),(.40,.50)),
                       ((.58,.51),(.61,.68)),((.58,.49),(.61,.32)),
                       ((.79,.69),(.82,.55)),((.79,.31),(.82,.45))]:
        ax.annotate("",xy=end,xytext=start,
                    arrowprops={"arrowstyle":"->","color":"#525b65","lw":.9})
    render_plot(fig, output, "Figure_01")
