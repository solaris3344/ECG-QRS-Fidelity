"""Create publication graphics directly from the frozen metrics."""
from pathlib import Path

import numpy as np

LEVELS = (0., .1, .2, .5)
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"serif","font.serif":["Times New Roman","DejaVu Serif"],
                     "font.size":9,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.labelsize":9,"axes.titlesize":10,"legend.fontsize":7.6,
                     "savefig.facecolor":"white","pdf.fonttype":42})
NAMES=["DRNN","FCN-DAE","Vanilla L","Vanilla NL","LANL","DeepFilter","DeScoD-ECG",
       "Repository FIR","Repository IIR","Zero-phase FIR","Noisy"]
COLOR=dict(zip(NAMES,["#325591","#427c9b","#965780","#919038","#22765d","#c14b36","#6d529b",
                     "#344252","#626c73","#30312d","#a0a0a0"]))
VC={"B1":"#636d78","B2":"#927443","B2-gated":"#b19367","B3":"#006f9a","B4":"#335d87","B5":"#27805e"}
VARIANT_LABEL={"B1":"Uncorrected","B2":"Scalar","B2-gated":"Gated scalar","B3":"Inverse FIR",
               "B4":"Gated inverse FIR","B5":"Phase locked","B6":"Zero-phase FIR","B0":"Noisy input"}


def finish(fig, name):
    name = FILENAMES.get(name, name)
    for extension in ("png","tiff","pdf"):
        kw={"pil_kwargs":{"compression":"tiff_lzw"}} if extension=="tiff" else {}
        fig.savefig(OUTPUT/f"{name}.{extension}",dpi=600,bbox_inches="tight",**kw)
    plt.close(fig)


def setup(x,y,ax):
    ax.set(xlabel=x,ylabel=y)
    ax.grid(axis="y",linewidth=.35,color="#d1d2d3",alpha=.7)
    ax.set_axisbelow(True)


def a1_plots():
    table = pd.read_csv(INPUTS/"A1_clean_input_results.csv")
    curves = pd.read_csv(INPUTS/"A1_frequency_curves.csv")
    fig,axes=plt.subplots(1,2,figsize=(7.4,3.5),layout="constrained",sharey=True)
    for ax,setting in zip(axes,("Native","Continuous")):
        view=table[(table.setting==setting)&(table.metric=="k")]
        for name in NAMES:
            row=view[view.method==name].sort_values("noise")
            if row.empty: continue
            style="--" if ("FIR" in name or "IIR" in name) else "-"
            ax.errorbar(row.noise,row.value,yerr=np.abs(np.array([row.value-row.lo,row.hi-row.value])),
                        marker="o",markersize=3,linewidth=.85,elinewidth=.5,linestyle=style,
                        color=COLOR[name],label=name)
        ax.axhline(1,c="#333333",lw=.5)
        ax.set_title(setting)
        ax.set_xticks(LEVELS)
        setup("Added wander amplitude a","Median QRS gain k" if ax==axes[0] else "",ax)
    axes[1].legend(loc="best",frameon=False,ncols=2)
    finish(fig,"A1_gain_vs_noise")
    fig,axes=plt.subplots(2,2,figsize=(7.4,5.35),layout="constrained",sharex=True,sharey=True)
    for ix,setting in enumerate(("Native","Continuous")):
        for j,level in enumerate((0.,.5)):
            ax=axes[ix,j]
            view=curves[(curves.setting==setting)&(curves.metric=="H")&(curves.noise==level)]
            for name in NAMES:
                row=view[view.method==name]
                if row.empty: continue
                ax.plot(row.frequency,row.value,color=COLOR[name],lw=.85,label=name)
            ax.axvspan(0,7,color="#e0e1e2",zorder=0)
            ax.axhline(1,c="#333333",lw=.5)
            ax.set(xlim=(4,43),title=f"{setting}, a = {level:g}")
            setup("Frequency (Hz)" if ix else "","Effective magnitude |H|" if j==0 else "",ax)
    axes[1,0].legend(loc="lower left",frameon=False,ncols=2)
    finish(fig,"A1_frequency_response")


def a2_plot():
    d=pd.read_csv(INPUTS/"A2_error_decomposition.csv").query("seed=='metric-average' and variant in ['B1','B3']")
    fig,axes=plt.subplots(1,2,figsize=(7.4,3.65),layout="constrained",sharex=True)
    for setting,ax in zip(("Native","Continuous"),axes):
        view=d[d.setting==setting]
        names=[n for n in NAMES if n in set(view.method)]
        y=np.arange(len(names))
        for v,offset,alpha in (("B1",-.18,.50),("B3",.18,1)):
            t=view[view.variant==v].pivot(index="method",columns="metric",values="value").reindex(names)
            ax.barh(y+offset,t.amplitude_energy,height=.31,color="#bf673b",alpha=alpha,label="Scale energy" if v=="B3" else None)
            ax.barh(y+offset,t.orthogonal_energy,left=t.amplitude_energy,height=.31,color="#297390",alpha=alpha,
                    label="Orthogonal energy" if v=="B3" else None)
        ax.set(yticks=y,yticklabels=names,title=setting,xlabel="Mean normalized QRS error energy")
        ax.invert_yaxis()
    axes[0].legend(loc="lower right",frameon=False,title="Pale = uncorrected")
    finish(fig,"A2_amplitude_residual_plot")


def a3_plot():
    d=pd.read_csv(INPUTS/"A3_QT_correction.csv")
    fig,axes=plt.subplots(1,2,figsize=(7.5,3.85),layout="constrained",sharey=True)
    names=NAMES[:7]
    y=np.arange(len(names))
    for ax,metric,label in zip(axes,("k","H_25_40"),("Median QRS gain k","Magnitude |H|, 25–40 Hz")):
        for i,v in enumerate(("B1","B2","B3","B4")):
            c=d[(d.setting=="Native")&(d.metric==metric)&(d.variant==v)].set_index("method").reindex(names)
            ax.errorbar(c.value,y+(i-1.5)*.13,xerr=np.abs(np.array([c.value-c.lo,c.hi-c.value])),
                        marker="o",markersize=3,lw=0,elinewidth=.60,color=VC[v],label=VARIANT_LABEL[v])
        ax.axvline(1,c="#333333",lw=.5)
        ax.set(yticks=y,yticklabels=names,xlabel=label)
        ax.grid(axis="x",color="#ccc",alpha=.5)
    axes[0].invert_yaxis()
    axes[0].legend(loc="lower left",frameon=False)
    finish(fig,"A3_before_after")


def clinical_plot():
    d=pd.read_csv(INPUTS/"A5_total_disagreement.csv")
    fig,axes=plt.subplots(2,3,figsize=(8.1,5.2),layout="constrained",sharey=True)
    states=[("Uncorrected","B1"),("Scalar","B2"),("Global","B3")]
    for i,cohort in enumerate(("LVH","Non-LVH")):
        for j,criterion in enumerate(("Cornell","Sokolow-Lyon","Low limb-lead voltage")):
            ax=axes[i,j]
            s=d[(d.cohort==cohort)&(d.criterion==criterion)&(d.noise==.5)]
            models=["Vanilla L","Vanilla NL","LANL","DeepFilter"]
            for kk,(method,code) in enumerate(states):
                v=s[s.variant==method].set_index("model").reindex(models)
                y=v.total_disagreement_value*100
                lo=v.total_disagreement_lo*100; hi=v.total_disagreement_hi*100
                ax.errorbar(np.arange(4)+(kk-1)*.20,y,yerr=np.abs(np.array([y-lo,hi-y])),
                            markersize=3,marker="o",linewidth=0,elinewidth=.6,color=VC[code],label=method)
            fir=s[s.model.str.startswith("Zero-phase FIR")]
            if len(fir):
                ax.axhline(float(fir.total_disagreement_value.iloc[0])*100,color="#323232",ls=":",lw=.75,label="FIR")
            ax.set_xticks(np.arange(4),models if i else [""]*4,rotation=27,ha="right")
            ax.set_title(criterion if i==0 else "")
            setup("",f"{cohort} disagreement (%)" if j==0 else "",ax)
    axes[0,0].legend(frameon=False,loc="upper right")
    finish(fig,"A5_clinical_tradeoff")


def pareto_plot():
    tab=pd.read_csv(INPUTS/"A6_filter_diagnostics.csv")
    use=tab[(tab.setting=="Continuous") & tab.variant.isin(["B0","B1","B6","Classical"])]
    fields=use.pivot(index="method",columns="metric",values="value")
    fig,ax=plt.subplots(figsize=(6.2,4.0),layout="constrained")
    for name,row in fields.iterrows():
        ax.scatter(row.baseline_band_mse,row.abs_1_minus_k,label=name,c=COLOR.get(name,"#323232"),s=33)
    ax.set_xscale("log")
    setup("Residual baseline-band MSE below 0.5 Hz (mV²)","Mean absolute QRS gain error |1 − k|",ax)
    ax.legend(loc="upper right",frameon=False,ncols=2)
    ax.text(.02,.025,"Lower values are preferred on both axes.",transform=ax.transAxes,fontsize=8,color="#444444")
    finish(fig,"A6_classical_pareto")


def render(inputs: Path, output: Path):
    global INPUTS, OUTPUT
    INPUTS, OUTPUT = inputs, output
    output.mkdir(parents=True, exist_ok=True)
    a1_plots()
    a2_plot()
    a3_plot()
    clinical_plot()
    pareto_plot()



FILENAMES = {
    "A1_gain_vs_noise": "Figure_05",
    "A1_frequency_response": "Figure_06",
    "A2_amplitude_residual_plot": "Figure_07",
    "A3_before_after": "Figure_08",
    "A5_clinical_tradeoff": "Figure_09",
    "A6_classical_pareto": "Figure_10",
}
