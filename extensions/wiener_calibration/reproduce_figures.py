"""Redraw Figure 10 and Figures S10-S11 from the aggregate results."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

ROOT=Path(__file__).resolve().parent
NATIVE=["DRNN","FCN-DAE","Vanilla L","Vanilla NL","LANL","DeepFilter","DeScoD-ECG"]
COLORS=dict(zip(NATIVE,("#355690","#447b91","#9b6384","#a0903a","#23725a","#bc4c38","#665297")))
COLORS["Zero-phase FIR"]="#47494e"
plt.rcParams.update({"font.family":"serif","font.serif":["Times New Roman","DejaVu Serif"],"font.size":9,
                     "axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"savefig.facecolor":"white"})


def savefig(fig,name):
    fig.savefig(FIGURES/f"{name}.pdf",bbox_inches="tight")
    fig.savefig(FIGURES/f"{name}.png",dpi=600,bbox_inches="tight")
    plt.close(fig)

def point(ax,y,r,color,scale=1):
    ax.plot([scale*r.lo,scale*r.hi],[y,y],lw=1.05,color=color)
    ax.scatter(scale*r.value,y,s=16,color=color,zorder=3)

def plot_lag(a):
    r=a[(a.stage=="relative reduction")&(a.metric.isin(("orthogonal_energy","normalized_qrs_energy")))]
    fig,axes=plt.subplots(2,2,figsize=(8.3,6.05),sharex=True,sharey=True,layout="constrained")
    order=NATIVE+["Zero-phase FIR"]
    for i,s in enumerate(("Native","Continuous")):
        for j,(m,title) in enumerate((("orthogonal_energy","Orthogonal residual"),("normalized_qrs_energy","Total normalized QRS error"))):
            ax=axes[i,j]
            sub=r[(r.setting==s)&(r.metric==m)]
            for row in sub.itertuples():
                point(ax,order.index(row.model),row,COLORS[row.model],scale=100)
            ax.axvline(0,color="0.42",lw=.65)
            ax.grid(axis="x",alpha=.25)
            ax.set(yticks=range(len(order)),yticklabels=order,ylim=(len(order)-.45,-.55))
            if i==0:
                ax.set_title(title)
            if j==0:
                ax.set_ylabel(f"{s} QT")
            if i==1:
                ax.set_xlabel("Relative reduction (%)")
    fig.suptitle("Fixed-support oracle alignment (±10 samples)")
    savefig(fig,"Figure_10")

def plot_wave(p):
    selected=p[(p.variant=="Wiener zero-phase")&(p.comparator=="Inverse")&(p.dataset=="QTDB")]
    fig,axes=plt.subplots(2,3,figsize=(10.4,5.6),sharey=True,layout="constrained")
    fields=(("loss_H_25_40","25–40 Hz loss",1),
        ("orthogonal_energy","Orthogonal energy",1),("st_error_mv","ST error (µV)",1000))
    for i,setting in enumerate(("Native","Continuous")):
        for j,(metric,title,scale) in enumerate(fields):
            ax=axes[i,j]
            for r in selected[(selected.setting==setting)&(selected.metric==metric)].itertuples():
                point(ax,NATIVE.index(r.model),r,COLORS[r.model],scale)
            ax.axvline(0,color="0.42",lw=.65)
            ax.grid(axis="x",alpha=.25)
            ax.set(yticks=range(len(NATIVE)),yticklabels=NATIVE,ylim=(len(NATIVE)-.45,-.55))
            ax.set_xlabel(title)
            if j==0:
                ax.set_ylabel(setting)
    fig.suptitle("QTDB paired differences · zero-phase Wiener type minus inverse response")
    savefig(fig,"Figure_S10")

def plot_ptb(p):
    selected=p[(p.variant=="Wiener zero-phase")&(p.comparator=="Inverse")&(p.metric=="total_disagreement")]
    models=NATIVE[2:6]
    metrics=("Sokolow-Lyon","Cornell","Low limb-lead voltage")
    fig,axes=plt.subplots(2,3,figsize=(9.2,5),sharex=True,sharey=True,layout="constrained")
    for i,group in enumerate(("LVH","Non-LVH")):
        for j,metric in enumerate(metrics):
            ax=axes[i,j]
            for r in selected[(selected.setting==group)&(selected.criterion==metric)].itertuples():
                point(ax,models.index(r.model)+(-.15 if str(r.noise)=="0.5" else .15),r,
                      "#1c638b" if str(r.noise)=="0.5" else "#a15736",100)
            ax.axvline(0,color="0.42",lw=.6)
            ax.grid(axis="x",alpha=.25)
            ax.set(yticks=range(len(models)),yticklabels=models,ylim=(len(models)-.45,-.55))
            if i==0:
                ax.set_title(metric.replace("Sokolow-Lyon","Sokolow–Lyon"))
            if j==0:
                ax.set_ylabel("LVH statement" if i==0 else "No LVH statement")
            if i==1:
                ax.set_xlabel("Disagreement difference (pp)")
    fig.legend(handles=[plt.Line2D([],[],marker="o",color=c,lw=1,label=l) for c,l in (("#1c638b","a = 0.5"),("#a15736","a = 1.0"))],
               loc="outside lower center",ncols=2,frameon=False)
    fig.suptitle("PTB-XL · zero-phase Wiener type minus inverse response")
    savefig(fig,"Figure_S11")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=ROOT/"build"/"figures")
    opts=parser.parse_args()
    global FIGURES
    FIGURES=opts.output.resolve()
    FIGURES.mkdir(parents=True,exist_ok=True)
    results=ROOT/"results"
    paired=pd.read_csv(results/"Paired_Statistical_Results.csv")
    oracle=pd.read_csv(results/"Orthogonal_Residual_Analysis.csv")
    e=pd.read_csv(results/"Wiener_Comparison.csv")
    assert len(e)==3792 and len(paired)==10056
    primary=paired[(paired.variant=="Wiener zero-phase")&(paired.comparator=="Inverse")]
    band=primary[primary.metric=="loss_H_25_40"]
    v=primary[primary.metric=="total_disagreement"]
    assert len(band)==28 and (band.value>0).sum()==28
    assert ((band.lo>0)&(band.p_holm<.05)).sum()==8
    assert ((v.value>0).sum(),(v.value<0).sum(),(v.value==0).sum())==(34,11,3)
    plot_lag(oracle)
    plot_wave(paired)
    plot_ptb(paired)
    print("Verified primary outcomes and rendered three figure pairs.")


if __name__=="__main__":
    main()
