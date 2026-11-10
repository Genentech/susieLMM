#!/usr/bin/env python3
"""Initial manuscript candidates, drawn from saved simulation and fit summaries."""
import argparse
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch
import numpy as np

COLORS={"susie":"#CD6352","pearson":"#888888","susielmm_native":"#8B63A5","control_cov":"#267B92"}
LABELS={"susie":"SuSiE","pearson":"Pearson","susielmm_native":"susieLMM","control_cov":"SuSiE + control covariance"}
MODULES=["#348C95","#D69A37","#9273AC"]


def matrix(path):
    with path.open() as handle:
        rows=list(csv.reader(handle))
    return np.asarray([r[1:] for r in rows[1:]],dtype=float)


def table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def network(ax,b,mean=None,limit=1,highlight=False,labels=True):
    pos={}
    for m,start in enumerate((0,10,20)):
        x=3.5*m
        pos[start]=(x+1.3,3)
        for branch in range(3):
            pos[start+1+branch]=(x+.25+branch*1.05,1.9)
            pos[start+4+2*branch]=(x+branch*1.05,.6)
            pos[start+5+2*branch]=(x+.5+branch*1.05,0)
        ax.text(x+1.3,3.65,f"Module {m+1}",ha="center",color=MODULES[m],fontsize=11,weight="bold")
    for target,source in zip(*np.nonzero(b)):
        ax.add_patch(FancyArrowPatch(pos[source],pos[target],arrowstyle="-|>" if b[target,source]>0 else "-[",
            mutation_scale=9,shrinkA=8,shrinkB=9,linewidth=1.1,
            connectionstyle="arc3,rad=-.20" if target//10!=source//10 else "arc3,rad=.03",
            color="#398397" if b[target,source]>0 else "#BB4B43",alpha=.8,zorder=1))
    for gene,(x,y) in pos.items():
        color=MODULES[gene//10] if mean is None else plt.get_cmap("RdBu_r")(Normalize(-limit,limit)(mean[gene]))
        ax.scatter(x,y,s=130 if labels else 85,c=[color],edgecolors="#777777" if mean is not None else "white",linewidths=.7,zorder=2)
        if labels and gene in (0,10,20):
            ax.text(x,y+.28,f"G{gene+1:02d}",ha="center",fontsize=9)
    if highlight:
        x,y=pos[0]
        ax.scatter(x,y,s=280,facecolors="none",edgecolors="#111111",linewidths=1.6,zorder=3)
    ax.set(xlim=(-.45,10.4),ylim=(-.5,4.1));ax.axis("off")


def label(fig,spec,letter,title,pad=.024):
    box=spec.get_position(fig)
    fig.text(box.x0-.018,box.y1+pad,letter,fontsize=19,weight="bold",ha="left",va="bottom")
    fig.text(box.x0+.02,box.y1+pad,title,fontsize=13,weight="bold",ha="left",va="bottom")


def heatmap(ax,data,limit,title,small=False):
    im=ax.imshow(data,cmap="RdBu_r",vmin=-limit,vmax=limit,interpolation="nearest")
    ticks=[0,9,19,29]
    ax.set_xticks(ticks,["G01","G10","G20","G30"],rotation=90,fontsize=8 if small else 10)
    ax.set_yticks(ticks,["G01","G10","G20","G30"],fontsize=8 if small else 10)
    ax.set_title(title,fontsize=11 if small else 12,pad=6)
    for boundary in (9.5,19.5):
        ax.axhline(boundary,color="grey",lw=.6);ax.axvline(boundary,color="grey",lw=.6)
    ax.tick_params(length=0)
    for spine in ax.spines.values():spine.set_visible(False)
    return im


def series(ax,rows,methods,field):
    for method in methods:
        z=sorted([r for r in rows if r["method"]==method],key=lambda r:float(r["h"]))
        x=np.array([float(r["h"]) for r in z]);lo=100*np.array([float(r[field+"_lower"]) for r in z]);hi=100*np.array([float(r[field+"_upper"]) for r in z])
        ax.plot(x,lo,"o-",color=COLORS[method],lw=2,ms=4,label=LABELS[method])
        ax.fill_between(x,lo,hi,color=COLORS[method],alpha=.2)
    ax.set(xlim=(-.02,.92),ylim=(-2,102),xlabel="Network-driven gene–gene correlation")
    ax.set_xticks(np.arange(0,1,.1),[f"{h:.1f}" for h in np.arange(0,1,.1)]);ax.set_yticks(np.arange(0,101,20));ax.grid(axis="y",color="#eeeeee",lw=.6)
    ax.spines[["top","right"]].set_visible(False)


def save(fig,out,name):
    for ext in ("pdf","png"):
        fig.savefig(out/f"{name}.{ext}",dpi=200,facecolor="white")
    plt.close(fig)


def main():
    p=argparse.ArgumentParser();p.add_argument("--workflow",type=Path,required=True);p.add_argument("--output",type=Path,required=True)
    p.add_argument("--main-only",action="store_true")
    args=p.parse_args();w=args.workflow;out=args.output
    assert (out/"DATA_READY").exists()
    third=(out/"third_method.txt").read_text().strip()
    methods=["susie","pearson"] + ([] if third=="none" else [third])
    if third=="none" and not args.main_only:
        raise ValueError("Two-method revision requires --main-only; preserve the existing supplement.")
    b=matrix(w/"output/edge_weights.csv");sigma=matrix(w/"output/sigma_theoretical.csv");cells=matrix(w/"output/control_cells.csv")
    metrics=table(out/"main_metrics.csv")
    curves=[] if args.main_only else table(out/"recovery_curves.csv")
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"pdf.fonttype":42,"ps.fonttype":42})
    fig=plt.figure(figsize=(17,6.3))
    grid=fig.add_gridspec(1,3,left=.035,right=.985,bottom=.23,top=.82,wspace=.27,width_ratios=[1,1.03,1.05])
    a=fig.add_subplot(grid[0]);network(a,b)
    a.text(.5,.02,"30 genes · three connected modules",transform=a.transAxes,ha="center",fontsize=11)
    a.legend(handles=[Line2D([0],[0],color="#398397",label="Activation"),Line2D([0],[0],color="#BB4B43",label="Inhibition")],
             loc="lower center",bbox_to_anchor=(.5,-.10),ncol=2,frameon=False,fontsize=10)
    sub=grid[1].subgridspec(2,2,hspace=.42,wspace=.22)
    covs=[sigma,*[np.cov(cells[:n],rowvar=False,ddof=1) for n in [25,50,100]]]
    lim=max(float(np.abs(m).max()) for m in covs)
    axes=[]
    for i,(m,title) in enumerate(zip(covs,["Known Σ","25 controls","50 controls","100 controls"])):
        ax=fig.add_subplot(sub[i//2,i%2]);im=heatmap(ax,m,lim,title,True);axes.append(ax)
    box=grid[1].get_position(fig)
    cax=fig.add_axes([box.x0+.02,.095,box.width-.04,.015]);fig.colorbar(im,cax=cax,orientation="horizontal",label="Covariance · same scale")
    c=fig.add_subplot(grid[2]);series(c,metrics,methods,"fdr")
    c.set_ylabel("False discoveries among target calls (%)",fontsize=11)
    c.legend(loc="upper left",frameon=False,fontsize=11)
    c.text(.5,-.23,"Calibrated calls; 6 perturbed : 1 null",transform=c.transAxes,ha="center",fontsize=10)
    for spec,letter,title in zip(grid,["A","B","C"],["Toy regulatory network","Learning background covariance","Target-call false discoveries"]):
        label(fig,spec,letter,title,pad=.075)
    save(fig,out,"Main_Figure_draft")
    if args.main_only:
        (out/"FIGURES_READY").write_text("Main-only revision rendered.\n")
        return

    fig=plt.figure(figsize=(13,16.8))
    outer=fig.add_gridspec(3,1,left=.07,right=.98,bottom=.065,top=.95,height_ratios=[1,1,2.7],hspace=.36)
    top=outer[0].subgridspec(1,2,width_ratios=[.9,1.35],wspace=.32)
    a=fig.add_subplot(top[0]);limit=float(np.ceil(np.abs(cells[:80]).max()))
    im=a.imshow(cells[:80].T,cmap="RdBu_r",vmin=-limit,vmax=limit,aspect="auto",interpolation="nearest")
    a.set_yticks([0,9,19,29],["G01","G10","G20","G30"]);a.set_xticks([0,19,39,59,79],[1,20,40,60,80])
    a.set(xlabel="Unperturbed cells (draw order)",ylabel="Gene")
    for boundary in (9.5,19.5):a.axhline(boundary,color="grey",lw=.6)
    fig.colorbar(im,ax=a,fraction=.045,pad=.025,label="Expression deviation")
    bp=top[1].subgridspec(1,2,wspace=.14)
    transfer=np.linalg.solve(np.eye(30)-b,np.eye(30))
    shift=-transfer[:,0];shift*=.5/np.sqrt(np.mean(shift**2));lim=float(np.abs(shift).max())
    before=fig.add_subplot(bp[0]);after=fig.add_subplot(bp[1])
    network(before,b,mean=np.zeros(30),limit=lim,labels=False)
    network(after,b,mean=shift,limit=lim,highlight=True,labels=False)
    before.set_title("Baseline mean",fontsize=11);after.set_title("Reduce input to G01",fontsize=11)
    before.text(.5,-.05,"μ = 0",transform=before.transAxes,ha="center",fontsize=12)
    after.text(.5,-.05,"μ = −a A e₁",transform=after.transAxes,ha="center",fontsize=12)
    box=top[1].get_position(fig)
    cax=fig.add_axes([box.x0+.08,box.y0-.043,box.width-.16,.009])
    fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(-lim,lim),cmap="RdBu_r"),cax=cax,orientation="horizontal",label="Mean shift; background covariance stays Σ")
    label(fig,top[0],"A","Baseline variation")
    label(fig,top[1],"B","Intervention changes the mean")
    mid=outer[1].subgridspec(1,2,wspace=.3)
    ax1=fig.add_subplot(mid[0]);series(ax1,metrics,methods,"correct");ax1.set_ylabel("Correct calibrated calls (%)")
    ax1.set_title("Correct target call",fontsize=12)
    ax2=fig.add_subplot(mid[1]);series(ax2,metrics,["susie",third],"null_cs");ax2.set_ylabel("Null queries with any credible set (%)")
    ax2.set_title("Null query returns a credible set",fontsize=12)
    label(fig,outer[1],"C","Recovery and null assignments")
    bottom=outer[2].subgridspec(3,3,hspace=.52,wspace=.35)
    for i,amp in enumerate([.25,.5,1]):
        for j,h in enumerate([0,.5,.8]):
            ax=fig.add_subplot(bottom[i,j]);ax.set_title(f"Background {100*h:.0f}% · signal RMS {amp:g}",fontsize=11)
            for method in methods:
                z=sorted([r for r in curves if r["method"]==method and float(r["h"])==h and float(r["amplitude"])==amp],key=lambda r:float(r["budget"]))
                x=100*np.array([float(r["null_lower"]) for r in z]);y=100*np.array([float(r["correct_lower"]) for r in z])
                xu=100*np.array([float(r["null_upper"]) for r in z]);yu=100*np.array([float(r["correct_upper"]) for r in z])
                ax.plot(x,y,color=COLORS[method],lw=1.8)
                ax.hlines(y,x,xu,color=COLORS[method],lw=1);ax.vlines(x,y,yu,color=COLORS[method],lw=1)
                k=next(k for k,r in enumerate(z) if float(r["budget"])==.05)
                ax.scatter(x[k],y[k],color=COLORS[method],s=16,zorder=3)
            ax.axvline(5,color="grey",lw=.7,ls=":")
            ax.set(xlim=(0,20),ylim=(0,100),xlabel="Held-out null-call rate (%)",ylabel="Correct target calls (%)")
            ax.spines[["top","right"]].set_visible(False)
            ax.tick_params(labelsize=9);ax.xaxis.label.set_size(10);ax.yaxis.label.set_size(10)
    label(fig,outer[2],"D","Target recovery across calibrated thresholds")
    handles=[Line2D([0],[0],color=COLORS[m],lw=2,label=LABELS[m]) for m in methods]
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.52,.012),ncol=3,frameon=False,fontsize=12)
    save(fig,out,"Sup_Figure_1_draft")
    (out/"FIGURES_READY").write_text("Draft main 1x3 and supplement A-D rendered.\n")


if __name__=="__main__":main()
