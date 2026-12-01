"""Restyled draft: previous Figure 1 LD illustrations, fonts and effect strip."""
from pathlib import Path
import os
os.environ.setdefault("MPLCONFIGDIR", "/tmp/figure1-mpl-cache")
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib import font_manager
from fontTools.ttLib import TTCollection

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "output/pdf/figure1-three-panel-draft"
data = np.genfromtxt(OUT / "plot-data.csv", delimiter=",", names=True,
                     dtype=None, encoding="utf-8")
with (OUT / "fit-summary.csv").open() as f:
    summaries = {r["panel"]: r for r in csv.DictReader(f)}
LD_SOURCE = ROOT / "output/pdf/figure1-horizontal"
ld_in = np.loadtxt(LD_SOURCE / "LD_display_in_sample.csv", delimiter=",",skiprows=1)
ld_ref = np.loadtxt(LD_SOURCE / "LD_display_reference.csv", delimiter=",",skiprows=1)
causal = data["causal"].astype(bool)
variants = data["variant"]
assert variants[causal].tolist() == [178,518,835]
for p,s in summaries.items():
    cs=data[f"cs_{p}"]
    ids=np.unique(cs[cs>0])
    assert len(ids)==int(s["n_cs"])
    assert sum(not np.any(causal[cs==k]) for k in ids)==int(s["n_false"])
    assert np.all((data[f"pip_{p}"]>=0) & (data[f"pip_{p}"]<=1))
INK, GRAY, LIGHT = "#000000", "#000000", "#E6E6E6"
TEAL, RED, ORANGE = "#0072B2", "#B22222", "#D55E00"
# Match the original Helvetica layout, including real bold and oblique faces.
font_family = "Helvetica" if any(f.name == "Helvetica" for f in font_manager.fontManager.ttflist) else "DejaVu Sans"
plt.rcParams.update({
    "font.family": font_family, "font.size": 10,
    "text.color": INK, "axes.labelcolor": GRAY,
    "xtick.color": GRAY, "ytick.color": GRAY,
    "axes.edgecolor": "#333333", "axes.linewidth": .65,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "mathtext.fontset": "cm",
})
fig = plt.figure(figsize=(12.8, 7.3), facecolor="white")
with (OUT / "CS-palette.csv").open() as f:
    palette=[r["hex"] for r in csv.DictReader(f)]
cmap = LinearSegmentedColormap.from_list("signed_ld", ["#2166AC", "white", "#B2182B"],N=101)

def label(x, y, s, **kw):
    return fig.text(x, y, s, ha="center", va="center", **kw)

def matrix(rect, values, alpha=1, dashed=False):
    ax = fig.add_axes(rect)
    n=values.shape[0]
    # Discrete cells and white boundaries reproduce the original R illustration.
    ax.pcolormesh(np.arange(n+1),np.arange(n+1),values,
                  cmap=cmap,vmin=-1,vmax=1,edgecolors="white",linewidth=.25,alpha=alpha)
    ax.set_xlim(0,n); ax.set_ylim(n,0); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor("#666666" if dashed else "#595959")
        sp.set_linewidth(1 if dashed else .7)
        if dashed: sp.set_linestyle((0,(3,3)))
    return ax

def axes_style(ax):
    ax.spines[["top", "right"]].set_visible(True)
    ax.tick_params(length=2.5, pad=3, labelsize=13)

panels = [
    ("A",.720,"SuSiE-RSS with in-sample LD"),
    ("B",.420,"SuSiE-RSS with mismatched reference LD"),
    ("C",.100,"SuSiE-IW models LD uncertainty"),
]
for p,y,method in panels:
    label(.026,y+.215,p,fontsize=20,fontweight="bold")
    fig.text(.05,y+.215,method,fontsize=16,fontweight="bold",va="center")

    ax=fig.add_axes([.05,y,.185,.165])
    ax.axhline(0,color=LIGHT,lw=.65,zorder=0)
    ax.scatter(variants,data["z"],s=7,color="black",linewidths=0)
    ax.scatter(variants[causal],data["z"][causal],s=30,color=RED,linewidths=0,zorder=4)
    ax.set_xlim(1,1000); ax.set_ylim(-38,38)
    ax.set_xticks([1,500,1000]); ax.set_yticks([-30,0,30])
    ax.set_ylabel("z-score",labelpad=3,fontsize=15)
    if p=="C": ax.set_xlabel("Variant",fontsize=15,labelpad=3)
    axes_style(ax)
    label(.2745,y+.083,r"$\approx$",fontsize=24,color=GRAY)

    if p!="C":
        matrix([.314,y-.008,.104,.1824], ld_in if p=="A" else ld_ref)
        label(.366,y-.031,"In-sample LD" if p=="A" else "Reference LD",fontsize=15)
    else:
        # Center in the clear gap below the Reference LD label and above the stack.
        label(.366,.335,r"$\sim$",fontsize=28,rotation=90)
        label(.414,.335,r"$(\eta_0,\lambda)$",fontsize=17)
        # Faded, offset copies are a symbol for uncertainty, not fitted matrices.
        for off,alpha in [(.008,.12),(.004,.2),(0,.45)]:
            matrix([.314+off,y-.008+off,.104,.1824],ld_ref,alpha=alpha,dashed=True)
        label(.366,y-.031,"Modeled via IW",fontsize=15,color=INK)
    label(.4595,y+.083,r"$\times$",fontsize=21,color=GRAY)

    # Square cells, with an ellipsis to represent omitted dimensions.
    cell_height=.150*12.8/(11*7.3)
    eff=fig.add_axes([.491,y+.083-cell_height/2,.150,cell_height])
    eff.set_xlim(0,11); eff.set_ylim(0,1); eff.axis("off")
    cs=data[f"cs_{p}"]
    filled=[2,4,9] if p!="B" else [2,4,5,9,11]
    for k in range(1,12):
        if k==6:
            eff.text(5.5,.5,r"$\cdots$",ha="center",va="center",fontsize=11)
            continue
        eff.add_patch(Rectangle((k-1,0),1,1,facecolor="#CE777E" if k in filled else "white",
                               edgecolor="#595959",lw=.7,clip_on=False))
    if p=="B": label(.566,y+.037,"Extra apparent effects",fontsize=13)
    else: label(.566,y+.037,"Sparse effects",fontsize=15)
    arrow=FancyArrowPatch((.645,y+.083),(.682,y+.083),transform=fig.transFigure,
                          arrowstyle="-|>",mutation_scale=12,lw=1.1,color="black")
    fig.add_artist(arrow)

    ax=fig.add_axes([.735,y,.240,.165])
    for loc in variants[causal]: ax.plot([loc,loc],[-.055,-.025],color=RED,lw=.8,zorder=1)
    for level in np.arange(0,1.01,.2): ax.axhline(level,color=LIGHT,lw=.65,ls=(0,(1,4)),zorder=0)
    for loc in np.arange(0,1001,200): ax.axvline(loc,color=LIGHT,lw=.65,ls=(0,(1,4)),zorder=0)
    pip=data[f"pip_{p}"]
    ax.scatter(variants,pip,s=10,color=INK,linewidths=0,zorder=2)
    # Match CS colors by causal identity across panels, as in the old Figure 1.
    colors={178:palette[0],835:palette[1],518:palette[2]}
    false_index=3
    false_leads=[]
    for k in np.unique(cs[cs>0]):
        members=cs==k
        truth=variants[members & causal]
        if len(truth):
            color=colors[int(truth[0])]
        else:
            color=palette[false_index]
            false_index+=1
            lead=np.flatnonzero(members)[np.argmax(pip[members])]
            false_leads.append((variants[lead],pip[lead]))
        ax.scatter(variants[members],pip[members],s=110,facecolors="none",edgecolors=color,lw=1.6,zorder=3)
    ax.scatter(variants[causal],pip[causal],s=34,color=RED,linewidths=0,zorder=4)
    ax.set_xlim(-15,1015); ax.set_ylim(-.06,1.10)
    ax.set_xticks([1,500,1000]); ax.set_yticks([0,.5,1]); ax.set_yticklabels(["0","0.5","1"])
    ax.set_ylabel("PIPs",fontsize=15,labelpad=4)
    if p=="C": ax.set_xlabel("Variant",fontsize=15,labelpad=3)
    axes_style(ax)
    if p=="B":
        # Mark representative false sets; the ellipsis indicates additional sets.
        cs_label=ax.text(.425,1.25,"False-positive CSs",transform=ax.transAxes,
                         ha="center",va="bottom",fontsize=15)
        fig.canvas.draw()
        label_box=cs_label.get_window_extent(fig.canvas.get_renderer()).transformed(ax.transAxes.inverted())
        arrow_paths=[]
        for variant,source_x in [(162,.26),(388,.40),(682,.58)]:
            target=next((v,q) for v,q in false_leads if v==variant)
            # Aim at the left edge of the false CS, away from the nearby true CS.
            if variant==162:
                target=(target[0]-30,target[1])
            target_axes=ax.transAxes.inverted().transform(ax.transData.transform(target))
            arrow_paths.append((source_x,target_axes))
            ax.annotate("",xy=target,xycoords="data",xytext=(source_x,label_box.y0),
                        textcoords="axes fraction",annotation_clip=False,
                        arrowprops=dict(arrowstyle="->",lw=1,color="#333333",shrinkA=1.5,shrinkB=8))
        # Center the ellipsis in the actual gap between the middle/right arrows.
        dot_y=1.105
        gap_edges=[sx+(tx-sx)*(dot_y-label_box.y0)/(ty-label_box.y0)
                   for sx,(tx,ty) in arrow_paths[1:]]
        ax.text(np.mean(gap_edges),dot_y,r"$\cdots$",transform=ax.transAxes,
                ha="center",va="center",fontsize=14)

stem=OUT/"Figure1-three-panel-v6"
fig.savefig(stem.with_suffix(".pdf"))
fig.savefig(stem.with_suffix(".svg"))
fig.savefig(stem.with_suffix(".png"),dpi=200)
plt.close(fig)
print(stem)
