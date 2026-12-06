# Fig. 4 (gastrulation atlas expression panel of C3-linked genes; Pijuan-Sala et al. atlas, input from 03_atlas_expression_C3_genes.R).
#
# PROVENANCE: extracted from the interactive analysis notebook (Nov-Dec 2026): the notebook
# steps that produced the published panel and its inputs, concatenated in run order
# (preview calls removed, absolute paths made relative to EPIPRIME_ROOT).
# Kept close to the original for traceability; it has not been re-run end-to-end from a clean
# checkout and may print diagnostics or write intermediate files in the working directory.

import os, sys
import numpy as np, pandas as pd
import matplotlib as mpl, matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.environ.get("EPIPRIME_REPO", "."), "code", "00_utils"))
from figure_style import apply_figure_style, panel_letter, set_frame, META_GREY
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd()); os.chdir(ROOT)
R = ROOT + "/"
os.makedirs("work", exist_ok=True)

# ---- notebook step 314 ----
import pandas as pd, numpy as np
A="./intermediate/analysis/"
r=pd.read_csv(A+"atlas_expression_C3genes_by_stage_celltype.csv")
r["stage_num"]=r.stage.str.replace("E","").astype(float)
SETS={"C3 endothelial-linked":["Nfatc1","Notch1","Rasgrp3","Aplnr","Cdh13"],
      "later endothelial markers":["Etv2","Kdr","Tal1","Cdh5","Erg","Pecam1"]}
CT=["Epiblast","Primitive Streak","Nascent mesoderm","Haematoendothelial progenitors","Endothelium","Cardiomyocytes"]
for name,genes in SETS.items():
    s=r[r.gene.isin(genes)&r.celltype.isin(CT)]
    m=s.groupby(["celltype","stage_num"]).frac_expr.mean().reset_index()
    nm=m[(m.celltype=="Nascent mesoderm")]
    print(f"{name}: nascent mesoderm max {nm.frac_expr.max():.2f} at E{nm.loc[nm.frac_expr.idxmax(),'stage_num']}, "
          f"epiblast max {m[m.celltype=='Epiblast'].frac_expr.max():.2f}, "
          f"endothelium max {m[m.celltype=='Endothelium'].frac_expr.max():.2f}")

# ---- notebook step 315 ----
import matplotlib.pyplot as plt, matplotlib as mpl, numpy as np
apply_figure_style(sizes=(8,7,6))
ctcol={"Epiblast":"#3F84AA","Primitive Streak":"#DABE99","Nascent mesoderm":"#C594BF",
       "Haematoendothelial progenitors":"#FBBE92","Endothelium":"#ff891c","Cardiomyocytes":"#B51D8D"}
SH={"Epiblast":"Epiblast","Primitive Streak":"Prim. streak","Nascent mesoderm":"Nascent mes.",
    "Haematoendothelial progenitors":"Haem.-endo.","Endothelium":"Endothelium","Cardiomyocytes":"Cardiomyo."}
fig,axes=plt.subplots(2,1,figsize=(3.3,3.9),sharex=True)
fig.subplots_adjust(left=0.185,right=0.70,top=0.845,bottom=0.095,hspace=0.26)
for ax,(name,genes) in zip(axes,SETS.items()):
    s=r[r.gene.isin(genes)&r.celltype.isin(CT)]
    m=s.groupby(["celltype","stage_num"]).frac_expr.mean().reset_index()
    for ct,d in m.groupby("celltype"):
        d=d.sort_values("stage_num")
        lw,z=(1.8,4) if ct in("Nascent mesoderm","Endothelium") else (1.0,3)
        ax.plot(d.stage_num,d.frac_expr,"-o",c=ctcol[ct],ms=2.6,lw=lw,zorder=z)
        ax.text(d.stage_num.iloc[-1]+0.04,d.frac_expr.iloc[-1],SH[ct],color=ctcol[ct],
                fontsize=6,va="center",ha="left")
    ax.set_title(name,loc="left",pad=3)
    ax.set_ylabel("fraction of cells\nexpressing"); ax.set_ylim(0,None); ax.margins(x=0.02)
    set_frame(ax,"open")
nmx=0.32
axes[0].annotate("",xy=(7.75,0.32),xytext=(7.75,0.12),
                 arrowprops=dict(arrowstyle="<->",lw=0.8,color="#444444"))
axes[0].text(7.62,0.22,"on early in\nnascent mesoderm",fontsize=6,ha="right",va="center",color="#444444")
axes[1].text(7.0,0.135,"still low",fontsize=6,color="#444444",ha="center")
axes[1].set_xlabel("embryonic day")
fig.suptitle("C3 endothelial-linked genes switch on in\nnascent mesoderm, before definitive\nendothelial markers",
             x=0.02,ha="left",fontsize=8,y=0.995)
fig.savefig("Fig4G_revised.png",dpi=400); fig.savefig("Fig4G_revised.pdf"); fig.savefig("Fig4G_revised.svg")
rr=fig.canvas.get_renderer()
tx=[(t,t.get_window_extent(rr)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print("overlaps:",[(a.get_text()[:14],b.get_text()[:14]) for i,(a,ba) in enumerate(tx) for b,bb in tx[i+1:] if ba.overlaps(bb)][:6])

# ---- notebook step 316 ----
import matplotlib.pyplot as plt, matplotlib as mpl, numpy as np
fig,axes=plt.subplots(2,1,figsize=(3.4,4.1),sharex=True)
fig.subplots_adjust(left=0.215,right=0.975,top=0.835,bottom=0.215,hspace=0.30)
hands=[]
for k,(ax,(name,genes)) in enumerate(zip(axes,SETS.items())):
    s=r[r.gene.isin(genes)&r.celltype.isin(CT)]
    m=s.groupby(["celltype","stage_num"]).frac_expr.mean().reset_index()
    for ct in CT:
        d=m[m.celltype==ct].sort_values("stage_num")
        if not len(d): continue
        lw,z=(2.1,4) if ct in("Nascent mesoderm","Endothelium") else (1.0,3)
        ln,=ax.plot(d.stage_num,d.frac_expr,"-o",c=ctcol[ct],ms=2.8,lw=lw,zorder=z,label=SH[ct])
        if k==0: hands.append(ln)
    ax.set_title(name,loc="left",pad=3)
    ax.set_ylabel("fraction of cells\nexpressing"); ax.set_ylim(0,None); ax.margins(x=0.04)
    set_frame(ax,"open")
axes[0].text(6.62,0.40,"nascent mesoderm\nreaches 0.32",fontsize=6.5,color="#C594BF",va="top")
axes[1].text(6.62,0.62,"nascent mesoderm\nonly 0.12",fontsize=6.5,color="#C594BF",va="top")
axes[1].set_xlabel("embryonic day")
fig.legend(handles=hands,loc="lower center",ncol=3,frameon=False,fontsize=6.2,
           handlelength=1.1,columnspacing=0.9,bbox_to_anchor=(0.56,-0.012))
fig.suptitle("C3 endothelial-linked genes switch on in nascent\nmesoderm, before definitive endothelial markers",
             x=0.015,ha="left",fontsize=8,y=0.995)
fig.savefig("Fig4G_revised.png",dpi=400); fig.savefig("Fig4G_revised.pdf"); fig.savefig("Fig4G_revised.svg")
rr=fig.canvas.get_renderer()
tx=[(t,t.get_window_extent(rr)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print("overlaps:",[(a.get_text()[:14],b.get_text()[:14]) for i,(a,ba) in enumerate(tx) for b,bb in tx[i+1:] if ba.overlaps(bb)][:5])
