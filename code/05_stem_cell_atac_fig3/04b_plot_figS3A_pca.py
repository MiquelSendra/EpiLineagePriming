# Fig. S3A: PCA of size-factor-normalised accessibility over C2/C3/C4 marker peaks, corrected sample sheet (verified accessions, data S3), E6.5 cluster pseudobulks projected.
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

# ---- notebook step 54 ----
import pandas as pd, numpy as np, pyBigWig, os
R="./"
QC=f"{R}/results/WT_text_steady_and_studywise_meta/qc"
sf=pd.read_csv(f"{QC}/steady_state_plus_epiblast_size_factors.csv")
smp=pd.read_csv(f"{QC}/steady_state_plus_epiblast_samples.csv")
print("size factors:", sf.shape, sf.columns.tolist())
print("samples:", smp.shape, smp.columns.tolist())
print(smp.state.value_counts(dropna=False).to_dict(), "| source_type:", smp.source_type.value_counts().to_dict())

# corrected labels
va=pd.read_excel(f"{R}/Paper_V27_for_Miguel/Supplementary_Data/Sub_Data_3.xlsx", sheet_name="sample_accessions_verified")
corr=dict(zip(va.sample_id, va.state_in_fig3A_corrected))
ss=smp[smp.source_type=="steady_state"].copy()
ss["state_corrected"]=ss.sample_id.map(corr).fillna(ss.state)
ss=ss[ss.state_corrected.isin(["ESC","EpiLC","EpiSC"])]
ss=ss.merge(sf[["sample_id","size_factor"]], on="sample_id", how="inner")
ss=ss[ss.size_factor>0].drop_duplicates("sample_id")
print("\nAFTER correction:", ss.state_corrected.value_counts().to_dict())
print("BEFORE (old labels):", smp[(smp.source_type=='steady_state')&(smp.state.isin(['ESC','EpiLC','EpiSC']))].drop_duplicates('sample_id').state.value_counts().to_dict())
ss["bw_path"]=ss.bw_path.str.replace(r'^.*/data/','./data/',regex=True)
print("\nbw exists:", ss.bw_path.apply(os.path.exists).sum(), "/", len(ss))

# ---- notebook step 58 ----
import pandas as pd, numpy as np, matplotlib.pyplot as plt
P="./Paper_V27_for_Miguel/Supplementary_Data"
pca=pd.read_excel(f"{P}/Sub_Data_4.xlsx", sheet_name="PCA_corrected")
print(pca.shape, pca.columns.tolist()); print(pca.head(4).to_string())
print("\nstates:", pca.iloc[:,pca.columns.str.contains('state',case=False)].iloc[:,0].value_counts().to_dict() if pca.columns.str.contains('state',case=False).any() else "n/a")

# ---- notebook step 59 ----
import matplotlib.pyplot as plt, numpy as np
apply_figure_style(sizes=(8,7,6))
cols={'ESC':'#4d4d4d','EpiLC':'#d55e00','EpiSC':'#0e8a9e'}
epic={'E6.5 C2':'#EF8A62','E6.5 C3':'#C2185B','E6.5 C4':'#2166AC','E6.5 C0':'#9E9E9E','E6.5 C1':'#BDBDBD'}
clus=['C2','C3','C4']
fig,axes=plt.subplots(1,3,figsize=(7.2,2.5))
for ax,c in zip(axes,clus):
    d=pca[pca.cluster==c]
    for st,col in cols.items():
        q=d[d.state==st]; ax.scatter(q.PC1,q.PC2,s=13,c=col,alpha=.75,lw=0,label=f"{st} (n={len(q)})")
    for st,col in epic.items():
        q=d[d.state==st]
        if len(q): ax.scatter(q.PC1,q.PC2,s=46,c=col,marker='^',edgecolor='k',linewidth=.5,zorder=5,
                              label=st if c=='C2' else None)
    ax.set_title(f"{c} marker peaks",loc='left',fontsize=7)
    ax.set_xlabel("PC1"); ax.set_ylabel("PC2" if c=='C2' else "")
    ax.margins(.08); set_frame(ax); panel_letter(ax, {'C2':'A','C3':'','C4':''}[c]) if c=='C2' else None
h,l=axes[0].get_legend_handles_labels()
fig.legend(h,l,frameon=False,fontsize=5.8,loc='lower center',ncol=8,bbox_to_anchor=(.5,-.12),handletextpad=.25,columnspacing=.9)
fig.suptitle("Corrected sample sheet (ESC 27 / EpiLC 29 / EpiSC 17); E6.5 pseudobulks projected (triangles)",
             fontsize=6.5,x=.02,ha='left',y=1.03)
fig.tight_layout()
fig.savefig("FigureS3A_corrected.png",dpi=300,bbox_inches='tight'); fig.savefig("FigureS3A_corrected.pdf",bbox_inches='tight')

# ---- notebook step 60 ----
import matplotlib.pyplot as plt
pca_ids=set(pca[pca.cluster=='C2'].sample_id)
miss=set(ss.sample_id)-pca_ids
print("in corrected sheet but absent from PCA:", miss)
print("size factor(s):", sf[sf.sample_id.isin(miss)].to_string(index=False))
print("PCA state counts (C2):", pca[pca.cluster=='C2'].state.value_counts().to_dict())

apply_figure_style(sizes=(8,7,6))
cols={'ESC':'#4d4d4d','EpiLC':'#d55e00','EpiSC':'#0e8a9e'}
epic={'E6.5 C2':'#EF8A62','E6.5 C3':'#C2185B','E6.5 C4':'#2166AC','E6.5 C0':'#9E9E9E','E6.5 C1':'#BDBDBD'}
fig,axes=plt.subplots(1,3,figsize=(7.2,2.5))
for ax,c in zip(axes,['C2','C3','C4']):
    d=pca[pca.cluster==c]
    for st,col in cols.items():
        q=d[d.state==st]; ax.scatter(q.PC1,q.PC2,s=13,c=col,alpha=.75,lw=0,label=f"{st} (n={len(q)})")
    for st,col in epic.items():
        q=d[d.state==st]
        if len(q): ax.scatter(q.PC1,q.PC2,s=46,c=col,marker='^',edgecolor='k',linewidth=.5,zorder=5,label=st if c=='C2' else None)
    ax.set_title(f"{c} marker peaks",loc='left',fontsize=7)
    ax.set_xlabel("PC1"); ax.set_ylabel("PC2" if c=='C2' else "")
    ax.margins(.08); set_frame(ax)
panel_letter(axes[0],'A')
h,l=axes[0].get_legend_handles_labels()
fig.legend(h,l,frameon=False,fontsize=5.8,loc='lower center',ncol=8,bbox_to_anchor=(.5,-.12),handletextpad=.25,columnspacing=.9)
fig.suptitle("Corrected sample sheet; E6.5 pseudobulks projected (triangles). "
             "SRX4147802 (ESC) omitted: size factor = 0, so 26 of 27 ESC samples are shown",
             fontsize=6.2,x=.02,ha='left',y=1.04)
fig.tight_layout()
fig.savefig("FigureS3A_corrected.png",dpi=300,bbox_inches='tight'); fig.savefig("FigureS3A_corrected.pdf",bbox_inches='tight')
print("re-saved")

# ---- notebook step 61 ----
import matplotlib.pyplot as plt
apply_figure_style(sizes=(8,7,6))
fig,axes=plt.subplots(1,3,figsize=(7.2,2.5))
for ax,c in zip(axes,['C2','C3','C4']):
    d=pca[pca.cluster==c]
    for st,col in cols.items():
        q=d[d.state==st]; ax.scatter(q.PC1,q.PC2,s=13,c=col,alpha=.75,lw=0,label=f"{st} (n={len(q)})")
    for st,col in epic.items():
        q=d[d.state==st]
        if len(q): ax.scatter(q.PC1,q.PC2,s=46,c=col,marker='^',edgecolor='k',linewidth=.5,zorder=5,label=st if c=='C2' else None)
    ax.set_title(f"{c} marker peaks",loc='left',fontsize=7)
    ax.set_xlabel("PC1"); ax.set_ylabel("PC2" if c=='C2' else "")
    ax.margins(.08); set_frame(ax)
panel_letter(axes[0],'A')
h,l=axes[0].get_legend_handles_labels()
fig.legend(h,l,frameon=False,fontsize=5.8,loc='lower center',ncol=8,bbox_to_anchor=(.5,-.12),handletextpad=.25,columnspacing=.9)
fig.suptitle("Corrected sample sheet; E6.5 cluster pseudobulks projected (triangles). "
             "SRX4147802 is absent from the PCA table, so 26 of the 27 ESC samples are shown",
             fontsize=6.2,x=.02,ha='left',y=1.04)
fig.tight_layout()
fig.savefig("FigureS3A_corrected.png",dpi=300,bbox_inches='tight'); fig.savefig("FigureS3A_corrected.pdf",bbox_inches='tight')

# record of what changed
chgtab=va.loc[va.state_in_fig3A.fillna('')!=va.state_in_fig3A_corrected.fillna(''),
              ['sample_id','gse','state_in_fig3A','state_in_fig3A_corrected','correction_note']]
chgtab.to_csv("fig3_sample_corrections.csv", index=False)
pd.DataFrame({"state":["ESC","EpiLC","EpiSC"],
              "n_old_sheet":[24,29,25],
              "n_corrected":[27,29,17]}).to_csv("fig3_sample_counts.csv", index=False)
print("saved; corrections:", len(chgtab))
