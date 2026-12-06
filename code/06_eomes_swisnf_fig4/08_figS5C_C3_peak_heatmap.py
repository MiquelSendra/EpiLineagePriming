# Fig. S5C: heatmap of the 97 C3 marker peaks grouped by EOMES binding class and ordered by EOMES ChIP signal (input: C3_peaks_signal_table_annotated.tsv from 01_extract_bigwig_signal.py / 06_signal_heatmaps_boxplots.py).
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

# ---- notebook step 547 ----
import glob
cand=glob.glob(R+"**/C3_peaks_signal_table_annotated.tsv",recursive=True)
print("source table:",cand)
c3=pd.read_csv(cand[0],sep="\t").drop_duplicates('region_id')
print("rows:",len(c3))
print("\nsubclass counts (file order):")
print(c3.subclass.value_counts().to_string())
order={'a_EOMES_denovo':0,'b_EOMES_preaccessible':1,'c_EOMES_other':2,'d_not_EOMES_peak':3}
c3['o']=c3.subclass.map(order)
print("\nunmapped subclass values:",c3[c3.o.isna()].subclass.unique())
c3s=c3.sort_values(['o','EOMES ChIP WT d3'],ascending=[True,False])
print("\nordered class sequence (first 60 'o' values):")
print("".join(str(int(v)) for v in c3s.o.values))
print("\ncounts in plotted order:", c3s.groupby('o').size().to_dict())

# ---- notebook step 550 ----
plt.close('all'); apply_figure_style(sizes=(8,7,6))
blocks=[('E6.5 snATAC',['E6.5 C0','E6.5 C1','E6.5 C2','E6.5 C3','E6.5 C4']),
 ('EB ATAC-seq',['ATAC WT d2','ATAC WT d3','ATAC dKO d3','ATAC dKO+Eomes d3 (dox ActA)','ATAC dKO+Eomes d3 SB/XAV','ATAC dKO+Eomes BRM014','ATAC EoER 4OHT+AMA']),
 ('EB ChIP-seq',['EOMES ChIP WT d3','SMARCA4 WT d2','SMARCA4 WT d3','SMARCA4 dKO d3','H3K4me1 WT d2','H3K27ac WT d2','H3K27ac WT d3','H3K27ac dKO d3']),
 ('MESP1 (Lin)',['MESP1 ChIP 12h dox (Lin)','H3K27ac no dox (Lin)','H3K27ac Mesp1 12h dox (Lin)'])]
nice={'E6.5 C0':'C0','E6.5 C1':'C1','E6.5 C2':'C2','E6.5 C3':'C3','E6.5 C4':'C4',
 'ATAC WT d2':'WT d2','ATAC WT d3':'WT d3','ATAC dKO d3':'dKO d3','ATAC dKO+Eomes d3 (dox ActA)':'dKO+EOMES',
 'ATAC dKO+Eomes d3 SB/XAV':'dKO+EOMES SB/XAV','ATAC dKO+Eomes BRM014':'dKO+EOMES BRM014',
 'ATAC EoER 4OHT+AMA':'EOMES:ER +AMA','EOMES ChIP WT d3':'EOMES d3','SMARCA4 WT d2':'SMARCA4 d2',
 'SMARCA4 WT d3':'SMARCA4 d3','SMARCA4 dKO d3':'SMARCA4 dKO d3','H3K4me1 WT d2':'H3K4me1 d2',
 'H3K27ac WT d2':'H3K27ac d2','H3K27ac WT d3':'H3K27ac d3','H3K27ac dKO d3':'H3K27ac dKO d3',
 'MESP1 ChIP 12h dox (Lin)':'MESP1 ChIP','H3K27ac no dox (Lin)':'H3K27ac no dox',
 'H3K27ac Mesp1 12h dox (Lin)':'H3K27ac +Mesp1'}
GL=[('EOMES-bound / opens de novo',0),('EOMES-bound / already accessible',1),
    ('EOMES-bound / other',2),('no EOMES peak',3)]
bounds=[]; start=0
for lab,o in GL:
    n=int((c3s.o==o).sum()); bounds.append((lab,start,start+n,n)); start+=n
print("group spans:",[(l,a,b,n) for l,a,b,n in bounds])
fig=plt.figure(figsize=(10.4,3.9))
gs=fig.add_gridspec(len(blocks)+1,1,height_ratios=[0.34]+[len(b[1]) for b in blocks],hspace=0.10)
axL=fig.add_subplot(gs[0]); axL.set_xlim(-0.5,len(c3s)-0.5); axL.set_ylim(0,1); axL.axis('off')
for lab,a,b,n in bounds:
    mid=(a+b-1)/2
    axL.plot([a-0.4,b-0.6],[0.12,0.12],color='#333333',lw=1.0,solid_capstyle='butt')
    axL.plot([a-0.4,a-0.4],[0.12,0.26],color='#333333',lw=1.0)
    axL.plot([b-0.6,b-0.6],[0.12,0.26],color='#333333',lw=1.0)
    axL.text(mid,0.34,f"{lab}  (n = {n})",ha='center',va='bottom',fontsize=7)
for bi,(title,cols) in enumerate(blocks):
    ax=fig.add_subplot(gs[bi+1])
    Zfull=np.log2(c3[cols].values.astype(float)+1).T
    scale=np.nanpercentile(Zfull,98,axis=1,keepdims=True)
    Z=np.log2(c3s[cols].values.astype(float)+1).T/scale
    im=ax.imshow(np.clip(Z,0,1),aspect='auto',cmap='viridis',vmin=0,vmax=1)
    ax.set_yticks(range(len(cols))); ax.set_yticklabels([nice[c] for c in cols],fontsize=6.5)
    ax.set_xticks([]); ax.set_ylabel(title,fontsize=7,fontweight='bold',labelpad=42,rotation=90)
    for sp in ax.spines.values(): sp.set_visible(False)
    for lab,a,b,n in bounds[:-1]:
        ax.axvline(b-0.5,color='white',lw=1.4)
    if bi==len(blocks)-1:
        ax.set_xticks(range(len(c3s)))
        ax.set_xticklabels(c3s.gene,rotation=45,ha='right',fontsize=6.3,style='italic')
sm=plt.cm.ScalarMappable(cmap='viridis',norm=plt.Normalize(0,1))
cb=fig.colorbar(sm,ax=fig.axes,shrink=0.20,pad=0.008,aspect=12,location='right')
cb.set_label('log2(RPKM + 1)\nscaled per track',fontsize=6.5); cb.ax.tick_params(labelsize=6)
cb.outline.set_visible(False)
for e_ in ("png","pdf","svg"): fig.savefig(f"v29figs/FigS4C_C3_heatmap.{e_}",dpi=400,bbox_inches='tight')
print("saved")

# ---- notebook step 551 ----
allZ=[]
for title,cols in blocks:
    Zfull=np.log2(c3[cols].values.astype(float)+1).T
    scale=np.nanpercentile(Zfull,98,axis=1,keepdims=True)
    Z=np.log2(c3s[cols].values.astype(float)+1).T/scale
    allZ.append(np.clip(Z,0,1))
Zc=np.concatenate([z.ravel() for z in allZ])
print("scaled value distribution:")
print(pd.Series(Zc).describe(percentiles=[.01,.05,.25,.5,.75,.95,.99]).round(3).to_string())
print("\nfraction below 0.3:",round((Zc<0.3).mean(),3),"| between 0.4 and 0.9:",round(((Zc>0.4)&(Zc<0.9)).mean(),3))

# ---- notebook step 552 ----
plt.close('all'); apply_figure_style(sizes=(8,7,6))
SHORT=[('opens de novo',0),('already accessible',1),('other EOMES-bound',2),('no EOMES peak',3)]
bounds=[]; start=0
for lab,o in SHORT:
    n=int((c3s.o==o).sum()); bounds.append((lab,start,start+n,n)); start+=n
VMIN,VMAX=0.20,1.0
fig=plt.figure(figsize=(12.0,4.1))
gs=fig.add_gridspec(len(blocks)+1,1,height_ratios=[0.30]+[len(b[1]) for b in blocks],hspace=0.10)
axL=fig.add_subplot(gs[0]); axL.set_xlim(-0.5,len(c3s)-0.5); axL.set_ylim(0,1); axL.axis('off')
axL.text(-0.4,0.78,"EOMES binding class:",fontsize=6.8,style='italic',color=META_GREY,ha='left',va='bottom')
for lab,a,b,n in bounds:
    mid=(a+b-1)/2
    axL.plot([a-0.4,b-0.6],[0.20,0.20],color='#333333',lw=1.0,solid_capstyle='butt')
    for xx in (a-0.4,b-0.6): axL.plot([xx,xx],[0.20,0.33],color='#333333',lw=1.0)
    axL.text(mid,0.40,f"{lab}\n(n = {n})",ha='center',va='bottom',fontsize=6.8,linespacing=1.25)
for bi,(title,cols) in enumerate(blocks):
    ax=fig.add_subplot(gs[bi+1])
    Zfull=np.log2(c3[cols].values.astype(float)+1).T
    scale=np.nanpercentile(Zfull,98,axis=1,keepdims=True)
    Z=np.clip(np.log2(c3s[cols].values.astype(float)+1).T/scale,0,1)
    ax.imshow(Z,aspect='auto',cmap='viridis',vmin=VMIN,vmax=VMAX)
    ax.set_yticks(range(len(cols))); ax.set_yticklabels([nice[c] for c in cols],fontsize=6.3)
    ax.set_xticks([])
    ax.annotate(title,xy=(0,0.5),xycoords='axes fraction',xytext=(-88,0),
                textcoords='offset points',rotation=90,ha='center',va='center',
                fontsize=7,fontweight='bold')
    for sp in ax.spines.values(): sp.set_visible(False)
    for lab,a,b,n in bounds[:-1]: ax.axvline(b-0.5,color='white',lw=1.4)
    if bi==len(blocks)-1:
        ax.set_xticks(range(len(c3s)))
        ax.set_xticklabels(c3s.gene,rotation=45,ha='right',fontsize=5.9,style='italic')
sm=plt.cm.ScalarMappable(cmap='viridis',norm=plt.Normalize(VMIN,VMAX))
cb=fig.colorbar(sm,ax=fig.axes,shrink=0.20,pad=0.006,aspect=12,location='right',extend='min')
cb.set_label('log2(RPKM + 1)\nscaled per track',fontsize=6.5); cb.ax.tick_params(labelsize=6)
cb.outline.set_visible(False)
for e_ in ("png","pdf","svg"): fig.savefig(f"v29figs/FigS4C_C3_heatmap.{e_}",dpi=400,bbox_inches='tight')
print("saved")

# ---- notebook step 553 ----
plt.close('all'); apply_figure_style(sizes=(8,7,6))
LAB2=["EOMES-bound\nopens de novo","EOMES-bound\nalready accessible","EOMES-bound\nother","no EOMES peak"]
fig=plt.figure(figsize=(12.0,4.6))
gs=fig.add_gridspec(len(blocks)+1,1,height_ratios=[0.34]+[len(b[1]) for b in blocks],hspace=0.10)
axL=fig.add_subplot(gs[0]); axL.set_xlim(-0.5,len(c3s)-0.5); axL.set_ylim(0,1); axL.axis('off')
for (lab,a,b,n),txt in zip(bounds,LAB2):
    mid=(a+b-1)/2
    axL.plot([a-0.4,b-0.6],[0.10,0.10],color='#333333',lw=1.0,solid_capstyle='butt')
    for xx in (a-0.4,b-0.6): axL.plot([xx,xx],[0.10,0.22],color='#333333',lw=1.0)
    axL.text(mid,0.30,f"{txt}  (n = {n})",ha='center',va='bottom',fontsize=6.9,linespacing=1.3)
for bi,(title,cols) in enumerate(blocks):
    ax=fig.add_subplot(gs[bi+1])
    Zfull=np.log2(c3[cols].values.astype(float)+1).T
    scale=np.nanpercentile(Zfull,98,axis=1,keepdims=True)
    Z=np.clip(np.log2(c3s[cols].values.astype(float)+1).T/scale,0,1)
    ax.imshow(Z,aspect='auto',cmap='viridis',vmin=VMIN,vmax=VMAX)
    ax.set_yticks(range(len(cols))); ax.set_yticklabels([nice[c] for c in cols],fontsize=6.3)
    ax.set_xticks([])
    ax.annotate(title,xy=(0,0.5),xycoords='axes fraction',xytext=(-88,0),textcoords='offset points',
                rotation=90,ha='center',va='center',fontsize=7,fontweight='bold')
    for sp in ax.spines.values(): sp.set_visible(False)
    for lab,a,b,n in bounds[:-1]: ax.axvline(b-0.5,color='white',lw=1.4)
    if bi==len(blocks)-1:
        ax.set_xticks(range(len(c3s)))
        ax.set_xticklabels(c3s.gene,rotation=90,ha='center',fontsize=5.6,style='italic')
        ax.tick_params(axis='x',pad=1.5,length=1.5)
sm=plt.cm.ScalarMappable(cmap='viridis',norm=plt.Normalize(VMIN,VMAX))
cb=fig.colorbar(sm,ax=fig.axes,shrink=0.20,pad=0.006,aspect=12,location='right',extend='min')
cb.set_label('log2(RPKM + 1)\nscaled per track',fontsize=6.5); cb.ax.tick_params(labelsize=6)
cb.outline.set_visible(False)
for e_ in ("png","pdf","svg"): fig.savefig(f"v29figs/FigS4C_C3_heatmap.{e_}",dpi=400,bbox_inches='tight')
c3s[['region_id','gene','subclass','EOMES ChIP WT d3']].to_csv("v29figs/FigS4C_peak_order.csv",index=False)
print("saved; group order:",[(t,n) for t,(_,_,_,n) in zip(LAB2,bounds)])
