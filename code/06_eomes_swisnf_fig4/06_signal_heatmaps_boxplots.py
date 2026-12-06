import os
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd())  # data root (see README)
import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, wilcoxon
F=ROOT+'/intermediate/figures/'
import glob, os
reg = pd.read_csv('signal_regions.tsv', sep='\t')
M = reg.copy(); P = {}
for f in sorted(glob.glob('sig_parts/*.npz')):
    n = os.path.basename(f)[:-4]; z = np.load(f); M[n] = z['mean']; P[n] = z['prof']
M.to_csv('signal_matrix_means.tsv', sep='\t', index=False)
tr = [c for c in M.columns if c.startswith(('SCH_','LIN_','EPI_'))]
def rep(name):  # average replicates
    cs = [c for c in tr if c.startswith('SCH_'+name+'_rep') or c=='SCH_'+name or c.startswith(name)]
    return cs
def avg(prefix):
    cs=[c for c in tr if c.startswith(prefix)]
    return M[cs].mean(axis=1), np.nanmean(np.stack([P[c] for c in cs]),axis=0)
conds = {
 'ATAC WT d2':'SCH_ATAC_WT_d2_rep','ATAC WT d2.5':'SCH_ATAC_WT_d2.5','ATAC WT d3':'SCH_ATAC_WT_d3_rep','ATAC WT d3.5':'SCH_ATAC_WT_d3.5',
 'ATAC dKO d3':'SCH_ATAC_dKO_d3','ATAC dKO d2 (EoGFP nodox)':'SCH_ATAC_dKOEoGFP_d2','ATAC dKO d3 nodox ActA':'SCH_ATAC_dKOEoGFP_d3_nodox_ActA','ATAC dKO+Eomes d3 (dox ActA)':'SCH_ATAC_dKOEoGFP_d3_dox_ActA',
 'ATAC dKO+Eomes d3 SB/XAV':'SCH_ATAC_dKOEoGFP_d3_dox_SB_XAV','ATAC dKO+Eomes BRM014':'SCH_ATAC_dKOEoGFP_d3_dox_BRM014','ATAC dKO+Eomes BRM017':'SCH_ATAC_dKOEoGFP_d3_dox_BRM017',
 'ATAC EoER no4OHT':'SCH_ATAC_dKOEoER_C4_d2.75_dox_no4OHT','ATAC EoER 4OHT':'SCH_ATAC_dKOEoER_C4_d2.75_dox_4OHT_noAMA','ATAC EoER 4OHT+AMA':'SCH_ATAC_dKOEoER_C4_d2.75_dox_4OHT_3ug_AMA',
 'EOMES ChIP WT d3':'SCH_ChIP_WT_d3_anti-EO','SMARCA4 WT d2':'SCH_ChIP_WT_d2_anti-Brg1','SMARCA4 WT d3':'SCH_ChIP_WT_d3_anti-Brg1','SMARCA4 dKO d3':'SCH_ChIP_dKO_d3_anti-Brg1','SMARCA4 dKO+Eomes d3':'SCH_ChIP_dKOEoGFP_d3_dox_anti-Brg1',
 'H3K27ac WT d2':'SCH_ChIP_WT_d2_anti-H3K27ac','H3K27ac WT d3':'SCH_ChIP_WT_d3_anti-H3K27ac','H3K27ac dKO d3':'SCH_ChIP_dKO_d3_anti-H3K27ac','H3K27ac dKO+Eomes d3':'SCH_ChIP_dKOEoGFP_d3_dox_ActA_anti-H3K27ac','H3K27ac dKO+Eomes SB/XAV':'SCH_ChIP_dKOEoGFP_d3_dox_SB_XAV_anti-H3K27ac',
 'H3K4me1 WT d2':'SCH_ChIP_WT_d2_anti-H3K4me1','H3K4me1 WT d3':'SCH_ChIP_WT_d3_anti-H3K4me1','H3K4me1 dKO d3':'SCH_ChIP_dKO_d3_anti-H3K4me1','H3K4me3 WT d2':'SCH_ChIP_WT_d2_anti-H3K4me3',
 'MESP1 ChIP 12h dox (Lin)':'LIN_GSM5026170','H3K27ac no dox (Lin)':'LIN_GSM5026172','H3K27ac Mesp1 12h dox (Lin)':'LIN_GSM5026173',
 'E6.5 C0':'EPI_Sendra_C0','E6.5 C1':'EPI_Sendra_C1','E6.5 C2':'EPI_Sendra_C2','E6.5 C3':'EPI_Sendra_C3','E6.5 C4':'EPI_Sendra_C4'}
means = {}; prof = {}
for k,v in conds.items():
    m,p = avg(v); means[k]=m; prof[k]=p
A = pd.DataFrame(means); A['set']=M.set; A['cluster']=M.cluster; A['gene']=M.gene; A['region_id']=M.region_id; A['log2FC']=M.log2FC
A.to_csv('signal_matrix_condition_means.tsv', sep='\t', index=False)
sets = ['marker_C1','marker_C2','marker_C3','marker_C4','bg_random_epiblast_peaks','schroder_EOMES_ME_enh','schroder_closing']
lab = {'marker_C1':'C1 peaks','marker_C2':'C2 peaks','marker_C3':'C3 peaks','marker_C4':'C4 peaks','bg_random_epiblast_peaks':'all epiblast peaks (random 8k)','schroder_EOMES_ME_enh':'EOMES ME enhancers (Schröder)','schroder_closing':'closing NE sites (Schröder)'}
colr = {'marker_C1':'#4e79a7','marker_C2':'#f28e2b','marker_C3':'#e15759','marker_C4':'#59a14f','bg_random_epiblast_peaks':'#777777','schroder_EOMES_ME_enh':'#b07aa1','schroder_closing':'#bab0ac'}
# summary table: mean & median per set per condition
S = A.groupby('set')[list(conds)].median().T; S.to_csv('summary_median_signal_by_set.tsv', sep='\t'); print(S.round(2).to_string())
# stats: each cluster vs background per condition
rows=[]
for k in conds:
    bg = A.loc[A.set=='bg_random_epiblast_peaks',k].dropna()
    for s in ['marker_C1','marker_C2','marker_C3','marker_C4']:
        v = A.loc[A.set==s,k].dropna(); u,p = mannwhitneyu(v,bg,alternative='two-sided')
        rows.append(dict(condition=k, set=s, n=len(v), median=v.median(), bg_median=bg.median(), log2_ratio_median=np.log2((v.median()+0.1)/(bg.median()+0.1)), p=p))
ST=pd.DataFrame(rows); ST.to_csv('stats_cluster_vs_background_by_condition.tsv', sep='\t', index=False)
# Figure A: metaplots key conditions, panels per condition, lines per set
keys = ['ATAC WT d2','ATAC WT d3','ATAC dKO d3','EOMES ChIP WT d3','SMARCA4 WT d2','SMARCA4 WT d3','H3K4me1 WT d2','H3K27ac WT d2','H3K27ac WT d3','H3K27ac dKO d3','ATAC dKO+Eomes d3 SB/XAV','ATAC dKO+Eomes BRM014']
x = np.arange(-2500,2500,50)+25
fig, axes = plt.subplots(3,4, figsize=(16,10))
for ax,k in zip(axes.flat, keys):
    for s in ['marker_C1','marker_C3','marker_C4','bg_random_epiblast_peaks','schroder_EOMES_ME_enh']:
        idx = np.where(M.set==s)[0]; y = np.nanmean(prof[k][idx],axis=0); ax.plot(x,y,c=colr[s],label=lab[s],lw=1.8)
    ax.set_title(k, fontsize=10); ax.set_xlabel('distance from peak centre (bp)'); ax.set_ylabel('RPKM')
axes[0,0].legend(fontsize=7, frameon=False); plt.tight_layout(); plt.savefig(F+'FigX_metaplots_schroder_tracks.png', dpi=200); plt.savefig(F+'FigX_metaplots_schroder_tracks.pdf')
# Figure B: boxplots of key quantities for C1..C4 vs bg
fig, axes = plt.subplots(2,4, figsize=(16,8))
plots = [('EOMES ChIP WT d3','EOMES ChIP (RPKM)'),('SMARCA4 WT d3','SMARCA4 ChIP d3 (RPKM)'),('H3K4me1 WT d2','H3K4me1 d2, pre-marking (RPKM)'),('H3K27ac WT d3','H3K27ac d3 (RPKM)')]
for ax,(k,t) in zip(axes[0],plots):
    data=[A.loc[A.set==s,k].dropna() for s in sets]; bp=ax.boxplot(data, labels=[lab[s] for s in sets], patch_artist=True, showfliers=False)
    for p,s in zip(bp['boxes'],sets): p.set_facecolor(colr[s])
    ax.set_title(t, fontsize=10); ax.tick_params(axis='x', rotation=60, labelsize=7)
# derived: ATAC d3/d2 log2FC; dKO effect; SB/XAV; BRM014; AMA
A['ATAC log2(d3/d2) WT'] = np.log2((A['ATAC WT d3']+1)/(A['ATAC WT d2']+1))
A['ATAC log2(WT d3/dKO d3)'] = np.log2((A['ATAC WT d3']+1)/(A['ATAC dKO d3']+1))
A['ATAC log2(Eomes dox/nodox) dKO'] = np.log2((A['ATAC dKO+Eomes d3 (dox ActA)']+1)/(A['ATAC dKO d3 nodox ActA']+1))
A['ATAC log2(Eomes SB/XAV / nodox)'] = np.log2((A['ATAC dKO+Eomes d3 SB/XAV']+1)/(A['ATAC dKO d3 nodox ActA']+1))
A['ATAC log2(BRM014/BRM017)'] = np.log2((A['ATAC dKO+Eomes BRM014']+1)/(A['ATAC dKO+Eomes BRM017']+1))
A['ATAC log2(4OHT+AMA / no4OHT)'] = np.log2((A['ATAC EoER 4OHT+AMA']+1)/(A['ATAC EoER no4OHT']+1))
A['H3K27ac log2(Mesp1 dox/nodox) Lin'] = np.log2((A['H3K27ac Mesp1 12h dox (Lin)']+1)/(A['H3K27ac no dox (Lin)']+1))
A['H3K27ac log2(d3/d2) WT'] = np.log2((A['H3K27ac WT d3']+1)/(A['H3K27ac WT d2']+1))
der = ['ATAC log2(d3/d2) WT','ATAC log2(WT d3/dKO d3)','ATAC log2(Eomes dox/nodox) dKO','ATAC log2(Eomes SB/XAV / nodox)','ATAC log2(BRM014/BRM017)','ATAC log2(4OHT+AMA / no4OHT)','H3K27ac log2(Mesp1 dox/nodox) Lin','H3K27ac log2(d3/d2) WT']
for ax,k in zip(axes[1],der[:4]):
    data=[A.loc[A.set==s,k].dropna() for s in sets]; bp=ax.boxplot(data, labels=[lab[s] for s in sets], patch_artist=True, showfliers=False)
    for p,s in zip(bp['boxes'],sets): p.set_facecolor(colr[s])
    ax.axhline(0,ls='--',c='k',lw=0.8); ax.set_title(k, fontsize=10); ax.tick_params(axis='x', rotation=60, labelsize=7)
plt.tight_layout(); plt.savefig(F+'FigX_boxplots_schroder_tracks.png', dpi=200); plt.savefig(F+'FigX_boxplots_schroder_tracks.pdf')
fig, axes = plt.subplots(1,4, figsize=(16,4.5))
for ax,k in zip(axes,der[4:]):
    data=[A.loc[A.set==s,k].dropna() for s in sets]; bp=ax.boxplot(data, labels=[lab[s] for s in sets], patch_artist=True, showfliers=False)
    for p,s in zip(bp['boxes'],sets): p.set_facecolor(colr[s])
    ax.axhline(0,ls='--',c='k',lw=0.8); ax.set_title(k, fontsize=10); ax.tick_params(axis='x', rotation=60, labelsize=7)
plt.tight_layout(); plt.savefig(F+'FigX_boxplots_schroder_tracks_2.png', dpi=200)
A.to_csv('signal_matrix_condition_means_derived.tsv', sep='\t', index=False)
# stats for derived
rows=[]
for k in der:
    bg = A.loc[A.set=='bg_random_epiblast_peaks',k].dropna()
    for s in ['marker_C1','marker_C2','marker_C3','marker_C4','schroder_EOMES_ME_enh']:
        v=A.loc[A.set==s,k].dropna(); rows.append(dict(metric=k,set=s,n=len(v),median=v.median(),bg_median=bg.median(),frac_pos=(v>0.5).mean(),p_vs_bg=mannwhitneyu(v,bg).pvalue, p_vs_zero=wilcoxon(v).pvalue if len(v)>5 else np.nan))
D=pd.DataFrame(rows); D.to_csv('stats_derived_metrics.tsv', sep='\t', index=False); print(D.round(3).to_string())
# Figure C: C3 peak heatmap, sorted by EOMES ChIP, with annotations
c3 = A[A.set=='marker_C3'].copy().sort_values('EOMES ChIP WT d3', ascending=False)
cols_hm = ['E6.5 C3','E6.5 C0','ATAC WT d2','ATAC WT d3','ATAC dKO d3','ATAC dKO+Eomes d3 (dox ActA)','ATAC dKO+Eomes d3 SB/XAV','ATAC dKO+Eomes BRM014','EOMES ChIP WT d3','SMARCA4 WT d2','SMARCA4 WT d3','H3K4me1 WT d2','H3K27ac WT d2','H3K27ac WT d3','H3K27ac dKO d3','MESP1 ChIP 12h dox (Lin)','H3K27ac no dox (Lin)','H3K27ac Mesp1 12h dox (Lin)']
Z = c3[cols_hm].copy()
Zn = np.log2(Z+1); Zn = (Zn - Zn.mean())/Zn.std()
fig, ax = plt.subplots(figsize=(11, 18))
im = ax.imshow(Zn.values, cmap='RdBu_r', vmin=-2.5, vmax=2.5, aspect='auto')
ax.set_xticks(range(len(cols_hm))); ax.set_xticklabels(cols_hm, rotation=90, fontsize=8)
ax.set_yticks(range(len(c3))); ax.set_yticklabels([f"{g}  ({r})" for g,r in zip(c3.gene, c3.region_id)], fontsize=6)
plt.colorbar(im, ax=ax, shrink=0.4, label='z-score of log2(RPKM+1) per track'); ax.set_title('C3 marker peaks (n=%d), sorted by EOMES ChIP'%len(c3))
plt.tight_layout(); plt.savefig(F+'FigX_C3_peaks_heatmap_schroder.png', dpi=200); plt.savefig(F+'FigX_C3_peaks_heatmap_schroder.pdf')
c3.to_csv('C3_peaks_signal_table.tsv', sep='\t', index=False)
print('DONE PLOTS')
