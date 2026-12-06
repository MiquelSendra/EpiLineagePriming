import os
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd())  # data root (see README)
import pyBigWig, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, glob, os, re, pandas as pd
F=ROOT+'/intermediate/figures/'
G=ROOT+'/intermediate/schroder2025/geo'; L=ROOT+'/intermediate/lin2022'; E=ROOT+'/data/Epiblast'
def g(pat, d=G): return sorted(glob.glob(f'{d}/*{pat}*'))
tracks = [
 ('E6.5 C0', [f'{E}/Sendra_C0.bw'], '#9e9e9e'),('E6.5 C1',[f'{E}/Sendra_C1.bw'],'#4e79a7'),('E6.5 C2',[f'{E}/Sendra_C2.bw'],'#f28e2b'),('E6.5 C3',[f'{E}/Sendra_C3.bw'],'#e15759'),('E6.5 C4',[f'{E}/Sendra_C4.bw'],'#59a14f'),
 ('ATAC WT d2', g('ATAC_WT_d2_rep'), '#2a9d8f'),('ATAC WT d3', g('ATAC_WT_d3_rep'), '#2a9d8f'),('ATAC dKO d3', g('ATAC_dKO_d3'), '#2a9d8f'),('ATAC dKO+Eomes d3', g('ATAC_dKOEoGFP_d3_dox_ActA'), '#2a9d8f'),('ATAC dKO+Eomes SB/XAV', g('ATAC_dKOEoGFP_d3_dox_SB_XAV'), '#2a9d8f'),('ATAC dKO+Eomes BRM014', g('ATAC_dKOEoGFP_d3_dox_BRM014'), '#2a9d8f'),
 ('EOMES ChIP d3', g('anti-EO'), '#1d3557'),('SMARCA4 d2', g('WT_d2_anti-Brg1'), '#e9c46a'),('SMARCA4 d3', g('WT_d3_anti-Brg1'), '#e9c46a'),('SMARCA4 dKO d3', g('dKO_d3_anti-Brg1'), '#e9c46a'),
 ('H3K4me1 d2', g('WT_d2_anti-H3K4me1'), '#8d99ae'),('H3K27ac d2', g('WT_d2_anti-H3K27ac'), '#d62828'),('H3K27ac d3', g('WT_d3_anti-H3K27ac'), '#d62828'),('H3K27ac dKO d3', g('dKO_d3_anti-H3K27ac'), '#d62828'),
 ('MESP1 ChIP (Lin)', [f'{L}/GSM5026170_Mesp1_ChIP-seq-12h-dox.bw'], '#003049'),('H3K27ac no dox (Lin)', [f'{L}/GSM5026172_H3K27Ac-12h-nodox.bw'], '#6a040f'),('H3K27ac +Mesp1 (Lin)', [f'{L}/GSM5026173_H3K27Ac-12h-dox.bw'], '#6a040f')]
loci = {'Nfatc1':('chr18',80600000,80720000),'Mesp1':('chr7',79775000,79812000),'Aplnr':('chr2',85115000,85150000),'Notch1':('chr2',26455000,26500000),'Rasgrp3':('chr17',75440000,75490000),'Pdgfra':('chr5',75130000,75170000)}
mk = pd.read_csv('marker_peaks_annotated_schroder.tsv', sep='\t'); c3 = mk[mk.cluster=='C3']
for gene,(c,s,e) in loci.items():
    nb = 600
    fig, axes = plt.subplots(len(tracks),1, figsize=(9, 0.62*len(tracks)), sharex=True)
    x = np.linspace(s,e,nb)
    for ax,(name,files,col) in zip(axes,tracks):
        ys=[]
        for f in files:
            bw=pyBigWig.open(f); v=bw.stats(c,s,e,type='mean',nBins=nb); ys.append([0 if q is None else q for q in v]); bw.close()
        y=np.mean(ys,axis=0)
        if name.startswith('E6.5'): y = np.log2(y+1)
        ax.fill_between(x,0,y,color=col,lw=0); ax.set_ylim(0, max(y.max()*1.05, 1e-3)); ax.set_yticks([]); ax.set_ylabel(name, rotation=0, ha='right', va='center', fontsize=7)
        for sp in ['top','right','bottom']: ax.spines[sp].set_visible(False)
        ax.text(1.0, 0.9, f'{y.max():.1f}', transform=ax.transAxes, fontsize=5, ha='right', va='top', color='grey')
        for _,r in c3[(c3.Chromosome==c)&(c3.End>s)&(c3.Start<e)].iterrows(): ax.axvspan(r.Start, r.End, color='gold', alpha=0.25, lw=0)
    axes[-1].set_xlabel(f'{gene}  {c}:{s:,}-{e:,} (mm10); yellow = C3 marker peaks')
    axes[0].set_title(f'{gene} locus', fontsize=10)
    plt.subplots_adjust(hspace=0.15, left=0.22, right=0.98, top=0.96, bottom=0.05)
    plt.savefig(F+f'FigX_browser_{gene}.png', dpi=200); plt.savefig(F+f'FigX_browser_{gene}.pdf'); plt.close()
    print(gene,'done', flush=True)
