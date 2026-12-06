import os
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd())  # data root (see README)
import pandas as pd, numpy as np, pyranges as pr
from scipy import stats
rng=np.random.default_rng(7)
A=ROOT+'/intermediate/analysis/'
pk=pd.read_csv('all_peaks_annot_accessibility.tsv',sep='\t')
mk=pd.read_excel(ROOT+'/Supplementary_Data_11_updated.xlsx',sheet_name='marker_peaks_annotated')
print(len(pk),mk.cluster.value_counts().to_dict())
sets={'opening':'schroder_opening','EOMES_ME_enhancers':'schroder_EOMES_ME_enhancers','EOMES_all_peaks':'schroder_EOMES_all_peaks','SMARCA4_gained':'schroder_SMARCA4_gained_d2to3','closing':'schroder_closing'}
P=pr.PyRanges(pk.rename(columns={'chrom':'Chromosome','start':'Start','end':'End'})[['Chromosome','Start','End']].assign(i=np.arange(len(pk))))
flags=pd.DataFrame(index=pk.index)
for k,f in sets.items():
    b=pr.read_bed(A+'beds/'+f+'.bed')
    hit=P.overlap(b).df['i'].unique()
    flags[k]=False; flags.loc[hit,k]=True
pk=pd.concat([pk,flags],axis=1)
# map marker peaks to all-peak index
key=pk.set_index(['chrom','start','end']).index
m=mk.rename(columns={'Chromosome':'chrom','Start':'start','End':'end'})
idx=pd.MultiIndex.from_frame(m[['chrom','start','end']])
pos=key.get_indexer(idx)
if (pos<0).mean()>0.05:
    idx=pd.MultiIndex.from_frame(pd.DataFrame({'chrom':m.chrom,'start':m.start-1,'end':m.end})); pos=key.get_indexer(idx)
print('marker peaks mapped',(pos>=0).mean())
m['pi']=pos; m=m[m.pi>=0]
pk['class']=pd.cut(pk.dist_TSS,[-1,2000,10000,50000,1e12],labels=['promoter<=2kb','2-10kb','10-50kb','>50kb'])
pk['acc_bin']=pd.qcut(np.log1p(pk.n_cells_open),10,labels=False,duplicates='drop')
pk['w_bin']=pd.qcut(pk.width,5,labels=False,duplicates='drop')
print('width range',pk.width.min(),pk.width.max())
rows=[]; comp=[]
distal=pk[pk.dist_TSS>2000]
for c in ['C1','C2','C3','C4']:
    sel=m[m.cluster==c]; mp=pk.loc[sel.pi]
    comp.append(dict(cluster=c,n=len(mp),pct_promoter=100*(mp.dist_TSS<=2000).mean(),median_dist_TSS=mp.dist_TSS.median(),median_n_cells_open=mp.n_cells_open.median()))
    pool=pk.drop(index=sel.pi.values)
    for s in sets:
        obs=mp[s].mean()
        bg_all=pool[s].mean(); bg_dist=pool[pool.dist_TSS>2000][s].mean()
        # matched: same (class, acc_bin, w_bin) strata; fall back to (class, acc_bin)
        groups={k:g.index.values for k,g in pool.groupby(['class','acc_bin'],observed=True)}
        draws=[]
        for _ in range(2000):
            tot=0
            for (cl,ab),n in mp.groupby(['class','acc_bin'],observed=True).size().items():
                tot+=pool.loc[rng.choice(groups[(cl,ab)],n,replace=True),s].sum()
            draws.append(tot/len(mp))
        draws=np.array(draws)
        p_emp=(1+(draws>=obs).sum())/(len(draws)+1)
        k=int(round(obs*len(mp)))
        _,p_f_dist=stats.fisher_exact([[k,len(mp)-k],[int(round(bg_dist*(pool.dist_TSS>2000).sum())),int((pool.dist_TSS>2000).sum()-round(bg_dist*(pool.dist_TSS>2000).sum()))]],alternative='greater')
        rows.append(dict(cluster=c,set=s,n_marker=len(mp),n_overlap=k,frac_marker=obs,bg_all_peaks=bg_all,bg_distal_gt2kb=bg_dist,bg_matched_mean=draws.mean(),bg_matched_95pct=np.percentile(draws,97.5),enrichment_vs_all=obs/bg_all if bg_all else np.nan,enrichment_vs_distal=obs/bg_dist if bg_dist else np.nan,enrichment_vs_matched=obs/draws.mean() if draws.mean() else np.nan,p_fisher_vs_distal=p_f_dist,p_empirical_matched=p_emp))
res=pd.DataFrame(rows); res.to_csv('eomes_enrichment_distal_matched.tsv',sep='\t',index=False)
pd.DataFrame(comp).to_csv('marker_peak_composition.tsv',sep='\t',index=False)
pd.set_option('display.width',250); pd.set_option('display.max_columns',30)
print(pd.DataFrame(comp).round(2)); print(res[['cluster','set','n_overlap','n_marker','frac_marker','bg_all_peaks','bg_distal_gt2kb','bg_matched_mean','enrichment_vs_matched','p_fisher_vs_distal','p_empirical_matched']].round(4).to_string())
pk[['peak','chrom','start','end','dist_TSS','n_cells_open','class']+list(sets)].to_csv('all_peaks_with_schroder_flags.tsv.gz',sep='\t',index=False)
