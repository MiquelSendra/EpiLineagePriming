import os
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd())  # data root (see README)
import pandas as pd, numpy as np
rng=np.random.default_rng(11)
pk=pd.read_csv('all_peaks_gene_go.tsv',sep='\t')
mk=pd.read_excel(ROOT+'/Supplementary_Data_11_updated.xlsx',sheet_name='marker_peaks_annotated')
key=pk.set_index(['chrom','start','end']).index
pos=key.get_indexer(pd.MultiIndex.from_frame(mk.rename(columns={'Chromosome':'chrom','Start':'start','End':'end'})[['chrom','start','end']]))
mk['pi']=pos
pk['class']=pd.cut(pk.dist_TSS,[-1,2000,10000,50000,1e12],labels=['p','a','b','c'])
pk['acc_bin']=pd.qcut(np.log1p(pk.n_cells_open),10,labels=False,duplicates='drop')
terms=['endothelium_development','vasculature_development','angiogenesis','cardiac_muscle_cell_differentiation','heart_development','somitogenesis','hemopoiesis','endoderm_development','mesoderm_development','nervous_system_development','neuron_differentiation']
rows=[]
for c in ['C2','C3','C4','C1']:
    sel=mk[mk.cluster==c]; mp=pk.loc[sel.pi]; pool=pk.drop(index=sel.pi.values)
    groups={k:g.index.values for k,g in pool.groupby(['class','acc_bin'],observed=True)}
    sizes=mp.groupby(['class','acc_bin'],observed=True).size()
    for t in terms:
        obs=mp[t].mean(); bg=[]
        for _ in range(2000):
            tot=sum(pool.loc[rng.choice(groups[k],n),t].sum() for k,n in sizes.items()); bg.append(tot/len(mp))
        bg=np.array(bg)
        rows.append(dict(cluster=c,term=t,n_peaks=len(mp),n_with_gene_in_term=int(mp[t].sum()),frac=obs,bg_all_peaks=pool[t].mean(),bg_matched_mean=bg.mean(),enrichment=obs/bg.mean(),p_empirical=(1+(bg>=obs).sum())/(len(bg)+1)))
r=pd.DataFrame(rows)
from statsmodels.stats.multitest import multipletests
r['p_BH']=multipletests(r.p_empirical,method='fdr_bh')[1]
r.to_csv('geneset_enrichment_matched.tsv',sep='\t',index=False)
print(r.round(4).to_string())
