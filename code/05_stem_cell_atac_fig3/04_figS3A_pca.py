import os
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd())  # data root (see README)
import pandas as pd, numpy as np, pyBigWig, random, json, os
R=ROOT+'/'
d=pd.read_csv('fig3A_sample_level_corrected.csv'); samples=d.drop_duplicates('sample_id')[['sample_id','state','study_accession']]
path={}
import openpyxl
wb=openpyxl.load_workbook(R+'Supplementary_Data_3_6_linear_update.xlsx',read_only=True)
for i,row in enumerate(wb['3A_sample_profiles'].iter_rows(values_only=True)):
    if i: path[row[0]]=row[5]
mk=pd.read_excel(R+'Supplementary_Data_11_updated.xlsx',sheet_name='marker_peaks_annotated')
allp=pd.read_csv('../analysis/new/all_peaks_annot_accessibility.tsv',sep='\t').sample(15000,random_state=1)
ref=allp[['chrom','start','end']].values.tolist()
peaks={c:mk[mk.cluster==c][['Chromosome','Start','End']].values.tolist() for c in ['C2','C3','C4']}
def stat(bw,regs):
    out=[]
    for ch,s,e in regs:
        mid=(s+e)//2
        try:
            v=bw.stats(ch,max(0,mid-250),mid+250,type='mean',exact=False)[0]
        except Exception: v=None
        out.append(0.0 if v is None or np.isnan(v) else v)
    return np.array(out)
res={}
files={s:path[s] for s in samples.sample_id}
for c in range(5): files['Sendra_C%d'%c]=R+'data/Epiblast/Sendra_C%d.bw'%c
for k,(s,p) in enumerate(files.items()):
    bw=pyBigWig.open(p)
    sf=np.median(stat(bw,ref))
    res[s]={'sf':sf,**{c:stat(bw,peaks[c]) for c in peaks}}
    print(k,s,round(sf,4),flush=True)
import pickle; pickle.dump(res,open('pca_raw.pkl','wb'))
