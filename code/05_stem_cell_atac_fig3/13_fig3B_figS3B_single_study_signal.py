# Fig. 3B / fig. S3B / data S4: per-sample normalised signal at the displayed C3 peaks within the single study PRJNA648362 (ESC, EpiLC, EpiSC; GEO SRX8818178-83), % change vs E6.5 C3 pseudobulk and within-study log2FC vs ESC.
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

# ---- notebook step 943 ----
import pandas as pd
B="./results/C3_marker_browser_montage_selected_studies/tables/"
g=pd.read_csv(B+"all_selected_studies_group_mean_C3_signal.csv")
print(g.shape, list(g.columns))
print(g.head(6).to_string()[:1200])
print("\nstudies:", g['study_accession'].unique() if 'study_accession' in g else None)

# ---- notebook step 949 ----
sf=pd.read_csv(B+"selected_studies_plus_epiblastC3_size_factors.csv"); print(sf.shape); print(sf.to_string()[:1500])
import glob,os
print("\nmanifest cols:"); m=pd.read_csv(B+"render_manifest_C3_browser_panels.csv"); print(list(m.columns)); print(m.head(3).to_string()[:600])
try:
    import pyBigWig; print("\npyBigWig OK")
except ImportError as e: print("\nNO pyBigWig", e)

# ---- notebook step 950 ----
import pyBigWig, numpy as np, glob, os
meta=pd.read_csv("./results/WT_text_steady_and_studywise_meta/qc/metadata_text_classification_full.csv")
cols=[c for c in meta.columns if 'srx' in c.lower() or 'sample' in c.lower() or 'group' in c.lower() or 'class' in c.lower() or 'accession' in c.lower()]
mm=meta[meta.apply(lambda r: r.astype(str).str.contains('SRX881818').any(),axis=1)]
print(mm[cols].to_string()[:1200])

# ---- notebook step 951 ----
s=meta[meta.study_accession=='PRJNA648362'][['sample_id','sample_title','genotype_class']]
print(s.to_string())
D="./data/"
import glob
have={os.path.basename(f)[:-3] for f in glob.glob(D+"**/*.bw",recursive=True)}
print("\nbigwigs present:", {x:(x in have) for x in s.sample_id})

# ---- notebook step 952 ----
sf2=pd.read_csv(B+"bigwig_direct_size_factors_selected_studies.csv"); print(sf2.shape, list(sf2.columns)); print(sf2.to_string()[:900])

# ---- notebook step 953 ----
import pyBigWig, numpy as np
sfd=dict(zip(sf2.sample_id, sf2.size_factor))
grp={'SRX8818178':'ESC','SRX8818179':'ESC','SRX8818180':'EpiLC','SRX8818181':'EpiLC','SRX8818182':'EpiSC','SRX8818183':'EpiSC'}
paths={}
for f in glob.glob(D+"**/*.bw",recursive=True):
    paths[os.path.basename(f)[:-3]]=f
regions={'Nfatc1':'chr18-80624873-80625770','Mesp1_p1':'chr7-79789070-79789953',
         'Mesp1_p2':'chr7-79796897-79797786','Mesp1_p3':'chr7-79798696-79799579'}
def vals(sid,reg):
    c,s,e=reg.split('-'); bw=pyBigWig.open(paths[sid])
    v=np.nan_to_num(np.array(bw.values(c,int(s),int(e)),dtype=float)); bw.close()
    return v*sfd[sid]
rows=[]
for name,reg in regions.items():
    c3=vals('Sendra_C3',reg)
    ref_lin, ref_log = c3.mean(), np.log2(c3+1).mean()
    for g in ['ESC','EpiLC','EpiSC']:
        ss=[k for k,v in grp.items() if v==g]
        lin=np.mean([vals(k,reg).mean() for k in ss])
        lg =np.mean([np.log2(vals(k,reg)+1).mean() for k in ss])
        rows.append(dict(peak=name,region=reg,group=g,lin=lin,pct_lin=100*(lin/ref_lin-1),
                         log=lg,pct_log=100*(lg/ref_log-1),ref_lin=ref_lin,ref_log=ref_log))
t=pd.DataFrame(rows)
print(t.round(3).to_string(index=False))

# ---- notebook step 958 ----
sfm=pd.read_csv("./results/WT_text_steady_and_studywise_meta/qc/steady_state_plus_epiblast_size_factors.csv")
print(sfm.shape, list(sfm.columns))
print(sfm[sfm.sample_id.isin(list(grp)+['Epiblast_C3'])].to_string(index=False))

# ---- notebook step 959 ----
known={'SRX8818180':0.880585,'SRX8818181':1.071288,'SRX8818182':1.278524,'SRX8818183':1.370132}
for s in ['SRX8818178','SRX8818179']+list(known):
    bw=pyBigWig.open(paths[s]); h=bw.header()
    gl=sum(bw.chroms().values())
    print(s, "known",known.get(s,'--'), "| sumData/gl %.5f"%(h['sumData']/gl),
          "| mean %.5f"%h['sumData']*0+round(h['sumData']/h['nBasesCovered'],5), "| cov %.4f"%(h['nBasesCovered']/gl))
    bw.close()

# ---- notebook step 960 ----
for s in ['SRX8818178','SRX8818179']+list(known):
    bw=pyBigWig.open(paths[s]); h=bw.header(); gl=sum(bw.chroms().values()); bw.close()
    print(f"{s} known={known.get(s,'--')} sum/gl={h['sumData']/gl:.5f} sum/cov={h['sumData']/h['nBasesCovered']:.5f} cov={h['nBasesCovered']/gl:.4f}")
bw=pyBigWig.open(paths['Sendra_C3']); h=bw.header(); gl=sum(bw.chroms().values()); bw.close()
print(f"Sendra_C3 known=8.03771 sum/gl={h['sumData']/gl:.5f} sum/cov={h['sumData']/h['nBasesCovered']:.5f}")

# ---- notebook step 961 ----
mk=pd.read_csv("./results/Epiblast_clusters_marker_peaks_annotated_reg.tsv",sep="\t")
print(list(mk.columns)[:12], mk.shape)
cl=[c for c in mk.columns if c.lower() in ('cluster','group')][0]
pk=[c for c in mk.columns if 'peak' in c.lower() or 'region' in c.lower()][0]
print(mk[cl].value_counts().to_dict(), "| peakcol:",pk, mk[pk].iloc[0])
def meanset(sid, regs):
    bw=pyBigWig.open(paths[sid]); vs=[]
    for r in regs:
        c,s,e=r.replace(':','-').split('-')
        try: vs.append(np.nan_to_num(np.array(bw.values(c,int(s),int(e)),dtype=float)).mean())
        except Exception: pass
    bw.close(); return float(np.mean(vs))
c3regs=mk.loc[mk[cl].astype(str).str.contains('3'),pk].tolist()
allregs=mk[pk].tolist()
for s in ['SRX8818180','SRX8818182']:
    print(s,"known",known[s],"| C3set %.4f"%meanset(s,c3regs),"| allmarkers %.4f"%meanset(s,allregs))

# ---- notebook step 962 ----
peaks=[('Nfatc1','chr18-80624873-80625770','3B'),('Mesp1','chr7-79789070-79789932','3B'),
       ('Mesp1','chr7-79796897-79797786','3B'),('Mesp1','chr7-79798696-79799579','3B'),
       ('Aplnr','chr2-85131295-85132080','S3B'),('Aplnr','chr2-85135748-85136552','S3B'),
       ('Mixl1','chr1-180696875-180697756','S3B')]
sfdir=dict(zip(sf2.sample_id,sf2.size_factor))
title={'SRX8818178':'ATAC_ESC_rep1','SRX8818179':'ATAC_ESC_rep2','SRX8818180':'ATAC_EpiLC_rep1',
       'SRX8818181':'ATAC_EpiLC_rep2','SRX8818182':'ATAC_EpiSC_rep1','SRX8818183':'ATAC_EpiSC_rep2'}
grp2={**grp}
rows=[]
for gene,reg,panel in peaks:
    c,s,e=reg.split('-'); s,e=int(s),int(e)
    for sid in ['SRX8818178','SRX8818179','SRX8818180','SRX8818181','SRX8818182','SRX8818183']:
        bw=pyBigWig.open(paths[sid]); raw=np.nan_to_num(np.array(bw.values(c,s,e),dtype=float)).mean(); bw.close()
        rows.append(dict(panel=panel,gene=gene,peak=reg,study_accession='PRJNA648362',
                         sample_group=grp2[sid],sample_id=sid,sample_title=title[sid],
                         size_factor=round(sfdir[sid],6),raw_mean_signal=round(raw,6),
                         norm_mean_signal=round(raw/sfdir[sid],6)))
ps=pd.DataFrame(rows)
g3=ps.groupby(['panel','gene','peak','sample_group'],sort=False)['norm_mean_signal'].mean().reset_index()
w=g3.pivot_table(index=['panel','gene','peak'],columns='sample_group',values='norm_mean_signal',sort=False)[['ESC','EpiLC','EpiSC']]
w['EpiLC_vs_ESC_log2']=np.log2(w.EpiLC/w.ESC); w['EpiSC_vs_ESC_log2']=np.log2(w.EpiSC/w.ESC)
print(w.round(4).to_string())

# ---- notebook step 966 ----
def norm250(sid,reg,sf,half=250):
    c,s,e=reg.split('-'); ctr=(int(s)+int(e))//2
    bw=pyBigWig.open(paths[sid]); v=np.nan_to_num(np.array(bw.values(c,ctr-half,ctr+half),dtype=float)).mean(); bw.close()
    return v/sf
C3SF=sfdir['Sendra_C3']
out=[]
for gene,reg,panel in peaks:
    ref=norm250('Sendra_C3',reg,C3SF)
    d={'gene':gene,'peak':reg,'C3':round(ref,4)}
    for gl in ['ESC','EpiLC','EpiSC']:
        ss=[k for k,v in grp2.items() if v==gl]
        m=np.mean([norm250(k,reg,sfdir[k]) for k in ss]); d[gl]=round(m,4); d['pct_'+gl]=round(100*(m/ref-1),1)
    out.append(d)
print(pd.DataFrame(out).to_string(index=False))

# ---- notebook step 967 ----
rows=[]
for gene,reg,panel in peaks:
    c,s,e=reg.split('-'); ctr=(int(s)+int(e))//2
    for sid in ['SRX8818178','SRX8818179','SRX8818180','SRX8818181','SRX8818182','SRX8818183']:
        bw=pyBigWig.open(paths[sid])
        full=np.nan_to_num(np.array(bw.values(c,int(s),int(e)),dtype=float)).mean()
        cen =np.nan_to_num(np.array(bw.values(c,ctr-250,ctr+250),dtype=float)).mean(); bw.close()
        rows.append(dict(panel=panel,gene=gene,peak_mm10=reg,study_accession='PRJNA648362',
            sample_group=grp2[sid],sample_id=sid,sample_title=title[sid],size_factor=round(sfdir[sid],6),
            norm_mean_signal_full_peak=round(full/sfdir[sid],6),norm_mean_signal_center500bp=round(cen/sfdir[sid],6)))
# C3 reference rows
for gene,reg,panel in peaks:
    c,s,e=reg.split('-'); ctr=(int(s)+int(e))//2
    bw=pyBigWig.open(paths['Sendra_C3'])
    full=np.nan_to_num(np.array(bw.values(c,int(s),int(e)),dtype=float)).mean()
    cen =np.nan_to_num(np.array(bw.values(c,ctr-250,ctr+250),dtype=float)).mean(); bw.close()
    rows.append(dict(panel=panel,gene=gene,peak_mm10=reg,study_accession='this study (snATAC-seq)',
        sample_group='E6.5 epiblast C3',sample_id='Epiblast_C3_pseudobulk',sample_title='E6.5 epiblast C3 pseudobulk',
        size_factor=round(C3SF,6),norm_mean_signal_full_peak=round(full/C3SF,6),
        norm_mean_signal_center500bp=round(cen/C3SF,6)))
per_sample=pd.DataFrame(rows)

gm=(per_sample.groupby(['panel','gene','peak_mm10','sample_group'],sort=False)
    [['norm_mean_signal_full_peak','norm_mean_signal_center500bp']].agg(['mean','size']))
gm.columns=['_'.join(x) for x in gm.columns]; gm=gm.reset_index().rename(columns={'norm_mean_signal_full_peak_size':'n_samples'})
gm=gm.drop(columns=['norm_mean_signal_center500bp_size'])
summ=[]
for (pn,gene,reg),grpdf in gm.groupby(['panel','gene','peak_mm10'],sort=False):
    v={r.sample_group:r for r in grpdf.itertuples()}
    ref=v['E6.5 epiblast C3']
    for st in ['ESC','EpiLC','EpiSC']:
        x=v[st]
        summ.append(dict(panel=pn,gene=gene,peak_mm10=reg,study_accession='PRJNA648362',state=st,n_samples=int(x.n_samples),
            C3_norm_signal_full_peak=round(ref.norm_mean_signal_full_peak_mean,4),
            state_norm_signal_full_peak=round(x.norm_mean_signal_full_peak_mean,4),
            pct_change_vs_C3_full_peak=round(100*(x.norm_mean_signal_full_peak_mean/ref.norm_mean_signal_full_peak_mean-1),1),
            C3_norm_signal_center500bp=round(ref.norm_mean_signal_center500bp_mean,4),
            state_norm_signal_center500bp=round(x.norm_mean_signal_center500bp_mean,4),
            pct_change_vs_C3_center500bp=round(100*(x.norm_mean_signal_center500bp_mean/ref.norm_mean_signal_center500bp_mean-1),1)))
summary=pd.DataFrame(summ)
esc=summary[summary.state=='ESC'].set_index(['panel','gene','peak_mm10'])['state_norm_signal_full_peak']
summary['log2FC_vs_ESC_within_study']=[round(float(np.log2(r.state_norm_signal_full_peak/esc.loc[(r.panel,r.gene,r.peak_mm10)])),3) for r in summary.itertuples()]
print(summary.to_string(index=False))
