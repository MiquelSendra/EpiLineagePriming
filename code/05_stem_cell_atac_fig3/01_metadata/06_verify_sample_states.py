import os
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd())  # data root (see README)
import json,csv,re,openpyxl,collections
R=ROOT+'/'
ena={r['experiment_accession']:r for r in json.load(open('ena_experiments.json'))}
used=json.load(open('ids_used.json'))
wb=openpyxl.load_workbook(R+'Supplementary_Data_3_6_linear_update.xlsx',read_only=True)
state={};mut={}
for i,row in enumerate(wb['3A_sample_profiles'].iter_rows(values_only=True)):
    if i: state[row[0]]=row[4]
for i,row in enumerate(wb['3C_sample_profiles'].iter_rows(values_only=True)):
    if i: mut[row[0]]=(row[4],row[5])
rep='ATAC_bigwig_metadata_curated copy.csv'
meta={r['basename']:r for r in csv.DictReader(open(R+rep,encoding='utf-8',errors='replace'),delimiter=';')}
out=[]; flags=[]
for s in sorted(used):
    e=ena.get(s,{}); m=meta.get(s,{})
    txt=' '.join([e.get('sample_title',''),e.get('experiment_title',''),e.get('sample_alias',''),e.get('experiment_alias','')]).lower()
    st=state.get(s); flag=''
    if st:
        kw={'ESC':r'\besc|2i|naive|serum|mesc|e14|wt_?esc|ground','EpiLC':r'epilc|epi-lc|epiblast.like|d2|day ?2|48 ?h|24 ?h|day ?1|d1','EpiSC':r'episc|epic|epiblast stem'}
        hit={k for k,p in kw.items() if re.search(p,txt)}
        if st=='ESC' and ('episc' in txt or 'epilc' in txt) and not re.search(kw['ESC'],txt): flag='CHECK: ESC assigned but title says '+txt[:60]
        if st=='EpiSC' and 'episc' not in txt and 'epic' not in txt and 'epiblast stem' not in txt: flag='CHECK: EpiSC assigned; title: '+txt[:80]
        if st=='EpiLC' and 'epilc' not in txt and not re.search(r'epiblast.like|d2|day ?2|48 ?h|day ?1|d1|24 ?h',txt): flag='CHECK: EpiLC assigned; title: '+txt[:80]
    if s in mut:
        g,d=mut[s]
        if g=='WT' and re.search(r'tet|dnmt|ko',txt) and 'wt' not in txt: flag='CHECK genotype '+txt[:60]
        if g=='Tet_KO' and 'tet' not in txt: flag='CHECK genotype '+txt[:60]
        if g in('DNMT_KO','Dnmt_KO') and 'dnmt' not in txt: flag='CHECK genotype '+txt[:60]
    if e.get('scientific_name')!='Mus musculus' or e.get('library_strategy')!='ATAC-seq': flag+=' CHECK species/assay: %s/%s'%(e.get('scientific_name'),e.get('library_strategy'))
    out.append(dict(sample_id=s,figures=','.join(used[s]),state_in_fig3A=st or '',genotype_day_in_fig3C=('%s %s'%mut[s]) if s in mut else '',gse=e.get('study_alias',''),bioproject=e.get('study_accession',''),srp=e.get('secondary_study_accession',''),gsm_or_alias=e.get('experiment_alias',''),sample_accession=e.get('sample_accession',''),ena_sample_title=e.get('sample_title',''),ena_study_title=e.get('study_title',''),ai_cell_state=m.get('ai_cell_state',''),ai_genotype=m.get('ai_genotype',''),ai_day=m.get('ai_day',''),ai_treatments=m.get('ai_treatments',''),auto_check=flag.strip() or 'ok'))
    if flag: flags.append((s,flag))
w=csv.DictWriter(open('public_ATAC_sample_accessions_verified.tsv','w'),fieldnames=list(out[0]),delimiter='\t'); w.writeheader(); w.writerows(out)
print(len(out),'flags',len(flags))
for f in flags: print(f)
