import csv,re,urllib.request,time,json
rows=list(csv.DictReader(open('public_ATAC_sample_accessions_verified.tsv'),delimiter='\t'))
out={}
for r in rows:
    if not (r['state_in_fig3A'] or r['genotype_day_in_fig3C']): continue
    g=re.match(r'(GSM\d+)',r['gsm_or_alias'])
    if not g: out[r['sample_id']]={'note':'no GSM (ArrayExpress/other): '+r['gsm_or_alias']}; continue
    gsm=g.group(1)
    try:
        t=urllib.request.urlopen('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s&targ=self&form=text&view=brief'%gsm,timeout=40).read().decode()
    except Exception as e:
        out[r['sample_id']]={'gsm':gsm,'note':'ERR '+str(e)}; time.sleep(2); continue
    d={'gsm':gsm}
    for k in ['!Sample_title','!Sample_source_name_ch1','!Sample_description']:
        d[k]=' | '.join(re.findall(k+r' = (.*)',t))
    d['chars']=' ; '.join(re.findall(r'!Sample_characteristics_ch1 = (.*)',t))
    out[r['sample_id']]=d; time.sleep(0.35)
json.dump(out,open('geo_samples.json','w'),indent=0)
print(len(out))
