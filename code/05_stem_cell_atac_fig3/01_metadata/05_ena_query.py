import json, urllib.request, urllib.parse, csv, time
ids=sorted(json.load(open('ids_used.json')))
fields='experiment_accession,study_accession,secondary_study_accession,sample_accession,secondary_sample_accession,experiment_title,study_title,sample_title,sample_alias,experiment_alias,study_alias,library_strategy,scientific_name,library_layout'
rows=[]
for i in range(0,len(ids),40):
    b=ids[i:i+40]
    q='('+' OR '.join('experiment_accession=%s'%x for x in b)+')'
    url='https://www.ebi.ac.uk/ena/portal/api/search?result=read_experiment&format=tsv&limit=0&fields='+fields+'&query='+urllib.parse.quote(q)
    for t in range(3):
        try:
            d=urllib.request.urlopen(url,timeout=60).read().decode(); break
        except Exception as e:
            print('retry',e); time.sleep(3); d=''
    L=d.strip().split('\n'); 
    hdr=L[0].split('\t')
    for l in L[1:]: rows.append(dict(zip(hdr,l.split('\t'))))
    print(i,len(L)-1)
json.dump(rows,open('ena_experiments.json','w'),indent=0)
found={r['experiment_accession'] for r in rows}
print('missing',[x for x in ids if x not in found])
