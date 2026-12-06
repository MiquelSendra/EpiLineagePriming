import pandas as pd
import requests
import time

# read your file list
with open("list_bw.txt") as f:
    accessions = [x.strip().replace(".bw", "") for x in f.readlines() if x.strip()]

records = []

for acc in accessions:
    url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run&fields=experiment_accession,run_accession,study_accession,scientific_name,library_strategy,library_source,library_layout,instrument_platform,instrument_model,fastq_ftp,sample_accession,sample_title,experiment_title&format=json"

    try:
        r = requests.get(url)
        data = r.json()

        if len(data) > 0:
            row = data[0]
            records.append(
                {
                    "accession": acc,
                    "experiment_title": row.get("experiment_title"),
                    "sample_title": row.get("sample_title"),
                    "organism": row.get("scientific_name"),
                    "library_strategy": row.get("library_strategy"),
                    "library_source": row.get("library_source"),
                    "layout": row.get("library_layout"),
                    "instrument": row.get("instrument_model"),
                    "study": row.get("study_accession"),
                }
            )
        else:
            records.append({"accession": acc})

    except Exception as e:
        records.append({"accession": acc, "error": str(e)})

    time.sleep(0.2)  # avoid API overload

df = pd.DataFrame(records)
df.to_csv("ATAC_bigwig_metadata.csv", index=False)

print("Metadata table written to ATAC_bigwig_metadata.csv")
