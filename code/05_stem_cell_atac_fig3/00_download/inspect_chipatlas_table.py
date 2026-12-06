import os
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd())  # data root (see README)
from pathlib import Path
import pandas as pd
import csv

csv_path = Path(
    ROOT+"/python_download_bw/chipatlas_mm10_atac_query/chip_atlas_experiment_list.csv"
)

df = pd.read_csv(
    csv_path,
    sep=",",
    encoding="latin1",  # accepts all byte values
    engine="python",  # more tolerant parser
    quotechar='"',
    quoting=csv.QUOTE_MINIMAL,
    dtype=str,
).fillna("")

print("Shape:", df.shape)
print("\nColumns:")
for c in df.columns:
    print("-", c)

print("\nPreview:")
print(df.head(3).to_string(index=False))
