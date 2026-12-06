import os
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd())  # data root (see README)
from pathlib import Path
import pandas as pd

csv_path = Path(
    ROOT+"/python_download_bw/query/ATAC_bigwig_metadata_curated.csv"
)

df = pd.read_csv(csv_path, sep=";", dtype=str).fillna("")

print("Shape:", df.shape)
print("\nColumns:")
for c in df.columns:
    print("-", c)

print("\nFirst 5 rows:")
print(df.head().to_string(index=False))
