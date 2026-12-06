"""Data browser — derived assets for the web browser (run after 01_export_browser_data.R).

Inputs (under EPIPRIME_ROOT):
  browser_data/{epiblast_cells,embryo_cells,peaks}.tsv     from step 01
  supplementary/Data_S1.xlsx                               marker peaks (sheet DA_peaks_by_cluster)
  live_imaging/tracking/KM1_tracks_positions_distance_to_endoderm.csv
Outputs (browser_data/):
  cells.json        epiblast and whole-embryo nuclei (UMAP, clusters, annotation), columnar
  knn.bin           uint16, 30 nearest neighbours of each epiblast nucleus on the UMAP (smoothing)
  peaks.tsv.gz      peak table with closest gene, distance and marker cluster / log2FC
  marker_peaks.bed  C1-C4 marker peaks, coloured by cluster (genome browser track)
  all_peaks.bed.gz  all epiblast peaks (genome browser track)
  tracks_KM1.json   KM1 tracks (per track: fate, timepoints, XYZ in micrometres)
"""
import gzip, json, os, sys
import numpy as np, pandas as pd
from sklearn.neighbors import NearestNeighbors

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "00_utils"))
from paths import p

B = p("browser_data")
CLUSTER_RGB = {"C0": "140,110,99", "C1": "52,126,180", "C2": "220,188,140", "C3": "93,170,60",
               "C4": "236,130,180"}

# ---- nuclei ----------------------------------------------------------------------------
epi = pd.read_csv(B / "epiblast_cells.tsv", sep="\t")
emb = pd.read_csv(B / "embryo_cells.tsv", sep="\t")
cells = {
    "epiblast": {"barcode": epi.barcode.tolist(), "x": epi.umap1.tolist(), "y": epi.umap2.tolist(),
                 "cluster": epi.cluster.tolist(), "singlet": (epi.doublet == "singlet").astype(int).tolist(),
                 "n_peaks": epi.n_peaks.astype(int).tolist()},
    "embryo": {"barcode": emb.barcode.tolist(), "x": emb.umap1.tolist(), "y": emb.umap2.tolist(),
               "cluster": emb.cluster.tolist(), "annotation": emb.annotation.fillna("NA").tolist()},
}
json.dump(cells, open(B / "cells.json", "w"), separators=(",", ":"))

nn = NearestNeighbors(n_neighbors=30).fit(epi[["umap1", "umap2"]].values)
nn.kneighbors(return_distance=False).astype("<u2").tofile(B / "knn.bin")

# ---- peaks -----------------------------------------------------------------------------
pk = pd.read_csv(B / "peaks.tsv", sep="\t", keep_default_na=False)
da = pd.read_excel(p("supplementary", "Data_S1.xlsx"), sheet_name="DA_peaks_by_cluster")
da = da[(da.avg_log2FC > 0) & da.cluster.isin(["C1", "C2", "C3", "C4"])]
da = da.sort_values("avg_log2FC", ascending=False).drop_duplicates("region")
pk = pk.merge(da[["region", "cluster", "avg_log2FC"]].rename(columns={"cluster": "marker", "avg_log2FC": "log2FC"}),
              on="region", how="left")
pk["log2FC"] = pk.log2FC.round(3)
with gzip.open(B / "peaks.tsv.gz", "wt") as fh:
    pk.to_csv(fh, sep="\t", index=False, na_rep="")
print("marker peaks:", pk.marker.notna().sum())

co = pk.region.str.extract(r"^(chr[^-]+)-(\d+)-(\d+)$")
bed = pd.DataFrame({"chrom": co[0], "start": co[1].astype(int), "end": co[2].astype(int),
                    "name": pk.gene.where(pk.gene != "", "."), "score": 0, "strand": "."})
m = pk.marker.notna()
mb = bed[m].copy()
mb["name"] = pk.marker[m] + "_" + mb.name
mb["thickStart"], mb["thickEnd"] = mb.start, mb.end
mb["rgb"] = pk.marker[m].map(CLUSTER_RGB)
mb.sort_values(["chrom", "start"]).to_csv(B / "marker_peaks.bed", sep="\t", header=False, index=False)
with gzip.open(B / "all_peaks.bed.gz", "wt") as fh:
    bed.sort_values(["chrom", "start"]).to_csv(fh, sep="\t", header=False, index=False)

# ---- live imaging ----------------------------------------------------------------------
tr = pd.read_csv(p("live_imaging", "tracking", "KM1_tracks_positions_distance_to_endoderm.csv"), index_col=0)
tr = tr.drop_duplicates(["node_id", "timepoint"]).sort_values(["node_id", "timepoint"])
tracks = [{"id": int(k), "fate": g.cell_type.iloc[0], "name": g.track_name.iloc[0],
           "t": g.timepoint.astype(int).tolist(),
           "xyz": np.round(g[["X", "Y", "Z"]].values, 1).ravel().tolist()}
          for k, g in tr.groupby("node_id")]
json.dump({"embryo": "KM1", "minutes_per_frame": 5, "tracks": tracks},
          open(B / "tracks_KM1.json", "w"), separators=(",", ":"))
print("tracks:", len(tracks))
for f in sorted(os.listdir(B)):
    print(f"{os.path.getsize(B / f) / 1e6:8.2f} MB  {f}")
