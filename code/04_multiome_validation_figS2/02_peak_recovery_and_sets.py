"""Fig. S2A / data S2 — recovery of our E6.5 epiblast peaks in the Yang et al. peak set,
and translation of our marker peak sets (C1–C4) into Yang peak identifiers.

Inputs : <ROOT>/results/Epiblast_all_peaks.bed                       (275,661 peaks)
         <ROOT>/results/Epiblast_clusters_marker_peaks_annotated_reg.tsv  (marker peaks)
         <ROOT>/yang/yang_snATAC_features.txt                        (298,598 peaks)
Outputs: <ROOT>/yang/peak_conservation.csv  (n, recovered, %, one-sided binomial p)
         <ROOT>/yang/peak_sets.json         (Yang peak ids overlapping each marker set)

Published values: 80.5% of all peaks; 100% of the 693 marker peaks;
binomial p C1 2.4e-44, C2 0.22, C3 7.3e-10, C4 1.7e-12.
"""
import json, sys, bisect
from collections import defaultdict
import numpy as np, pandas as pd
from scipy.stats import binomtest
sys.path.insert(0, "code/00_utils"); from paths import p

def parse(ids):
    s = pd.Series(ids).str.extract(r"^(chr[^-:]+)[-:](\d+)-(\d+)$")
    return pd.DataFrame({"chrom": s[0], "start": s[1].astype(float), "end": s[2].astype(float),
                         "id": ids}).dropna().astype({"start": int, "end": int})

yang = parse(open(p("yang", "yang_snATAC_features.txt")).read().split())
index = {c: (g.sort_values("start").start.values, g.sort_values("start").end.values,
             g.sort_values("start").id.values) for c, g in yang.groupby("chrom")}

def overlaps(chrom, s, e):
    if chrom not in index: return []
    st, en, ids = index[chrom]
    j = max(0, bisect.bisect_left(st, s) - 5); hits = []
    while j < len(st) and st[j] <= e:
        if en[j] >= s: hits.append(ids[j])
        j += 1
    return hits

allp = pd.read_csv(p("results", "Epiblast_all_peaks.bed"), sep="\t", header=None).iloc[:, :3]
allp.columns = ["chrom", "start", "end"]
hit_all = np.array([len(overlaps(r.chrom, r.start, r.end)) > 0 for r in allp.itertuples()])

mk = pd.read_csv(p("results", "Epiblast_clusters_marker_peaks_annotated_reg.tsv"), sep="\t")
mk = mk[mk.avg_log2FC > 0].copy()
mk["region"] = mk.region.str.replace(":", "-")
mb = parse(mk.region.values).assign(cluster=mk.cluster.values)
mb["yang_ids"] = [overlaps(r.chrom, r.start, r.end) for r in mb.itertuples()]

bg = hit_all.mean()
rows = [dict(set="All epiblast peaks", n=len(allp), recovered=int(hit_all.sum()), p=np.nan)]
for cl, g in mb.groupby("cluster"):
    k = int((g.yang_ids.map(len) > 0).sum())
    rows.append(dict(set=cl, n=len(g), recovered=k,
                     p=binomtest(k, len(g), bg, alternative="greater").pvalue))
cons = pd.DataFrame(rows); cons["pct"] = (100 * cons.recovered / cons.n).round(1)
cons.to_csv(p("yang", "peak_conservation.csv"), index=False)
print(cons.to_string(index=False))

sets = {cl: sorted({i for L in g.yang_ids for i in L})
        for cl, g in mb.groupby("cluster") if cl in ("C1", "C2", "C3", "C4")}
json.dump(sets, open(p("yang", "peak_sets.json"), "w"))
print({k: len(v) for k, v in sets.items()})
