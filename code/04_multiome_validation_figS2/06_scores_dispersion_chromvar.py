"""Fig. S2B–D / data S2 — per-nucleus scores, dispersion test and motif correlation.

Score shown on the maps (Methods): log2[((fragments in set + 1) / (total in peaks + 1)) / f],
f = fraction of all atlas fragments falling in that set.
Dispersion test (Fig. S2C): IQR and s.d. of the C3 score across the 1,220 E6.5 epiblast nuclei
versus 300 accessibility-matched random sets (null from step 05; same score definition there,
log2((set/total + 1e-9)/f)). Published: IQR 0.52 vs null median 0.35, empirical p = 0.003.
Motif correlation (Fig. S2D): Spearman rho of each of the 746 chromVAR deviations with the
per-nucleus C3 score, BH-adjusted.

Inputs : <ROOT>/yang/{percell_counts,pooled_fractions,yang_snATAC_metadata,null_sd}.csv,
         <ROOT>/yang/epiblast_recluster.csv (step 03), chromvar_e65_epiblast.csv.gz, motif_names.csv
Outputs: <ROOT>/yang/out/{epiblast_recluster_scored,heterogeneity_test,chromvar_vs_C3}.csv
"""
import sys, os
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, "code/00_utils"); from paths import p

os.makedirs(p("yang", "out"), exist_ok=True)
pc = pd.read_csv(p("yang", "percell_counts.csv"))
md = pd.read_csv(p("yang", "yang_snATAC_metadata.csv"))
pf = pd.read_csv(p("yang", "pooled_fractions.csv")).set_index("set").pooled_frac
e = pc.merge(md, on="cell")
e = e[(e.celltype == "Epiblast") & (e.time == "E6.5")].copy()
print("E6.5 epiblast nuclei:", len(e))

for s in ["C1", "C2", "C3", "C4"]:
    e["sc_" + s] = np.log2(((e[s] + 1) / (e.total + 1)) / pf[s])          # map score
    print(f"{s}: nuclei with no fragments in set = {(e[s] == 0).sum()}")   # C2: 228 (18.7%)

# dispersion test
raw = np.log2(((e.C3 / e.total) + 1e-9) / pf["C3"])
ns = pd.read_csv(p("yang", "null_sd.csv"))
iqr = raw.quantile(.75) - raw.quantile(.25)
het = pd.DataFrame({
    "statistic": ["sd", "IQR"], "observed": [raw.std(), iqr],
    "null_median": [ns.sd.median(), ns.iqr.median()],
    "null_p95": [ns.sd.quantile(.95), ns.iqr.quantile(.95)],
    "p_empirical": [(1 + (ns.sd >= raw.std()).sum()) / (1 + len(ns)),
                    (1 + (ns.iqr >= iqr).sum()) / (1 + len(ns))]}).round(4)
het.to_csv(p("yang", "out", "heterogeneity_test.csv"), index=False)
print(het.to_string(index=False))

# independent reclustering of their epiblast (step 03) + scores
rc = pd.read_csv(p("yang", "epiblast_recluster.csv"))
sc = rc.merge(e[["cell", "total", "C1", "C2", "C3", "C4",
                 "sc_C1", "sc_C2", "sc_C3", "sc_C4"]], on="cell")
sc.to_csv(p("yang", "out", "epiblast_recluster_scored.csv"), index=False)
print(sc.groupby("res0.5")[["sc_C1", "sc_C2", "sc_C3", "sc_C4"]].mean().round(2))

# chromVAR motif activity vs C3 score
cv = pd.read_csv(p("yang", "chromvar_e65_epiblast.csv.gz"), index_col=0)
cv.columns = [c.replace(".", "-") for c in cv.columns]
names = pd.read_csv(p("yang", "motif_names.csv")).set_index("id").name
cells = [c for c in e.cell if c in cv.columns]
x = cv[cells].T.values; y = e.set_index("cell").loc[cells, "sc_C3"].values
r = np.array([spearmanr(x[:, i], y) for i in range(x.shape[1])])
mo = pd.DataFrame({"motif": names.reindex(cv.index).fillna(pd.Series(cv.index, cv.index)).values,
                   "id": cv.index, "rho": r[:, 0], "p": r[:, 1]}).dropna()
mo["q"] = multipletests(mo.p, method="fdr_bh")[1]
mo.sort_values("rho", ascending=False).to_csv(p("yang", "out", "chromvar_vs_C3.csv"), index=False)
print("motifs q<0.05:", int((mo.q < 0.05).sum()), "of", len(mo))
