"""Fig. 5 (founder positions; statistics in the Fig. 5 legend and supplementary text) / data S9 — position of fate-assigned progenitors at the first time point.

For each embryo (KM1, KM2): two-sided Mann–Whitney tests between endothelial-fated (ET) and
cardiomyocyte-fated (CM) founders along each image axis, plus two label-permutation tests
(10,000 permutations within embryo): ET–CM centroid separation, and the fraction of founders
whose nearest neighbour shares their fate.

Inputs : <ROOT>/live_imaging/tracking/KM1_tracks_positions.xlsx, KM2_tracks_positions.xlsx (figshare)
Outputs: <ROOT>/results/fig5/{Fig5_t0_positions,Fig5_t0_axis_tests,Fig5_t0_permutation_tests}.csv
Published: KM1 n = 12 ET / 6 CM, KM2 3 / 5; permutation p = 0.64 (KM1), 0.47 (KM2).
"""
import sys, os
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from scipy.spatial.distance import cdist
sys.path.insert(0, "code/00_utils"); from paths import p

out = p("results", "fig5"); os.makedirs(out, exist_ok=True)
files = {"KM1": p("live_imaging", "tracking", "KM1_tracks_positions.xlsx"),
         "KM2": p("live_imaging", "tracking", "KM2_tracks_positions.xlsx")}
t0 = []
for emb, f in files.items():
    d = pd.read_excel(f)
    g = d[d.timepoint == d.timepoint.min()].drop_duplicates(subset=["track_name"])
    t0.append(pd.DataFrame({"embryo": emb, "track": g.track_name, "fate": g.cell_type,
                            "X": g.X, "Y": g.Y, "Z": g.Z}))
t0 = pd.concat(t0, ignore_index=True)
t0.to_csv(os.path.join(out, "Fig5_t0_positions.csv"), index=False)

axis = []
for emb, g in t0.groupby("embryo"):
    for a in "XYZ":
        axis.append(dict(embryo=emb, axis=a, n_ET=int((g.fate == "ET").sum()), n_CM=int((g.fate == "CM").sum()),
                         mannwhitney_p=mannwhitneyu(g.loc[g.fate == "ET", a], g.loc[g.fate == "CM", a]).pvalue))
pd.DataFrame(axis).to_csv(os.path.join(out, "Fig5_t0_axis_tests.csv"), index=False)

rng = np.random.default_rng(0)
perm = []
for emb, g in t0.groupby("embryo"):
    P = g[["X", "Y", "Z"]].values; lab = (g.fate == "ET").values
    sep = lambda l: np.linalg.norm(P[l].mean(0) - P[~l].mean(0))
    obs = sep(lab); null = np.array([sep(rng.permutation(lab)) for _ in range(10000)])
    D = cdist(P, P); np.fill_diagonal(D, np.inf); nn = D.argmin(1)
    same = (lab[nn] == lab).mean()
    nulls = np.array([(l[nn] == l).mean() for l in (rng.permutation(lab) for _ in range(10000))])
    perm.append(dict(embryo=emb, n=len(g), n_ET=int(lab.sum()), n_CM=int((~lab).sum()),
                     centroid_sep_um=round(obs, 1), null_median=round(np.median(null), 1),
                     p_perm=round((1 + (null >= obs).sum()) / 10001, 3),
                     frac_NN_same_fate=round(same, 3), null_NN=round(nulls.mean(), 3),
                     p_NN=round((1 + (nulls >= same).sum()) / 10001, 3)))
perm = pd.DataFrame(perm); perm.to_csv(os.path.join(out, "Fig5_t0_permutation_tests.csv"), index=False)
print(perm.to_string(index=False))
