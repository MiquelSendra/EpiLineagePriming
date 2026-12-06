"""Fig. S2 panels A–D (assembled in Illustrator for the manuscript).

A  peak recovery (% of our peaks in the Yang peak set)
B  C1–C4 per-nucleus score maps on the reclustered E6.5 epiblast (symmetric scale, 98th pct)
C  C3-score dispersion versus 300 matched random sets
D  746 chromVAR motifs ranked by Spearman rho with the C3 score
"""
import re, sys
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import FixedLocator, FixedFormatter
sys.path.insert(0, "code/00_utils")
from paths import p
from figure_style import apply_figure_style, panel_letter, set_frame

apply_figure_style(sizes=(8, 7, 6))
sc = pd.read_csv(p("yang", "out", "epiblast_recluster_scored.csv"))
cons = pd.read_csv(p("yang", "peak_conservation.csv"))
cons = cons[cons.set.isin(["All epiblast peaks", "C1", "C2", "C3", "C4"])].reset_index(drop=True)
nul = pd.read_csv(p("yang", "null_sd.csv"))
het = pd.read_csv(p("yang", "out", "heterogeneity_test.csv"))
cm = pd.read_csv(p("yang", "out", "chromvar_vs_C3.csv")).sort_values("rho").reset_index(drop=True)

def family(n):
    if re.match(r"^(TBX|TBR)|EOMES|^MGA$", n): return "TBX / EOMES"
    if re.match(r"^(LEF1|TCF7)", n): return "LEF1 / TCF7"
    if re.match(r"^GATA\d?$", n): return "GATA"
    if re.match(r"^(POU|OCT)", n) or n == "Pou5f1::Sox2": return "POU / OCT"
    return None
cm["fam"] = cm.motif.map(family)
FC = {"TBX / EOMES": "#C2185B", "LEF1 / TCF7": "#F57C00", "GATA": "#00897B", "POU / OCT": "#1565C0"}
BAR = ["#9E9E9E", "#78909C", "#B0BEC5", "#C2185B", "#FFB74D"]
s = sc.iloc[np.random.default_rng(0).permutation(len(sc))]

fig = plt.figure(figsize=(7.2, 4.2))
G = GridSpec(2, 12, figure=fig, hspace=0.75, wspace=1.3, left=.07, right=.985, top=.93, bottom=.1)

ax = fig.add_subplot(G[0, 0:3])
ax.bar(range(5), cons.pct, color=BAR, width=.68)
for i, (v, n) in enumerate(zip(cons.pct, cons.n)):
    ax.text(i, v + 2, f"{v:.1f}", ha="center", fontsize=6.5)
    ax.text(i, 5, f"{n:,}", ha="center", fontsize=6, rotation=90, color="white", va="bottom")
ax.set_xticks(range(5)); ax.set_xticklabels(["All", "C1", "C2", "C3", "C4"])
ax.set_ylabel("in Yang peak set (%)"); ax.set_ylim(0, 122); ax.set_yticks([0, 50, 100])
ax.set_title("Peak recovery", loc="left"); set_frame(ax); panel_letter(ax, "A")

for j, k in enumerate(["sc_C1", "sc_C2", "sc_C3", "sc_C4"]):
    slot = [G[0, 3:6], G[0, 6:9], G[0, 9:12], G[1, 0:3]][j]
    ax = fig.add_subplot(slot)
    lim = np.percentile(np.abs(s[k]), 98)
    im = ax.scatter(s.UMAP1, s.UMAP2, c=np.clip(s[k], -lim, lim), cmap="RdBu_r", vmin=-lim, vmax=lim,
                    s=3, lw=0, rasterized=True)
    ax.set_xticks([]); ax.set_yticks([]); [sp.set_visible(False) for sp in ax.spines.values()]
    ax.set_title(k.replace("sc_", "") + " score", loc="left")
    bb = ax.get_position(); cax = fig.add_axes([bb.x0 + bb.width * .17, bb.y0 - .03, bb.width * .66, .01])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.outline.set_visible(False)
    cb.ax.xaxis.set_major_locator(FixedLocator([-lim, 0, lim]))
    cb.ax.xaxis.set_major_formatter(FixedFormatter([f"-{lim:.1f}", "0", f"{lim:.1f}"]))
    cb.ax.tick_params(labelsize=6, length=2, pad=1)
    if j == 0: panel_letter(ax, "B")

ax = fig.add_subplot(G[1, 3:7])
ax.hist(nul.iqr, bins=26, color="#BDBDBD", lw=0)
obs = float(het.loc[het.statistic == "IQR", "observed"].iloc[0])
pv = float(het.loc[het.statistic == "IQR", "p_empirical"].iloc[0])
ax.axvline(obs, color="#C2185B", lw=1.4)
ax.text(obs - .004, ax.get_ylim()[1] * .95, f"observed {obs:.2f}\np = {pv:.3f}",
        ha="right", va="top", fontsize=6.5, color="#C2185B")
ax.set_xlabel("IQR of C3 score (E6.5 epiblast)"); ax.set_ylabel("random peak sets")
set_frame(ax); panel_letter(ax, "C")

ax = fig.add_subplot(G[1, 7:12])
o = cm.fam.isna()
ax.scatter(cm.index[o], cm.rho[o], s=2.5, color="#D5D5D5", lw=0, rasterized=True)
for k, c in FC.items():
    m = cm.fam == k
    ax.scatter(cm.index[m], cm.rho[m], s=8, color=c, lw=0, label=f"{k} ({m.sum()})", zorder=3)
ax.axhline(0, ls="--", lw=.7, color=".5")
ax.set_xlabel(f"{len(cm)} chromVAR motifs, ranked"); ax.set_ylabel("Spearman rho with C3 score")
ax.legend(frameon=False, loc="upper left", handletextpad=.2, labelspacing=.18)
set_frame(ax); panel_letter(ax, "D")

for ext in ("pdf", "svg", "png"):
    fig.savefig(p("figures", f"FigureS2_panels.{ext}"), dpi=400)
print("saved figures/FigureS2_panels.*")
