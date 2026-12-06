"""Fig. 5 data panels (assembled in Illustrator; letters below are this script's, the published
figure shows the time courses as panel D and the model coefficients as panel E).

C  founder positions at t = 0 (two projections per embryo)
D–F migration speed, straightness and distance to the endoderm over time (w = 60; thin lines
    tracks, thick lines fate means)
G  ET − CM interaction coefficients of the linear mixed-effects models (w = 70, five spline
    windows); magenta = adjusted p < 0.05 (Holm, across all tests in the model table)

Inputs : results/fig5/Fig5_t0_positions.csv (step 02)
         live_imaging/tracking/KM1_migration_parameters_w60.csv
         live_imaging/tracking/KM1_lmm_results_ns5.csv  (step 01)
Outputs: results/fig5/Fig5_timecourses.csv.gz, Fig5_lmm.csv, figures/Fig5_panelsC_G.{pdf,svg,png}
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
sys.path.insert(0, "code/00_utils")
from paths import p
from figure_style import apply_figure_style, panel_letter, set_frame, CM_COLOR, ET_COLOR, SIG_COLOR

out = p("results", "fig5"); os.makedirs(out, exist_ok=True); os.makedirs(p("figures"), exist_ok=True)
t0 = pd.read_csv(os.path.join(out, "Fig5_t0_positions.csv"))
w = pd.read_csv(p("live_imaging", "tracking", "KM1_migration_parameters_w60.csv"))
w["hours"] = w.timepoint * 5 / 60.0                       # 5-min frames
PARS = [("speed_win60", "Speed", "µm h$^{-1}$"), ("straightness_win60", "Straightness", "displ. / path"),
        ("DistBorderMean_win60", "Distance to endoderm", "µm")]
w[["cell_type", "node_id", "timepoint", "hours"] + [c for c, _, _ in PARS]] \
    .to_csv(os.path.join(out, "Fig5_timecourses.csv.gz"), index=False, compression="gzip")

st = pd.read_csv(p("live_imaging", "tracking", "KM1_lmm_results_ns5.csv"))
st["base"] = st.Param.str.replace(r"_win\d+$", "", regex=True)
st["win"] = st.Param.str.extract(r"_win(\d+)$").astype(float)
st["time_window"] = st.Effect.str.extract(r"ns\(timepoint, 5\)(\d)").astype(float)
lmm = st[(st.win == 70) & st.base.isin(["speed", "straightness", "DistBorderMean"])].dropna(subset=["time_window"])
lmm = lmm.rename(columns={"base": "parameter", "Coef": "coefficient", "CI_upp": "CI_high",
                          "pval": "p", "pval.adj": "p_adj_holm", "Nobs": "n_obs", "Nsamp": "n_tracks"})
lmm = lmm[["parameter", "time_window", "coefficient", "CI_low", "CI_high", "p", "p_adj_holm", "n_obs", "n_tracks"]]
lmm.to_csv(os.path.join(out, "Fig5_lmm.csv"), index=False)

apply_figure_style(sizes=(9, 8, 7))
fig = plt.figure(figsize=(7.3, 3.2))
gs = GridSpec(3, 3, figure=fig, width_ratios=[1.95, 1.65, 1.05], wspace=.52, hspace=.45)
sub = gs[0:3, 0].subgridspec(2, 2, wspace=.7, hspace=.8)
first = None
for ri, emb in enumerate(["KM1", "KM2"]):
    g = t0[t0.embryo == emb]
    for ci, (a1, a2) in enumerate([("X", "Y"), ("X", "Z")]):
        ax = fig.add_subplot(sub[ri, ci]); first = first or ax
        for fate, c in (("CM", CM_COLOR), ("ET", ET_COLOR)):
            s = g[g.fate == fate]
            ax.scatter(s[a1], s[a2], s=15, c=c, edgecolor="white", linewidth=.4, zorder=3)
        ax.set_aspect("equal", "datalim"); ax.margins(.22); ax.locator_params(nbins=2)
        ax.set_xlabel(f"{a1} (µm)", labelpad=.5, fontsize=7); ax.set_ylabel(f"{a2} (µm)", labelpad=.5, fontsize=7)
        ax.tick_params(labelsize=6, pad=.8); set_frame(ax)
        if ci == 0:
            ax.text(-.62, .5, emb, transform=ax.transAxes, fontsize=8, fontweight="bold",
                    rotation=90, va="center", ha="center")
panel_letter(first, "C")

for k, (col, name, unit) in enumerate(PARS):
    ax = fig.add_subplot(gs[k, 1])
    for ct, c in (("CM", CM_COLOR), ("ET", ET_COLOR)):
        d = w[w.cell_type == ct]
        for _, tr in d.groupby("node_id"):
            ax.plot(tr.hours, tr[col], color=c, lw=.22, alpha=.18, zorder=1)
        m = d.groupby("timepoint").agg(h=("hours", "mean"), v=(col, "mean"))
        ax.plot(m.h, m.v, color=c, lw=1.8, zorder=3)
    ax.set_title(name, fontsize=8, pad=2, loc="left"); ax.set_ylabel(unit, labelpad=1, fontsize=7.5)
    ax.tick_params(labelsize=6.5, pad=1); ax.margins(x=.02); set_frame(ax)
    if k < 2: ax.set_xticklabels([])
    else: ax.set_xlabel("Time (h)", labelpad=1, fontsize=7.5)
    panel_letter(ax, "DEF"[k])

ax = fig.add_subplot(gs[0:3, 2]); y = 0; ticks = []; labels = []; mid = {}
for par in ("speed", "straightness", "DistBorderMean"):
    ys = []
    for wd in range(1, 6):
        r = lmm[(lmm.parameter == par) & (lmm.time_window == wd)].iloc[0]
        c = SIG_COLOR if r.p_adj_holm < .05 else "#9E9E9E"
        ax.plot([r.CI_low, r.CI_high], [y, y], color=c, lw=1.1, solid_capstyle="round", zorder=2)
        ax.plot([r.coefficient], [y], "o", ms=3.6, color=c, zorder=3)
        ticks.append(y); labels.append(f"W{wd}"); ys.append(y); y -= 1
    mid[par] = np.mean(ys); y -= .8
ax.axvline(0, ls="--", lw=.6, color="grey"); ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=6)
ax.set_xlabel("ET − CM coefficient", labelpad=1, fontsize=7.5); ax.tick_params(axis="x", labelsize=6.5)
for par, yy in mid.items():
    ax.annotate({"speed": "Speed", "straightness": "Straightness", "DistBorderMean": "Distance to\nendoderm"}[par],
                xy=(0, yy), xycoords=ax.get_yaxis_transform(), xytext=(-28, 0), textcoords="offset points",
                fontsize=7, rotation=90, va="center", ha="center")
set_frame(ax); panel_letter(ax, "G")
fig.legend(handles=[Line2D([], [], marker="o", ls="", mfc=CM_COLOR, mec="white", label="Cardiomyocyte-fated (CM)"),
                    Line2D([], [], marker="o", ls="", mfc=ET_COLOR, mec="white", label="Endothelial-fated (ET)"),
                    Line2D([], [], marker="o", ls="", color=SIG_COLOR, label="adjusted p < 0.05")],
           frameon=False, fontsize=7, ncol=3, loc="lower center", bbox_to_anchor=(.5, -.075))
for e in ("pdf", "svg", "png"):
    fig.savefig(p("figures", f"Fig5_panelsC_G.{e}"), dpi=400, bbox_inches="tight")
print(lmm.round(4).to_string(index=False))
