import os
ROOT = os.environ.get("EPIPRIME_ROOT", os.getcwd())  # data root (see README)
import pandas as pd, numpy as np, glob, os, re, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from PIL import Image, ImageDraw, ImageFont
import pyBigWig


# =====================  USER SETTINGS (edit here)  =====================
FIGSIZE = {            # (width, height) in inches for each panel figure
    'A': (7.2, 1.6),   # overlap bar chart
    'B': (7.2, 2.0),   # per-nucleus UMAPs / boxplots / motif heatmap
    'C': (7.2, 3.6),   # aggregate profiles (3 rows x 4 facets)
    'D': (7.2, 2.1),   # log2-ratio boxplots
    'E': (7.2, 7.6),   # C3 peak heatmap (two halves)
    'G': (3.6, 3.9),   # atlas RNA 2x2
    'S7F': (3.2, 2.5),
}
BROWSER_WIDTH = 3.6          # inches; height = BROWSER_TRACK_H * n_tracks + 0.5
BROWSER_TRACK_H = 0.17
import os as _os
VARIANT = _os.environ.get('FIG4_VARIANT', '')      # '' -> figures/final (E6.5 log2, rest linear) ; 'linear' -> figures/final_linear (all linear) ; 'log2' -> figures/final_log2 (all log2(signal+1))
BROWSER_GROUPS_ALL = ['E6.5', 'ATAC', 'EOMES', 'SMARCA4', 'H3K4me1', 'H3K27ac', 'MESP1', 'H3K27ac_Lin']
BROWSER_LOG2_GROUPS = set(BROWSER_GROUPS_ALL) if VARIANT == 'log2' else (set() if VARIANT in ('linear', 'v2') else {'E6.5'})
AGG_LINEAR = VARIANT == 'v2'     # panel C: mean (+-95% CI) of the LINEAR normalised signal instead of mean log2(signal+1)   # groups plotted as log2(signal+1). 'linear' variant: ALL tracks linear (E6.5 pseudobulk CPM-like, bulk RPKM)
# Group autoscale: tracks with the same group name share the same y-axis maximum
# (max over all tracks of that group within the locus window). Set a group to None for per-track autoscale.
BROWSER_GROUPS = {
    'C0': 'E6.5', 'C1': 'E6.5', 'C2': 'E6.5', 'C3': 'E6.5', 'C4': 'E6.5',
    'ATAC WT d2': 'ATAC', 'ATAC WT d3': 'ATAC', 'ATAC dKO d3': 'ATAC', 'ATAC dKO+EOMES': 'ATAC', 'ATAC dKO+EOMES SB/XAV': 'ATAC', 'ATAC dKO+EOMES BRM014': 'ATAC',
    'EOMES ChIP d3': 'EOMES', 'SMARCA4 d2': 'SMARCA4', 'SMARCA4 d3': 'SMARCA4', 'SMARCA4 dKO d3': 'SMARCA4',
    'H3K4me1 d2': 'H3K4me1', 'H3K27ac d2': 'H3K27ac', 'H3K27ac d3': 'H3K27ac', 'H3K27ac dKO d3': 'H3K27ac',
    'MESP1 ChIP': 'MESP1', 'H3K27ac no dox': 'H3K27ac_Lin', 'H3K27ac +Mesp1': 'H3K27ac_Lin',
}
# ========================================================================

A = ROOT+'/intermediate/analysis/'
F = os.path.abspath('fig4_log2_out') + '/'
os.makedirs(F, exist_ok=True)
PAL = {'C0': '#635547', 'C1': '#3F84AA', 'C2': '#DABE99', 'C3': '#65A83E', 'C4': '#F397C0'}
BG = '#9E9E9E'; ME = '#8B008B'; CL = '#C8C8C8'
SETCOL = {'marker_C1': PAL['C1'], 'marker_C2': PAL['C2'], 'marker_C3': PAL['C3'], 'marker_C4': PAL['C4'], 'bg_random_epiblast_peaks': BG, 'schroder_EOMES_ME_enh': ME, 'schroder_closing': CL}
SETLAB = {'marker_C1': 'C1', 'marker_C2': 'C2', 'marker_C3': 'C3', 'marker_C4': 'C4', 'bg_random_epiblast_peaks': 'all', 'schroder_EOMES_ME_enh': 'ME enh.', 'schroder_closing': 'closing'}
SETS = list(SETCOL)
MAG = LinearSegmentedColormap.from_list('mag', ['white', '#8B008B'])
plt.rcParams.update({'axes.labelweight': 'bold', 'axes.titleweight': 'bold', 'xtick.color': 'black', 'ytick.color': 'black', 'axes.edgecolor': 'black', 'axes.linewidth': 0.8, 'font.size': 8, 'axes.titlesize': 8.5, 'axes.labelsize': 8, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5, 'legend.fontsize': 7, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'font.family': 'Helvetica'})
DPI = 300
W_IN = 7.2
def save(fig, name):
    fig.savefig(F + name + '.png', dpi=DPI, bbox_inches='tight', pad_inches=0.03); fig.savefig(F + name + '.pdf', bbox_inches='tight', pad_inches=0.03); plt.close(fig)
def box(ax, data, cols, labels, ylabel=None, title=None, zero=False, rot=45, fs=7):
    bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.65, medianprops=dict(color='black', lw=1))
    for p, c in zip(bp['boxes'], cols): p.set_facecolor(c); p.set_edgecolor('black'); p.set_linewidth(0.6)
    ax.set_xticks(range(1, len(labels) + 1)); ax.set_xticklabels(labels, rotation=rot, ha='right' if rot else 'center', fontsize=fs)
    if zero: ax.axhline(0, ls='--', c='k', lw=0.6)
    if ylabel: ax.set_ylabel(ylabel)
    if title: ax.set_title(title)

# ---------------- data ----------------
mk = pd.read_csv(A + 'marker_peaks_annotated_schroder.tsv', sep='\t')
Ad = pd.read_csv(A + 'signal_matrix_condition_means_derived.tsv', sep='\t')
md = pd.read_csv(A + 'sc_umap_module_scores.csv'); u1, u2 = md.columns[0], md.columns[1]
cv = pd.read_csv(A + 'chromvar_selected_motifs_mean_by_cluster.csv').set_index('cluster')
reg = pd.read_csv(A + 'signal_regions.tsv', sep='\t')
prof = {os.path.basename(f)[:-4]: np.load(f)['prof'] for f in glob.glob(A + 'sig_parts/*.npz')}
def avgprof(prefix):
    cs = [k for k in prof if k.startswith(prefix)]
    return np.nanmean(np.stack([prof[k] for k in cs]), axis=0)

# ---------------- A: overlap grouped bars ----------------
classes = [('EOMES_ME_enhancers', 'EOMES ME\nenhancers', 0.0182), ('SMARCA4_gained', 'SMARCA4\ngained', 0.0291), ('EOMES_all_peaks', 'EOMES-\nbound', 0.0870), ('closing', 'closing\n(NE/pluri.)', 0.0502), ('SMARCA4_lost', 'SMARCA4\nlost', 0.0087), ('stable', 'stable', 0.0415)]
fig, ax = plt.subplots(figsize=FIGSIZE['A'])
groups = ['C1', 'C2', 'C3', 'C4', 'bg']; wbar = 0.15
for gi, g in enumerate(groups):
    vals = [(mk[mk.cluster == g][c].mean() if g != 'bg' else bgf) * 100 for c, _, bgf in classes]
    ax.bar(np.arange(len(classes)) + (gi - 2) * wbar, vals, wbar, color=PAL.get(g, BG), edgecolor='black', linewidth=0.4, label=g if g != 'bg' else 'all epiblast peaks')
ax.set_xticks(range(len(classes))); ax.set_xticklabels([c[1] for c in classes]); ax.set_ylabel('% of peaks'); ax.set_xlabel('EB regulatory element class (Schröder et al. 2025)')
ax.legend(frameon=False, ncol=5, loc='upper center', bbox_to_anchor=(0.5, 1.12), handlelength=1, columnspacing=1.2)
save(fig, 'A_overlap')

# ---------------- B: UMAPs + boxplots + motif heatmap ----------------
fig = plt.figure(figsize=FIGSIZE['B']); gs = fig.add_gridspec(1, 5, width_ratios=[1.5, 1.5, 1.0, 1.0, 1.4], wspace=0.7)
for k, (col, title) in enumerate([('EOMES_ME_enh_log2ratio', 'EOMES ME enhancers'), ('closing_log2ratio', 'closing NE sites')]):
    ax = fig.add_subplot(gs[0, k]); v = md[col].clip(md[col].quantile(0.02), md[col].quantile(0.98)); o = np.argsort(v.values); lim = abs(v).max()
    sc = ax.scatter(md[u1].values[o], md[u2].values[o], c=v.values[o], s=1.2, cmap='RdBu_r', vmin=-lim, vmax=lim, linewidths=0)
    ax.set_title(title + '\nper-nucleus accessibility'); ax.axis('off'); xr = md[u1].max() - md[u1].min(); ax.set_xlim(md[u1].min() - (0.38 * xr if k == 0 else 0.02 * xr), md[u1].max() + 0.02 * xr)
    cb = fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.01, aspect=18, orientation='horizontal', location='bottom'); cb.set_label('log2(obs/exp)', fontsize=7); cb.ax.tick_params(labelsize=6.5)
    if k == 0:  # inset cluster map
        ia = ax.inset_axes([0.0, 0.55, 0.30, 0.42])
        for c in PAL: s = md[md['res.Final'] == c]; ia.scatter(s[u1], s[u2], s=0.4, c=PAL[c], linewidths=0)
        ia.axis('off')
        for c, (x_, y_) in md.groupby('res.Final')[[u1, u2]].median().iterrows(): ia.text(x_, y_, c, fontsize=5.5, ha='center', va='center', fontweight='bold', color='white' if c in ('C0','C1','C3') else 'black')
for k, (col, title) in enumerate([('EOMES_ME_enh_log2ratio', 'EOMES ME enh.'), ('closing_log2ratio', 'closing sites')]):
    ax = fig.add_subplot(gs[0, 2 + k]); box(ax, [md.loc[md['res.Final'] == c, col] for c in PAL], [PAL[c] for c in PAL], list(PAL), ylabel='log2(obs/exp)' if k == 0 else None, title=title, zero=True, rot=0, fs=6.5)
ax = fig.add_subplot(gs[0, 4]); mot = ['TBX21', 'Tbx6', 'TBX20', 'GATA4', 'GATA6', 'Lef1', 'TCF7', 'FOXA2', 'SOX2', 'OTX2']
m = cv.loc[list(PAL), mot].T; im = ax.imshow(m.values, cmap='RdBu_r', vmin=-4.5, vmax=4.5, aspect='auto')
ax.set_xticks(range(5)); ax.set_xticklabels(list(PAL), fontsize=6.5); ax.set_yticks(range(len(mot))); ax.set_yticklabels([x.upper() if x != 'Lef1' else 'LEF1' for x in mot]); ax.set_title('chromVAR motif activity')
for sp in ax.spines.values(): sp.set_visible(False)
cb = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.04, aspect=15); cb.set_label('mean deviation', fontsize=7); cb.ax.tick_params(labelsize=6.5)
save(fig, 'B_singlecell')

# ---------------- C: aggregate profiles (facet = peak set, line = condition) ----------------
x = np.arange(-2500, 2500, 50) + 25
facets = [('marker_C2', 'C2'), ('marker_C3', 'C3'), ('marker_C4', 'C4'), ('bg_random_epiblast_peaks', 'all epiblast peaks')]
# colour = condition type (same across rows): day-2/primed grey-black dashed, WT day 3 blue solid, dKO red dotted, rescue green dash-dot
STY = {'d2': ('#222222', (0, (5, 2))), 'wt3': ('#0072B2', '-'), 'dko': ('#D55E00', (0, (1, 1.2))), 'resc': ('#009E73', (0, (5, 1.5, 1, 1.5))), 'eomes': ('#CC79A7', '-'), 'k4me1': ('#E69F00', (0, (3, 1.5)))}
rows = [('ATAC-seq (EBs)', [('WT day 2', 'SCH_ATAC_WT_d2_rep', 'd2'), ('WT day 3', 'SCH_ATAC_WT_d3_rep', 'wt3'), ('dKO day 3', 'SCH_ATAC_dKO_d3', 'dko'), ('dKO + EOMES, SB/XAV', 'SCH_ATAC_dKOEoGFP_d3_dox_SB_XAV', 'resc')]),
        ('EOMES / SMARCA4 ChIP', [('EOMES day 3', 'SCH_ChIP_WT_d3_anti-EO', 'eomes'), ('SMARCA4 day 2', 'SCH_ChIP_WT_d2_anti-Brg1', 'd2'), ('SMARCA4 day 3', 'SCH_ChIP_WT_d3_anti-Brg1', 'wt3'), ('SMARCA4 dKO day 3', 'SCH_ChIP_dKO_d3_anti-Brg1', 'dko')]),
        ('histone ChIP', [('H3K4me1 day 2', 'SCH_ChIP_WT_d2_anti-H3K4me1', 'k4me1'), ('H3K27ac day 2', 'SCH_ChIP_WT_d2_anti-H3K27ac', 'd2'), ('H3K27ac day 3', 'SCH_ChIP_WT_d3_anti-H3K27ac', 'wt3'), ('H3K27ac dKO day 3', 'SCH_ChIP_dKO_d3_anti-H3K27ac', 'dko')])]
fig, axes = plt.subplots(3, 5, figsize=FIGSIZE['C'], sharex='col', gridspec_kw={'width_ratios': [1, 1, 1, 1, 0.75]})
for ri, (rlab, conds) in enumerate(rows):
    for ci, (sname, flab) in enumerate(facets):
        ax = axes[ri, ci]; idx = np.where(reg.set == sname)[0]
        ax.axvspan(-0.25, 0.25, color='#F4D03F', alpha=0.25, lw=0)
        for clab, pre, key in conds:
            col, ls = STY[key]; P = avgprof(pre)[idx]; P = P if AGG_LINEAR else np.log2(P + 1)
            n = np.sum(~np.isnan(P[:, 0])); m = np.nanmean(P, axis=0); se = np.nanstd(P, axis=0, ddof=1) / np.sqrt(n)
            ax.plot(x / 1000, m, color=col, ls=ls, lw=1.7, label=clab); ax.fill_between(x / 1000, m - 1.96 * se, m + 1.96 * se, color=col, alpha=0.15, lw=0)
        ax.axvline(0, ls='--', c='black', lw=0.5)
        if ri == 0: ax.set_title(flab, fontsize=9, fontweight='bold', color=PAL.get(flab, 'black'))
        ax.set_xticks([-2, -1, 0, 1, 2]); ax.set_ylim(bottom=0)
    la = axes[ri, 4]; la.axis('off'); h, l = axes[ri, 0].get_legend_handles_labels(); la.legend(h, l, frameon=False, fontsize=7, loc='center left', title=rlab, title_fontsize=7.5, handlelength=2.6)
fig.supxlabel('Position from peak centre (kb)', fontsize=8, fontweight='bold', x=0.42)
fig.supylabel('Mean normalised signal (RPKM)' if AGG_LINEAR else 'Mean log2(signal + 1)', fontsize=8, fontweight='bold'); fig.tight_layout(w_pad=0.6, h_pad=0.6, rect=[0.02, 0.02, 1, 1]); save(fig, 'C_metaplots')

# ---------------- D: boxplots of ratios ----------------
der = [('ATAC log2(d3/d2) WT', 'ATAC day 3 / day 2\n(WT)'), ('ATAC log2(WT d3/dKO d3)', 'ATAC WT / dKO\n(day 3)'), ('ATAC log2(Eomes dox/nodox) dKO', 'EOMES rescue\n(dox / no dox)'), ('ATAC log2(Eomes SB/XAV / nodox)', 'EOMES + SB/XAV\n/ no dox'), ('ATAC log2(BRM014/BRM017)', 'SWI/SNF inhibitor\n(BRM014 / BRM017)'), ('ATAC log2(4OHT+AMA / no4OHT)', 'EOMES:ER + α-amanitin\n/ no 4OHT')]
fig, axes = plt.subplots(1, 6, figsize=FIGSIZE['D'])
for ax, (k, t) in zip(axes, der):
    box(ax, [Ad.loc[Ad.set == s, k].dropna() for s in SETS], [SETCOL[s] for s in SETS], [SETLAB[s] for s in SETS], title=None, zero=True); ax.set_title(t, fontsize=7.5)
axes[0].set_ylabel('log2 ratio'); fig.tight_layout(w_pad=0.6); save(fig, 'D_boxplots')

# ---------------- E: C3 heatmap, horizontal ----------------
c3 = pd.read_csv(A + 'C3_peaks_signal_table_annotated.tsv', sep='\t').drop_duplicates('region_id')
order = {'a_EOMES_denovo': 0, 'b_EOMES_preaccessible': 1, 'c_EOMES_other': 2, 'd_not_EOMES_peak': 3}
subcol = ['#65A83E', '#DABE99', '#9E9E9E', '#3F84AA']; sublab = ['EOMES de novo opening', 'EOMES-bound, pre-accessible', 'other EOMES-bound', 'not EOMES peak']
c3['o'] = c3.subclass.map(order); c3 = c3.sort_values(['o', 'EOMES ChIP WT d3'], ascending=[True, False])
blocks = [('E6.5 snATAC', ['E6.5 C0', 'E6.5 C1', 'E6.5 C2', 'E6.5 C3', 'E6.5 C4']),
          ('EB ATAC-seq', ['ATAC WT d2', 'ATAC WT d3', 'ATAC dKO d3', 'ATAC dKO+Eomes d3 (dox ActA)', 'ATAC dKO+Eomes d3 SB/XAV', 'ATAC dKO+Eomes BRM014', 'ATAC EoER 4OHT+AMA']),
          ('EB ChIP-seq', ['EOMES ChIP WT d3', 'SMARCA4 WT d2', 'SMARCA4 WT d3', 'SMARCA4 dKO d3', 'H3K4me1 WT d2', 'H3K27ac WT d2', 'H3K27ac WT d3', 'H3K27ac dKO d3']),
          ('MESP1 (Lin)', ['MESP1 ChIP 12h dox (Lin)', 'H3K27ac no dox (Lin)', 'H3K27ac Mesp1 12h dox (Lin)'])]
nice = {'E6.5 C0': 'C0', 'E6.5 C1': 'C1', 'E6.5 C2': 'C2', 'E6.5 C3': 'C3', 'E6.5 C4': 'C4', 'ATAC WT d2': 'WT d2', 'ATAC WT d3': 'WT d3', 'ATAC dKO d3': 'dKO d3', 'ATAC dKO+Eomes d3 (dox ActA)': 'dKO+EOMES', 'ATAC dKO+Eomes d3 SB/XAV': 'dKO+EOMES SB/XAV', 'ATAC dKO+Eomes BRM014': 'dKO+EOMES BRM014', 'ATAC EoER 4OHT+AMA': 'EOMES:ER +AMA', 'EOMES ChIP WT d3': 'EOMES d3', 'SMARCA4 WT d2': 'SMARCA4 d2', 'SMARCA4 WT d3': 'SMARCA4 d3', 'SMARCA4 dKO d3': 'SMARCA4 dKO d3', 'H3K4me1 WT d2': 'H3K4me1 d2', 'H3K27ac WT d2': 'H3K27ac d2', 'H3K27ac WT d3': 'H3K27ac d3', 'H3K27ac dKO d3': 'H3K27ac dKO d3', 'MESP1 ChIP 12h dox (Lin)': 'MESP1 ChIP', 'H3K27ac no dox (Lin)': 'H3K27ac no dox', 'H3K27ac Mesp1 12h dox (Lin)': 'H3K27ac +Mesp1'}
half = int(np.ceil(len(c3) / 2)); halves = [c3.iloc[:half], c3.iloc[half:]]
fig = plt.figure(figsize=FIGSIZE['E']); outer = fig.add_gridspec(2, 1, hspace=0.42)
for hi, sub in enumerate(halves):
    gs = outer[hi].subgridspec(len(blocks) + 1, 1, height_ratios=[0.3] + [len(b[1]) for b in blocks], hspace=0.08)
    ax0 = fig.add_subplot(gs[0]); ax0.imshow(np.array([sub.o.values]), aspect='auto', cmap=ListedColormap(subcol), vmin=-0.5, vmax=3.5); ax0.set_yticks([]); ax0.set_xticks([])
    for sp in ax0.spines.values(): sp.set_visible(False)
    if hi == 0:
        from matplotlib.patches import Patch
        ax0.legend(handles=[Patch(facecolor=c, label=l) for l, c in zip(sublab, subcol)], loc='lower center', bbox_to_anchor=(0.5, 1.05), ncol=4, frameon=False, fontsize=7, handlelength=1.2, columnspacing=1.5)
    for bi, (title, cols) in enumerate(blocks):
        ax = fig.add_subplot(gs[bi + 1]); Zfull = np.log2(c3[cols].values.astype(float) + 1).T; scale = np.nanpercentile(Zfull, 98, axis=1, keepdims=True)
        Z = np.log2(sub[cols].values.astype(float) + 1).T / scale
        ax.imshow(np.clip(Z, 0, 1), aspect='auto', cmap=MAG, vmin=0, vmax=1)
        ax.set_yticks(range(len(cols))); ax.set_yticklabels([nice[c] for c in cols], fontsize=6.5); ax.set_xticks([])
        ax.set_ylabel(title, fontsize=7, fontweight='bold', labelpad=40, rotation=90)
        for sp in ax.spines.values(): sp.set_visible(False)
        if bi == len(blocks) - 1:
            ax.set_xticks(range(len(sub))); ax.set_xticklabels(sub.gene, rotation=45, ha='right', fontsize=6.3, style='italic')
sm = plt.cm.ScalarMappable(cmap=MAG, norm=plt.Normalize(0, 1)); cb = fig.colorbar(sm, ax=fig.axes, shrink=0.18, pad=0.01, aspect=12, location='right'); cb.set_label('log2(RPKM+1)\nscaled per track', fontsize=6.5); cb.ax.tick_params(labelsize=6)
save(fig, 'E_heatmap')

# ---------------- F: browser views ----------------
G = ROOT+'/intermediate/schroder2025/geo'; L = ROOT+'/intermediate/lin2022'; E = ROOT+'/data/Epiblast'
def g(pat, d=G): return sorted(glob.glob(f'{d}/*{pat}*'))
tracks = [('C0', [f'{E}/Sendra_C0.bw'], PAL['C0']), ('C1', [f'{E}/Sendra_C1.bw'], PAL['C1']), ('C2', [f'{E}/Sendra_C2.bw'], PAL['C2']), ('C3', [f'{E}/Sendra_C3.bw'], PAL['C3']), ('C4', [f'{E}/Sendra_C4.bw'], PAL['C4']),
          ('ATAC WT d2', g('ATAC_WT_d2_rep'), '#2F4858'), ('ATAC WT d3', g('ATAC_WT_d3_rep'), '#2F4858'), ('ATAC dKO d3', g('ATAC_dKO_d3'), '#2F4858'), ('ATAC dKO+EOMES', g('ATAC_dKOEoGFP_d3_dox_ActA'), '#2F4858'), ('ATAC dKO+EOMES SB/XAV', g('ATAC_dKOEoGFP_d3_dox_SB_XAV'), '#2F4858'), ('ATAC dKO+EOMES BRM014', g('ATAC_dKOEoGFP_d3_dox_BRM014'), '#2F4858'),
          ('EOMES ChIP d3', g('anti-EO'), ME), ('SMARCA4 d2', g('WT_d2_anti-Brg1'), '#B8860B'), ('SMARCA4 d3', g('WT_d3_anti-Brg1'), '#B8860B'), ('SMARCA4 dKO d3', g('dKO_d3_anti-Brg1'), '#B8860B'),
          ('H3K4me1 d2', g('WT_d2_anti-H3K4me1'), '#7F8C8D'), ('H3K27ac d2', g('WT_d2_anti-H3K27ac'), '#C0392B'), ('H3K27ac d3', g('WT_d3_anti-H3K27ac'), '#C0392B'), ('H3K27ac dKO d3', g('dKO_d3_anti-H3K27ac'), '#C0392B'),
          ('MESP1 ChIP', [f'{L}/GSM5026170_Mesp1_ChIP-seq-12h-dox.bw'], '#1B2631'), ('H3K27ac no dox', [f'{L}/GSM5026172_H3K27Ac-12h-nodox.bw'], '#6E2C00'), ('H3K27ac +Mesp1', [f'{L}/GSM5026173_H3K27Ac-12h-dox.bw'], '#6E2C00')]
loci = {'Nfatc1': ('chr18', 80600000, 80720000), 'Mesp1': ('chr7', 79775000, 79812000), 'Aplnr': ('chr2', 85115000, 85150000), 'Notch1': ('chr2', 26455000, 26500000), 'Rasgrp3': ('chr17', 75440000, 75490000), 'Pdgfra': ('chr5', 75130000, 75170000)}
c3mk = mk[mk.cluster == 'C3']
def browser(gene, width=None):
    width = width or BROWSER_WIDTH
    c, s_, e = loci[gene]; nb = 500
    xx = np.linspace(s_, e, nb) / 1e6
    # pass 1: read all tracks
    data = []
    for name, files, col in tracks:
        ys = []
        for f in files:
            bw = pyBigWig.open(f); v = bw.stats(c, s_, e, type='mean', nBins=nb); ys.append([0 if q is None else q for q in v]); bw.close()
        y = np.mean(ys, axis=0)
        if BROWSER_GROUPS.get(name) in BROWSER_LOG2_GROUPS: y = np.log2(y + 1)
        data.append((name, y, col))
    # group maxima
    gmax = {}
    for name, y, col in data:
        g = BROWSER_GROUPS.get(name)
        if g is not None: gmax[g] = max(gmax.get(g, 0), y.max())
    fig, axes = plt.subplots(len(tracks), 1, figsize=(width, BROWSER_TRACK_H * len(tracks) + 0.5), sharex=True)
    for ax, (name, y, col) in zip(axes, data):
        g = BROWSER_GROUPS.get(name); top = gmax[g] if g is not None else y.max()
        ax.fill_between(xx, 0, y, color=col, lw=0); ax.set_ylim(0, max(top * 1.05, 1e-3)); ax.set_yticks([]); ax.set_ylabel(name, rotation=0, ha='right', va='center', fontsize=7)
        for sp in ['top', 'right', 'bottom', 'left']: ax.spines[sp].set_visible(False)
        ax.tick_params(axis='x', length=0)
        ax.text(1.0, 0.95, f'{top:.0f}' if top >= 10 else f'{top:.1f}', transform=ax.transAxes, fontsize=4.5, ha='right', va='top', color='grey')
        for _, r in c3mk[(c3mk.Chromosome == c) & (c3mk.End > s_) & (c3mk.Start < e)].iterrows(): ax.axvspan(r.Start / 1e6, r.End / 1e6, color='gold', alpha=0.3, lw=0)
    axes[-1].spines['bottom'].set_visible(True); axes[-1].tick_params(axis='x', length=2, labelsize=7); axes[-1].set_xlabel(f'{c} (Mb)' + ('; tracks: log2(signal + 1)' if VARIANT == 'log2' else ('; tracks: linear signal, y-axis shared within track group' if VARIANT in ('linear','v2') else '')), fontsize=7)
    axes[0].set_title(f'{gene}', fontsize=9, style='italic', loc='left')
    plt.subplots_adjust(hspace=0.25, left=0.3, right=0.98, top=0.95, bottom=0.07)
    save(fig, 'browser_' + gene)
for gname in loci: browser(gname); print('browser', gname, flush=True)

# ---------------- G: RNA ----------------
r = pd.read_csv(A + 'atlas_expression_C3genes_by_stage_celltype.csv'); r['stage_num'] = r.stage.str.replace('E', '').astype(float)
ctcol = {'Epiblast': PAL['C1'], 'Primitive Streak': '#DABE99', 'Nascent mesoderm': '#C594BF', 'Haematoendothelial progenitors': '#FBBE92', 'Endothelium': '#ff891c', 'Cardiomyocytes': '#B51D8D'}
panels = [(['Eomes', 'T', 'Fgf8'], 'Eomes, T, Fgf8'), (['Mesp1', 'Mixl1', 'Snai1', 'Sp5', 'Cxcr4', 'Pdgfra'], 'C3 mesoderm-linked'), (['Nfatc1', 'Notch1', 'Rasgrp3', 'Aplnr', 'Cdh13'], 'C3 endothelial-linked'), (['Etv2', 'Kdr', 'Tal1', 'Cdh5', 'Erg', 'Pecam1'], 'later endothelial markers')]
fig, axes = plt.subplots(2, 2, figsize=FIGSIZE['G']); axes = list(axes.flat)
for ax, (genes, t) in zip(axes, panels):
    sub = r[r.gene.isin(genes) & r.celltype.isin(ctcol)]; m = sub.groupby(['celltype', 'stage_num']).frac_expr.mean().reset_index()
    for ct, d in m.groupby('celltype'): d = d.sort_values('stage_num'); ax.plot(d.stage_num, d.frac_expr, '-o', c=ctcol[ct], ms=2.5, lw=1.2, label=ct)
    ax.set_title(t); ax.set_xlabel('embryonic day'); ax.set_ylim(0, None)
axes[0].set_ylabel('fraction of cells expressing'); axes[2].set_ylabel('fraction of cells expressing'); h_, l_ = axes[0].get_legend_handles_labels(); fig.tight_layout(w_pad=0.6, h_pad=0.6, rect=[0, 0.1, 1, 1]); fig.legend(h_, l_, loc='lower center', ncol=3, frameon=False, fontsize=6, handlelength=1.2, columnspacing=1.0); save(fig, 'G_rna')

# ---------------- S7F: derived boxplots ----------------
der2 = [('H3K27ac log2(Mesp1 dox/nodox) Lin', 'H3K27ac after Mesp1\n(dox / no dox)'), ('H3K27ac log2(d3/d2) WT', 'H3K27ac day 3 / day 2\n(WT EBs)')]
fig, axes = plt.subplots(1, 2, figsize=FIGSIZE['S7F'])
for ax, (k, t) in zip(axes, der2):
    box(ax, [Ad.loc[Ad.set == s, k].dropna() for s in SETS], [SETCOL[s] for s in SETS], [SETLAB[s] for s in SETS], title=t, zero=True)
axes[0].set_ylabel('log2 ratio'); fig.tight_layout(w_pad=0.8); save(fig, 'S7F_boxplots')

# ---------------- compose ----------------
font = ImageFont.truetype('/System/Library/Fonts/Helvetica.ttc', 42)
def load(n): return Image.open(F + n + '.png').convert('RGB')
def fit(im, w): return im.resize((w, int(im.height * w / im.width)), Image.LANCZOS)
def lab(im, L, x=0, y=0):
    d = ImageDraw.Draw(im); d.text((x + 6, y + 2), L, fill='black', font=font); return im
PW = int(W_IN * DPI); gap = 50
def hstack(items, total=PW):  # items: list of (img, letter); scale to equal height then to total width
    h = min(i.height for i, _ in items); items = [(i.resize((int(i.width * h / i.height), h), Image.LANCZOS), L) for i, L in items]
    wsum = sum(i.width for i, _ in items) + gap * (len(items) - 1); row = Image.new('RGB', (wsum, h), 'white'); x = 0
    for i, L in items: row.paste(i, (x, 0)); lab(row, L, x, 0); x += i.width + gap
    return fit(row, total)
def vstack(rows, total=PW):
    H = sum(r.height for r in rows) + gap * (len(rows) - 1); page = Image.new('RGB', (total, H), 'white'); y = 0
    for r in rows: page.paste(r, ((total - r.width) // 2, y)); y += r.height + gap
    return page
pad = lambda im: Image.new('RGB', (im.width + 70, im.height + 10), 'white').__class__  # unused
def padded(im): p = Image.new('RGB', (im.width + 60, im.height + 50), 'white'); p.paste(im, (60, 50)); return p
rowA = hstack([(padded(load('A_overlap')), 'A')])
rowB = hstack([(padded(load('B_singlecell')), 'B')])
rowC = hstack([(padded(load('C_metaplots')), 'C')])
rowD = hstack([(padded(load('D_boxplots')), 'D')])
rowE = hstack([(padded(load('E_heatmap')), 'E')])
rowFG = hstack([(padded(load('browser_Nfatc1')), 'F'), (padded(load('G_rna')), 'G')])
pages = [vstack([rowA, rowB]), vstack([rowC, rowD]), vstack([rowE]), vstack([rowFG])]
for i, p in enumerate(pages): p.save(F + f'Figure4_p{i+1}.png')
print('Fig4 pages', [p.size for p in pages])
s7row1 = hstack([(padded(load('browser_Mesp1')), 'A'), (padded(load('browser_Aplnr')), 'B'), (padded(load('browser_Notch1')), 'C')])
s7row2 = hstack([(padded(load('browser_Rasgrp3')), 'D'), (padded(load('browser_Pdgfra')), 'E'), (padded(load('S7F_boxplots')), 'F')])
s7 = vstack([s7row1, s7row2]); s7.save(F + 'FigureS7_p1.png'); print('S7', s7.size)
