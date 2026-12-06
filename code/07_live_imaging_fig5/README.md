# Fig. 5 — live imaging

1. `01_track_parameters_and_lmm.Rmd` — parses the MaMuT tracks of embryo KM1, computes migration
   parameters on sliding sub-tracks (celltrackR; w = 1–100 frames, 5 min/frame) and fits the
   linear mixed-effects models (parameter ~ cell type × ns(time, 5), random effects per track).
   Writes `stat_lmer_ns5.csv`.
2. `02_founder_positions_tests.py` — t = 0 positions of ET/CM founders in KM1 and KM2,
   Mann–Whitney per axis and label-permutation tests.
3. `03_plot_fig5_panels.py` — panels C–G.

Distance to the endoderm (`DistBorder*` columns) was computed in MATLAB R2022b (Euclidean
distance transform of the thresholded endoderm in each isotropically rescaled volume) and is
already included in the tracking tables on figshare.

`LinearMixModel_UnivDJC_nowarn_v2.R` fits, for each parameter, `scale(y) ~ cell_type *
ns(timepoint, 5) + (1 + ns(timepoint, 5) || node_id)` (lme4/lmerTest, Satterthwaite p values, Wald
95% intervals). It reproduces the published model table to within 1e-4.

Inputs are the tracking tables in figshare `Live_imaging/tracking/` (see its README), placed in
`<EPIPRIME_ROOT>/live_imaging/tracking/`.

**Multiple testing:** the adjusted p values in `stat_lmer_ns5.csv` (`pval.adj`, used for the
magenta points in Fig. 5G and in data S9) are Holm-adjusted across all 1,398 coefficients of
the table (all parameters × window widths × spline terms).
