# Figure → code map

Numbering follows the Science submission (main Figs. 1–5, figs. S1–S6, data S1–S9).
Paths are relative to `code/`.

| Figure | Panels | Script(s) | Source data |
|---|---|---|---|
| **Fig. 1** | B, C (global clusters GC0–GC7, label transfer from the chromatin atlas) | `01_snATACseq_processing/01_integration_annotation_full_embryo.Rmd` | — |
| | D (epiblast reclustering C0–C4), E (differentially accessible regions), F (*Mesp1*, *Sox5* coverage), J (inferred expression) | `02_epiblast_chromatin_states_fig1_fig2/01_epiblast_clusters_markers_motifs.Rmd` | data S1 |
| | G (motif enrichment, chromVAR) | `02_*/08_motif_enrichment_chromvar.R` | data S2 |
| | I (pseudobulk tracks) | `02_*/07a_gene_models_mm10.R`, `02_*/07b_pseudobulk_tracks_fig1I_fig2F.py` | — |
| **Fig. 2** | A (GO overlap, MSigDB) | `02_*/09_go_overlap_C3_genes.R` | data S1 |
| | B–D (C3 loci) | `02_*/01_epiblast_clusters_markers_motifs.Rmd`, `02_*/04_peak_gene_annotation.R` | data S1 |
| | E, F (MESP1 ChIP / H3K27ac, gastrulation-atlas tracks at *Nfatc1*) | `02_*/07b_pseudobulk_tracks_fig1I_fig2F.py`, `06_eomes_swisnf_fig4/07_figS5B_figS6_browser_views.py` | — |
| **Fig. 3** | A (ESC/EpiLC/EpiSC aggregate profiles, Kruskal–Wallis) | `05_stem_cell_atac_fig3/00_download/*`, `01_metadata/*`, `02_fig3A_fig3C_linear_profiles_kruskal.R`, `03_plot_fig3A.py` | data S3 |
| | B (*Nfatc1*, *Mesp1*, PRJNA648362) | `05_*/05_fig3B_figS3B_browser_views.Rmd`, `05_*/13_fig3B_figS3B_single_study_signal.py` | data S4 |
| | C (*Tet*/*Dnmt* KO EpiLC) | `05_*/06_fig3C_figS4A_tet_dnmt_ko.R`, `05_*/02_fig3A_fig3C_linear_profiles_kruskal.R` | data S5 |
| | D (CM / HE differentiation trajectories) | `05_*/08_fig3D_figS4_differentiation_trajectories.Rmd` (+ `08b_trajectory_plot_setup.R`) | data S6 |
| **Fig. 4** | A–F (EOMES/SWI-SNF overlap, single-nucleus scores, chromVAR, EB signal) | `06_eomes_swisnf_fig4/01_extract_bigwig_signal.py`, `02_single_nucleus_scores_chromvar.R`, `05_plot_fig4_figS6F.py` | data S8 |
| | atlas expression panel | `06_*/03_atlas_expression_C3_genes.R`, `06_*/09_fig4_atlas_expression_panel.py` | data S8 |
| **Fig. 5** | A, B, F (microscopy, Venus fate map) | image data on figshare; rendered in Fiji/BigDataViewer | — |
| | C (KM1 tracks; founder-position tests), D (speed, straightness, distance to endoderm), E (mixed models) | `07_live_imaging_fig5/01_track_parameters_and_lmm.Rmd` (+ `LinearMixModel_UnivDJC_nowarn_v2.R`), `02_founder_positions_tests.py`, `03_plot_fig5_panels.py` | data S9 |
| **fig. S1** | A–C (signature test), D | `03_epiblast_transcriptome_figS1/01–04` | data S1 |
| **fig. S2** | A–D (Yang et al. multiome validation) | `04_multiome_validation_figS2/01–07` | data S2 |
| **fig. S3** | A (PCA), B (*Aplnr*, *Mixl1*) | `05_*/04_figS3A_pca.py`, `05_*/04b_plot_figS3A_pca.py`, `05_*/05_fig3B_figS3B_browser_views.Rmd`, `05_*/13_*` | data S3, S4 |
| **fig. S4** | A (*Tet*/*Dnmt* loci) | `05_*/06_fig3C_figS4A_tet_dnmt_ko.R`, `05_*/07_steady_state_studywise_meta.Rmd` | data S5 |
| | B, C (differentiation browser views, selected peak trajectories) | `05_*/09_figS4B_differentiation_browser_views.Rmd`, `05_*/10_figS4C_selected_peak_trajectories.R` | data S6 |
| | D, E (BRM/BMP4 and cytokine series), PSM series | `05_*/08_*.Rmd`, `05_*/11_psm_progression.Rmd` | data S6, S7 |
| **fig. S5** | A (distal / matched background) | `06_*/04_figS5A_distal_matched_control.py` | data S8 |
| | B (*Nfatc1* EB browser view) | `06_*/07_figS5B_figS6_browser_views.py` | — |
| | C (97 C3 peaks heatmap) | `06_*/06_signal_heatmaps_boxplots.py`, `06_*/08_figS5C_C3_peak_heatmap.py` | data S8 |
| **fig. S6** | A–E (EB browser views), F (H3K27ac gains) | `06_*/07_figS5B_figS6_browser_views.py`, `06_*/05_plot_fig4_figS6F.py` | data S8 |
| data S3–S7 | tables for Fig. 3 and figs. S3–S4 | `05_*/12_build_source_tables_fig3_S3_S4.py` | — |
| data S8 | depth-matched control | `02_*/06_depth_matched_marker_control.R` | — |
| data S8 | cluster QC and subsampling stability | `02_*/02_cluster_qc_stability.R`, `02_*/03_cluster_stability_subsampling.R` | — |
