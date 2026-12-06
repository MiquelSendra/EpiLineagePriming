# Data

No data is stored in this repository. Every script reads from a single **data root**:

```bash
export EPIPRIME_ROOT=/path/to/EpiLineagePriming_data   # data root
export EPIPRIME_REPO=/path/to/EpiLineagePriming         # this repository
cd "$EPIPRIME_REPO"                                      # run scripts from the repo root
```

The data root mirrors the folder layout used during the analysis. Inputs come from four places:
our deposits, public repositories, other scripts in this repository, and R/Bioconductor packages
that download data themselves.

## Our data

| Path under the data root | What | Source |
|---|---|---|
| `data/snATACseq/scATAC.embryo.All.seurat.rds` | All 7,283 E6.5 nuclei (Signac/Seurat), global clusters GC0–GC7 | figshare [10.6084/m9.figshare.35219221](https://doi.org/10.6084/m9.figshare.35219221) (`E6.5_scATAC.embryo.All.seurat.rds`) |
| `data/snATACseq/scATAC.embryo.Epiblast.seurat_clean.rds` | 5,573 epiblast nuclei, clusters C0–C4, chromVAR assay | figshare (`E6.5_scATAC.embryo.Epiblast.seurat.rds`) |
| `data/snATACseq/fragments.tsv.gz` (+ `.tbi`) | Fragment file | figshare (`E6.5_snATACseq_fragments.tsv.gz`) |
| `data/Epiblast/Sendra_C0.bw` … `Sendra_C4.bw` | Cluster pseudobulk coverage, mm10 | figshare (`E6.5_scATAC_C*.bw`) |
| raw reads | snATAC-seq FASTQ | ArrayExpress E-MTAB-13802 |
| `live_imaging/KM1/`, `live_imaging/KM2/` | Tracking tables (MaMuT export with distances to endoderm), windowed parameter tables, mixed-model results | figshare (`Live_imaging/`) |
| `live_imaging/MS1`, `MS2` | Light-sheet image data (BigDataViewer h5/xml) | figshare (`Live_imaging/`) |

After downloading, re-point the fragment file stored inside each Seurat object with Signac `UpdatePath()`.

## Produced by this repository (also given in data S1–S9)

| Path | Produced by |
|---|---|
| `results/Epiblast_all_peaks.bed`, `results/Epiblast_clusters_marker_peaks_annotated_reg.tsv` | `code/02_*/01_epiblast_clusters_markers_motifs.Rmd` (data S1) |
| `intermediate/analysis/*` (signal tables, single-nucleus scores) | `code/06_eomes_swisnf_fig4/01–04` (data S8) |
| `intermediate/analysis/s1/*` | `code/03_epiblast_transcriptome_figS1/01–03` (data S1) |
| `yang/*` | `code/04_multiome_validation_figS2/01–06` (data S2) |
| `results/WT_text_steady_and_studywise_meta/*`, `results/C3_*` | `code/05_stem_cell_atac_fig3/*` (data S3–S7) |

## Public data

| Path | Dataset | Accession |
|---|---|---|
| `data/ESC_other/`, `data/ESCells_selection/` | Bulk ATAC-seq bigWigs of ESC, EpiLC, EpiSC and differentiation series (mm10, ChIP-Atlas) | 176 samples; accessions verified in data S3; download with `code/05_stem_cell_atac_fig3/00_download/` |
| `intermediate/schroder2025/geo/` | EB ATAC-seq and EOMES/SMARCA4/H3K4me1/H3K27ac ChIP-seq (Schröder et al. 2025) | GEO GSE272849 |
| `intermediate/analysis/beds/schroder_*.bed` | Region classes (opening, stable, closing, EOMES-bound ME enhancers) | Schröder et al. 2025, supplementary tables |
| `intermediate/lin2022/` | MESP1 ChIP-seq and H3K27ac ± Mesp1 induction (Lin et al. 2022) | GEO GSE165107 |
| `data/Arg/` | Pseudobulk snATAC tracks of gastrulation cell types (Argelaguet et al., bioRxiv 2022) | bioRxiv 10.1101/2022.06.15.496239 |
| `yang2026_snData/seurat_snATAC_celltype.RData`, `E6.5/` fragments | Paired snRNA/snATAC atlas E6.5–E7.5 (Yang et al. 2026) | figshare 10.6084/m9.figshare.31004662 |
| scRNA-seq atlas | Pijuan-Sala et al. 2019 | downloaded by `MouseGastrulationData` |
| Chromatin atlas for label transfer | Pijuan-Sala et al. 2020 | GEO GSE133244 |
