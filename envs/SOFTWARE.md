# Software versions

Versions as reported in the Materials and Methods. Where a lock file exists it is given.

| Step | Software | Version |
|---|---|---|
| Alignment, peak calling, fragments | Cell Ranger ATAC | 2.1.0 |
| snATAC-seq analysis | Signac / Seurat | 1.10.0 / 4.4.0 |
| Doublets | scDblFinder | 1.12.0 |
| Motif activity | chromVAR (JASPAR 2022) | 1.20.2 |
| Gene signatures (fig. S1) | UCell, MouseGastrulationData | Bioconductor |
| GO (Fig. 2A) | clusterProfiler | Bioconductor |
| Multiome validation (fig. S2) | Signac, GenomicRanges | as above |
| Bulk ATAC / ChIP signal (Figs. 3, 4) | pyBigWig, pandas, scipy, statsmodels | see `python-requirements.txt` |
| Live imaging parameters (Fig. 5) | celltrackR | 1.1.0 (paper); `renv_live_imaging.lock` pins 1.2.2 |
| Mixed models (Fig. 5) | lme4 / lmerTest | 1.1.32 / 3.1.3 (paper) |
| Distance to endoderm (Fig. 5) | MATLAB | R2022b |

`renv_live_imaging.lock` is the R library used for the live-imaging notebook
(`code/07_live_imaging_fig5`). The snATAC-seq objects were built with Signac 1.10 / Seurat 4.4;
reading them with Seurat 5 works for everything in this repository.
