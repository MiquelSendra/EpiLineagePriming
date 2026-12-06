# R packages used by the R scripts and notebooks of this repository (R >= 4.3).
# The snATAC-seq objects were built with Signac 1.10.0 / Seurat 4.4.0 (see envs/SOFTWARE.md).
cran <- c("Seurat", "Signac", "dplyr", "tidyr", "ggplot2", "patchwork", "data.table", "jsonlite",
          "Matrix", "zoo", "pracma", "celltrackR", "lme4", "lmerTest", "splines2", "pheatmap",
          "kableExtra", "readxl", "openxlsx")
bioc <- c("GenomicRanges", "rtracklayer", "chromVAR", "motifmatchr", "JASPAR2022", "TFBSTools",
          "BSgenome.Mmusculus.UCSC.mm10", "EnsDb.Mmusculus.v79", "TxDb.Mmusculus.UCSC.mm10.knownGene",
          "scDblFinder", "UCell", "MouseGastrulationData", "ComplexHeatmap")
install.packages(setdiff(cran, rownames(installed.packages())))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(setdiff(bioc, rownames(installed.packages())), update = FALSE)
