# Fig. 1G / data S2 — motif enrichment in marker peaks and chromVAR motif activity.
#
# 1. Add JASPAR 2022 vertebrate core motifs (latest version of each) to the epiblast object.
# 2. Motif over-representation in each cluster's marker peaks (FindMotifs, hypergeometric test
#    against 40,000 background peaks matched for GC content), BH-adjusted -> data S2
#    "motif_enrichment".
# 3. chromVAR deviations per nucleus (RunChromVAR) and mean deviation per cluster -> data S2
#    "chromVAR_mean_by_cluster", Fig. 1G and Fig. 4D.
#
# Inputs : <ROOT>/data/snATACseq/scATAC.embryo.Epiblast.seurat_clean.rds (clusters in Idents)
#          <ROOT>/results/Epiblast_clusters_marker_peaks_annotated_reg.tsv (from 01_*.Rmd)
# Outputs: <ROOT>/results/motifs/{motif_enrichment.csv, chromvar_mean_by_cluster.csv,
#          epiblast_with_chromvar.rds}
source(file.path("code", "00_utils", "paths.R"))
suppressPackageStartupMessages({
  library(Signac); library(Seurat); library(JASPAR2022); library(TFBSTools)
  library(BSgenome.Mmusculus.UCSC.mm10); library(chromVAR); library(dplyr)
})
set.seed(1)
out <- p("results", "motifs"); dir.create(out, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS(p("data", "snATACseq", "scATAC.embryo.Epiblast.seurat_clean.rds"))
DefaultAssay(obj) <- "peaks"

# 1. motifs
pfm <- getMatrixSet(JASPAR2022, opts = list(collection = "CORE", tax_group = "vertebrates",
                                            all_versions = FALSE))
obj <- AddMotifs(obj, genome = BSgenome.Mmusculus.UCSC.mm10, pfm = pfm)

# 2. over-representation in marker peaks (avg_log2FC > 0, Bonferroni-adjusted p < 0.01)
mk <- read.delim(p("results", "Epiblast_clusters_marker_peaks_annotated_reg.tsv"))
mk <- mk[mk$avg_log2FC > 0 & mk$p_val_adj < 0.01, ]
open_peaks <- AccessiblePeaks(obj)
meta <- GetAssayData(obj, assay = "peaks", layer = "meta.features")
enr <- lapply(split(mk$region, mk$cluster), function(regs) {
  regs <- gsub(":", "-", regs)
  if (length(regs) < 3) return(NULL)                     # too few peaks to test
  bg <- MatchRegionStats(meta.feature = meta[open_peaks, ], query.feature = meta[regs, ],
                         n = 40000)
  FindMotifs(obj, features = regs, background = bg)
})
enr <- bind_rows(enr, .id = "cluster")
write.csv(enr, file.path(out, "motif_enrichment.csv"), row.names = FALSE)

# 3. chromVAR
obj <- RunChromVAR(obj, genome = BSgenome.Mmusculus.UCSC.mm10)
dev <- GetAssayData(obj, assay = "chromvar", layer = "data")
names_ <- unlist(GetMotifData(obj, assay = "peaks", slot = "motif.names"))
rownames(dev) <- names_[rownames(dev)]
cl <- Idents(obj)
means <- t(sapply(levels(cl), function(k) Matrix::rowMeans(dev[, cl == k, drop = FALSE])))
write.csv(data.frame(cluster = levels(cl), means, check.names = FALSE),
          file.path(out, "chromvar_mean_by_cluster.csv"), row.names = FALSE)
saveRDS(obj, file.path(out, "epiblast_with_chromvar.rds"))
cat("DONE\n")
