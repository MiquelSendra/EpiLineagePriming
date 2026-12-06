# Fig. S2 / data S2 — step 1: extract what we need from the Yang et al. multiome atlas.
#
# Input : Yang et al. (2026) processed object, figshare 10.6084/m9.figshare.31004662
#         <ROOT>/yang2026_snData/seurat_snATAC_celltype.RData  (object `raw_atac_object`, mm10)
# Output: <ROOT>/yang/  (metadata, peak list, per-cell totals, per-peak totals,
#         chromVAR deviations for the 1,220 E6.5 epiblast nuclei, motif names)
# Only the chromatin arm of the atlas is used in the paper.
source(file.path("code", "00_utils", "paths.R"))
suppressPackageStartupMessages({library(Seurat); library(Signac); library(Matrix)})
OUT <- p("yang"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

e <- new.env()
load(p("yang2026_snData", "seurat_snATAC_celltype.RData"), envir = e)
ob <- e[["raw_atac_object"]]
md <- ob@meta.data
cm <- GetAssayData(ob, assay = "peak", layer = "counts")
cat("atlas:", nrow(cm), "peaks x", ncol(cm), "nuclei\n")            # 298,598 x 35,449

write.csv(data.frame(cell = rownames(md), celltype = md$celltype, time = md$time),
          file.path(OUT, "yang_snATAC_metadata.csv"), row.names = FALSE)
writeLines(rownames(cm), file.path(OUT, "yang_snATAC_features.txt"))
write.csv(data.frame(cell = colnames(cm), total = Matrix::colSums(cm)),
          gzfile(file.path(OUT, "cell_totals.csv.gz")), row.names = FALSE)
write.csv(data.frame(id = rownames(cm), total = Matrix::rowSums(cm)),
          file.path(OUT, "peak_totals.csv"), row.names = FALSE)
um <- Embeddings(ob, grep("umap", names(ob@reductions), value = TRUE)[1])
write.csv(data.frame(cell = rownames(um), UMAP1 = um[, 1], UMAP2 = um[, 2]),
          file.path(OUT, "umap_atac.csv"), row.names = FALSE)

# chromVAR deviations as computed by the atlas authors
cv <- GetAssayData(ob, assay = "chromvar", layer = "data")
nmz <- GetMotifData(Motifs(ob[["peak"]]), slot = "motif.names")
write.csv(data.frame(id = names(nmz), name = unlist(nmz)),
          file.path(OUT, "motif_names.csv"), row.names = FALSE)
keep <- rownames(md)[md$celltype == "Epiblast" & md$time == "E6.5"]
keep <- intersect(keep, colnames(cv))
cat("E6.5 epiblast nuclei:", length(keep), "\n")                    # 1,220
write.csv(as.matrix(cv[, keep]), gzfile(file.path(OUT, "chromvar_e65_epiblast.csv.gz")))
saveRDS(cm, file.path(OUT, "yang_peak_counts.rds"))                  # used by step 2/4
cat("DONE\n")
