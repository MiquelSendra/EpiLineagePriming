# Data browser — export compact, web-friendly files from the processed Seurat/Signac objects.
#
# Inputs : <ROOT>/data/snATACseq/scATAC.embryo.Epiblast.seurat_clean.rds
#          <ROOT>/data/snATACseq/scATAC.embryo.All.seurat.rds
# Outputs: <ROOT>/browser_data/
#   epiblast_cells.tsv        barcode, UMAP, cluster (C0-C4), doublet class, fragments in peaks
#   embryo_cells.tsv          barcode, UMAP, global cluster (GC0-GC7), label-transfer annotation
#   peaks.tsv                 275,661 peaks: coordinates, closest gene and distance to it
#   peak_counts.bin           per-peak sparse accessibility: for peak j, n_j uint16 nucleus
#                             indices followed by n_j uint8 counts (little-endian)
#   peak_offsets.bin          uint32 start (in records) of each peak; length n_peaks + 1
#   chromvar.bin              float32 chromVAR deviations, motif-major (motif x nucleus)
#   motifs.tsv                JASPAR ID and name of each chromVAR row
source(file.path("code", "00_utils", "paths.R"))
suppressPackageStartupMessages({library(Seurat); library(Signac); library(Matrix)})
out <- p("browser_data"); dir.create(out, showWarnings = FALSE, recursive = TRUE)

## epiblast ------------------------------------------------------------------------------
epi <- readRDS(p("data", "snATACseq", "scATAC.embryo.Epiblast.seurat_clean.rds"))
um <- Embeddings(epi, "umap")
cells <- data.frame(barcode = colnames(epi), umap1 = round(um[, 1], 3), umap2 = round(um[, 2], 3),
                    cluster = as.character(Idents(epi)), doublet = epi$scDblFinder.class,
                    n_peaks = epi$nCount_peaks)
write.table(cells, file.path(out, "epiblast_cells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cm <- GetAssayData(epi, assay = "peaks", layer = "counts")
regions <- rownames(cm)
cf <- ClosestFeature(epi, regions = regions)
cf <- cf[match(regions, cf$query_region), ]
pk <- data.frame(region = regions, gene = cf$gene_name, distance = cf$distance)
write.table(pk, file.path(out, "peaks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

tcm <- as(t(cm), "CsparseMatrix")           # nuclei x peaks: one column per peak
n <- diff(tcm@p)
con <- file(file.path(out, "peak_counts.bin"), "wb")
for (j in seq_len(ncol(tcm))) {
  if (n[j] == 0) next
  s <- tcm@p[j] + 1; e <- tcm@p[j + 1]
  writeBin(as.integer(tcm@i[s:e]), con, size = 2, endian = "little")
  writeBin(as.integer(pmin(tcm@x[s:e], 255)), con, size = 1, endian = "little")
}
close(con)
writeBin(as.integer(tcm@p), file.path(out, "peak_offsets.bin"), size = 4, endian = "little")

cv <- GetAssayData(epi, assay = "chromvar", layer = "data")
writeBin(as.numeric(t(cv)), file.path(out, "chromvar.bin"), size = 4, endian = "little")
mn <- unlist(GetMotifData(epi, assay = "peaks", slot = "motif.names"))
write.table(data.frame(id = rownames(cv), name = mn[rownames(cv)]), file.path(out, "motifs.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
rm(epi, cm, tcm); gc()

## whole embryo --------------------------------------------------------------------------
all <- readRDS(p("data", "snATACseq", "scATAC.embryo.All.seurat.rds"))
red <- grep("umap", Reductions(all), value = TRUE)[1]
ua <- Embeddings(all, red)
lab <- grep("integrated|predicted|celltype", colnames(all@meta.data), value = TRUE)[1]
emb <- data.frame(barcode = colnames(all), umap1 = round(ua[, 1], 3), umap2 = round(ua[, 2], 3),
                  cluster = paste0("GC", sub("^C", "", as.character(Idents(all)))), annotation = all@meta.data[[lab]])
write.table(emb, file.path(out, "embryo_cells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("DONE\n")
