# Fig. S2B — independent reclustering of the 1,220 E6.5 epiblast nuclei of Yang et al. on their own
# peak matrix (no information from our data). LSI component 1 is dropped (depth), dims 2-30, resolution 0.5.
source(file.path("code", "00_utils", "paths.R"))
suppressMessages({library(Seurat); library(Signac); library(Matrix)})
set.seed(1)
e <- new.env()
load(file.path(ROOT, "yang2026_snData/seurat_snATAC_celltype.RData"), envir = e)
ob <- e[["raw_atac_object"]]
md <- ob@meta.data
keep <- rownames(md)[md$celltype == "Epiblast" & md$time == "E6.5"]
cat("epiblast cells:", length(keep), "\n")
sub <- subset(ob, cells = keep)
DefaultAssay(sub) <- "peak"
sub <- RunTFIDF(sub)
sub <- FindTopFeatures(sub, min.cutoff = "q25")
cat("variable features:", length(VariableFeatures(sub)), "\n")
sub <- RunSVD(sub, n = 50)
dc <- DepthCor(sub)$data
cat("LSI components correlated with depth (|r|>0.75):", paste(dc$Component[abs(dc$counts) > 0.75], collapse = ","), "\n")
use <- setdiff(2:30, dc$Component[abs(dc$counts) > 0.75])
cat("dims used:", paste(range(use), collapse = "-"), "n =", length(use), "\n")
sub <- RunUMAP(sub, reduction = "lsi", dims = use, verbose = FALSE)
sub <- FindNeighbors(sub, reduction = "lsi", dims = use, verbose = FALSE)
for (res in c(0.3, 0.5, 0.8)) {
  sub <- FindClusters(sub, resolution = res, algorithm = 3, verbose = FALSE)
  cat("res", res, ":", paste(table(sub$seurat_clusters), collapse = "/"), "\n")
}
out <- data.frame(cell = colnames(sub),
                  UMAP1 = Embeddings(sub, "umap")[, 1],
                  UMAP2 = Embeddings(sub, "umap")[, 2],
                  nCount_peak = sub$nCount_peak,
                  res0.3 = sub$peak_snn_res.0.3,
                  res0.5 = sub$peak_snn_res.0.5,
                  res0.8 = sub$peak_snn_res.0.8)
write.csv(out, p("yang", "epiblast_recluster.csv"), row.names = FALSE)
cat("DONE\n")
