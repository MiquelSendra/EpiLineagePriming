# Data S8 (depth-matched control): marker peaks recovered and per-nucleus scores after downsampling every epiblast nucleus to a common depth (Seurat SampleUMI); same cells, peak universe and LR test.
#
# PROVENANCE: extracted from the interactive analysis notebook (Nov-Dec 2026): the notebook
# steps that produced the published panel and its inputs, concatenated in run order
# (preview calls removed, absolute paths made relative to EPIPRIME_ROOT).
# Kept close to the original for traceability; it has not been re-run end-to-end from a clean
# checkout and may print diagnostics or write intermediate files in the working directory.

source(file.path(Sys.getenv("EPIPRIME_REPO", "."), "code", "00_utils", "paths.R")); setwd(ROOT)

# ---- notebook step 27 ----
suppressPackageStartupMessages({library(Seurat); library(Signac); library(Matrix)})
cat("Seurat", as.character(packageVersion("Seurat")), " Signac", as.character(packageVersion("Signac")), "\n")
p <- "./data/snATACseq/scATAC.embryo.Epiblast.seurat_clean.rds"
ob <- readRDS(p)
cat("class:", class(ob), "\n")
cat("dims:", dim(ob), "\n")
cat("assays:", names(ob@assays), "\n")
cat("reductions:", names(ob@reductions), "\n")
print(head(colnames(ob@meta.data), 40))

# ---- notebook step 28 ----
md <- ob@meta.data
cat("--- candidate cluster columns ---\n")
for (cn in c("seurat_clusters","res.Final")) if (cn %in% names(md)) {cat(cn,": "); print(table(md[[cn]]))}
cat("\n--- all metadata columns ---\n"); print(names(md))
cat("\n--- doublet-ish columns ---\n")
print(grep("doub|Doub|scDbl|singlet", names(md), value=TRUE))
cat("\n--- depth by cluster (peak_region_fragments median) ---\n")
cl <- md$seurat_clusters
print(tapply(md$peak_region_fragments, cl, median))
cat("\n--- nCount_peaks median by cluster ---\n")
print(tapply(md$nCount_peaks, cl, median))
cat("\nIdents:\n"); print(table(Idents(ob)))

# ---- notebook step 29 ----
set.seed(42)
suppressPackageStartupMessages({library(Matrix)})
md <- ob@meta.data
cl <- factor(md$res.Final, levels=c("C0","C1","C2","C3","C4"))
cat("median nCount_peaks by published cluster:\n"); print(tapply(md$nCount_peaks, cl, median))
cat("median peak_region_fragments by published cluster:\n"); print(tapply(md$peak_region_fragments, cl, median))

cnt <- GetAssayData(ob, assay="peaks", layer="counts")
cat("\ncounts dim:", dim(cnt), " class:", class(cnt)[1], "\n")
tot <- Matrix::colSums(cnt)
T <- as.integer(median(tot[cl=="C0"]))
cat("target depth T (C0 median total counts) =", T, "\n")
keep <- tot >= T
cat("cells retained:\n"); print(table(cl[keep]))
cat("retained fraction:", round(mean(keep),3), "\n")
saveRDS(list(T=T, keep=keep, cl=cl, tot=tot), "work/depth_setup.rds")

# ---- notebook step 30 ----
set.seed(42)
sub_cnt <- cnt[, keep, drop=FALSE]
ds <- Seurat::SampleUMI(data=sub_cnt, max.umi=T, upsample=FALSE, verbose=FALSE)
cat("downsampled dim:", dim(ds), "\n")
cat("per-cell totals after downsampling: min", min(Matrix::colSums(ds)), " max", max(Matrix::colSums(ds)), "\n")
clk <- droplevels(cl[keep])
# peak universe: detected in >=5% of cells of at least one cluster
pct <- sapply(levels(clk), function(k) Matrix::rowMeans(ds[, clk==k, drop=FALSE] > 0))
univ <- rownames(ds)[apply(pct, 1, max) >= 0.05]
cat("peaks passing min.pct 0.05 in >=1 cluster:", length(univ), "of", nrow(ds), "\n")
saveRDS(list(ds=ds, clk=clk, univ=univ), "work/depth_matched.rds")

# ---- notebook step 31 ----
set.seed(42)
cat("post-downsampling median total by cluster:\n")
print(tapply(Matrix::colSums(ds), clk, median))

mk_test <- function(mat, groups, universe, label){
  so <- CreateSeuratObject(counts=mat[universe, , drop=FALSE], assay="peaks")
  Idents(so) <- groups
  m <- FindAllMarkers(so, test.use="LR", min.pct=0.05, logfc.threshold=0,
                      only.pos=FALSE, verbose=FALSE)
  m$run <- label
  m
}
# depth-matched
mm <- mk_test(ds, clk, univ, "depth_matched")
# original depth, same cells, same universe, same test  -> isolates depth
mo <- mk_test(sub_cnt, clk, univ, "original_depth")
res <- rbind(mm, mo)
saveRDS(res, "work/depth_marker_results.rds")
sig <- subset(res, p_val_adj < 0.05 & avg_log2FC > 0)
cat("\n=== significant positive marker peaks per cluster ===\n")
print(table(sig$cluster, sig$run))
write.csv(res, "work/depth_marker_results_all.csv", row.names=FALSE)

# ---- notebook step 45 ----
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
set.seed(1)
small <- univ[1:300]
so <- CreateSeuratObject(counts=ds[small,], assay="peaks")
cat("layers:", Layers(so), "\n")
Idents(so) <- clk
m <- try(FindAllMarkers(so, test.use="LR", min.pct=0.05, logfc.threshold=0, verbose=FALSE), silent=TRUE)
cat("class:", class(m), " nrow:", if(is.data.frame(m)) nrow(m) else NA, "\n")
if(inherits(m,"try-error")) cat("ERR:", as.character(m), "\n")
so2 <- NormalizeData(so, verbose=FALSE)
m2 <- try(FindAllMarkers(so2, test.use="LR", min.pct=0.05, logfc.threshold=0, verbose=FALSE), silent=TRUE)
cat("after NormalizeData -> nrow:", if(is.data.frame(m2)) nrow(m2) else NA, "\n")
if(is.data.frame(m2) && nrow(m2)) print(head(m2,3))

# ---- notebook step 46 ----
set.seed(42)
mk_test <- function(mat, groups, universe, label){
  so <- CreateSeuratObject(counts=mat[universe, , drop=FALSE], assay="peaks")
  so <- NormalizeData(so, verbose=FALSE)
  Idents(so) <- groups
  m <- FindAllMarkers(so, test.use="LR", min.pct=0.05, logfc.threshold=0, verbose=FALSE)
  if (nrow(m)) m$run <- label
  m
}
mm <- mk_test(ds,       clk, univ, "depth_matched")
mo <- mk_test(sub_cnt,  clk, univ, "original_depth")
res <- rbind(mm, mo)
saveRDS(res, "work/depth_marker_results.rds")
write.csv(res, "work/depth_marker_results_all.csv", row.names=FALSE)
sig <- subset(res, p_val_adj < 0.05 & avg_log2FC > 0)
cat("=== significant positive marker peaks per cluster ===\n")
print(table(sig$cluster, sig$run))
cat("\n=== published (V27) counts: C0 0, C1 463, C2 7, C3 97, C4 125 ===\n")
