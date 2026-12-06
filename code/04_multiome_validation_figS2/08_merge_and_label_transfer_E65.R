# Merge our E6.5 snATAC-seq nuclei with the E6.5 nuclei of Yang et al. and annotate the merged
# set in a single label transfer from the E6.5 gastrulation atlas (Pijuan-Sala et al. 2019),
# the reference used for the original annotation (column EmbryoTimecourse2018.E6.5.integrated).
#
# Inputs : <ROOT>/snATACseq/scATAC.embryo.All.seurat.rds          (our 7,283 nuclei, peaks assay)
#          <ROOT>/snATACseq/scATAC.embryo.Epiblast.seurat_clean.rds (epiblast clusters C0-C4)
#          <ROOT>/yang2026_snData/E6.5/atac_fragments.tsv.gz        (Yang et al. E6.5 fragments)
#          <ROOT>/yang/umap_atac.csv                                (Yang et al. metadata, step 1)
#          MouseGastrulationData::EmbryoAtlasData, E6.5 samples
# Output : <ROOT>/results/yang_merge/merged_E65_label_transfer.csv  one row per nucleus
#          <ROOT>/results/yang_merge/merged_E65_label_summary.csv   cross-tabulations
#
# Steps
#   1. Count Yang E6.5 fragments in our 275,661 peaks (FeatureMatrix).
#   2. Merge; LSI on the 100,000 peaks accessible in most nuclei; reciprocal-LSI integration
#      (FindIntegrationAnchors reduction = "rlsi", LSI 2-30 without depth-correlated components).
#   3. Gene activity: counts in peaks overlapping each protein-coding gene body + 2 kb upstream.
#   4. Reference: E6.5 atlas samples integrated across samples; cell types with >= 10 cells.
#   5. FindTransferAnchors on the reference PCA (reduction = "pcaproject"); TransferData weighted by the
#      integrated LSI, so both datasets are labelled in the same transfer. Of the standard settings
#      (CCA or PCA projection; integrated or plain reference), this one best reproduces the original
#      annotation of our nuclei (93% agreement, Cohen's kappa 0.78).
source(file.path("code", "00_utils", "paths.R"))
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(Matrix); library(GenomicRanges); library(RANN)
  library(MouseGastrulationData); library(SingleCellExperiment)
})
set.seed(1)
OUT <- p("results", "yang_merge"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## 1. our nuclei and Yang E6.5 nuclei on the same peaks ------------------------------------------
o   <- readRDS(p("snATACseq", "scATAC.embryo.All.seurat.rds"))
om  <- GetAssayData(o, assay = "peaks", layer = "counts")
ann <- Annotation(o[["peaks"]])
orig <- setNames(as.character(o$EmbryoTimecourse2018.E6.5.integrated), colnames(o))
gcl  <- setNames(as.character(o$res.Final), colnames(o)); rm(o); invisible(gc())
e  <- readRDS(p("snATACseq", "scATAC.embryo.Epiblast.seurat_clean.rds"))
ec <- setNames(as.character(e$res.Final), colnames(e)); rm(e); invisible(gc())

ym <- read.csv(p("yang", "umap_atac.csv"), stringsAsFactors = FALSE)
ym <- ym[ym$time == "E6.5", ]; rownames(ym) <- ym$cell
cells <- setNames(sub("^E6\\.5_", "", ym$cell), ym$cell)
frag <- CreateFragmentObject(p("yang2026_snData", "E6.5", "atac_fragments.tsv.gz"),
                             cells = cells, validate.fragments = FALSE)
fm <- FeatureMatrix(fragments = frag, features = StringToGRanges(rownames(om), sep = c("-", "-")),
                    process_n = 4000)
stopifnot(identical(rownames(om), rownames(fm)))

MD <- rbind(
  data.frame(cell = paste0("ours_", colnames(om)), dataset = "ours", orig_label = orig[colnames(om)],
             gc = gcl[colnames(om)], epi_cluster = unname(ec[colnames(om)]), yang_celltype = NA),
  data.frame(cell = paste0("yang_", colnames(fm)), dataset = "Yang", orig_label = NA, gc = NA,
             epi_cluster = NA, yang_celltype = ym[colnames(fm), "celltype"]))
rownames(MD) <- MD$cell
colnames(om) <- paste0("ours_", colnames(om)); colnames(fm) <- paste0("yang_", colnames(fm))

## 3. gene activity (computed on all peaks before subsetting) ------------------------------------
pc <- ann[ann$gene_biotype == "protein_coding" & !is.na(ann$gene_id)]
gb <- unlist(range(split(pc, pc$gene_id), ignore.strand = TRUE))
st <- vapply(split(as.character(strand(pc)), pc$gene_id),
             function(s) { u <- setdiff(unique(s), "*"); if (length(u) == 1) u else "*" }, "")
strand(gb) <- st[names(gb)]; gb$gene_id <- names(gb)
gb <- gb[as.character(seqnames(gb)) %in% paste0("chr", c(1:19, "X", "Y"))]
gb <- Extend(gb, upstream = 2000, downstream = 0)
ov <- findOverlaps(gb, StringToGRanges(rownames(om), sep = c("-", "-")))
G  <- sparseMatrix(i = queryHits(ov), j = subjectHits(ov), x = 1,
                   dims = c(length(gb), nrow(om)), dimnames = list(gb$gene_id, NULL))
GA <- cbind(G %*% om, G %*% fm); GA <- GA[Matrix::rowSums(GA) > 0, rownames(MD)]

## 2. merge and reciprocal-LSI integration -------------------------------------------------------
nacc <- Matrix::rowSums(om > 0) + Matrix::rowSums(fm > 0)
keep <- order(nacc, decreasing = TRUE)[1:100000]
om <- om[keep, ]; fm <- fm[keep, ]
mk <- function(M) CreateSeuratObject(CreateChromatinAssay(M, sep = c("-", "-")), assay = "peaks")
cmb <- mk(cbind(om, fm))
depth <- cmb$nCount_peaks
cmb <- RunTFIDF(cmb); cmb <- FindTopFeatures(cmb, min.cutoff = "q50"); cmb <- RunSVD(cmb, n = 50)
feat <- VariableFeatures(cmb); lsi <- cmb[["lsi"]]; rm(cmb); invisible(gc())
dc <- apply(Embeddings(lsi), 2, function(x) abs(cor(x, depth)))
DIMS <- setdiff(2:30, which(dc > 0.75))
prep <- function(M) { ob <- mk(M[feat, ]); ob <- RunTFIDF(ob); VariableFeatures(ob) <- feat; RunSVD(ob, n = 50) }
a <- prep(om); b <- prep(fm); rm(om, fm); invisible(gc())
an  <- FindIntegrationAnchors(object.list = list(a, b), anchor.features = feat,
                              reduction = "rlsi", dims = DIMS)
itg <- IntegrateEmbeddings(anchorset = an, reductions = lsi, new.reduction = "integrated_lsi",
                           dims.to.integrate = 1:50)
E <- Embeddings(itg, "integrated_lsi")[rownames(MD), DIMS]; rm(a, b, an, itg); invisible(gc())
isy  <- MD$dataset == "Yang"
mixf <- function(X, k = 30) { nn <- nn2(X, X, k = k + 1)$nn.idx[, -1]; rowMeans(matrix(isy[nn], nrow = nrow(nn))) }
mix <- mixf(E)
cat(sprintf("Yang share of 30 neighbours: Yang nuclei %.3f, our nuclei %.3f (expected %.3f)\n",
            mean(mix[isy]), mean(mix[!isy]), mean(isy)))
U <- uwot::umap(E, n_neighbors = 30, min_dist = 0.3, metric = "cosine", seed = 1)

## 4. E6.5 atlas reference -----------------------------------------------------------------------
smp <- AtlasSampleMetadata$sample[AtlasSampleMetadata$stage == "E6.5"]
sce <- EmbryoAtlasData(samples = smp); sce <- sce[, !sce$doublet & !sce$stripped]
cnt <- counts(sce); colnames(cnt) <- sce$cell
rmd <- data.frame(colData(sce))[, c("cell", "sample", "stage", "celltype")]; rownames(rmd) <- rmd$cell
n <- table(rmd$celltype); ok <- rmd$celltype %in% names(n)[n >= 10]
ref <- CreateSeuratObject(cnt[, ok], meta.data = rmd[ok, ])
lst <- lapply(SplitObject(ref, split.by = "sample"),
              function(x) FindVariableFeatures(NormalizeData(x), nfeatures = 2000))
ref <- IntegrateData(FindIntegrationAnchors(lst, dims = 1:30, k.filter = 200), dims = 1:30, k.weight = 100)
DefaultAssay(ref) <- "integrated"; ref <- ScaleData(ref); ref <- RunPCA(ref, npcs = 30)

## 5. one label transfer for all merged nuclei ---------------------------------------------------
tot  <- Matrix::colSums(GA)
tf   <- intersect(VariableFeatures(ref), rownames(GA))
GAf  <- as(GA[tf, ], "CsparseMatrix")
norm <- GAf; norm@x <- log1p(norm@x / rep(unname(tot), diff(norm@p)) * median(tot))
q <- CreateSeuratObject(GAf, assay = "ACTIVITY", meta.data = MD)
q <- SetAssayData(q, assay = "ACTIVITY", layer = "data", new.data = norm)
q <- ScaleData(q, features = tf)
q[["itg"]] <- CreateDimReducObject(embeddings = E, key = "itg_", assay = "ACTIVITY")
ta <- FindTransferAnchors(reference = ref, query = q, features = tf, reference.assay = "integrated",
                          query.assay = "ACTIVITY", reduction = "pcaproject")
pr <- TransferData(anchorset = ta, refdata = ref$celltype, weight.reduction = q[["itg"]], dims = 1:ncol(E))

MD$label <- pr$predicted.id; MD$score <- round(pr$prediction.score.max, 3)
MD$UMAP1 <- U[, 1]; MD$UMAP2 <- U[, 2]
write.csv(MD, file.path(OUT, "merged_E65_label_transfer.csv"), row.names = FALSE)

o <- MD$dataset == "ours"; y <- !o; ep <- o & !is.na(MD$epi_cluster)
long <- function(t, nm) { t <- as.data.frame.matrix(t)
  do.call(rbind, lapply(colnames(t), function(cn) data.frame(table = nm, new_label = rownames(t), group = cn, n = t[, cn]))) }
S <- rbind(long(table(MD$label, MD$dataset), "label_x_dataset"),
           long(table(MD$label[ep], MD$epi_cluster[ep]), "label_x_our_epiblast_cluster"),
           long(table(MD$label[y], MD$yang_celltype[y]), "label_x_yang_original_celltype"),
           long(table(MD$label[o], MD$orig_label[o]), "label_x_our_original_label"))
write.csv(S, file.path(OUT, "merged_E65_label_summary.csv"), row.names = FALSE)
cat(sprintf("agreement with the original annotation on our nuclei: %.1f%%\n",
            100 * mean(MD$label[o] == MD$orig_label[o])))
print(round(100 * tapply(MD$label[ep] == "Primitive Streak", MD$epi_cluster[ep], mean), 1))
