suppressMessages({library(Seurat); library(Signac); library(GenomicRanges); library(Matrix)})
obj <- readRDS("data/snATACseq/scATAC.embryo.Epiblast.seurat_clean.rds")
out <- "intermediate/analysis/"
keep <- obj$scDblFinder.class=="singlet"
cl <- as.character(obj$res.Final)[keep]
# chromVAR
mot <- Motifs(obj[["peaks"]]); nm <- unlist(mot@motif.names)
sel <- names(nm)[grepl("^(EOMES|TBX21|TBX3|Tbx6|TBX18|TBX5|TBX1|TBX2|TBX4|TBX15|TBX20|TBXT|T$|GATA4|GATA6|GATA3|GATA2|FOXA2|SOX2|SOX9|Lef1|TCF7|Smad4|SMAD2|SMAD5|Sox17|FOXH1|OTX2|ZIC3|ZIC2|Pou5f1::Sox2|POU5F1)$", nm)]
cv <- as.matrix(GetAssayData(obj, assay="chromvar", layer="data")[sel, keep, drop=FALSE])
df <- data.frame(t(cv)); colnames(df) <- nm[sel]; df$cluster <- cl
agg <- aggregate(. ~ cluster, df, mean); write.csv(agg, paste0(out,"chromvar_selected_motifs_mean_by_cluster.csv"), row.names=FALSE)
print(t(round(agg[,-1],2)))
for (m in intersect(c("TBX21","TBX3","Tbx6","TBX18","TBX20","GATA4","GATA6","FOXA2","SOX2","Lef1","Smad4"), colnames(df))) {
  w <- wilcox.test(df[df$cluster=="C3", m], df[df$cluster!="C3", m]); cat(m, "C3 vs rest: medianC3", round(median(df[df$cluster=="C3",m]),2), "medianRest", round(median(df[df$cluster!="C3",m]),2), "p", signif(w$p.value,3), "\n") }
# module scores from normalized peak matrix
pk <- StringToGRanges(rownames(obj), sep=c("-","-")); names(pk) <- rownames(obj)
rd <- function(f){ d <- read.table(f, sep="\t"); GRanges(d$V1, IRanges(d$V2+1, d$V3)) }
sets <- list(EOMES_ME_enh="beds/schroder_EOMES_ME_enhancers.bed", EOMES_all="beds/schroder_EOMES_all_peaks.bed", opening="beds/schroder_opening.bed", closing="beds/schroder_closing.bed", stable="beds/schroder_stable.bed")
feat <- lapply(sets, function(f){ g <- rd(paste0("intermediate/analysis/",f)); unique(names(pk)[queryHits(findOverlaps(pk, g))]) })
cat("features per set:", sapply(feat, length), "\n")
X <- GetAssayData(obj, assay="peaks", layer="counts")[, keep]
X <- X[, Matrix::colSums(X)>0]; cl <- cl[colnames(obj)[keep] %in% colnames(X)]
# fraction of fragments in set, normalized by cell depth (reads-in-peaks)
depth <- Matrix::colSums(X)
sc <- sapply(feat, function(f) Matrix::colSums(X[f, , drop=FALSE])/depth*1e4)
# control: 2000 random peaks matched roughly in mean accessibility? use all-peaks baseline: expected fraction
exp_frac <- sapply(feat, function(f) sum(Matrix::rowSums(X[f,]))/sum(depth)*1e4)
md <- data.frame(cell=colnames(X), res.Final=cl, sc)
for (s in names(feat)) md[[paste0(s,"_log2ratio")]] <- log2((md[[s]]+1)/(exp_frac[s]+1))
write.csv(md, paste0(out,"sc_module_scores_schroder_sets.csv"), row.names=FALSE)
agg2 <- aggregate(. ~ res.Final, md[,-1], mean); print(t(round(agg2[,-1],3))); write.csv(agg2, paste0(out,"sc_module_scores_mean_by_cluster.csv"), row.names=FALSE)
for (s in names(feat)) { w <- wilcox.test(md[md$res.Final=="C3", s], md[md$res.Final!="C3", s]); cat(s, "C3 vs rest p=", signif(w$p.value,3), " medians:", round(median(md[md$res.Final=="C3", s]),2), round(median(md[md$res.Final!="C3", s]),2), "\n") }
um <- Embeddings(obj, "umap")[md$cell,]; write.csv(cbind(um, md), paste0(out,"sc_umap_module_scores.csv"), row.names=FALSE)
cat("DONE\n")
