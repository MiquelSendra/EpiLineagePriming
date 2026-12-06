suppressMessages({library(MouseGastrulationData); library(SingleCellExperiment); library(Matrix)})
out <- "intermediate/analysis/"
samp <- AtlasSampleMetadata; samp <- samp[samp$stage %in% c("E6.5","E6.75","E7.0","E7.25","E7.5","E7.75","E8.0","E8.25"),]
cat("samples:", nrow(samp), "\n")
sce <- EmbryoAtlasData(samples = samp$sample)
sce <- sce[, !is.na(sce$celltype) & sce$doublet==FALSE & sce$stripped==FALSE]
cat("cells:", ncol(sce), "\n")
genes <- c("Nfatc1","Notch1","Rasgrp3","Aplnr","Cdh13","Pdgfra","Cxcr4","Mesp1","Mixl1","Snai1","Sp5","Gata6","Hey1","Eomes","T","Fgf8","Mesp2","Lhx1","Etv2","Kdr","Tal1","Cdh5","Pecam1","Erg","Sox17","Pou5f1","Nanog","Sox2","Otx2","Foxa2","Gsc","Lefty2","Nodal","Wnt3","Fst","Itga6","Tiam2","Kirrel","Rftn1","Lrtm2","Pla2g6","Hgd","Bcl11b","Cdh4","Hkdc1","Tenm4","Ntn1","Sox4","Zfp36l2","Tacc1")
gid <- rowData(sce)$ENSEMBL[match(genes, rowData(sce)$SYMBOL)]; ok <- !is.na(gid); genes <- genes[ok]; gid <- gid[ok]
cnt <- counts(sce)[gid,]; rownames(cnt) <- genes
sf <- sizeFactors(sce); if (is.null(sf)) sf <- colSums(counts(sce))/1e4
norm <- t(t(cnt)/sf)
grp <- paste(sce$stage, sce$celltype, sep="|")
tab <- table(grp); keep <- names(tab)[tab>=20]
res <- do.call(rbind, lapply(keep, function(g){ idx <- grp==g; data.frame(group=g, stage=sub("\\|.*","",g), celltype=sub(".*\\|","",g), n=sum(idx), gene=genes, mean_norm=rowMeans(norm[,idx,drop=FALSE]), frac_expr=rowMeans(cnt[,idx,drop=FALSE]>0)) }))
write.csv(res, paste0(out,"atlas_expression_C3genes_by_stage_celltype.csv"), row.names=FALSE)
# focused summary: Epiblast per stage, PS, nascent mesoderm, haematoendothelial progenitors, endothelium, mixed mesoderm
foc <- res[res$celltype %in% c("Epiblast","Primitive Streak","Nascent mesoderm","Haematoendothelial progenitors","Endothelium","Mixed mesoderm","Pharyngeal mesoderm","Blood progenitors 1","Blood progenitors 2","Intermediate mesoderm","Caudal epiblast","Rostral neurectoderm","Anterior Primitive Streak","Def. endoderm","Cardiomyocytes"),]
w <- reshape(foc[,c("group","gene","frac_expr")], idvar="gene", timevar="group", direction="wide"); colnames(w) <- sub("frac_expr.","",colnames(w))
write.csv(w, paste0(out,"atlas_fracexpr_C3genes_wide.csv"), row.names=FALSE)
print(round(w[w$gene %in% c("Nfatc1","Notch1","Rasgrp3","Aplnr","Mesp1","Mixl1","Eomes","T","Etv2","Kdr","Cdh5","Erg","Pou5f1"), grepl("gene|E6.5\\|Epiblast|E6.75\\|Epiblast|E7.0\\|Epiblast|E6.5\\|Primitive|E6.75\\|Primitive|E7.0\\|Primitive|E7.25\\|Primitive|E7.0\\|Nascent|E7.25\\|Nascent|E7.25\\|Haemato|E7.5\\|Haemato|E7.75\\|Haemato|E8.25\\|Endothelium|E8.25\\|Cardiomyocytes", colnames(w))], 3))
cat("DONE\n")
