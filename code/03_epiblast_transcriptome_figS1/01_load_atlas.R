suppressMessages({library(MouseGastrulationData); library(SingleCellExperiment); library(Matrix)})
md <- AtlasSampleMetadata
early <- md$sample[md$stage %in% c("E6.5","E6.75","E7.0","E7.25")]
late  <- md$sample[md$stage %in% c("E8.0","E8.25","E8.5")]
sce <- EmbryoAtlasData(samples = c(early, late))
print(dim(sce))
sce <- sce[, !sce$doublet & !sce$stripped]
print(dim(sce)); print(table(sce$stage))
print(table(sce$celltype, sce$stage))
cd <- as.data.frame(colData(sce))[, c("cell","sample","stage","celltype","sizeFactor","cluster","cluster.sub","theiler")]
saveRDS(list(counts = counts(sce), coldata = cd, genes = as.data.frame(rowData(sce))), "intermediate/analysis/s1/atlas_E65-E85_counts.rds")
