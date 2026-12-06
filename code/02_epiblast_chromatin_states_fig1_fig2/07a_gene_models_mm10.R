# Exon/gene models (EnsDb.Mmusculus.v79) for the pseudobulk track panels Fig. 1I and Fig. 2F.
# Extracted from the interactive analysis notebook (Nov-Dec 2026): the steps below are the
# ones that produced the published panel, concatenated in the order they were run. Interactive
# preview calls were removed. Paths are relative to the data root (EPIPRIME_ROOT); see docs/DATA.md.
# NOTE: kept close to the original for provenance; not yet re-run end-to-end from a clean checkout.

source(file.path("code", "00_utils", "paths.R")); setwd(ROOT)

# ---- notebook step 238 ----
suppressMessages({library(EnsDb.Mmusculus.v79); library(GenomicRanges)})
edb <- EnsDb.Mmusculus.v79
GA <- genes(edb); EA <- exons(edb, columns=c("gene_name","gene_biotype"))
win <- data.frame(panel=c("Eomes","Nfatc1_wide"), chrom=c("9","18"),
                  start=c(118470000,80590000), end=c(118490000,80810000))
allex<-list(); allgn<-list()
for (i in seq_len(nrow(win))) {
  w<-win[i,]; gr<-GRanges(w$chrom, IRanges(w$start,w$end))
  g2<-subsetByOverlaps(GA,gr); g2<-g2[g2$gene_biotype=="protein_coding"]
  e2<-subsetByOverlaps(EA,gr); e2<-e2[mcols(e2)$gene_name %in% g2$gene_name]
  allgn[[w$panel]]<-data.frame(panel=w$panel,gene_name=g2$gene_name,start=start(g2),end=end(g2),
                               strand=as.character(strand(g2)))
  allex[[w$panel]]<-data.frame(panel=w$panel,gene_name=mcols(e2)$gene_name,start=start(e2),end=end(e2))
}
ex2<-do.call(rbind,allex); gn2<-do.call(rbind,allgn)
write.csv(ex2,"exons_windows2.csv",row.names=FALSE); write.csv(gn2,"genes_windows2.csv",row.names=FALSE)
print(tapply(gn2$gene_name,gn2$panel,function(x) paste(unique(x),collapse=",")))
eo <- GA[GA$gene_name=="Eomes"]; print(data.frame(chr=as.character(seqnames(eo)),s=start(eo),e=end(eo),str=as.character(strand(eo))))
