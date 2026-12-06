suppressMessages({library(GenomicRanges);library(TxDb.Mmusculus.UCSC.mm10.knownGene);library(org.Mm.eg.db)})
pk<-read.delim("intermediate/analysis/new/all_peaks_annot_accessibility.tsv")
gr<-GRanges(pk$chrom,IRanges(pk$start,pk$end))
tx<-transcripts(TxDb.Mmusculus.UCSC.mm10.knownGene,columns=c("gene_id","tx_name")); tss<-resize(tx,1,fix="start")
tss<-tss[lengths(tss$gene_id)>0]; tss$gene_id<-sapply(tss$gene_id,`[`,1)
d<-distanceToNearest(gr,tss); eg<-rep(NA_character_,length(gr)); eg[queryHits(d)]<-tss$gene_id[subjectHits(d)]
sym<-mapIds(org.Mm.eg.db,eg[!is.na(eg)],"SYMBOL","ENTREZID"); pk$gene_entrez<-eg; pk$gene<-NA; pk$gene[!is.na(eg)]<-sym[eg[!is.na(eg)]]
terms<-c(endothelium_development="GO:0003158",vasculature_development="GO:0001944",angiogenesis="GO:0001525",cardiac_muscle_cell_differentiation="GO:0055007",heart_development="GO:0007507",somitogenesis="GO:0001756",hemopoiesis="GO:0030097",endoderm_development="GO:0007492",mesoderm_development="GO:0007498",nervous_system_development="GO:0007399",neuron_differentiation="GO:0030182")
all<-select(org.Mm.eg.db,keys=unique(na.omit(eg)),keytype="ENTREZID",columns="GOALL")
all<-all[all$ONTOLOGY=="BP",]
for(n in names(terms)) pk[[n]]<-pk$gene_entrez %in% all$ENTREZID[all$GOALL==terms[n]]
write.table(pk,"intermediate/analysis/new/all_peaks_gene_go.tsv",sep="\t",quote=FALSE,row.names=FALSE)
print(colSums(pk[,names(terms)]))
