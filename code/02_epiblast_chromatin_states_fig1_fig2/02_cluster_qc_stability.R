ROOT <- Sys.getenv("EPIPRIME_ROOT", getwd())  # data root (see README)
suppressMessages({library(Seurat);library(Signac);library(Matrix);library(GenomicRanges);library(TxDb.Mmusculus.UCSC.mm10.knownGene)})
set.seed(1)
adjustedRandIndex<-function(a,b){t<-table(a,b);n<-sum(t);c2<-function(x) x*(x-1)/2;s<-sum(c2(t));sa<-sum(c2(rowSums(t)));sb<-sum(c2(colSums(t)));e<-sa*sb/c2(n);(s-e)/(0.5*(sa+sb)-e)}
o<-readRDS(file.path(ROOT, "data/snATACseq/scATAC.embryo.Epiblast.seurat_clean.rds"))
DefaultAssay(o)<-"peaks"
md<-o@meta.data
# ---- (a) per-cluster QC
qc<-do.call(rbind,lapply(split(md,md$res.Final),function(d) data.frame(
  n_nuclei=nrow(d), pct_of_epiblast=100*nrow(d)/nrow(md), n_singlets=sum(d$scDblFinder.class=="singlet"), pct_doublet=100*mean(d$scDblFinder.class=="doublet"),
  median_fragments_in_peaks=median(d$peak_region_fragments), median_passed_filters=median(d$passed_filters), median_TSS_enrichment=median(d$TSS.enrichment),
  median_nucleosome_signal=median(d$nucleosome_signal), median_pct_reads_in_peaks=median(d$pct_reads_in_peaks), median_mito=median(d$mitochondrial))))
qc$cluster<-rownames(qc); write.csv(qc,"intermediate/analysis/new/cluster_qc_by_cluster.csv",row.names=FALSE); print(qc)
kw<-sapply(c("peak_region_fragments","TSS.enrichment","nucleosome_signal","pct_reads_in_peaks"),function(v) kruskal.test(md[[v]]~md$res.Final)$p.value); print(kw)
# ---- (c) per-peak accessibility + TSS distance
cnt<-GetAssayData(o,assay="peaks",layer="counts")
npc<-Matrix::rowSums(cnt>0)
pk<-rownames(cnt); sp<-do.call(rbind,strsplit(pk,"-"))
gr<-GRanges(sp[,1],IRanges(as.integer(sp[,2]),as.integer(sp[,3])))
tx<-transcripts(TxDb.Mmusculus.UCSC.mm10.knownGene); tss<-resize(tx,1,fix="start")
dd<-distanceToNearest(gr,tss)
dist<-rep(NA_integer_,length(gr)); dist[queryHits(dd)]<-mcols(dd)$distance
pkdf<-data.frame(peak=pk,chrom=sp[,1],start=as.integer(sp[,2]),end=as.integer(sp[,3]),width=width(gr),n_cells_open=npc,dist_TSS=dist)
write.table(pkdf,"intermediate/analysis/new/all_peaks_annot_accessibility.tsv",sep="\t",quote=FALSE,row.names=FALSE)
cat("peaks:",nrow(pkdf),"  promoter(<=2kb):",sum(dist<=2000,na.rm=TRUE),"\n")
# ---- (b) stability by subsampling (re-run TF-IDF/SVD/clustering on 80% of nuclei)
cl0<-md$res.Final; names(cl0)<-rownames(md)
prep<-function(obj,res){obj<-RunTFIDF(obj,verbose=FALSE);obj<-FindTopFeatures(obj,min.cutoff="q25",verbose=FALSE);obj<-RunSVD(obj,n=30,verbose=FALSE)
 obj<-FindNeighbors(obj,reduction="lsi",dims=2:30,verbose=FALSE);obj<-FindClusters(obj,resolution=res,verbose=FALSE);obj}
# choose resolution that gives 5 clusters on the full data
best<-NULL
for(r in c(0.1,0.2,0.3,0.4,0.5)){ x<-prep(o,r); k<-length(unique(x$seurat_clusters)); ari<-adjustedRandIndex(x$seurat_clusters,cl0); cat("res",r,"k",k,"ARI vs res.Final",round(ari,3),"\n"); if(k==5 && (is.null(best)||ari>best$ari)) best<-list(r=r,ari=ari) }
if(is.null(best)) best<-list(r=0.3,ari=NA); cat("using res",best$r,"\n")
B<-30; jac<-matrix(NA,B,5,dimnames=list(NULL,sort(unique(cl0)))); aris<-numeric(B)
for(b in 1:B){ keep<-sample(colnames(o),round(0.8*ncol(o))); s<-subset(o,cells=keep); s<-prep(s,best$r)
  nc<-s$seurat_clusters; names(nc)<-colnames(s); aris[b]<-adjustedRandIndex(nc,cl0[names(nc)])
  for(c0 in colnames(jac)){ A<-names(nc)[cl0[names(nc)]==c0]; jac[b,c0]<-max(sapply(unique(nc),function(k){B2<-names(nc)[nc==k];length(intersect(A,B2))/length(union(A,B2))})) } }
st<-data.frame(cluster=colnames(jac),mean_best_jaccard=colMeans(jac),sd=apply(jac,2,sd),frac_runs_jaccard_gt_0.6=colMeans(jac>0.6))
write.csv(st,"intermediate/analysis/new/cluster_stability_subsampling.csv",row.names=FALSE); print(st); cat("ARI subsample vs original: mean",mean(aris),"sd",sd(aris),"\n")
writeLines(c(paste("resolution",best$r),paste("ARI_full_vs_res.Final",best$ari),paste("ARI_subsample_mean",mean(aris))),"intermediate/analysis/new/stability_params.txt")
