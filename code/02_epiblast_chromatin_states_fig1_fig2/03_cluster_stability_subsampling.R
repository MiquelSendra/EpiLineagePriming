suppressMessages({library(Seurat);library(Matrix);library(irlba)})
set.seed(1)
adjustedRandIndex<-function(a,b){t<-table(a,b);n<-sum(t);c2<-function(x) x*(x-1)/2;s<-sum(c2(t));sa<-sum(c2(rowSums(t)));sb<-sum(c2(colSums(t)));e<-sa*sb/c2(n);(s-e)/(0.5*(sa+sb)-e)}
o<-readRDS("data/snATACseq/scATAC.embryo.Epiblast.seurat_clean.rds")
cl0<-o$res.Final; names(cl0)<-colnames(o)
cnt<-GetAssayData(o,assay="peaks",layer="counts"); cnt@x[]<-1  # binarise
rm(o); gc()
lsi_cluster<-function(m,res){
  keep<-Matrix::rowSums(m)>=quantile(Matrix::rowSums(m),0.25); m<-m[keep,]
  tf<-t(t(m)/Matrix::colSums(m)); idf<-log(1+ncol(m)/Matrix::rowSums(m)); X<-log1p(1e4*Diagonal(x=idf)%*%tf)
  sv<-irlba(t(X),nv=30); emb<-sv$u[,2:30]%*%diag(sv$d[2:30]); rownames(emb)<-colnames(m)
  emb<-emb/sqrt(rowSums(emb^2))
  g<-FindNeighbors(emb,k.param=20,verbose=FALSE)$snn
  cl<-FindClusters(g,resolution=res,verbose=FALSE)[[1]]; names(cl)<-colnames(m); cl}
res<-0.3
full<-lsi_cluster(cnt,res); cat("full-data reproduction: k=",length(unique(full)),"ARI vs res.Final",adjustedRandIndex(full,cl0[names(full)]),"\n")
jf<-sapply(sort(unique(cl0)),function(c0){A<-names(cl0)[cl0==c0];max(sapply(unique(full),function(k){B<-names(full)[full==k];length(intersect(A,B))/length(union(A,B))}))}); print(round(jf,2))
B<-30; jac<-matrix(NA,B,5,dimnames=list(NULL,sort(unique(cl0)))); aris<-numeric(B); ariself<-numeric(B)
for(b in 1:B){ keep<-sample(colnames(cnt),round(0.8*ncol(cnt))); nc<-lsi_cluster(cnt[,keep],res)
  aris[b]<-adjustedRandIndex(nc,cl0[names(nc)]); ariself[b]<-adjustedRandIndex(nc,full[names(nc)])
  for(c0 in colnames(jac)){A<-names(nc)[cl0[names(nc)]==c0]; jac[b,c0]<-max(sapply(unique(nc),function(k){B2<-names(nc)[nc==k];length(intersect(A,B2))/length(union(A,B2))}))}; cat(b,"")}
st<-data.frame(cluster=colnames(jac),jaccard_full_reproduction=jf,mean_best_jaccard_subsample=colMeans(jac),sd=apply(jac,2,sd),frac_runs_jaccard_gt_0.5=colMeans(jac>0.5))
write.csv(st,"intermediate/analysis/new/cluster_stability_subsampling.csv",row.names=FALSE); print(st)
cat("\nARI subsample vs res.Final: mean",mean(aris),"sd",sd(aris),"; vs own full-data clustering: mean",mean(ariself),"sd",sd(ariself),"\n")
writeLines(c(paste("resolution",res),paste("ARI_full_vs_res.Final",adjustedRandIndex(full,cl0[names(full)])),paste("ARI_subsample_vs_res.Final_mean",mean(aris)),paste("ARI_subsample_vs_full_mean",mean(ariself))),"intermediate/analysis/new/stability_params.txt")
