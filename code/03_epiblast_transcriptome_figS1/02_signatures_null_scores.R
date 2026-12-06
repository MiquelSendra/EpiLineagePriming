# Fig S1 redo: E8.0-8.5 lineage signatures from Pijuan-Sala 2019 atlas; null-calibrated UCell in E6.5-E7.25 cells
suppressMessages({library(Matrix); library(UCell)})
set.seed(1)
OUT <- "intermediate/analysis/s1/"
d <- readRDS(paste0(OUT, "atlas_E65-E85_counts.rds"))
cnt <- d$counts; cd <- d$coldata; rd <- d$genes
sym <- rd$SYMBOL; names(sym) <- rownames(cnt)
ct <- as.character(cd$celltype)
ct[ct %in% c("Blood progenitors 1","Blood progenitors 2")] <- "Blood progenitors"
ct[ct %in% c("Erythroid1","Erythroid2","Erythroid3")] <- "Erythroid"
cd$ct <- ct
late <- cd$stage %in% c("E8.0","E8.25","E8.5"); early <- !late
# log-normalise
logn <- cnt %*% Diagonal(x = 1/cd$sizeFactor); logn@x <- log2(logn@x + 1)
# ---- signatures: top-40 specific markers of each E8.0-8.5 cell type
ref_types <- names(which(table(cd$ct[late]) >= 150))
drop <- c("Caudal epiblast","Parietal endoderm","PGC","Visceral endoderm","ExE endoderm","ExE ectoderm","Anterior Primitive Streak","Primitive Streak","Epiblast","Nascent mesoderm","Mixed mesoderm","Def. endoderm","Haematoendothelial progenitors")
# Haematoendothelial progenitors kept (present at E8.0-8.5)
ref_types <- setdiff(ref_types, setdiff(drop, "Haematoendothelial progenitors"))
cat("signature types:", ref_types, "\n")
bad <- sym %in% c("Xist","Tsix","Ddx3y","Eif2s3y","Uty","Kdm5d") | grepl("^(mt-|Rpl|Rps|Gm[0-9]|Hb[ab]-)", sym) | is.na(sym)
L <- which(late)
Lm <- logn[, L]; Lc <- (cnt[, L] > 0)
sigs <- list()
for (t in ref_types) {
  i <- ct[L] == t
  min_in <- Matrix::rowMeans(Lm[, i]); mo <- Matrix::rowMeans(Lm[, !i])
  pin <- Matrix::rowMeans(Lc[, i]); pout <- Matrix::rowMeans(Lc[, !i])
  sc <- min_in - mo; sc[pin < 0.3 | (pin - pout) < 0.2 | bad] <- -Inf
  g <- names(sort(sc, decreasing = TRUE))[1:40]
  sigs[[gsub("[^A-Za-z0-9]+", "_", t)]] <- g
}
saveRDS(sigs, paste0(OUT, "signatures_E8-E85_top40_ensembl.rds"))
write.csv(do.call(rbind, lapply(names(sigs), function(n) data.frame(signature = n, rank = 1:40, ensembl = sigs[[n]], symbol = sym[sigs[[n]]]))), paste0(OUT, "signatures_E8-E85_top40.csv"), row.names = FALSE)
# ---- null gene sets: 200 per signature, matched on expression decile (mean logn in E6.5-E7.25 cells)
E <- which(early & cd$celltype == "Epiblast")   # match on expression in the TESTED population (epiblast)
mu <- Matrix::rowMeans(logn[, E]); det <- mu > 0
dec <- rep(NA_integer_, length(mu)); names(dec) <- names(mu); dec[det] <- as.integer(cut(mu[det], quantile(mu[det], 0:20/20), include.lowest = TRUE))
allsig <- unique(unlist(sigs)); pool <- setdiff(names(mu)[det & !bad], allsig)
NN <- 150; nulls <- list()
for (s in names(sigs)) {
  dd <- dec[sigs[[s]]]; dd[is.na(dd)] <- 1
  for (k in 1:NN) nulls[[paste0(s, "|", k)]] <- vapply(dd, function(q) sample(pool[dec[pool] == q], 1), "")
}
cat("null sets:", length(nulls), " NA genes:", sum(is.na(unlist(nulls))), "\n"); stopifnot(!anyNA(unlist(nulls)))
# ---- cap cells per group to keep run time manageable (all epiblast cells kept)
grp0 <- paste(ifelse(early, as.character(cd$stage), "E8+"), ct, sep = "|")
keep <- unlist(lapply(split(seq_len(ncol(cnt)), grp0), function(ix) { g <- grp0[ix[1]]; cap <- if (grepl("\\|Epiblast$", g)) Inf else if (startsWith(g, "E8+")) 300 else 1000; if (length(ix) > cap) sample(ix, cap) else ix }))
keep <- sort(keep); cnt <- cnt[, keep]; cd <- cd[keep, ]; ct <- ct[keep]; early <- early[keep]; late <- late[keep]; logn <- NULL
cat("cells scored:", ncol(cnt), "\n")
# ---- score all cells in chunks (early + late), keep per-cell null mean/sd and per-group null sums
grp <- paste(ifelse(early, as.character(cd$stage), "E8+"), ct, sep = "|")
G <- sparseMatrix(i = seq_along(grp), j = as.integer(factor(grp)), x = 1); colnames(G) <- levels(factor(grp))
ncell <- ncol(cnt); chunks <- split(seq_len(ncell), ceiling(seq_len(ncell) / 6000))
true_sc <- matrix(NA_real_, ncell, length(sigs), dimnames = list(cd$cell, names(sigs)))
nmean <- true_sc; nsd <- true_sc
gnull <- matrix(0, ncol(G), length(nulls), dimnames = list(colnames(G), names(nulls)))
gtrue <- matrix(0, ncol(G), length(sigs), dimnames = list(colnames(G), names(sigs)))
nsig <- sub("\\|.*", "", names(nulls))
for (ch in chunks) {
  cat("chunk", min(ch), "\n")
  rk <- StoreRankings_UCell(cnt[, ch], maxRank = 1500, ncores = 4)
  st <- ScoreSignatures_UCell(features = sigs, precalc.ranks = rk, maxRank = 1500, ncores = 4)
  sn <- ScoreSignatures_UCell(features = nulls, precalc.ranks = rk, maxRank = 1500, ncores = 4)
  colnames(st) <- sub("_UCell$", "", colnames(st)); colnames(sn) <- sub("_UCell$", "", colnames(sn))
  true_sc[ch, ] <- st[, names(sigs)]
  for (s in names(sigs)) { m <- sn[, nsig == s, drop = FALSE]; nmean[ch, s] <- rowMeans(m); nsd[ch, s] <- apply(m, 1, sd) }
  gnull <- gnull + as.matrix(crossprod(G[ch, ], sn[, names(nulls)]))
  gtrue <- gtrue + as.matrix(crossprod(G[ch, ], st[, names(sigs)]))
}
gn <- colSums(G)
saveRDS(list(true = true_sc, nmean = nmean, nsd = nsd, gnull_mean = gnull / gn, gtrue_mean = gtrue / gn, gn = gn, nsig = nsig, cd = cd, sym = sym), paste0(OUT, "nullscores.rds"))
cat("done\n")
