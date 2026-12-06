# group-level competitive test vs expression-matched null sets + detection limit
suppressMessages(library(Matrix))
OUT <- "intermediate/analysis/s1/"
r <- readRDS(paste0(OUT, "nullscores.rds"))
sigs <- colnames(r$gtrue_mean); G <- rownames(r$gtrue_mean); NN <- sum(r$nsig == sigs[1])
rows <- list(); det <- list()
for (g in G) for (s in sigs) {
  nl <- r$gnull_mean[g, r$nsig == s]; obs <- r$gtrue_mean[g, s]
  rows[[length(rows) + 1]] <- data.frame(group = g, n = r$gn[g], signature = s, obs = obs, null_mean = mean(nl), null_sd = sd(nl), z = (obs - mean(nl)) / sd(nl), p = (1 + sum(nl >= obs)) / (NN + 1), null_q95 = quantile(nl, .95), null_q99 = quantile(nl, .99))
}
T <- do.call(rbind, rows); rownames(T) <- NULL
T$stage <- sub("\\|.*", "", T$group); T$celltype <- sub(".*\\|", "", T$group)
T$padj <- p.adjust(T$p, "BH")
write.csv(T, paste0(OUT, "S1_group_tests.csv"), row.names = FALSE)
# detection limit: min fraction f of cells from a source population mixed into epiblast that lifts the group mean above null q95 / q99
sig2type <- c(Allantois = "Allantois", Blood_progenitors = "Blood progenitors", Cardiomyocytes = "Cardiomyocytes", Caudal_Mesoderm = "Caudal Mesoderm", Caudal_neurectoderm = "Caudal neurectoderm", Endothelium = "Endothelium", Erythroid = "Erythroid", ExE_mesoderm = "ExE mesoderm", Forebrain_Midbrain_Hindbrain = "Forebrain/Midbrain/Hindbrain", Gut = "Gut", Haematoendothelial_progenitors = "Haematoendothelial progenitors", Intermediate_mesoderm = "Intermediate mesoderm", Mesenchyme = "Mesenchyme", Neural_crest = "Neural crest", NMP = "NMP", Notochord = "Notochord", Paraxial_mesoderm = "Paraxial mesoderm", Pharyngeal_mesoderm = "Pharyngeal mesoderm", Rostral_neurectoderm = "Rostral neurectoderm", Somitic_mesoderm = "Somitic mesoderm", Spinal_cord = "Spinal cord", Surface_ectoderm = "Surface ectoderm")
tgt <- function(s) { k <- paste0("E8+|", sig2type[[s]]); r$gtrue_mean[k, s] }
for (st in c("E6.5", "E6.75", "E7.0", "E7.25")) for (s in sigs) {
  g <- paste0(st, "|Epiblast"); if (!g %in% G) next
  nl <- r$gnull_mean[g, r$nsig == s]; o <- r$gtrue_mean[g, s]; t8 <- tgt(s)
  # realistic early target: best-scoring E7.25 non-epiblast state
  e725 <- T[T$stage == "E7.25" & T$signature == s & T$n >= 40 & T$celltype %in% c("Primitive Streak","Anterior Primitive Streak","Nascent mesoderm","Mixed mesoderm","Haematoendothelial progenitors","Mesenchyme","ExE mesoderm","Blood progenitors","Def. endoderm"), ]; tb <- max(e725$obs)
  det[[length(det) + 1]] <- data.frame(stage = st, signature = s, epi_obs = o, f95_E8 = max(0, (quantile(nl, .95) - o) / (t8 - o)), f99_E8 = max(0, (quantile(nl, .99) - o) / (t8 - o)),
    f95_E725 = max(0, (quantile(nl, .95) - o) / (tb - o)), f99_E725 = max(0, (quantile(nl, .99) - o) / (tb - o)), best_E725_state = e725$celltype[which.max(e725$obs)])
}
D <- do.call(rbind, det); write.csv(D, paste0(OUT, "S1_detection_limit.csv"), row.names = FALSE)
cat("done stats\n"); print(subset(T, celltype == "Epiblast" & signature %in% c("Endothelium", "Haematoendothelial_progenitors", "Cardiomyocytes", "Allantois", "Paraxial_mesoderm"))[, c("stage", "signature", "n", "z", "p", "padj")])
print(subset(D, signature %in% c("Endothelium", "Haematoendothelial_progenitors", "Cardiomyocytes")))
