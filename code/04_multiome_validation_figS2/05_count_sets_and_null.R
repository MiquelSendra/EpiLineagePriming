# Fig. S2B,C / data S2 — per-nucleus marker-set counts and the matched random null.
#
# For every Yang nucleus: fragments in each marker set (C1–C4) and total fragments in peaks.
# For the C3 dispersion test: 300 random peak sets of the C3 size, matched on the
# accessibility decile of the C3 peaks (sets drawn in step 04, seed 1).
# Inputs : <ROOT>/yang/yang_peak_counts.rds, peak_sets.json, random_sets.json
# Outputs: <ROOT>/yang/percell_counts.csv, pooled_fractions.csv, null_sd.csv
source(file.path("code", "00_utils", "paths.R"))
suppressPackageStartupMessages({library(Matrix); library(jsonlite)})
cm   <- readRDS(p("yang", "yang_peak_counts.rds"))
md   <- read.csv(p("yang", "yang_snATAC_metadata.csv"), stringsAsFactors = FALSE)
sets <- fromJSON(p("yang", "peak_sets.json"))
tot  <- Matrix::colSums(cm)

res <- data.frame(cell = colnames(cm), total = tot)
pooled <- data.frame()
for (nm in names(sets)) {
  ids <- intersect(sets[[nm]], rownames(cm))
  sm  <- Matrix::colSums(cm[ids, , drop = FALSE])
  res[[nm]] <- sm
  pooled <- rbind(pooled, data.frame(set = nm, n_peaks = length(ids), pooled_frac = sum(sm) / sum(tot)))
}
write.csv(res, p("yang", "percell_counts.csv"), row.names = FALSE)
write.csv(pooled, p("yang", "pooled_fractions.csv"), row.names = FALSE)

# Null distribution of the dispersion of a C3-sized score within the E6.5 epiblast.
# Score here = log2((set/total + 1e-9) / pooled), identical for observed and null sets.
keep <- which(md$time[match(colnames(cm), md$cell)] == "E6.5" &
              md$celltype[match(colnames(cm), md$cell)] == "Epiblast")
rs <- fromJSON(p("yang", "random_sets.json"), simplifyVector = FALSE)
null <- do.call(rbind, lapply(seq_along(rs), function(i) {
  ids <- intersect(unlist(rs[[i]]), rownames(cm))
  sm  <- Matrix::colSums(cm[ids, keep, drop = FALSE])
  pf  <- sum(Matrix::colSums(cm[ids, , drop = FALSE])) / sum(tot)
  sc  <- log2(((sm / tot[keep]) + 1e-9) / pf)
  data.frame(i = i, sd = sd(sc), frac_pos = mean(sc > 0), iqr = IQR(sc))
}))
write.csv(null, p("yang", "null_sd.csv"), row.names = FALSE)
cat("DONE\n")
