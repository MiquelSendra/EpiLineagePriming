# Fig. 3A and 3C aggregate profiles on a LINEAR scale (mean of size-factor-normalised signal, +-95% CI across samples)
# Re-implements section 8 and section 16.3 of 07_steady_state_studywise_meta.Rmd without the log2 transform.
# Run from the repository root:  Rscript code/05_stem_cell_atac_fig3/02_fig3A_fig3C_linear_profiles_kruskal.R
suppressMessages({
  library(dplyr); library(readr); library(tibble); library(purrr); library(tidyr); library(ggplot2)
  library(GenomicRanges); library(rtracklayer); library(ChIPpeakAnno); library(Signac)
})
ROOT <- Sys.getenv("EPIPRIME_ROOT", getwd())
OUT  <- file.path(ROOT, "agent_work", "figures", "fig3_linear"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
QC   <- file.path(ROOT, "results", "WT_text_steady_and_studywise_meta", "qc")
profile_window_bp <- 2000; half_width_bp <- 250
state_colors <- c("ESC" = "#4D4D4D", "EpiLC" = "#D55E00", "EpiSC" = "#007C91")
cond_colors  <- c("WT" = "#4D4D4D", "Tet_KO" = "#E15759", "DNMT_KO" = "#59A14F")
fix_path <- function(p) ifelse(grepl("^\\.\\./", p), file.path(ROOT, sub("^\\.\\./", "", p)), p)
theme_pub <- function() theme_classic(base_size = 12) + theme(axis.title = element_text(face = "bold"), axis.text = element_text(color = "black"), strip.text = element_text(face = "bold"), legend.title = element_text(face = "bold"))

cache <- readRDS(file.path(ROOT, "results", "qc", "matrix_and_metadata_refiltered_marker_peaks.rds"))
peak_annot <- cache$peak_annot %>% mutate(cluster = as.character(cluster))
gr0 <- Signac::StringToGRanges(peak_annot$region, sep = c("-", "-")); gr0$cluster <- peak_annot$cluster
centers <- start(gr0) + floor(width(gr0) / 2)
gr_win <- GRanges(seqnames(gr0), IRanges(centers - profile_window_bp, centers + profile_window_bp), strand = strand(gr0)); gr_win$cluster <- peak_annot$cluster
cat("peaks per cluster:", paste(names(table(gr_win$cluster)), table(gr_win$cluster), collapse = "; "), "\n")

ci_summary <- function(df, group_col) {
  df %>% group_by(across(all_of(c(group_col, "cluster", "position_bp")))) %>%
    summarise(mean_signal = mean(sample_mean_signal_linear, na.rm = TRUE), n_samples = n_distinct(sample_id), sd = sd(sample_mean_signal_linear, na.rm = TRUE), .groups = "drop") %>%
    mutate(se = sd / sqrt(pmax(n_samples, 1)), ci_mult = ifelse(n_samples > 1, qt(0.975, pmax(n_samples - 1, 1)), NA_real_),
           ci_low = ifelse(n_samples > 1, mean_signal - ci_mult * se, mean_signal), ci_high = ifelse(n_samples > 1, mean_signal + ci_mult * se, mean_signal))
}
sample_profiles_for <- function(meta, sf = NULL, clusters = c("C2", "C3", "C4")) {
  meta <- meta %>% filter(file.exists(bw_path))
  gr_use <- gr_win[gr_win$cluster %in% clusters]
  cat("importing", nrow(meta), "bigWigs\n")
  cv <- lapply(seq_len(nrow(meta)), function(i) { cat(i, "") ; rtracklayer::import(meta$bw_path[i], format = "BigWig", which = gr_use, as = "RleList") })
  names(cv) <- meta$sample_id
  out <- list()
  for (cl in clusters) {
    g <- gr_win[gr_win$cluster == cl]
    sig <- ChIPpeakAnno::featureAlignedSignal(cv, g, upstream = profile_window_bp, downstream = profile_window_bp)
    out[[cl]] <- purrr::imap_dfr(sig, function(mat, sid) {
      f <- if (is.null(sf)) 1 else { v <- sf[[sid]]; if (is.null(v) || !is.finite(v) || v <= 0) 1 else v }
      tibble(sample_id = sid, cluster = cl, position_bp = seq(-profile_window_bp, profile_window_bp, length.out = ncol(mat)),
             sample_mean_signal_linear = colMeans(mat / f, na.rm = TRUE))
    })
  }
  bind_rows(out) %>% left_join(meta %>% select(-any_of(c("cluster"))), by = "sample_id")
}
micropeak_stats <- function(sp, group_col) {
  sl <- sp %>% group_by(sample_id, cluster, across(all_of(group_col))) %>%
    summarise(micropeak = mean(sample_mean_signal_linear[abs(position_bp) <= half_width_bp], na.rm = TRUE), .groups = "drop")
  kw <- sl %>% group_by(cluster) %>% group_modify(~ tibble(kw_p = kruskal.test(micropeak ~ get(group_col), data = .x)$p.value)) %>% ungroup() %>% mutate(kw_p_bh = p.adjust(kw_p, "BH"))
  means <- sl %>% group_by(cluster, across(all_of(group_col))) %>% summarise(mean_micro = mean(micropeak), n = n(), .groups = "drop")
  list(sample = sl, kw = kw, means = means)
}
plot_profiles <- function(prof, stats, group_col, colors, ref_level, fname, title_ylab = "Mean signal (size-factor normalised)", plot_title = NULL, legend_title = NULL) {
  half <- tibble(cluster = c("C2", "C3", "C4"))
  ymax <- max(prof$ci_high, na.rm = TRUE) * 1.15
  ann <- stats$means %>% group_by(cluster) %>% summarise(hi = .data[[group_col]][which.max(mean_micro)], hi_v = max(mean_micro),
            ref = if (is.null(ref_level)) .data[[group_col]][which.min(mean_micro)] else ref_level,
            ref_v = if (is.null(ref_level)) min(mean_micro) else mean_micro[.data[[group_col]] == ref_level], .groups = "drop") %>%
    mutate(pct = 100 * (hi_v - ref_v) / ref_v) %>% left_join(stats$kw, by = "cluster") %>%
    mutate(label_p = paste0("adj. KW p(BH)=", formatC(kw_p_bh, format = "f", digits = 3)), label_pct = paste0(round(pct), "%"))
  # bracket between the peak-window maxima of the highest and the reference curve (ends coloured by group)
  pkv <- prof %>% filter(abs(position_bp) <= half_width_bp) %>% group_by(cluster, grp = .data[[group_col]]) %>% summarise(pk = max(mean_signal), .groups = "drop")
  br <- ann %>% left_join(pkv, by = c("cluster", "hi" = "grp")) %>% dplyr::rename(pk_hi = pk) %>% left_join(pkv, by = c("cluster", "ref" = "grp")) %>% dplyr::rename(pk_ref = pk) %>%
    mutate(x = -520, y1 = pmin(pk_hi, pk_ref), y2 = pmax(pk_hi, pk_ref), col_hi = unname(colors[as.character(hi)]), col_ref = unname(colors[as.character(ref)]))
  p <- ggplot(prof, aes(position_bp, mean_signal, color = .data[[group_col]], fill = .data[[group_col]])) +
    geom_rect(data = half, aes(xmin = -half_width_bp, xmax = half_width_bp, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "#F4D03F35", color = NA) +
    geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.20, linewidth = 0, show.legend = FALSE) +
    geom_line(linewidth = 1.0) + geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35, color = "grey30") +
    geom_segment(data = br, aes(x = x, xend = x, y = y1, yend = y2), inherit.aes = FALSE, color = "grey25", linewidth = 0.5) +
    geom_segment(data = br, aes(x = x - 90, xend = x + 90, y = pk_hi, yend = pk_hi), inherit.aes = FALSE, color = br$col_hi, linewidth = 0.9) +
    geom_segment(data = br, aes(x = x - 90, xend = x + 90, y = pk_ref, yend = pk_ref), inherit.aes = FALSE, color = br$col_ref, linewidth = 0.9) +
    geom_text(data = br, aes(x = x - 130, y = (y1 + y2) / 2, label = label_pct), inherit.aes = FALSE, size = 3.4, hjust = 1) +
    geom_text(data = ann, aes(x = -1900, y = ymax * 0.98, label = label_p), inherit.aes = FALSE, size = 3.2, hjust = 0) +
    facet_wrap(~cluster, scales = "fixed", ncol = 3) +
    scale_color_manual(values = colors, drop = FALSE) + scale_fill_manual(values = colors, drop = FALSE) +
    coord_cartesian(ylim = c(0, ymax)) + scale_x_continuous(breaks = c(-2000, -1000, 0, 1000, 2000), labels = c("-2000", "-1000", "0", "1000", "2000")) +
    theme_pub() + theme(panel.spacing.x = unit(1.1, "lines"), axis.text.x = element_text(size = 9), plot.title = element_text(face = "plain", size = 12)) +
    labs(x = "Position from peak center (bp)", y = title_ylab, color = legend_title, title = plot_title)
  ggsave(file.path(OUT, paste0(fname, ".png")), p, width = 8, height = 3, dpi = 400)
  ggsave(file.path(OUT, paste0(fname, ".svg")), p, width = 8, height = 3)
  ggsave(file.path(OUT, paste0(fname, ".pdf")), p, width = 8, height = 3, device = grDevices::cairo_pdf)
  p
}

## ---------------- Fig. 3A: ESC / EpiLC / EpiSC ----------------
smp <- read_csv(file.path(QC, "steady_state_plus_epiblast_samples.csv"), show_col_types = FALSE) %>% mutate(bw_path = fix_path(bw_path)) %>% filter(source_type == "steady_state")
sfs <- read_csv(file.path(QC, "steady_state_plus_epiblast_size_factors.csv"), show_col_types = FALSE); sf <- setNames(sfs$size_factor, sfs$sample_id)
smp <- smp %>% filter(state %in% c("ESC", "EpiLC", "EpiSC"), sample_id %in% names(sf)) %>% distinct(sample_id, .keep_all = TRUE)
cat("Fig3A samples:", paste(names(table(smp$state)), table(smp$state), collapse = "; "), "\n")
csvA <- file.path(OUT, "fig3A_sample_profiles_linear.csv")
spA <- if (Sys.getenv("FIG3_REUSE") == "1" && file.exists(csvA)) read_csv(csvA, show_col_types = FALSE) else sample_profiles_for(smp %>% select(sample_id, state, bw_path), sf = sf)
write_csv(spA, csvA)
profA <- ci_summary(spA, "state") %>% mutate(state = factor(state, c("ESC", "EpiLC", "EpiSC")))
stA <- micropeak_stats(spA, "state")
write_csv(profA, file.path(OUT, "fig3A_state_profiles_linear.csv")); write_csv(stA$kw, file.path(OUT, "fig3A_kw_linear.csv")); write_csv(stA$means, file.path(OUT, "fig3A_micropeak_means_linear.csv"))
pA <- plot_profiles(profA, stA, "state", state_colors, "ESC", "Fig3A_linear", plot_title = "Chromatin accessibility ATAC-seq (ESC/EpiLC/EpiSC), \u00b12 kb around epiblast marker peaks", legend_title = "Cell type")

## ---------------- Fig. 3C: PRJNA926890 WT / Tet_KO / DNMT_KO (all days, as section 16.3) ----------------
mc <- read_csv(file.path(QC, "metadata_text_classification_full.csv"), show_col_types = FALSE)
extract_day <- function(x) { x <- tolower(x); dplyr::case_when(grepl("(^|[^a-z0-9])d[ _-]*1([^0-9]|$)|\\bday[ _-]*1\\b", x) ~ "D1", grepl("(^|[^a-z0-9])d[ _-]*2([^0-9]|$)|\\bday[ _-]*2\\b", x) ~ "D2", TRUE ~ NA_character_) }
mp <- mc %>% filter(study_accession == "PRJNA926890", bw_exists, inferred_state %in% c("EpiSC", "EpiLC", "ESC")) %>%
  mutate(mutant_type = case_when(grepl("tet", mutant_label, ignore.case = TRUE) ~ "Tet_KO", grepl("dnmt", mutant_label, ignore.case = TRUE) ~ "DNMT_KO", has_wt_keyword & !has_mut_keyword ~ "WT", TRUE ~ "Other"),
         day = dplyr::coalesce(extract_day(sample_title), extract_day(sample_id)), bw_path = fix_path(bw_path)) %>% filter(mutant_type %in% c("WT", "Tet_KO", "DNMT_KO"))
cat("Fig3C samples:", paste(names(table(mp$mutant_type)), table(mp$mutant_type), collapse = "; "), "\n")
csvC <- file.path(OUT, "fig3C_sample_profiles_linear.csv")
spC <- if (Sys.getenv("FIG3_REUSE") == "1" && file.exists(csvC)) read_csv(csvC, show_col_types = FALSE) else sample_profiles_for(mp %>% select(sample_id, mutant_type, day, bw_path), sf = NULL)
write_csv(spC, csvC)
profC <- ci_summary(spC, "mutant_type") %>% mutate(mutant_type = factor(mutant_type, c("WT", "Tet_KO", "DNMT_KO")))
stC <- micropeak_stats(spC, "mutant_type")
write_csv(profC, file.path(OUT, "fig3C_condition_profiles_linear.csv")); write_csv(stC$kw, file.path(OUT, "fig3C_kw_linear.csv")); write_csv(stC$means, file.path(OUT, "fig3C_micropeak_means_linear.csv"))
pC <- plot_profiles(profC, stC, "mutant_type", cond_colors, NULL, "Fig3C_linear", plot_title = "Chromatin accessibility ATAC-seq (EpiLC), \u00b12 kb around epiblast marker peaks", legend_title = "Condition")   # % = highest vs lowest group, as in the original panel
print(stA$kw); print(stA$means); print(stC$kw); print(stC$means)
cat("DONE\n")
