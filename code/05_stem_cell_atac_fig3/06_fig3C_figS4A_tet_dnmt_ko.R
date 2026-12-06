#!/usr/bin/env Rscript
# ============================================================================
# Standalone PRJNA926890 Analysis: Chromatin Modifier Mutants (Tet KO, DNMT)
# ============================================================================
# This script runs the full PRJNA926890 analysis independently without 
# requiring the full notebook to be knitted.
# Usage: source("prjna926890_analysis.R") or Rscript prjna926890_analysis.R

# Setup =====================================================================
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
renv::activate()

# Load required packages
cran_pkgs <- c(
  "tidyverse", "magrittr", "ggplot2", "patchwork", "scales", "rstatix",
  "matrixStats", "ggrepel", "glue", "stringr", "ggbeeswarm"
)
bioc_pkgs <- c(
  "GenomicRanges", "rtracklayer", "Signac", "ChIPpeakAnno", "Gviz",
  "TxDb.Mmusculus.UCSC.mm10.knownGene", "org.Mm.eg.db"
)

for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg, ask = FALSE, update = FALSE)
}

suppressMessages({
  library(tidyverse)
  library(magrittr)
  library(GenomicRanges)
  library(rtracklayer)
  library(Signac)
  library(ChIPpeakAnno)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(rstatix)
  library(matrixStats)
  library(ggrepel)
  library(glue)
  library(stringr)
  library(ggbeeswarm)
})

set.seed(42)

# Configuration =============================================================
DATA_DIR <- file.path("..", "data")
RESULTS_DIR <- file.path("..", "results")
METADATA_FILE <- file.path("..", "ATAC_bigwig_metadata_curated.csv")
MARKER_RAW_FILE <- file.path(RESULTS_DIR, "Epiblast_clusters_marker_peaks_annotated_reg.tsv")

OUT_ROOT <- file.path(RESULTS_DIR, "WT_text_steady_and_studywise_meta")
OUT_PRJNA <- file.path(OUT_ROOT, "PRJNA926890_analysis")
OUT_PRJNA_PLOTS <- file.path(OUT_PRJNA, "plots")
OUT_PRJNA_TABLES <- file.path(OUT_PRJNA, "tables")

for (d in c(OUT_ROOT, OUT_PRJNA, OUT_PRJNA_PLOTS, OUT_PRJNA_TABLES)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

marker_log2fc_cutoff <- 0.5
marker_padj_cutoff <- 0.05
half_width_bp <- 250
profile_window_bp <- 2000
fdr_cutoff <- 0.05
min_abs_log2fc <- 0.20

theme_pub <- function() {
  theme_classic(base_size = 12) +
    theme(
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      strip.text = element_text(face = "bold"),
      legend.title = element_text(face = "bold")
    )
}

# Helper Functions ==========================================================
clean_str <- function(x) {
  x <- ifelse(is.na(x), "", x)
  gsub("\\s+", " ", trimws(x))
}

parse_bool_flag <- function(x) {
  x <- tolower(clean_str(as.character(x)))
  dplyr::case_when(
    x %in% c("true", "t", "yes", "y", "1") ~ TRUE,
    x %in% c("false", "f", "no", "n", "0", "") ~ FALSE,
    TRUE ~ FALSE
  )
}

sanitize_numeric_matrix <- function(mat) {
  mat <- as.matrix(mat)
  storage.mode(mat) <- "double"
  mat[!is.finite(mat)] <- NA_real_
  mat
}

parse_first_gene <- function(x) {
  y <- strsplit(ifelse(is.na(x), "", x), "[,;|/ ]+")
  vapply(y, function(xx) {
    xx <- xx[nzchar(xx)]
    if (length(xx) == 0) NA_character_ else xx[1]
  }, character(1))
}

parse_time_hours <- function(txt) {
  txt <- tolower(txt)
  # explicit hour tokens
  h <- stringr::str_match(txt, "(\\d+(?:\\.\\d+)?)\\s*(h|hr|hrs|hour|hours)\\b")
  if (!is.na(h[1,2])) return(as.numeric(h[1,2]))
  # day tokens: day2, d2, day 2
  d <- stringr::str_match(txt, "(?:\\bday\\s*|\\bd)(\\d+(?:\\.\\d+)?)\\b")
  if (!is.na(d[1,2])) return(as.numeric(d[1,2]) * 24)
  NA_real_
}

extract_mutant_label <- function(txt) {
  txt <- tolower(txt)
  labs <- c(
    stringr::str_extract(txt, "[a-z0-9/_-]*dko[a-z0-9/_-]*"),
    stringr::str_extract(txt, "[a-z0-9/_-]*cko[a-z0-9/_-]*"),
    stringr::str_extract(txt, "[a-z0-9/_-]*ko[0-9a-z/_-]*"),
    stringr::str_extract(txt, "[a-z0-9/_-]*mut[a-z0-9/_-]*")
  )
  labs <- labs[!is.na(labs) & nzchar(labs)]
  if (length(labs) == 0) return(NA_character_)
  labs[1]
}

extract_treatment_label <- function(txt) {
  txt <- tolower(txt)
  trt_dict <- c("dox", "nodox", "dmso", "vehicle", "chir", "bmp", "ra", "tgf", "activin", "vegf", "ifn", "serum")
  hit <- trt_dict[stringr::str_detect(txt, paste0("\\b", trt_dict, "\\b"))]
  if (length(hit) == 0) return(NA_character_)
  paste(unique(hit), collapse = "+")
}

infer_state_from_text <- function(txt, ai_cell_state) {
  t <- tolower(txt)
  out <- dplyr::case_when(
    stringr::str_detect(t, "\\bepisc\\b|epiblast stem") ~ "EpiSC",
    stringr::str_detect(t, "\\bepilc\\b|epiblast-like|epiblast like") ~ "EpiLC",
    stringr::str_detect(t, "\\besc\\b|embryonic stem") ~ "ESC",
    TRUE ~ NA_character_
  )

  ifelse(
    is.na(out),
    dplyr::case_when(
      stringr::str_detect(tolower(ai_cell_state), "episc") ~ "EpiSC",
      stringr::str_detect(tolower(ai_cell_state), "epilc|epiblast-like") ~ "EpiLC",
      stringr::str_detect(tolower(ai_cell_state), "esc") ~ "ESC",
      TRUE ~ ai_cell_state
    ),
    out
  )
}

make_profile_window <- function(gr, window_bp = 2000) {
  centers <- start(gr) + floor(width(gr) / 2)
  out <- GRanges(seqnames = seqnames(gr), ranges = IRanges(start = centers - window_bp, end = centers + window_bp), strand = strand(gr))
  mcols(out) <- mcols(gr)
  out
}

bw_mean_over_ranges <- function(bw_path, gr) {
  cov <- rtracklayer::import(bw_path, format = "BigWig", which = gr, as = "RleList")
  vals <- rep(NA_real_, length(gr))
  gr_chr <- as.character(seqnames(gr))
  cov_chr <- names(cov)

  map_df <- tibble(gr_chr = unique(gr_chr)) %>%
    mutate(mapped = case_when(
      gr_chr %in% cov_chr ~ gr_chr,
      paste0("chr", gr_chr) %in% cov_chr ~ paste0("chr", gr_chr),
      sub("^chr", "", gr_chr) %in% cov_chr ~ sub("^chr", "", gr_chr),
      TRUE ~ NA_character_
    ))

  mapped_all <- map_df$mapped[match(gr_chr, map_df$gr_chr)]
  valid_idx <- which(!is.na(mapped_all))

  if (length(valid_idx) > 0) {
    idx_by_chr <- split(valid_idx, mapped_all[valid_idx])
    for (chr in names(idx_by_chr)) {
      idx <- idx_by_chr[[chr]]
      v <- Views(cov[[chr]], start = start(gr[idx]), end = end(gr[idx]))
      vals[idx] <- viewMeans(v, na.rm = TRUE)
    }
  }

  vals[is.na(vals)] <- 0
  vals
}

# Load Data =================================================================
cat("Loading marker peaks and metadata...\n")
marker_raw <- read.delim(MARKER_RAW_FILE, sep = "\t", stringsAsFactors = FALSE)
marker_refiltered <- marker_raw %>%
  filter(avg_log2FC > marker_log2fc_cutoff, p_val_adj < marker_padj_cutoff)

meta <- readr::read_delim(METADATA_FILE, delim = ";", show_col_types = FALSE)
optional_meta_cols <- c(
  "ai_cell_state", "ai_diff_target", "ai_day", "ai_genotype", "ai_genes",
  "ai_treatments", "steady_state", "perturbation", "source_database"
)
for (nm in setdiff(optional_meta_cols, names(meta))) {
  meta[[nm]] <- NA_character_
}

meta <- meta %>%
  mutate(
    ai_cell_state = ifelse(is.na(ai_cell_state) | ai_cell_state == "", cell_state, ai_cell_state),
    ai_cell_state = clean_str(ai_cell_state),
    sample_title = clean_str(sample_title),
    experiment_title = clean_str(experiment_title),
    sample_id = ifelse(is.na(basename) | basename == "", tools::file_path_sans_ext(filename), basename),
    bw_path = file.path(DATA_DIR, "ESC_other", filename),
    bw_exists = file.exists(bw_path)
  )

# Load cached matrix
cat("Loading peak matrix...\n")
matrix_cache <- file.path(RESULTS_DIR, "qc", "matrix_and_metadata_refiltered_marker_peaks.rds")

if (!file.exists(matrix_cache)) {
  stop("Cached matrix not found at: ", matrix_cache, 
       "\nRun the exhaustive notebook first to build the matrix cache.")
}

cached <- readRDS(matrix_cache)
peak_matrix_raw <- sanitize_numeric_matrix(cached$peak_matrix_raw)
peak_matrix_norm <- sanitize_numeric_matrix(cached$peak_matrix_norm)
peak_annot <- cached$peak_annot
size_factor <- cached$size_factor

peak_matrix_norm[is.na(peak_matrix_norm)] <- 0
peak_matrix_norm[peak_matrix_norm < 0] <- 0

peak_annot <- peak_annot %>%
  mutate(
    cluster = as.character(cluster),
    primary_gene = ifelse(is.na(primary_gene) | primary_gene == "", parse_first_gene(closest_TSS), primary_gene)
  )

peak_regions_gr <- Signac::StringToGRanges(peak_annot$region, sep = c("-", "-"))
peak_regions_gr$peak_id <- peak_annot$peak_id
peak_regions_gr$cluster <- peak_annot$cluster

cat("Marker peaks loaded:", nrow(peak_annot), "\n")
cat("Peaks by cluster:\n")
print(table(peak_annot$cluster))

# PRJNA926890 Metadata Classification ====================================
cat("\nProcessing PRJNA926890 metadata...\n")

gene_tokens <- meta %>%
  transmute(tok = tolower(paste(ai_genes, ai_genotype))) %>%
  pull(tok) %>%
  paste(collapse = " ") %>%
  strsplit("[^a-z0-9]+") %>%
  unlist() %>%
  unique()

gene_tokens <- gene_tokens[nchar(gene_tokens) >= 3]
gene_tokens <- setdiff(gene_tokens, c("wt", "esc", "episc", "epilc", "mus", "atac", "seq", "rna", "chip", "none", "na"))

mut_pattern <- "(^|[^a-z])(dko|cko|ko|knockout|knock-out|mut|mutant|crispr|overexpression|oe)([^a-z]|$)|[a-z0-9]*ko[0-9a-z/_-]*"
trt_pattern <- "dox|nodox|dmso|vehicle|chir|bmp|ra|tgf|activin|vegf|ifn|serum|inhib|treat"
time_pattern <- "(\\d+(?:\\.\\d+)?)\\s*(h|hr|hrs|hour|hours)\\b|\\bday\\s*\\d+\\b|\\bd\\d+\\b"
diff_pattern <- "differentiat|transition|mesoderm|endoderm|nmp|cardiac|presomitic|somite|embryoid|\\beb\\b|hemato|endothelial"
wt_pattern <- "(^|[^a-z])(wt|wild type|wild-type)([^a-z]|$)"

meta_class <- meta %>%
  mutate(
    sample_text = tolower(sample_title),
    experiment_text = tolower(experiment_title),
    text_combo = paste(experiment_text, sample_text, sep = " | "),
    has_wt_in_sample = str_detect(sample_text, wt_pattern),
    has_wt_in_experiment = str_detect(experiment_text, wt_pattern),
    has_wt_keyword = has_wt_in_sample | has_wt_in_experiment,
    has_mut_in_sample = str_detect(sample_text, mut_pattern),
    has_mut_in_experiment = str_detect(experiment_text, mut_pattern),
    has_mut_keyword = has_mut_in_sample | has_mut_in_experiment,
    has_treatment_in_sample = str_detect(sample_text, trt_pattern),
    has_treatment_in_experiment = str_detect(experiment_text, trt_pattern),
    has_treatment_keyword = has_treatment_in_sample | has_treatment_in_experiment,
    has_time_in_sample = str_detect(sample_text, time_pattern),
    has_time_in_experiment = str_detect(experiment_text, time_pattern),
    has_time_keyword = has_time_in_sample | has_time_in_experiment,
    has_diff_in_sample = str_detect(sample_text, diff_pattern),
    has_diff_in_experiment = str_detect(experiment_text, diff_pattern),
    has_diff_keyword = has_diff_in_sample | has_diff_in_experiment,
    mutant_label = vapply(text_combo, extract_mutant_label, character(1)),
    treatment_label = vapply(text_combo, extract_treatment_label, character(1)),
    time_hours = vapply(text_combo, parse_time_hours, numeric(1)),
    inferred_state = infer_state_from_text(text_combo, ai_cell_state),
    inferred_state = ifelse(inferred_state %in% c("ESC", "EpiLC", "EpiSC"), inferred_state, ai_cell_state),
    inferred_state = ifelse(inferred_state %in% c("ESC", "EpiLC", "EpiSC"), inferred_state, NA_character_)
  )

# PRJNA926890 Subsetting ===================================================
prjna_id <- "PRJNA926890"
meta_prjna <- meta_class %>%
  filter(study_accession == prjna_id, bw_exists, inferred_state %in% c("EpiSC", "EpiLC", "ESC")) %>%
  mutate(
    # D1/D2 as EpiLC
    inferred_state = case_when(
      grepl("day[ _-]*1|d1", sample_title, ignore.case = TRUE) ~ "EpiLC",
      grepl("day[ _-]*2|d2", sample_title, ignore.case = TRUE) ~ "EpiLC",
      TRUE ~ inferred_state
    ),
    # Day extraction for plots
    day = case_when(
      grepl("day[ _-]*1|d1", sample_id, ignore.case = TRUE) ~ "D1",
      grepl("day[ _-]*2|d2", sample_id, ignore.case = TRUE) ~ "D2",
      TRUE ~ NA_character_
    ),
    mutant_type = case_when(
      grepl("tet", mutant_label, ignore.case = TRUE) ~ "Tet_KO",
      grepl("dnmt", mutant_label, ignore.case = TRUE) ~ "DNMT_KO",
      has_wt_keyword & !has_mut_keyword ~ "WT",
      TRUE ~ "Other"
    )
  ) %>%
  filter(mutant_type %in% c("WT", "Tet_KO", "DNMT_KO"))

prjna_ids <- intersect(meta_prjna$sample_id, rownames(peak_matrix_norm))
prjna_mat <- peak_matrix_norm[prjna_ids, , drop = FALSE]
meta_prjna <- meta_prjna %>% filter(sample_id %in% rownames(prjna_mat))

cat("PRJNA926890 samples:", nrow(meta_prjna), "\n")
print(table(meta_prjna$mutant_type, meta_prjna$inferred_state))

# Define feature regions for per-peak analysis
feature_recentered_prjna <- make_profile_window(peak_regions_gr, window_bp = profile_window_bp)
feature_recentered_prjna$cluster <- peak_annot$cluster
prjna_cluster_idx <- split(peak_annot$peak_id, peak_annot$cluster)

# Prepare helper function to check BigWig files
file.exists <- base::file.exists

# Coverage Profile Extraction Helper ======================================
build_cluster_condition_profile <- function(cluster_name) {
  idx <- which(feature_recentered_prjna$cluster == cluster_name)
  if (length(idx) == 0) return(list(profile = tibble(), sample = tibble()))
  
  gr <- feature_recentered_prjna[idx]
  st <- meta_prjna %>% filter(file.exists(bw_path))
  
  if (nrow(st) < 2) return(list(profile = tibble(), sample = tibble()))
  
  cvglists <- lapply(st$bw_path, function(p) {
    rtracklayer::import(p, format = "BigWig", which = gr, as = "RleList")
  })
  names(cvglists) <- st$sample_id
  sig <- ChIPpeakAnno::featureAlignedSignal(cvglists, gr, upstream = profile_window_bp, downstream = profile_window_bp)
  
  sample_profiles <- purrr::imap_dfr(sig, function(mat, sid) {
    tibble(
      sample_id = sid,
      position_bp = seq(-profile_window_bp, profile_window_bp, length.out = ncol(mat)),
      sample_mean_signal = colMeans(log2(mat + 1), na.rm = TRUE)
    )
  }) %>%
    left_join(st %>% select(sample_id, mutant_type, inferred_state, day), by = "sample_id")
  
  profile_cond <- sample_profiles %>%
    group_by(mutant_type, position_bp) %>%
    summarise(
      mean_signal = mean(sample_mean_signal, na.rm = TRUE),
      n_samples = dplyr::n_distinct(sample_id),
      sd_signal = sd(sample_mean_signal, na.rm = TRUE),
      se_signal = sd_signal / sqrt(pmax(n_samples, 1)),
      ci_mult = dplyr::if_else(n_samples > 1, qt(0.975, df = pmax(n_samples - 1, 1)), NA_real_),
      ci_low = dplyr::if_else(n_samples > 1, mean_signal - ci_mult * se_signal, mean_signal),
      ci_high = dplyr::if_else(n_samples > 1, mean_signal + ci_mult * se_signal, mean_signal),
      .groups = "drop"
    ) %>%
    mutate(cluster = cluster_name)
  
  sample_level <- sample_profiles %>%
    group_by(sample_id, mutant_type, inferred_state, day) %>%
    summarise(
      profile_mean_signal = mean(sample_mean_signal, na.rm = TRUE),
      micropeak_mean_signal = mean(sample_mean_signal[abs(position_bp) <= half_width_bp], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(cluster = cluster_name, micropeak_half_width_bp = half_width_bp)
  
  list(profile = profile_cond, sample = sample_level)
}

# Per-peak effects extraction =============================================
extract_per_peak_effects <- function(cluster_name) {
  idx <- which(feature_recentered_prjna$cluster == cluster_name)
  if (length(idx) == 0) return(tibble())
  gr <- feature_recentered_prjna[idx]
  peak_ids_cluster <- peak_annot$peak_id[peak_annot$cluster == cluster_name]
  
  st <- meta_prjna %>% filter(file.exists(bw_path))
  if (nrow(st) < 2) return(tibble())
  
  cvglists <- lapply(st$bw_path, function(p) {
    rtracklayer::import(p, format = "BigWig", which = gr, as = "RleList")
  })
  names(cvglists) <- st$sample_id
  sig <- ChIPpeakAnno::featureAlignedSignal(cvglists, gr, upstream = profile_window_bp, downstream = profile_window_bp)
  
  per_peak_effects <- purrr::imap_dfr(sig, function(mat, sid) {
    peak_window_idx <- abs(seq(-profile_window_bp, profile_window_bp, length.out = ncol(mat))) <= half_width_bp
    micropeak_means <- rowMeans(log2(mat[, peak_window_idx, drop = FALSE] + 1), na.rm = TRUE)
    
    tibble(
      sample_id = sid,
      peak_id = peak_ids_cluster,
      micropeak_signal = micropeak_means
    )
  }) %>%
    left_join(st %>% select(sample_id, mutant_type, inferred_state, day), by = "sample_id") %>%
    left_join(peak_annot %>% select(peak_id, primary_gene, cluster, region), by = "peak_id")
  
  per_peak_effects
}

# Per-peak coverage extraction ============================================
extract_per_peak_coverage <- function(cluster_name) {
  idx <- which(feature_recentered_prjna$cluster == cluster_name)
  if (length(idx) == 0) return(tibble())
  gr <- feature_recentered_prjna[idx]
  peak_ids_cluster <- peak_annot$peak_id[peak_annot$cluster == cluster_name]
  
  st <- meta_prjna %>% filter(file.exists(bw_path))
  if (nrow(st) < 2) return(tibble())
  
  cvglists <- lapply(st$bw_path, function(p) {
    rtracklayer::import(p, format = "BigWig", which = gr, as = "RleList")
  })
  names(cvglists) <- st$sample_id
  sig <- ChIPpeakAnno::featureAlignedSignal(cvglists, gr, upstream = profile_window_bp, downstream = profile_window_bp)
  
  per_peak_cov <- purrr::imap_dfr(sig, function(mat, sid) {
    purrr::imap_dfr(seq_len(nrow(mat)), function(peak_idx, .idx) {
      tibble(
        sample_id = sid,
        peak_id = peak_ids_cluster[peak_idx],
        position_bp = seq(-profile_window_bp, profile_window_bp, length.out = ncol(mat)),
        signal = log2(mat[peak_idx, ] + 1)
      )
    })
  }) %>%
    left_join(st %>% select(sample_id, mutant_type, inferred_state, day), by = "sample_id") %>%
    left_join(peak_annot %>% select(peak_id, primary_gene, cluster, region), by = "peak_id")
  
  per_peak_cov
}

# Build Coverage Profiles ==================================================
cat("\nBuilding coverage profiles...\n")
cov_build_prjna <- lapply(c("C2", "C3", "C4"), build_cluster_condition_profile)
cov_prjna <- bind_rows(lapply(cov_build_prjna, `[[`, "profile"))
cov_prjna_sample <- bind_rows(lapply(cov_build_prjna, `[[`, "sample"))

per_peak_prjna <- bind_rows(lapply(c("C2", "C3", "C4"), extract_per_peak_effects))
per_peak_cov_prjna <- bind_rows(lapply(c("C2", "C3", "C4"), extract_per_peak_coverage))

# Calculate pairwise stats ==================================================
cat("Calculating pairwise statistics...\n")
cov_prjna_stats <- cov_prjna_sample %>%
  filter(is.finite(micropeak_mean_signal), !is.na(mutant_type))

state_means_prjna <- cov_prjna_stats %>%
  group_by(cluster, mutant_type) %>%
  summarise(mean_signal = mean(micropeak_mean_signal, na.rm = TRUE), .groups = "drop")

pairwise_stats_prjna <- cov_prjna_stats %>%
  group_by(cluster) %>%
  group_modify(~{
    d <- .x
    st <- sort(unique(as.character(d$mutant_type)))
    if (length(st) < 2) return(tibble())
    cmb <- combn(st, 2, simplify = FALSE)
    bind_rows(lapply(cmb, function(cc) {
      x <- d$micropeak_mean_signal[d$mutant_type == cc[1]]
      y <- d$micropeak_mean_signal[d$mutant_type == cc[2]]
      wt <- suppressWarnings(wilcox.test(x, y, exact = FALSE))
      tibble(group1 = cc[1], group2 = cc[2], p = as.numeric(wt$p.value))
    }))
  }) %>%
  ungroup() %>%
  mutate(p_adj_bh = p.adjust(p, method = "BH")) %>%
  left_join(state_means_prjna %>% dplyr::rename(group1 = mutant_type, mean1 = mean_signal), by = c("cluster", "group1")) %>%
  left_join(state_means_prjna %>% dplyr::rename(group2 = mutant_type, mean2 = mean_signal), by = c("cluster", "group2")) %>%
  mutate(
    pct_diff_group1_vs_group2 = 100 * (mean1 - mean2) / pmax(abs(mean2), 1e-9),
    fold_change_group1_vs_group2 = (mean1 + 1e-9) / (mean2 + 1e-9),
    log2_fold_change_group1_vs_group2 = log2((mean1 + 1e-9) / (mean2 + 1e-9)),
    higher_state = ifelse(mean1 >= mean2, group1, group2),
    significant = p_adj_bh < fdr_cutoff
  )

# Aggregate Coverage Plot ===================================================
cat("Creating aggregate coverage plots...\n")
y_lim_max_prjna <- max(cov_prjna$ci_high, na.rm = TRUE) * 1.05
y_lim_max_prjna <- ifelse(is.finite(y_lim_max_prjna) && y_lim_max_prjna > 0, y_lim_max_prjna, 1)

p_cov_prjna <- ggplot(cov_prjna, aes(position_bp, mean_signal, color = mutant_type, fill = mutant_type)) +
  geom_rect(
    data = tibble(cluster = c("C2", "C3", "C4"), xmin = -half_width_bp, xmax = half_width_bp, ymin = -Inf, ymax = Inf),
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = "#F4D03F35",
    color = NA
  ) +
  geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.20, linewidth = 0, show.legend = FALSE) +
  geom_line(linewidth = 1.0) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35, color = "grey30") +
  facet_wrap(~cluster, scales = "fixed", ncol = 3) +
  scale_color_manual(values = c("WT" = "#4D4D4D", "Tet_KO" = "#E15759", "DNMT_KO" = "#59A14F"), drop = FALSE) +
  scale_fill_manual(values = c("WT" = "#4D4D4D", "Tet_KO" = "#E15759", "DNMT_KO" = "#59A14F"), drop = FALSE) +
  coord_cartesian(ylim = c(0, y_lim_max_prjna)) +
  theme_pub() +
  labs(
    title = "PRJNA926890: Coverage profiles around C2/C3/C4 marker peaks",
    subtitle = paste0(
      "Cluster-specific profiles (C2/C3/C4), ±2 kb around peak center | faint ribbon = 95% CI of the mean profile | ",
      "all inferential statistics use only the yellow center micropeak window (±", half_width_bp, " bp)"
    ),
    x = "Position from peak center (bp)",
    y = "Mean log2(signal + 1)",
    color = "Condition"
  )

ggsave(file.path(OUT_PRJNA_PLOTS, "aggregate_coverage_profiles.png"), p_cov_prjna, width = 10, height = 3.5, dpi = 550)
ggsave(file.path(OUT_PRJNA_PLOTS, "aggregate_coverage_profiles.svg"), p_cov_prjna, width = 10, height = 3.5)
print(p_cov_prjna)

# Peak-level Analysis ======================================================
cat("\nAnalyzing per-peak effects...\n")
interesting_genes <- c("Nfatc1", "Aplnr", "Mesp1")

key_gene_peaks <- per_peak_prjna %>%
  filter(primary_gene %in% interesting_genes) %>%
  distinct(peak_id, primary_gene, cluster)

peak_effects_key_genes <- per_peak_prjna %>%
  filter(primary_gene %in% interesting_genes) %>%
  group_by(peak_id, primary_gene, cluster, mutant_type) %>%
  summarise(
    mean_signal = mean(micropeak_signal, na.rm = TRUE),
    n = dplyr::n(),
    .groups = "drop"
  ) %>%
  tidyr::pivot_wider(names_from = mutant_type, values_from = mean_signal) %>%
  mutate(
    pct_change_TetKO_vs_WT = 100 * (Tet_KO - WT) / pmax(abs(WT), 1e-6),
    pct_change_DNMTKO_vs_WT = 100 * (DNMT_KO - WT) / pmax(abs(WT), 1e-6)
  ) %>%
  arrange(primary_gene, cluster, peak_id)

readr::write_csv(peak_effects_key_genes, file.path(OUT_PRJNA_TABLES, "key_gene_peaks_percent_change.csv"))

# All peaks analysis
all_peak_effects <- per_peak_prjna %>%
  group_by(peak_id, primary_gene, cluster, mutant_type) %>%
  summarise(mean_signal = mean(micropeak_signal, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = mutant_type, values_from = mean_signal, values_fill = 0) %>%
  mutate(
    pct_change_TetKO_vs_WT = 100 * (Tet_KO - WT) / pmax(abs(WT), 1e-6),
    pct_change_DNMTKO_vs_WT = 100 * (DNMT_KO - WT) / pmax(abs(WT), 1e-6)
  )

top_tet_up <- all_peak_effects %>% arrange(desc(pct_change_TetKO_vs_WT)) %>% slice_head(n = 10)
top_tet_down <- all_peak_effects %>% arrange(pct_change_TetKO_vs_WT) %>% slice_head(n = 10)
top_dnmt_up <- all_peak_effects %>% arrange(desc(pct_change_DNMTKO_vs_WT)) %>% slice_head(n = 10)
top_dnmt_down <- all_peak_effects %>% arrange(pct_change_DNMTKO_vs_WT) %>% slice_head(n = 10)

readr::write_csv(top_tet_up, file.path(OUT_PRJNA_TABLES, "top_10_TET_increased.csv"))
readr::write_csv(top_tet_down, file.path(OUT_PRJNA_TABLES, "top_10_TET_decreased.csv"))
readr::write_csv(top_dnmt_up, file.path(OUT_PRJNA_TABLES, "top_10_DNMT_increased.csv"))
readr::write_csv(top_dnmt_down, file.path(OUT_PRJNA_TABLES, "top_10_DNMT_decreased.csv"))
readr::write_csv(pairwise_stats_prjna, file.path(OUT_PRJNA_TABLES, "pairwise_statistics.csv"))

# Individual Peak Plots ====================================================
cat("Creating individual peak plots...\n")
peaks_to_plot <- c(
  key_gene_peaks$peak_id,
  top_tet_up$peak_id[1:3],
  top_tet_down$peak_id[1:3],
  top_dnmt_up$peak_id[1:3],
  top_dnmt_down$peak_id[1:3]
) %>% unique()

plot_individual_peak <- function(peak_id_sel) {
  peak_data <- per_peak_cov_prjna %>% filter(peak_id == peak_id_sel)
  if (nrow(peak_data) == 0) return(NULL)
  
  peak_summary <- peak_data %>%
    group_by(mutant_type, day, position_bp) %>%
    summarise(
      mean_signal = mean(signal, na.rm = TRUE),
      sd_signal = sd(signal, na.rm = TRUE),
      n_samples = dplyr::n_distinct(sample_id),
      se_signal = sd_signal / sqrt(pmax(n_samples, 1)),
      ci_mult = dplyr::if_else(n_samples > 1, qt(0.975, df = pmax(n_samples - 1, 1)), NA_real_),
      ci_low = mean_signal - ci_mult * se_signal,
      ci_high = mean_signal + ci_mult * se_signal,
      .groups = "drop"
    )

  peak_summary <- peak_summary %>%
    filter(!is.na(day), !is.na(mutant_type), is.finite(mean_signal))

  if (nrow(peak_summary) == 0) return(NULL)
  
  peak_info <- per_peak_cov_prjna %>% filter(peak_id == peak_id_sel) %>% dplyr::slice(1) %>%
    transmute(peak_id, primary_gene, cluster, region)
  
  y_max <- max(peak_summary$ci_high, na.rm = TRUE) * 1.05
  y_max <- ifelse(is.finite(y_max) && y_max > 0, y_max, 1)
  
  p <- ggplot(peak_summary, aes(position_bp, mean_signal, color = mutant_type, fill = mutant_type)) +
    geom_rect(
      data = tibble(day = unique(peak_summary$day), xmin = -half_width_bp, xmax = half_width_bp, ymin = -Inf, ymax = Inf),
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE,
      fill = "#F4D03F35",
      color = NA
    ) +
    geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.25, linewidth = 0, show.legend = FALSE) +
    geom_line(linewidth = 1.0) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35, color = "grey30") +
    facet_wrap(~day, ncol = 2) +
    scale_color_manual(values = c("WT" = "#4D4D4D", "Tet_KO" = "#E15759", "DNMT_KO" = "#59A14F"), drop = FALSE) +
    scale_fill_manual(values = c("WT" = "#4D4D4D", "Tet_KO" = "#E15759", "DNMT_KO" = "#59A14F"), drop = FALSE) +
    coord_cartesian(ylim = c(0, y_max)) +
    theme_pub() +
    labs(
      title = paste0(peak_info$primary_gene, " | ", peak_info$cluster, " | ", peak_info$region),
      x = "Position from peak center (bp)",
      y = "Mean log2(signal + 1)",
      color = "Condition",
      fill = "Condition"
    )
  
  p
}

peak_plots <- lapply(peaks_to_plot, plot_individual_peak)
peak_plots <- peak_plots[!sapply(peak_plots, is.null)]

if (length(peak_plots) > 0) {
  combined_plot <- wrap_plots(peak_plots, ncol = 3) &
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  
  n_plots <- length(peak_plots)
  height <- max(3 + ceiling(n_plots / 3) * 2.5, 9)
  
  ggsave(file.path(OUT_PRJNA_PLOTS, "individual_peak_plots.png"), combined_plot, width = 15, height = height, dpi = 550)
  ggsave(file.path(OUT_PRJNA_PLOTS, "individual_peak_plots.svg"), combined_plot, width = 15, height = height)
  
  print(combined_plot)
}

# Summary Report ===========================================================
cat("\n========== PRJNA926890 ANALYSIS SUMMARY ==========\n")
cat("Output directory:", OUT_PRJNA, "\n\n")
cat("Tables:\n")
cat("-", file.path(OUT_PRJNA_TABLES, "key_gene_peaks_percent_change.csv"), "\n")
cat("-", file.path(OUT_PRJNA_TABLES, "top_10_TET_increased.csv"), "\n")
cat("-", file.path(OUT_PRJNA_TABLES, "top_10_TET_decreased.csv"), "\n")
cat("-", file.path(OUT_PRJNA_TABLES, "top_10_DNMT_increased.csv"), "\n")
cat("-", file.path(OUT_PRJNA_TABLES, "top_10_DNMT_decreased.csv"), "\n")
cat("-", file.path(OUT_PRJNA_TABLES, "pairwise_statistics.csv"), "\n\n")

cat("Plots:\n")
cat("-", file.path(OUT_PRJNA_PLOTS, "aggregate_coverage_profiles.png"), "\n")
cat("-", file.path(OUT_PRJNA_PLOTS, "individual_peak_plots.png"), "\n\n")

cat("Key Gene Peaks with % Change vs WT:\n")
print(peak_effects_key_genes)

cat("\n\nPairwise Statistics (% difference in micropeak accessibility):\n")
print(pairwise_stats_prjna)

cat("\n\nTop 10 peaks increased in Tet_KO:\n")
print(top_tet_up %>% select(peak_id, primary_gene, cluster, WT, Tet_KO, pct_change_TetKO_vs_WT))

cat("\n\nTop 10 peaks decreased in Tet_KO:\n")
print(top_tet_down %>% select(peak_id, primary_gene, cluster, WT, Tet_KO, pct_change_TetKO_vs_WT))

cat("\n\nTop 10 peaks increased in DNMT_KO:\n")
print(top_dnmt_up %>% select(peak_id, primary_gene, cluster, WT, DNMT_KO, pct_change_DNMTKO_vs_WT))

cat("\n\nTop 10 peaks decreased in DNMT_KO:\n")
print(top_dnmt_down %>% select(peak_id, primary_gene, cluster, WT, DNMT_KO, pct_change_DNMTKO_vs_WT))

cat("\n===== Analysis Complete =====\n")
