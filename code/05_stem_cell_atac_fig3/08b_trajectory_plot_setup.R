options(stringsAsFactors = FALSE)

ROOT_DIR <- normalizePath(if (basename(getwd()) == "R_code") ".." else ".", mustWork = TRUE)
DATA_DIR <- file.path(ROOT_DIR, "data", "ESC_other")
MARKER_PEAKS_FILE <- file.path(ROOT_DIR, "results", "Epiblast_clusters_marker_peaks_annotated_reg_log2FC0.5.tsv")
RESULTS_DIR <- file.path(ROOT_DIR, "results", "C3_lineage_trajectory_main_figure")
FIGURES_DIR <- file.path(RESULTS_DIR, "figures")
TABLES_DIR <- file.path(RESULTS_DIR, "tables")
OBJECTS_DIR <- file.path(RESULTS_DIR, "objects")

for (d in c(RESULTS_DIR, FIGURES_DIR, TABLES_DIR, OBJECTS_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

cran_pkgs <- c("tidyverse", "readxl", "patchwork", "scales", "glue", "matrixStats", "svglite")
bioc_pkgs <- c(
  "ComplexHeatmap", "circlize", "GenomicRanges", "IRanges", "rtracklayer",
  "AnnotationDbi", "GenomicFeatures", "TxDb.Mmusculus.UCSC.mm10.knownGene", "org.Mm.eg.db"
)

missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran) > 0) install.packages(missing_cran, repos = "https://cloud.r-project.org")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc) > 0) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
  library(scales)
  library(glue)
  library(matrixStats)
  library(svglite)
  library(GenomicRanges)
  library(IRanges)
  library(rtracklayer)
  library(AnnotationDbi)
  library(GenomicFeatures)
})

txdb <- getNamespace("TxDb.Mmusculus.UCSC.mm10.knownGene")$TxDb.Mmusculus.UCSC.mm10.knownGene
orgdb <- getNamespace("org.Mm.eg.db")$org.Mm.eg.db

lineage_colors <- c(
  "Cardiomyocyte" = "#f9766e",
  "Endothelial" = "#00bfc4",
  "Endoderm" = "#7CAE00"
)
lineage_order <- c("Cardiomyocyte", "Endothelial", "Endoderm")

read_any_table <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    first_line <- readLines(path, n = 1, warn = FALSE)
    delim <- if (grepl(";", first_line) && !grepl(",", first_line)) ";" else ","
    return(readr::read_delim(path, delim = delim, show_col_types = FALSE, progress = FALSE))
  }
  if (ext %in% c("tsv", "txt")) {
    first_line <- readLines(path, n = 1, warn = FALSE)
    delim <- if (grepl("\t", first_line)) "\t" else if (grepl(";", first_line)) ";" else ","
    return(readr::read_delim(path, delim = delim, show_col_types = FALSE, progress = FALSE))
  }
  if (ext == "xlsx") return(readxl::read_xlsx(path))
  stop("Unsupported metadata format: ", path)
}

normalize_colnames <- function(x) {
  x %>% gsub("[^A-Za-z0-9]+", "_", .) %>% gsub("(^_|_$)", "", .) %>% tolower()
}

pick_exact <- function(df, exact_name) {
  cn <- normalize_colnames(names(df))
  if (exact_name %in% cn) names(df)[match(exact_name, cn)] else NA_character_
}

preferred_metadata_path <- file.path(ROOT_DIR, "ATAC_bigwig_metadata_curated.csv")
metadata_path <- preferred_metadata_path
metadata_raw <- read_any_table(metadata_path)
schema_tbl <- tibble(
  role = c("study", "study_title", "experiment_title", "sample_title", "cell_state", "perturbation", "file_name"),
  chosen_column = c(
    pick_exact(metadata_raw, "study_accession"),
    pick_exact(metadata_raw, "study_title"),
    pick_exact(metadata_raw, "experiment_title"),
    pick_exact(metadata_raw, "sample_title"),
    pick_exact(metadata_raw, "cell_state"),
    pick_exact(metadata_raw, "perturbation"),
    pick_exact(metadata_raw, "filename")
  )
)
metadata_tbl <- metadata_raw %>%
  transmute(
    study_accession = .data[[schema_tbl$chosen_column[schema_tbl$role == "study"]]],
    study_title = .data[[schema_tbl$chosen_column[schema_tbl$role == "study_title"]]],
    experiment_title = .data[[schema_tbl$chosen_column[schema_tbl$role == "experiment_title"]]],
    sample_title = .data[[schema_tbl$chosen_column[schema_tbl$role == "sample_title"]]],
    cell_state = .data[[schema_tbl$chosen_column[schema_tbl$role == "cell_state"]]],
    perturbation = .data[[schema_tbl$chosen_column[schema_tbl$role == "perturbation"]]],
    filename = .data[[schema_tbl$chosen_column[schema_tbl$role == "file_name"]]]
  )

sample_annotation <- readr::read_csv(file.path(TABLES_DIR, "sample_annotation.csv"), show_col_types = FALSE)
psm_annotation <- readr::read_csv(file.path(TABLES_DIR, "psm_sample_annotation.csv"), show_col_types = FALSE)
marker_peaks_all <- read.delim(MARKER_PEAKS_FILE, sep = "\t", stringsAsFactors = FALSE)

extract_primary_gene <- function(x) {
  xs <- strsplit(ifelse(is.na(x), "", x), "[,;|/ ]+")
  vapply(xs, function(y) {
    y <- y[nzchar(y)]
    if (length(y) == 0) NA_character_ else y[1]
  }, character(1))
}

harmonize_gene_symbols <- function(x) {
  x <- ifelse(is.na(x), "", x)
  out <- x

  ens_idx <- grepl("^ENSMUSG", out)
  if (any(ens_idx)) {
    ens_map <- AnnotationDbi::mapIds(
      orgdb,
      keys = unique(out[ens_idx]),
      column = "SYMBOL",
      keytype = "ENSEMBL",
      multiVals = "first"
    )
    out[ens_idx] <- ifelse(!is.na(ens_map[out[ens_idx]]) & nzchar(ens_map[out[ens_idx]]), unname(ens_map[out[ens_idx]]), out[ens_idx])
  }

  entrez_idx <- grepl("^[0-9]+$", out)
  if (any(entrez_idx)) {
    entrez_map <- AnnotationDbi::mapIds(
      orgdb,
      keys = unique(out[entrez_idx]),
      column = "SYMBOL",
      keytype = "ENTREZID",
      multiVals = "first"
    )
    out[entrez_idx] <- ifelse(!is.na(entrez_map[out[entrez_idx]]) & nzchar(entrez_map[out[entrez_idx]]), unname(entrez_map[out[entrez_idx]]), out[entrez_idx])
  }

  out[out == ""] <- NA_character_
  out
}

marker_peaks <- marker_peaks_all %>%
  dplyr::mutate(
    region = as.character(region),
    linked_gene = dplyr::coalesce(closest_TSS, extract_primary_gene(TSS_in_same_regulatory_region)),
    linked_gene = harmonize_gene_symbols(linked_gene)
  )

c3_tbl <- marker_peaks %>% dplyr::filter(cluster == "C3") %>% dplyr::mutate(peak_id = paste0("C3_", seq_len(dplyr::n())))
c2_tbl <- marker_peaks %>% dplyr::filter(cluster == "C2") %>% dplyr::mutate(peak_id = paste0("C2_", seq_len(dplyr::n())))

region_to_gr <- function(region_vec) Signac::StringToGRanges(region_vec, sep = c("-", "-"))
c3_gr <- region_to_gr(c3_tbl$region)
c2_gr <- region_to_gr(c2_tbl$region)

main_cache_path <- file.path(OBJECTS_DIR, "main_c3_c2_quant_cache.rds")
if (file.exists(main_cache_path)) list2env(readRDS(main_cache_path), envir = .GlobalEnv)
extra_cache_path <- file.path(OBJECTS_DIR, "extra_candidate_quant_cache.rds")
if (file.exists(extra_cache_path)) list2env(readRDS(extra_cache_path), envir = .GlobalEnv)
expanded_cache_path <- file.path(OBJECTS_DIR, "expanded_c3_quant_cache.rds")
if (file.exists(expanded_cache_path)) list2env(readRDS(expanded_cache_path), envir = .GlobalEnv)

gene_signal_tbl <- if (file.exists(file.path(OBJECTS_DIR, "signal_matrix_selected_genes.rds"))) readRDS(file.path(OBJECTS_DIR, "signal_matrix_selected_genes.rds")) else NULL
c3_long <- if (exists("c3_long", inherits = FALSE)) c3_long else if (file.exists(file.path(OBJECTS_DIR, "signal_matrix_C3_long.rds"))) readRDS(file.path(OBJECTS_DIR, "signal_matrix_C3_long.rds")) else NULL
c2_long <- if (exists("c2_long", inherits = FALSE)) c2_long else if (file.exists(file.path(OBJECTS_DIR, "signal_matrix_C2_long.rds"))) readRDS(file.path(OBJECTS_DIR, "signal_matrix_C2_long.rds")) else NULL

ec_core_peak_tbl <- if (file.exists(file.path(TABLES_DIR, "ec_core_c3_peak_regions.csv"))) readr::read_csv(file.path(TABLES_DIR, "ec_core_c3_peak_regions.csv"), show_col_types = FALSE) else NULL
mesoderm_core_peak_tbl <- if (file.exists(file.path(TABLES_DIR, "mesoderm_core_c3_peak_regions.csv"))) readr::read_csv(file.path(TABLES_DIR, "mesoderm_core_c3_peak_regions.csv"), show_col_types = FALSE) else NULL

range_summary <- function(df, value_col) {
  vals <- df[[value_col]]
  tibble(
    n = sum(!is.na(vals)),
    mean = mean(vals, na.rm = TRUE),
    ymin = min(vals, na.rm = TRUE),
    ymax = max(vals, na.rm = TRUE)
  )
}

cm_ec_axis_map <- tibble::tribble(
  ~lineage,         ~trajectory_stage, ~aligned_stage, ~aligned_label,
  "Cardiomyocyte",  "Day 0",           0,              "CM D0\nEC ES",
  "Cardiomyocyte",  "Day 3",           3,              "CM D3\nEC HE1",
  "Cardiomyocyte",  "Day 6",           6,              "CM D6\nEC HE2",
  "Endothelial",    "ES",              0,              "CM D0\nEC ES",
  "Endothelial",    "HE1",             3,              "CM D3\nEC HE1",
  "Endothelial",    "HE2",             6,              "CM D6\nEC HE2"
)

cm_ec_lineage_colors <- c("Cardiomyocyte" = "#f9766e", "Endothelial" = "#00bfc4")
cm_ec_lineage_labels <- c("Cardiomyocyte" = "CM", "Endothelial" = "EC")

if (exists("sample_scores", inherits = FALSE)) {
  cm_ec_sample_scores <- sample_scores %>%
    dplyr::filter(
      (lineage == "Cardiomyocyte" & stage_rank %in% c(0, 3, 6)) |
        (lineage == "Endothelial" & trajectory_stage %in% c("ES", "HE1", "HE2"))
    ) %>%
    dplyr::left_join(cm_ec_axis_map, by = c("lineage", "trajectory_stage")) %>%
    dplyr::filter(!is.na(aligned_stage))

  cm_ec_stage_scores <- cm_ec_sample_scores %>%
    dplyr::group_by(lineage, trajectory_stage, aligned_stage, aligned_label) %>%
    dplyr::group_modify(~range_summary(.x, "C3_norm")) %>%
    dplyr::ungroup()

  panelA <- ggplot() +
    geom_line(
      data = cm_ec_sample_scores,
      aes(x = aligned_stage, y = C3_norm, group = interaction(lineage, replicate), color = lineage),
      linewidth = 0.45,
      alpha = 0.35
    ) +
    geom_point(
      data = cm_ec_sample_scores,
      aes(x = aligned_stage, y = C3_norm, color = lineage),
      size = 1.4,
      alpha = 0.55
    ) +
    geom_linerange(
      data = cm_ec_stage_scores %>% dplyr::filter(n > 1),
      aes(x = aligned_stage, ymin = ymin, ymax = ymax, color = lineage),
      linewidth = 1.1,
      alpha = 0.22
    ) +
    geom_line(
      data = cm_ec_stage_scores,
      aes(x = aligned_stage, y = mean, group = lineage, color = lineage),
      linewidth = 1.45
    ) +
    geom_point(
      data = cm_ec_stage_scores,
      aes(x = aligned_stage, y = mean, color = lineage),
      size = 2.8
    ) +
    scale_color_manual(values = cm_ec_lineage_colors, labels = cm_ec_lineage_labels) +
    scale_x_continuous(
      breaks = c(0, 3, 6),
      labels = c("CM D0\nEC ES", "CM D3\nEC HE1", "CM D6\nEC HE2")
    ) +
    labs(
      title = "Panel A. C3 marker accessibility across CM and EC differentiation",
      subtitle = "All C3 marker peaks. Thin lines = replicates; thick line = stage mean; range bar = min-max across replicates",
      x = NULL,
      y = "Globally normalized mean C3 accessibility"
    ) +
    theme_classic(base_size = 13) +
    theme(legend.position = "top", axis.text.x = element_text(size = 10))
}

if (!is.null(gene_signal_tbl) && !is.null(c3_tbl)) {
  selected_gene_representation <- tibble(
    gene = c(
      "Nfatc1", "Notch1", "Aplnr", "Kdr", "Etv2", "Tal1", "Gata2", "Hey1",
      "Mesp1", "Mixl1", "Snai1", "Sp5", "Foxa2", "Sox17", "Otx2", "Tnnt2", "Nkx2-5"
    )
  ) %>%
    dplyr::left_join(
      c3_tbl %>%
        dplyr::count(linked_gene, name = "n_strict_c3_peaks") %>%
        dplyr::rename(gene = linked_gene),
      by = "gene"
    ) %>%
    dplyr::mutate(n_strict_c3_peaks = tidyr::replace_na(n_strict_c3_peaks, 0L))

  genes_panelB <- selected_gene_representation %>%
    dplyr::filter(n_strict_c3_peaks > 0) %>%
    dplyr::pull(gene)

  gene_cm_ec <- gene_signal_tbl %>%
    dplyr::filter(
      gene %in% genes_panelB,
      (lineage == "Cardiomyocyte" & stage_rank %in% c(0, 3, 6)) |
        (lineage == "Endothelial" & trajectory_stage %in% c("ES", "HE1", "HE2"))
    ) %>%
    dplyr::left_join(cm_ec_axis_map, by = c("lineage", "trajectory_stage")) %>%
    dplyr::filter(!is.na(aligned_stage))

  gene_stage_summary <- gene_cm_ec %>%
    dplyr::group_by(lineage, gene, trajectory_stage, aligned_stage, aligned_label) %>%
    dplyr::group_modify(~range_summary(.x, "signal_norm")) %>%
    dplyr::ungroup() %>%
    dplyr::rename(mean_signal = mean)

  panelB <- ggplot() +
    geom_line(
      data = gene_cm_ec,
      aes(x = aligned_stage, y = signal_norm, group = interaction(lineage, replicate), color = lineage),
      linewidth = 0.35,
      alpha = 0.30
    ) +
    geom_point(
      data = gene_cm_ec,
      aes(x = aligned_stage, y = signal_norm, color = lineage),
      size = 0.9,
      alpha = 0.45
    ) +
    geom_linerange(
      data = gene_stage_summary %>% dplyr::filter(n > 1),
      aes(x = aligned_stage, ymin = ymin, ymax = ymax, color = lineage),
      linewidth = 0.9,
      alpha = 0.22
    ) +
    geom_line(
      data = gene_stage_summary,
      aes(x = aligned_stage, y = mean_signal, group = lineage, color = lineage),
      linewidth = 1.1
    ) +
    geom_point(
      data = gene_stage_summary,
      aes(x = aligned_stage, y = mean_signal, color = lineage),
      size = 1.8
    ) +
    facet_wrap(~gene, ncol = 3, scales = "free_y") +
    scale_color_manual(values = cm_ec_lineage_colors, labels = cm_ec_lineage_labels) +
    scale_x_continuous(
      breaks = c(0, 3, 6),
      labels = c("CM D0\nEC ES", "CM D3\nEC HE1", "CM D6\nEC HE2")
    ) +
    labs(
      title = "Panel B. C3 marker peak regions linked to selected genes across CM and EC differentiation",
      subtitle = "Only exact C3 marker peak regions linked to these genes are summarized here; these are accessibility values over annotated C3 regions, not gene expression",
      x = NULL,
      y = "Mean normalized accessibility of linked C3 marker peak regions"
    ) +
    theme_classic(base_size = 11) +
    theme(legend.position = "top", strip.text = element_text(face = "bold"), axis.text.x = element_text(size = 9))
}

if (!is.null(c3_long) && !is.null(ec_core_peak_tbl)) {
  ec_related_signal_tbl <- c3_long %>%
    dplyr::left_join(sample_annotation %>% dplyr::select(file_name, lineage, trajectory_stage, stage_rank, replicate), by = "file_name") %>%
    dplyr::left_join(ec_core_peak_tbl %>% dplyr::select(peak_id, region, region_label, linked_gene), by = "peak_id") %>%
    dplyr::filter(
      !is.na(region),
      (lineage == "Cardiomyocyte" & stage_rank %in% c(0, 3, 6)) |
        (lineage == "Endothelial" & trajectory_stage %in% c("ES", "HE1", "HE2"))
    ) %>%
    dplyr::left_join(cm_ec_axis_map, by = c("lineage", "trajectory_stage")) %>%
    dplyr::filter(!is.na(aligned_stage)) %>%
    dplyr::group_by(file_name, lineage, trajectory_stage, aligned_stage, aligned_label, replicate) %>%
    dplyr::summarise(ec_related_mean = mean(signal_norm, na.rm = TRUE), .groups = "drop")

  ec_related_stage_tbl <- ec_related_signal_tbl %>%
    dplyr::group_by(lineage, trajectory_stage, aligned_stage, aligned_label) %>%
    dplyr::group_modify(~range_summary(.x, "ec_related_mean")) %>%
    dplyr::ungroup() %>%
    dplyr::rename(mean_signal = mean)

  p_ec_related <- ggplot(ec_related_signal_tbl, aes(x = aligned_stage, y = ec_related_mean, color = lineage, group = interaction(lineage, replicate))) +
    geom_line(linewidth = 0.45, alpha = 0.35) +
    geom_point(size = 1.2, alpha = 0.55) +
    geom_linerange(
      data = ec_related_stage_tbl %>% dplyr::filter(n > 1),
      aes(x = aligned_stage, ymin = ymin, ymax = ymax, color = lineage),
      linewidth = 0.95,
      alpha = 0.20,
      inherit.aes = FALSE
    ) +
    geom_line(
      data = ec_related_stage_tbl,
      aes(x = aligned_stage, y = mean_signal, group = lineage, color = lineage),
      linewidth = 1.4,
      inherit.aes = FALSE
    ) +
    geom_point(
      data = ec_related_stage_tbl,
      aes(x = aligned_stage, y = mean_signal, color = lineage),
      size = 2.2,
      inherit.aes = FALSE
    ) +
    scale_color_manual(values = cm_ec_lineage_colors, labels = cm_ec_lineage_labels) +
    scale_x_continuous(
      breaks = c(0, 3, 6),
      labels = c("CM D0\nEC ES", "CM D3\nEC HE1", "CM D6\nEC HE2")
    ) +
    labs(
      title = "EC-related C3 marker peaks across CM and EC differentiation",
      subtitle = "Regions linked to Nfatc1, Rasgrp3, and Aplnr peak 2; values are accessibility over C3 marker regions, not gene expression",
      x = NULL,
      y = "Mean normalized accessibility"
    ) +
    theme_classic(base_size = 11) +
    theme(legend.position = "top", axis.text.x = element_text(size = 9))

  ec_region_signal_tbl <- c3_long %>%
    dplyr::left_join(sample_annotation %>% dplyr::select(file_name, lineage, trajectory_stage, stage_rank, replicate), by = "file_name") %>%
    dplyr::left_join(ec_core_peak_tbl %>% dplyr::select(peak_id, region, region_label), by = "peak_id") %>%
    dplyr::filter(
      !is.na(region),
      (lineage == "Cardiomyocyte" & stage_rank %in% c(0, 3, 6)) |
        (lineage == "Endothelial" & trajectory_stage %in% c("ES", "HE1", "HE2"))
    ) %>%
    dplyr::left_join(cm_ec_axis_map, by = c("lineage", "trajectory_stage")) %>%
    dplyr::filter(!is.na(aligned_stage))

  ec_region_stage_tbl <- ec_region_signal_tbl %>%
    dplyr::group_by(region_label, lineage, trajectory_stage, aligned_stage, aligned_label) %>%
    dplyr::group_modify(~range_summary(.x, "signal_norm")) %>%
    dplyr::ungroup() %>%
    dplyr::rename(mean_signal = mean)

  ec_region_plot <- ggplot(ec_region_signal_tbl, aes(x = aligned_stage, y = signal_norm, color = lineage, group = interaction(lineage, replicate))) +
    geom_line(linewidth = 0.38, alpha = 0.32) +
    geom_point(size = 0.95, alpha = 0.48) +
    geom_linerange(
      data = ec_region_stage_tbl %>% dplyr::filter(n > 1),
      aes(x = aligned_stage, ymin = ymin, ymax = ymax, color = lineage),
      linewidth = 0.85,
      alpha = 0.18,
      inherit.aes = FALSE
    ) +
    geom_line(
      data = ec_region_stage_tbl,
      aes(x = aligned_stage, y = mean_signal, group = lineage, color = lineage),
      linewidth = 1.15,
      inherit.aes = FALSE
    ) +
    geom_point(
      data = ec_region_stage_tbl,
      aes(x = aligned_stage, y = mean_signal, color = lineage),
      size = 1.7,
      inherit.aes = FALSE
    ) +
    facet_wrap(~region_label, ncol = 2, scales = "free_y") +
    scale_color_manual(values = cm_ec_lineage_colors, labels = cm_ec_lineage_labels) +
    scale_x_continuous(
      breaks = c(0, 3, 6),
      labels = c("CM D0\nEC ES", "CM D3\nEC HE1", "CM D6\nEC HE2")
    ) +
    labs(
      title = "Individual EC-related C3 peak trajectories across CM and EC differentiation",
      subtitle = "Each facet is one exact C3 marker region; labels include genomic coordinates",
      x = NULL,
      y = "Normalized accessibility"
    ) +
    theme_classic(base_size = 10) +
    theme(legend.position = "top", strip.text = element_text(face = "bold", size = 8), axis.text.x = element_text(size = 8))
}

if (!is.null(c3_long) && !is.null(mesoderm_core_peak_tbl)) {
  mesoderm_related_signal_tbl <- c3_long %>%
    dplyr::left_join(sample_annotation %>% dplyr::select(file_name, lineage, trajectory_stage, stage_rank, replicate), by = "file_name") %>%
    dplyr::left_join(mesoderm_core_peak_tbl %>% dplyr::select(peak_id, region, region_label, linked_gene), by = "peak_id") %>%
    dplyr::filter(
      !is.na(region),
      (lineage == "Cardiomyocyte" & stage_rank %in% c(0, 3, 6)) |
        (lineage == "Endothelial" & trajectory_stage %in% c("ES", "HE1", "HE2"))
    ) %>%
    dplyr::left_join(cm_ec_axis_map, by = c("lineage", "trajectory_stage")) %>%
    dplyr::filter(!is.na(aligned_stage)) %>%
    dplyr::group_by(file_name, lineage, trajectory_stage, aligned_stage, aligned_label, replicate) %>%
    dplyr::summarise(mesoderm_related_mean = mean(signal_norm, na.rm = TRUE), .groups = "drop")

  mesoderm_related_stage_tbl <- mesoderm_related_signal_tbl %>%
    dplyr::group_by(lineage, trajectory_stage, aligned_stage, aligned_label) %>%
    dplyr::group_modify(~range_summary(.x, "mesoderm_related_mean")) %>%
    dplyr::ungroup() %>%
    dplyr::rename(mean_signal = mean)

  p_mesoderm_related <- ggplot(mesoderm_related_signal_tbl, aes(x = aligned_stage, y = mesoderm_related_mean, color = lineage, group = interaction(lineage, replicate))) +
    geom_line(linewidth = 0.45, alpha = 0.35) +
    geom_point(size = 1.2, alpha = 0.55) +
    geom_linerange(
      data = mesoderm_related_stage_tbl %>% dplyr::filter(n > 1),
      aes(x = aligned_stage, ymin = ymin, ymax = ymax, color = lineage),
      linewidth = 0.95,
      alpha = 0.20,
      inherit.aes = FALSE
    ) +
    geom_line(
      data = mesoderm_related_stage_tbl,
      aes(x = aligned_stage, y = mean_signal, group = lineage, color = lineage),
      linewidth = 1.4,
      inherit.aes = FALSE
    ) +
    geom_point(
      data = mesoderm_related_stage_tbl,
      aes(x = aligned_stage, y = mean_signal, color = lineage),
      size = 2.2,
      inherit.aes = FALSE
    ) +
    scale_color_manual(values = cm_ec_lineage_colors, labels = cm_ec_lineage_labels) +
    scale_x_continuous(
      breaks = c(0, 3, 6),
      labels = c("CM D0\nEC ES", "CM D3\nEC HE1", "CM D6\nEC HE2")
    ) +
    labs(
      title = "Mesoderm-related C3 marker peaks across CM and EC differentiation",
      subtitle = "Regions linked to Mesp1, Snai1, Mixl1, and Sp5; values are accessibility over C3 marker regions, not gene expression",
      x = NULL,
      y = "Mean normalized accessibility"
    ) +
    theme_classic(base_size = 11) +
    theme(legend.position = "top", axis.text.x = element_text(size = 9))

  mesoderm_region_signal_tbl <- c3_long %>%
    dplyr::left_join(sample_annotation %>% dplyr::select(file_name, lineage, trajectory_stage, stage_rank, replicate), by = "file_name") %>%
    dplyr::left_join(mesoderm_core_peak_tbl %>% dplyr::select(peak_id, region, region_label), by = "peak_id") %>%
    dplyr::filter(
      !is.na(region),
      (lineage == "Cardiomyocyte" & stage_rank %in% c(0, 3, 6)) |
        (lineage == "Endothelial" & trajectory_stage %in% c("ES", "HE1", "HE2"))
    ) %>%
    dplyr::left_join(cm_ec_axis_map, by = c("lineage", "trajectory_stage")) %>%
    dplyr::filter(!is.na(aligned_stage))

  mesoderm_region_stage_tbl <- mesoderm_region_signal_tbl %>%
    dplyr::group_by(region_label, lineage, trajectory_stage, aligned_stage, aligned_label) %>%
    dplyr::group_modify(~range_summary(.x, "signal_norm")) %>%
    dplyr::ungroup() %>%
    dplyr::rename(mean_signal = mean)

  mesoderm_region_plot <- ggplot(mesoderm_region_signal_tbl, aes(x = aligned_stage, y = signal_norm, color = lineage, group = interaction(lineage, replicate))) +
    geom_line(linewidth = 0.38, alpha = 0.32) +
    geom_point(size = 0.95, alpha = 0.48) +
    geom_linerange(
      data = mesoderm_region_stage_tbl %>% dplyr::filter(n > 1),
      aes(x = aligned_stage, ymin = ymin, ymax = ymax, color = lineage),
      linewidth = 0.85,
      alpha = 0.18,
      inherit.aes = FALSE
    ) +
    geom_line(
      data = mesoderm_region_stage_tbl,
      aes(x = aligned_stage, y = mean_signal, group = lineage, color = lineage),
      linewidth = 1.15,
      inherit.aes = FALSE
    ) +
    geom_point(
      data = mesoderm_region_stage_tbl,
      aes(x = aligned_stage, y = mean_signal, color = lineage),
      size = 1.7,
      inherit.aes = FALSE
    ) +
    facet_wrap(~region_label, ncol = 2, scales = "free_y") +
    scale_color_manual(values = cm_ec_lineage_colors, labels = cm_ec_lineage_labels) +
    scale_x_continuous(
      breaks = c(0, 3, 6),
      labels = c("CM D0\nEC ES", "CM D3\nEC HE1", "CM D6\nEC HE2")
    ) +
    labs(
      title = "Individual mesoderm-related C3 peak trajectories across CM and EC differentiation",
      subtitle = "Each facet is one exact C3 marker region; labels include genomic coordinates",
      x = NULL,
      y = "Normalized accessibility"
    ) +
    theme_classic(base_size = 10) +
    theme(legend.position = "top", strip.text = element_text(face = "bold", size = 8), axis.text.x = element_text(size = 8))
}

message("Manual setup loaded. Core cached data and main plot objects are now available for interactive resizing.")
