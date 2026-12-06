suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

ROOT_DIR <- normalizePath('.', mustWork = TRUE)
RESULTS_DIR <- file.path(ROOT_DIR, 'results', 'C3_lineage_trajectory_main_figure')
FIGURES_DIR <- file.path(RESULTS_DIR, 'figures')
TABLES_DIR <- file.path(RESULTS_DIR, 'tables')
dir.create(FIGURES_DIR, recursive = TRUE, showWarnings = FALSE)

lineage_cols <- c(
  'Cardiomyocyte' = '#f9766e',
  'Endothelial' = '#00bfc4'
)

range_summary <- function(df, value_col) {
  vals <- df[[value_col]]
  tibble(
    n = sum(!is.na(vals)),
    mean = mean(vals, na.rm = TRUE),
    ymin = min(vals, na.rm = TRUE),
    ymax = max(vals, na.rm = TRUE)
  )
}

ec_tbl <- readr::read_csv(file.path(TABLES_DIR, 'ec_related_c3_peak_region_trajectories.csv'), show_col_types = FALSE)
mes_tbl <- readr::read_csv(file.path(TABLES_DIR, 'mesoderm_related_c3_peak_region_trajectories.csv'), show_col_types = FALSE)

keep_regions <- c(
  'Nfatc1 | chr18:80624873-80625770',
  'Aplnr peak 2 | chr2:85135748-85136685',
  'Rasgrp3 | chr17:75464938-75465788',
  'Mesp1 peak 2 | chr7:79789070-79789932',
  'Mixl1 | chr1:180696875-180697652',
  'Sp5 peak 1 | chr2:70474570-70475352'
)

plot_tbl <- bind_rows(ec_tbl, mes_tbl) %>%
  filter(region_label %in% keep_regions) %>%
  mutate(
    region_label = factor(region_label, levels = keep_regions),
    lineage = factor(lineage, levels = c('Cardiomyocyte', 'Endothelial'))
  )

stage_tbl <- plot_tbl %>%
  group_by(region_label, lineage, aligned_stage, aligned_label) %>%
  group_modify(~range_summary(.x, 'signal_norm')) %>%
  ungroup() %>%
  rename(mean_norm = mean)

facet_labels <- c(
  'Nfatc1 | chr18:80624873-80625770' = "italic('Nfatc1')~' | chr18:80624873-80625770'",
  'Aplnr peak 2 | chr2:85135748-85136685' = "italic('Aplnr')~' | chr2:85135748-85136685'",
  'Rasgrp3 | chr17:75464938-75465788' = "italic('Rasgrp3')~' | chr17:75464938-75465788'",
  'Mesp1 peak 2 | chr7:79789070-79789932' = "italic('Mesp1')~' | chr7:79789070-79789932'",
  'Mixl1 | chr1:180696875-180697652' = "italic('Mixl1')~' | chr1:180696875-180697652'",
  'Sp5 peak 1 | chr2:70474570-70475352' = "italic('Sp5')~' | chr2:70474570-70475352'"
)

p <- ggplot(plot_tbl, aes(x = aligned_stage, y = signal_norm, color = lineage, group = interaction(lineage, replicate))) +
  geom_line(linewidth = 0.4, alpha = 0.38) +
  geom_point(size = 1.0, alpha = 0.55) +
  geom_linerange(
    data = stage_tbl %>% filter(n > 1),
    aes(x = aligned_stage, ymin = ymin, ymax = ymax, color = lineage),
    linewidth = 0.85,
    alpha = 0.18,
    inherit.aes = FALSE
  ) +
  geom_line(
    data = stage_tbl,
    aes(x = aligned_stage, y = mean_norm, color = lineage, group = lineage),
    linewidth = 1.0,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = stage_tbl,
    aes(x = aligned_stage, y = mean_norm, color = lineage),
    size = 1.8,
    inherit.aes = FALSE
  ) +
  facet_wrap(~region_label, ncol = 2, labeller = as_labeller(facet_labels, label_parsed)) +
  scale_color_manual(values = lineage_cols) +
  scale_x_continuous(
    breaks = c(0, 1, 2),
    labels = c('CM D0\nEC ES', 'CM D3\nEC HE1', 'CM D6\nEC HE2')
  ) +
  labs(x = NULL, y = 'Normalized accessibility') +
  theme_classic(base_size = 8.2) +
  theme(
    text = element_text(family = 'Arial'),
    axis.title.y = element_text(size = 8),
    axis.text.x = element_text(size = 6.7, lineheight = 0.88),
    axis.text.y = element_text(size = 6.8),
    strip.text = element_text(size = 8.2),
    legend.position = 'top',
    legend.title = element_blank(),
    legend.text = element_text(size = 7),
    panel.spacing = unit(0.9, 'lines')
  )

out_png <- file.path(FIGURES_DIR, 'selected_ec_mesoderm_peak_trajectories_2x3.png')
out_pdf <- file.path(FIGURES_DIR, 'selected_ec_mesoderm_peak_trajectories_2x3.pdf')

ggsave(out_png, p, width = 5.8, height = 7.8, dpi = 400)
status <- suppressWarnings(system2("sips", c("-s", "format", "pdf", out_png, "--out", out_pdf)))
if (!identical(status, 0L)) {
  warning("PNG-to-PDF conversion failed; PNG output is still available at: ", out_png)
}

cat(out_png, '\n', out_pdf, '\n', sep = '')
