# Fig. 2A / data S1 (sheet GO_terms_Fig2A) — Gene Ontology overlap of C3-associated genes.
#
# The genes whose TSS lies in the same regulatory region as a C3 marker peak (column
# TSS_in_same_regulatory_region of the marker-peak table) are collected and submitted to the
# MSigDB "Investigate Gene Sets" overlap tool (https://www.gsea-msigdb.org/gsea/msigdb/),
# collection GO (10,771 gene sets), top 10 overlaps by FDR q. The tool reports a
# hypergeometric p value against its default universe (46,339 genes) and a Benjamini-Hochberg
# FDR q value. Its output is reproduced verbatim in data S1, sheet GO_terms_Fig2A.
#
# Input : <ROOT>/results/Epiblast_clusters_marker_peaks_annotated_reg.tsv
# Output: <ROOT>/results/GO/C3_regulatory_domain_genes.txt  (gene list to paste into MSigDB)
source(file.path("code", "00_utils", "paths.R"))
mk <- read.delim(p("results", "Epiblast_clusters_marker_peaks_annotated_reg.tsv"))
c3 <- mk[mk$cluster == "C3" & mk$avg_log2FC > 0, ]
genes <- unique(trimws(unlist(strsplit(as.character(c3$TSS_in_same_regulatory_region), "[,;]"))))
genes <- sort(genes[genes != "" & !is.na(genes)])
dir.create(p("results", "GO"), showWarnings = FALSE, recursive = TRUE)
writeLines(genes, p("results", "GO", "C3_regulatory_domain_genes.txt"))
cat(length(genes), "genes written (the published query used 129)\n")
