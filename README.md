# EpiLineagePriming

Code for **"Epigenetic priming in the epiblast anticipates the early divergence of endothelial
progenitors"** — Miquel Sendra, Katie McDole, Susana Temiño, Carlos Relaño, Daniel
Jiménez-Carretero, Léo Guignard, Philipp J. Keller, Jorge N. Domínguez, Miguel Torres.

> The code for the 2024 bioRxiv preprint (including the clonal analyses later published in
> Sendra et al., *Dev. Cell* 2025, and the unsupervised live-imaging behaviour classification) is
> preserved in the branch [`biorxiv-2024`](https://github.com/MiquelSendra/EpiLineagePriming/tree/biorxiv-2024).

## What the paper does

- **Single-nucleus ATAC-seq of 38 pooled pre-streak E6.5 mouse embryos** (7,283 nuclei; 5,573
  epiblast nuclei) reveals epiblast clusters with chromatin primed towards mesendoderm (C2),
  mesoderm (C3) and neuroectoderm (C4), although the epiblast transcriptome carries no lineage
  signature (fig. S1). The peaks and the C3/C4 states are recovered in an independent multiome
  atlas (fig. S2).
- **C3** carries mesoderm, vascular and heart regulatory elements, including endothelial/
  endocardial regulators (*Nfatc1*, *Notch1*, *Aplnr*, *Rasgrp3*) (Fig. 2).
- Public **bulk ATAC-seq** of ESC, EpiLC, EpiSC and differentiation series shows how these
  elements behave *in vitro* (Fig. 3).
- C3 elements coincide with the enhancers that **EOMES and SWI/SNF** open de novo at exit from
  pluripotency, and are the MESP1-responsive subset (Fig. 4).
- **Live imaging** shows that endothelial-fated progenitors diverge in migratory behaviour from
  cardiomyocyte-fated progenitors before mesoderm epithelialization (Fig. 5).

## Repository layout

```
code/
  00_utils/                               paths (R/Python) and the shared figure style
  01_snATACseq_processing/                QC, integration, label transfer, global clusters
  02_epiblast_chromatin_states_fig1_fig2/ epiblast clusters, marker peaks, motifs, tracks, QC
  03_epiblast_transcriptome_figS1/        null-calibrated signature test on the scRNA-seq atlas
  04_multiome_validation_figS2/           validation in the Yang et al. multiome atlas
  05_stem_cell_atac_fig3/                 public ESC/EpiLC/EpiSC and differentiation ATAC-seq
  06_eomes_swisnf_fig4/                   integration with EOMES/SWI-SNF and MESP1 datasets
  07_live_imaging_fig5/                   migration parameters, mixed models, founder positions
docs/
  FIGURE_MAP.md   every figure panel → script → source data file
  DATA.md         where each input comes from and the expected data-root layout
envs/             software versions, Python requirements, R lock file (live imaging)
```

Scripts inside each folder are numbered in the order they run. **[docs/FIGURE_MAP.md](docs/FIGURE_MAP.md)**
gives the script behind every panel.

## Data

Nothing large is stored here. See **[docs/DATA.md](docs/DATA.md)**.

| | |
|---|---|
| Raw snATAC-seq | ArrayExpress **E-MTAB-13802** |
| Processed Seurat objects (all nuclei, epiblast), fragments, cluster bigWigs, live-imaging data | figshare **[10.6084/m9.figshare.35219221](https://doi.org/10.6084/m9.figshare.35219221)** |
| Public datasets reanalysed | listed with accessions in docs/DATA.md and data S3 |

## Running

```bash
git clone https://github.com/MiquelSendra/EpiLineagePriming.git
cd EpiLineagePriming
export EPIPRIME_REPO=$PWD
export EPIPRIME_ROOT=/path/to/data_root        # layout in docs/DATA.md

pip install -r envs/python-requirements.txt
# R: Signac/Seurat, chromVAR, UCell, celltrackR, lme4/lmerTest — versions in envs/SOFTWARE.md

python code/04_multiome_validation_figS2/02_peak_recovery_and_sets.py   # example
Rscript code/04_multiome_validation_figS2/03_recluster_E65_epiblast.R
```

Run every script from the repository root. Each script states its inputs, outputs and the
published numbers it should reproduce in its header.

## Status of the code

- Scripts written during the analysis are kept close to their original form so the published
  numbers can be traced; absolute paths were replaced by `EPIPRIME_ROOT`.
- Files whose header says **PROVENANCE** were extracted from an interactive analysis session
  (cells concatenated in run order). They document exactly what produced the panel but have not
  yet been re-run from a clean checkout.
- `07_live_imaging_fig5/LinearMixModel_UnivDJC_nowarn_v2.R` reproduces the published mixed-model
  table (`KM1_lmm_results_ns5.csv` on figshare) to within 1e-4 in every coefficient and
  confidence limit; `02_founder_positions_tests.py` and `03_plot_fig5_panels.py` reproduce data S9
  exactly from the deposited tracking tables.
- The Gene Ontology overlap of Fig. 2A was run on the MSigDB web tool; `09_go_overlap_C3_genes.R`
  writes the gene list that was submitted.

## Interactive browser

The data browser for the preprint is at <https://bioinfo.cnic.es/EpiLineagePriming/>. A browser
for this version of the paper is in preparation.

## Citation

See [CITATION.cff](CITATION.cff). Code released under the MIT licence.
