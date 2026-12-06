# EpiLineagePriming

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Data: figshare](https://img.shields.io/badge/data-10.6084%2Fm9.figshare.35219221-blue)](https://doi.org/10.6084/m9.figshare.35219221)
[![Raw data: ArrayExpress](https://img.shields.io/badge/raw%20data-E--MTAB--13802-blue)](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13802)
[![Browser](https://img.shields.io/badge/data%20browser-Hugging%20Face-ffcc4d)](https://huggingface.co/spaces/MiquelSendra/EpiLineagePriming)
[![bioRxiv](https://img.shields.io/badge/bioRxiv-2024.01.11.575188-b31b1b)](https://doi.org/10.1101/2024.01.11.575188)

Analysis code for

> **Epigenetic priming in the epiblast anticipates the early divergence of endothelial progenitors**
> Miquel Sendra, Katie McDole, Susana Temiño, Carlos Relaño, Daniel Jiménez-Carretero,
> Léo Guignard, Philipp J. Keller, Jorge N. Domínguez, Miguel Torres

Embryonic cell lineages begin to diverge around gastrulation, yet single-cell transcriptomes of the
pluripotent epiblast reveal no lineage-specific signatures. We profiled chromatin accessibility in
single nuclei of the pre-gastrulation mouse epiblast and identified clusters with selective opening
of regulatory regions associated with endoderm, ectoderm or mesoderm. Mesoderm-primed cells showed a
preferential vascular and cardiac signature, and their regulatory regions coincide with the enhancers
that EOMES and the SWI/SNF complex open at exit from pluripotency. Live imaging showed that
endothelial precursors diverge in migratory behaviour from other mesoderm shortly after gastrulation
onset.

This repository contains the code used to process the single-nucleus ATAC-seq data, integrate it with
public datasets, analyse the live-imaging tracks and generate the figures of the paper.

## Description of the repository

```
code/
├── 00_utils/                                  path handling (R, Python) and figure style
├── 01_snATACseq_processing/                   QC, LSI, clustering, label transfer (Fig. 1B,C)
├── 02_epiblast_chromatin_states_fig1_fig2/    epiblast clusters, marker peaks, motifs, GO (Figs. 1, 2)
├── 03_epiblast_transcriptome_figS1/           signature test on the gastrulation scRNA-seq atlas (fig. S1)
├── 04_multiome_validation_figS2/              validation in an independent multiome atlas (fig. S2)
├── 05_stem_cell_atac_fig3/                    ESC/EpiLC/EpiSC and differentiation ATAC-seq (Fig. 3, figs. S3–S4)
├── 06_eomes_swisnf_fig4/                      EOMES/SWI-SNF and MESP1 embryoid body datasets (Fig. 4, figs. S5–S6)
├── 07_live_imaging_fig5/                      migration parameters and mixed-effects models (Fig. 5)
└── 08_data_browser/                           export of the data for the interactive browser
browser/                                       static web browser (Hugging Face Space)
docs/
├── FIGURE_MAP.md                              script and source-data file behind every figure panel
└── DATA.md                                    data sources and expected folder layout
envs/                                          conda environment, R packages, software versions
```

Scripts in each folder are numbered in the order in which they are run.
[`docs/FIGURE_MAP.md`](docs/FIGURE_MAP.md) lists the script that produces each panel.

## Installation

We recommend a dedicated conda environment for the Python scripts:

```bash
git clone https://github.com/MiquelSendra/EpiLineagePriming.git
cd EpiLineagePriming
conda env create -f envs/environment.yml
conda activate epilineagepriming
```

R scripts and notebooks require R ≥ 4.3 and the packages listed in `envs/install_R_packages.R`:

```bash
Rscript envs/install_R_packages.R
```

Package versions used in the paper are given in [`envs/SOFTWARE.md`](envs/SOFTWARE.md).

## Data

| Dataset | Location |
|---|---|
| Raw snATAC-seq reads | ArrayExpress [E-MTAB-13802](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13802) |
| Processed snATAC-seq (Seurat/Signac objects, fragments, cluster bigWigs) | figshare [10.6084/m9.figshare.35219221](https://doi.org/10.6084/m9.figshare.35219221) |
| Live-imaging data and tracking tables | figshare [10.6084/m9.figshare.35219221](https://doi.org/10.6084/m9.figshare.35219221) |
| Public datasets reanalysed | accessions in [`docs/DATA.md`](docs/DATA.md) and data S3 |

Download the data into one folder and point the scripts to it:

```bash
export EPIPRIME_ROOT=/path/to/EpiLineagePriming_data
```

The expected layout of that folder is described in [`docs/DATA.md`](docs/DATA.md).

## Usage

All scripts are run from the repository root. For example, to reproduce the validation in the
independent multiome atlas (fig. S2):

```bash
Rscript code/04_multiome_validation_figS2/01_extract_yang_atlas.R
python  code/04_multiome_validation_figS2/02_peak_recovery_and_sets.py
Rscript code/04_multiome_validation_figS2/03_recluster_E65_epiblast.R
python  code/04_multiome_validation_figS2/04_draw_matched_random_sets.py
Rscript code/04_multiome_validation_figS2/05_count_sets_and_null.R
python  code/04_multiome_validation_figS2/06_scores_dispersion_chromvar.py
python  code/04_multiome_validation_figS2/07_plot_figS2_panels.py
```

and the live-imaging analysis (Fig. 5):

```bash
Rscript -e 'rmarkdown::render("code/07_live_imaging_fig5/01_track_parameters_and_lmm.Rmd")'
python  code/07_live_imaging_fig5/02_founder_positions_tests.py
python  code/07_live_imaging_fig5/03_plot_fig5_panels.py
```

Each script states its inputs and outputs in its header. Tables are written to
`$EPIPRIME_ROOT/results/` and figures to `$EPIPRIME_ROOT/figures/`.

## Interactive data browser

Explore the data at **<https://huggingface.co/spaces/MiquelSendra/EpiLineagePriming>**: cluster
UMAPs, accessibility of any of the 275,661 epiblast peaks per nucleus, chromVAR motif activity,
a genome browser of the cluster pseudobulks and the 3D live-imaging tracks. The browser is a static
page (`browser/`) that reads compact files from the
[Hugging Face dataset](https://huggingface.co/datasets/MiquelSendra/EpiLineagePriming), which also
hosts the processed Seurat/Signac objects; they are built by `code/08_data_browser/`.

## Previous version

The code accompanying the 2024 bioRxiv preprint, including the clonal analyses later published in
Sendra et al. (*Dev. Cell* 2025), is available in the
[`biorxiv-2024`](https://github.com/MiquelSendra/EpiLineagePriming/tree/biorxiv-2024) branch.

## Citation

If you use this code or data, please cite the article (see [`CITATION.cff`](CITATION.cff)).

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE).

## Contact

Miquel Sendra (miquel.SENDRA-ORTOLA@univ-amu.fr) · Miguel Torres (mtorres@cnic.es)
