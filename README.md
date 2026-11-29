# Temporal Transcriptomic Atlas of Trilineage Differentiation in hUC-MSCs

Analysis code for the study:

> **A temporal transcriptomic atlas of trilineage differentiation in umbilical cord mesenchymal stromal cells reveals asynchronous, transient and convergent lineage programmes**

## Overview

This repository contains the R and Python scripts for cross-lineage temporal specificity analysis of time-matched RNA-seq profiles from human umbilical cord Wharton's jelly mesenchymal stromal cells (hUC-MSCs) induced towards adipogenic, osteogenic, and chondrogenic lineages across 4, 7, 14, and 21 days alongside same-day uninduced controls (84 libraries).

Upstream per-lineage responsive-set screening, temporal kinetics, and hub nomination were performed with our previously published **METI-FS** framework:

> Zhang Z, Ma T, Xu Y, Deng S, Xu C, Li J, Chen N, Qin M, Wang P. METI-FS: a multi-evidence temporal integration framework for biomarker discovery in small-sample time-series transcriptomics. *BMC Bioinformatics*. 2026;27:290. https://doi.org/10.1186/s12859-026-06588-9

The published METI-FS R implementation is publicly available at https://github.com/zhenzhensiat/METI-FS (archived at https://doi.org/10.5281/zenodo.20319754). To avoid duplicating published code, the within-lineage METI-FS implementation is not bundled here; this repository focuses on the cross-lineage temporal atlas, marker calendar, reference-gene evaluation, external cohort transfer, and manuscript figure generation:

1. **Quality control (`scripts/00_qc/`)**: computational screening of all 84 raw paired-end RNA-seq libraries (first 1,000,000 read pairs per library prior to rRNA depletion) against a 9-species Mollicutes (*Mycoplasma*/*Acholeplasma*) complete-genome reference panel with human 45S rRNA/mtDNA competitive decoys and rRNA/non-rRNA stratification.
2. **Shared-core characterization (`scripts/01_shared_core/`)**: cross-lineage overlap of METI-FS responsive pools, directional concordance (402 shared responsive genes; 344 same-direction core), GO/KEGG enrichment, and candidate statistics.
3. **Cross-lineage temporal atlas (`scripts/02_temporal_atlas/`)**: joint 84-library DESeq2 difference-in-differences (DiD) contrasts, onset and turnover tracking, five-layer temporal classification with seven-threshold sensitivity analysis, canonical marker onset and control drift, per-time-point resampling stability, early-window annotation, LMG variance budgeting, window-specific separable marker calendar, TF activity inference, and integration of within-lineage and cross-lineage analyses.
4. **Reference genes and composite panel (`scripts/03_references_and_panel/`)**: comparison-matched RT-qPCR reference gene screening, leave-one-time-point-out (LOTO) validation across six comparison frames, composite multi-gene lineage scoring (including matched-reference noise simulations), and export of atlas summary tables.
5. **External cohort validation (`scripts/04_external_validation/`)**: transfer of lineage signatures, composite panels, and reference-gene stability to public microarray and RNA-seq cohorts (`GSE80614`, `GSE52778`/airway, `GSE37521`, `GSE204847`, `GSE109503`, `GSE198481`).
6. **Manuscript and supplementary figures (`scripts/05_figures/`)**: reproducible generation of BMC-specification (170 mm width, CVD-safe palette) Figures 1-7 and all supplementary figures (`Fig. S1`-`Fig. S12`), including raw compensated `.fcs` flow cytometry gating and empirical histograms (`Fig. S1`).

## Repository Structure

```text
.
├── R/
│   ├── config.R                      # Shared paths, parameters, and palettes
│   ├── theme.R                       # General publication ggplot2 theme
│   ├── nature_style.R                # Unified BMC/SCRT design system (170 mm, CVD-safe palettes)
│   ├── cross_setup.R                 # Cross-lineage setup and precomputed summary loader
│   └── clean_xlsx.py                 # OpenXML workbook cleanup helper
├── scripts/
│   ├── 00_qc/                        # 84-library Mollicutes read screen and panel manifest (Python)
│   ├── 01_shared_core/               # Responsive-set overlap and shared core (4 scripts)
│   ├── 02_temporal_atlas/            # Joint model, layers, budget, calendar, TF inference (12 scripts)
│   ├── 03_references_and_panel/      # Matched references, LOTO, composite panel, tables (4 scripts)
│   ├── 04_external_validation/       # External microarray and RNA-seq transfer (4 scripts)
│   └── 05_figures/                   # Figures 1-7 and supplementary figures S1-S12 (9 R + 1 Python)
├── data/
│   └── README.md                     # Expected data directory schema and download guide
├── install_dependencies.R            # CRAN and Bioconductor dependency installer
├── run_all.R                         # Modular master execution script
├── session_info.txt                  # Reference R 4.5.2 session metadata
├── CITATION.cff                      # Machine-readable citation metadata
└── LICENSE                           # MIT License
```

## Software Requirements

- **R** (>= 4.5.0; analyses were executed on R 4.5.2)
- **Python 3** (standard library for `R/clean_xlsx.py` and `scripts/00_qc/screen_mycoplasma_84libs.py`; `numpy`, `Pillow`, and `PyMuPDF` for `scripts/05_figures/figS1_cell_characterisation.py`)
- Required CRAN and Bioconductor packages can be installed via:

```r
source("install_dependencies.R")
```

## Data Availability and Directory Setup

Raw RNA-seq reads are archived in the Genome Sequence Archive for Human (GSA-Human, CNCB-NGDC) under BioProject accession `PRJCA080818` and dataset accession `HRA022717` (https://ngdc.cncb.ac.cn/gsa-human; controlled access, released upon publication with reviewer access provided upon submission; see [`data/README.md`](data/README.md)). A permanent Zenodo snapshot of this repository is archived at https://doi.org/10.5281/zenodo.24575291. Expected directory layout, upstream METI-FS summary inputs, and external dataset preparation instructions are documented in [`data/README.md`](data/README.md).

Set `MSC_BASE_DIR` to the directory containing the per-lineage and external validation folders (defaults to `./data`):

```r
Sys.setenv(MSC_BASE_DIR = "/path/to/data_root")
```

## Reproducing the Analysis

Run the cross-lineage atlas and figure generation pipeline from the repository root:

```bash
MSC_BASE_DIR=/path/to/data_root Rscript run_all.R
```

The two Python steps are run separately:

```bash
# Fig. S1: flow cytometry gating/histograms from raw .fcs files and staining micrographs
python scripts/05_figures/figS1_cell_characterisation.py --fcs-source /path/to/fcs_dir_or_zip \
    --stain-dir /path/to/stain_images --out-dir /path/to/output

# Table S12: Mollicutes screen exactly as reported (built-in engine, first 1,000,000 read pairs per library)
python scripts/00_qc/screen_mycoplasma_84libs.py --fastq-dir /path/to/raw_fastq \
    --ref-dir scripts/00_qc/reference_panel --engine python --max-pairs 1000000
```

See [`scripts/00_qc/README.md`](scripts/00_qc/README.md) for the reference-panel files and FASTQ naming expected by the screen.

Optional environment flags control execution stages:

| Variable | Default | Stage | Approx. runtime |
|---|---|---|---|
| `MSC_RUN_SHARED` | `true` | Responsive-set overlap and shared core (`01_shared_core`) | < 2 min |
| `MSC_RUN_ATLAS` | `true` | Joint DESeq2 model, temporal atlas, references, panel (`02`-`03`) | ~30-60 min |
| `MSC_RUN_EXTERNAL` | `false` | External cohort validation (`04_external_validation`) | ~5-10 min |
| `MSC_RUN_FIGURES` | `true` | Figures 1-7 and supplementary panels (`05_figures`) | < 2 min |

## Figure-to-Script Map

| Manuscript figure | Script | Primary upstream inputs |
|---|---|---|
| Figure 1 (and Fig. S4) | `scripts/05_figures/fig1_design_overview.R` | Joint DESeq2 DEGs, control drift, METI-FS pools, deduplicated shared-core GO |
| Figure 2 | `scripts/05_figures/fig2_async_onset.R` | Onset and cumulative specificity counts, canonical onset, early GO, TF activity |
| Figure 3 | `scripts/05_figures/fig3_transient_layers.R` | Temporal layers, gene turnover, per-time-point stability, persistent/late GO & DiD |
| Figure 4 | `scripts/05_figures/fig4_convergence.R` | LMG variance budget & response size, drift-free convergence, design effects |
| Figure 5 (and Fig. S9) | `scripts/05_figures/fig5_marker_calendar.R` | Separation margins, marker calendar, replicate trajectories, matched-ref noise & LOTO |
| Figure 6 (and Fig. S12) | `scripts/05_figures/fig6_reference_transfer.R` | Reference LOTO shifts, GSE80614 DiD concordance, external module AUCs |
| Figure 7 (summary model) | `scripts/05_figures/fig7_summary_model.R` | Synthesis schematic of temporal specificity windows and design rules |
| Fig. S1 (cell characterisation) | `scripts/05_figures/figS1_cell_characterisation.py` | Raw compensated BD FACSAria III `.fcs` files (gating + empirical histograms) and staining micrographs |
| Fig. S2 (transcriptomic QC) | `scripts/05_figures/figS2_msc_identity_qc.R` | Unfiltered control TPMs (ISCT markers) and canonical/terminal marker trajectories |
| Fig. S3, S5-S8, S10-S11 | `scripts/05_figures/figS_remaining_panels.R` | Joint model QC, top-30 TFs, subsample stability, variance budget, shared core, panel & reference diagnostics |

## Table-to-Script Map

| Manuscript table | Script | Notes |
|---|---|---|
| Table 1 (design effects) | `scripts/02_temporal_atlas/03_onset_turnover_design.R`, `06_canonical_onset_drift.R` | Single-day capture, 4-d baseline discordance, control drift |
| Table 2 (window markers) | `scripts/02_temporal_atlas/10_marker_calendar.R` | Separable markers by day and window |
| Table 3 (composite modules) | `scripts/03_references_and_panel/03_composite_panel.R` | 23-gene lineage panel, induction controls, drift controls |
| Table 4 (matched references) | `scripts/03_references_and_panel/01_reference_screening.R`, `02_reference_frames_loto.R` | Comparison-matched pairs and LOTO normalisation shifts |
| Table S1 (media composition) | Literature compilation | Commercial and published trilineage induction cocktails |
| Table S2 (canonical markers) | `scripts/02_temporal_atlas/06_canonical_onset_drift.R` | 33 canonical markers: onset, specificity, control drift, max TPM |
| Table S3 (GO/KEGG enrichment) | `scripts/01_shared_core/03_shared_core_enrichment.R`, `scripts/02_temporal_atlas/12_two_axis_integration.R` | Shared core, temporal layers, and separable sets |
| Table S4 (full temporal atlas) | `scripts/02_temporal_atlas/05_layer_sensitivity.R`, `scripts/03_references_and_panel/04_export_atlas_tables.R` | Complete atlas, margins, stability, and 7-threshold sensitivity |
| Table S5 (early transient GO) | `scripts/02_temporal_atlas/03_onset_turnover_design.R`, `08_early_window_annotation.R` | 4-d chondrogenic and 7-d osteogenic transient windows |
| Table S6 (37 priority candidates) | `scripts/01_shared_core/04_candidate_statistics.R`, `scripts/02_temporal_atlas/12_two_axis_integration.R` | Within-lineage METI-FS candidates mapped onto temporal atlas |
| Table S7 (composite panel metrics) | `scripts/03_references_and_panel/03_composite_panel.R` | In-sample, LOTO, noise (same-ref & GAPDH+ACTB), panel-size sweep |
| Table S8 (reference rankings) | `scripts/03_references_and_panel/01_reference_screening.R` | geNorm, NormFinder, BestKeeper across 8 scopes |
| Table S9 (reference shifts) | `scripts/03_references_and_panel/02_reference_frames_loto.R` | Equal-input TPM and DESeq2 frames, LOTO shifts, global offsets |
| Table S10 (external validation) | `scripts/04_external_validation/01_gse80614_airway_gse37521.R`, `04_rnaseq_cohort_validation.R` | Sign agreement, module AUCs, gene coverage, glucocorticoid checks |
| Table S11 (prior studies) | Literature compilation | Structured comparison with published MSC time-course studies |
| Table S12 (mycoplasma screen) | `scripts/00_qc/screen_mycoplasma_84libs.py` | 84-library raw read-pair screen against 9 complete *Mycoplasma*/*Acholeplasma* genomes (`mycoplasma_panel_manifest.csv`) |

## License

This repository is released under the MIT License (see [`LICENSE`](LICENSE)).
