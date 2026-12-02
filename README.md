# HEOSCHMA

**Code accompanying the manuscript**
*A single-cell histone modification atlas reveals transcription factor programs in early human organogenesis*

[![Language: R](https://img.shields.io/badge/language-R-276DC3)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![Status](https://img.shields.io/badge/manuscript-under%20review-orange)](#citation)

This repository contains the analysis code for single-cell profiling of four histone
modifications (**H3K27ac, H3K27me3, H3K4me3, H3K4me1**) in human embryos at
post-conception weeks 4–6, together with the regulatory-network, mutant-validation and
public-data analyses that support the manuscript. The study identifies
mark-specific regulatory elements and transcription factor programmes of choroid plexus
(ChP) and cardiac development, and shows that **RARB targets *NUDC*** and directly
up-regulates it during cardiomyogenesis.

---

## Contents

| # | Module | Question | Key methods | Script |
|:-:|--------|----------|-------------|--------|
| 01 | [`01-scCUT-and-Tag-ArchR`](01-scCUT-and-Tag-ArchR) | Which cells and regulatory elements are marked by each histone modification? | ArchR: Arrow files, doublet removal, IterativeLSI + Harmony, clustering, UMAP, gene-score markers | `01_archr_histone_marks_w6.R` |
| 02 | [`02-GRN-Pando`](02-GRN-Pando) | Which TFs drive the H3K27ac-defined programmes, and what do they target? | ArchR→Signac conversion, Pando: motif matching, `glmnet` GRN inference, module detection, TF–gene subgraph | `02_archr_to_signac_to_pando.R` |
| 03 | [`03-RARB-mutant-scRNA`](03-RARB-mutant-scRNA) | What is the cellular consequence of RARB perturbation? | Seurat + DoubletFinder, SCTransform, CCA integration, cell type annotation | `03_seurat_cca_integration.R` |
| 04 | [`04-pcw11-snRNA-snATAC`](04-pcw11-snRNA-snATAC) | How do RNA and chromatin accessibility agree at PCW11? | Seurat/Signac multiome QC, marker heat map, weighted nearest neighbour (WNN) embedding | `04_wnn_multimodal.R` |
| 05 | [`05-public-ChP-GSE168704`](05-public-ChP-GSE168704) | Is the ChP TF signature reproducible in an independent dataset? | Harmony integration of public mouse ChP scRNA-seq ([GSE168704](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168704)), density plots, markers | `05_public_mouse_chp_GSE168704.R` |

```
HEOSCHMA/
├── config/
│   ├── config.R                 # single place for input/output paths and globals
│   └── check-environment.R      # package/version report + sessionInfo() snapshot
├── 01-scCUT-and-Tag-ArchR/
│   ├── README.md
│   └── scripts/01_archr_histone_marks_w6.R
├── 02-GRN-Pando/
│   ├── README.md
│   └── scripts/02_archr_to_signac_to_pando.R
├── 03-RARB-mutant-scRNA/
│   ├── README.md
│   └── scripts/03_seurat_cca_integration.R
├── 04-pcw11-snRNA-snATAC/
│   ├── README.md
│   └── scripts/04_wnn_multimodal.R
├── 05-public-ChP-GSE168704/
│   ├── README.md
│   └── scripts/05_public_mouse_chp_GSE168704.R
├── docs/
│   └── dependencies.md          # packages, installation, version recording
├── CITATION.cff
└── LICENSE
```

---

## Workflow

```mermaid
flowchart LR
    A["scCUT&Tag fragments<br/>H3K27ac · H3K27me3<br/>H3K4me3 · H3K4me1<br/>PCW6, 3 replicates"] --> B["01 ArchR<br/>doublets, LSI + Harmony<br/>clusters, gene scores"]
    B --> C["02 ArchR → Signac → Pando<br/>motifs, glmnet GRN<br/>TF–gene modules"]
    C --> D["Candidate TFs and targets<br/>e.g. RARB → NUDC"]
    E["RARB-mutant / control<br/>scRNA-seq"] --> F["03 Seurat<br/>SCTransform + CCA<br/>cell types"]
    D --> G["Functional validation<br/>(mouse Nudc deletion)"]
    F --> G
    H["PCW11 snRNA + snATAC"] --> I["04 Seurat/Signac<br/>WNN embedding"]
    J["Public mouse ChP<br/>GSE168704"] --> K["05 Harmony<br/>ChP TF signature"]
    G --> L["Manuscript"]
    I --> L
    K --> L
```

---

## Getting started

### 1. Requirements

R ≥ 4.1 (the analysis was run on R 4.x Linux clusters) with the packages listed in
[`docs/dependencies.md`](docs/dependencies.md). The heavyweight dependencies are
`ArchR`, `Pando`, `ArchRtoSignac`, `Signac`, `Seurat`, `chromVAR`, `chromVARmotifs`,
`DoubletFinder`, `harmony` and the Bioconductor annotation/genome packages
`BSgenome.Hsapiens.UCSC.hg38` and `EnsDb.Hsapiens.v86`.

### 2. Configure paths

Nothing in the scripts points to a specific server. All paths live in
[`config/config.R`](config/config.R) and every one of them can be overridden with an
environment variable, so the repository can be cloned anywhere:

```r
# Option A: create ./data and ./results inside the repository (default)
# Option B: keep large inputs elsewhere
Sys.setenv(HEOSCHMA_DATA_ROOT    = "/path/to/raw/data")
Sys.setenv(HEOSCHMA_RESULTS_ROOT = "/path/to/results")
```

| Variable | Default | Meaning |
|----------|---------|---------|
| `HEOSCHMA_DATA_ROOT` | `./data` | raw fragment files, CellRanger output, processed RDS, downloaded series |
| `HEOSCHMA_RESULTS_ROOT` | `./results` | ArchR projects, figures, tables written by the scripts |
| `HEOSCHMA_MOD01_FRAGMENTS` | `<data>/01_scCUT_and_Tag/fragments` | `*-fragmentsInCells.tsv.gz` for module 01 |
| `HEOSCHMA_MOD02_ARCHR_PROJECT` | `<results>/01_scCUT_and_Tag/ArchR/k27ac_w4_w6` | merged H3K27ac ArchR project for the GRN |
| `HEOSCHMA_MOD02_FRAGMENTS` | `<data>/02_GRN_Pando/fragments` | fragment files for the ArchR→Signac conversion |
| `HEOSCHMA_MOD02_FEATURES` | *unset* | comma-separated gene panel for the TF–gene subgraph |
| `HEOSCHMA_MOD03_CELLRANGER` | `<data>/03_RARB_mutant_scRNA` | parent of the CellRanger output directories |
| `HEOSCHMA_MOD04_RDS` | `<data>/04_pcw11_multiome/W11.rds` | processed PCW11 multiome object |
| `HEOSCHMA_MOD05_DIR` | `<data>/05_public_ChP_GSE168704` | downloaded GSE168704 files |

### 3. Run

Every script is executed from the repository root, so `source("config/config.R")`
resolves and all relative paths stay consistent:

```bash
cd HEOSCHMA

Rscript 01-scCUT-and-Tag-ArchR/scripts/01_archr_histone_marks_w6.R
Rscript 02-GRN-Pando/scripts/02_archr_to_signac_to_pando.R
Rscript 03-RARB-mutant-scRNA/scripts/03_seurat_cca_integration.R
Rscript 04-pcw11-snRNA-snATAC/scripts/04_wnn_multimodal.R
Rscript 05-public-ChP-GSE168704/scripts/05_public_mouse_chp_GSE168704.R
```

Modules 03–05 are independent of 01–02 and can be run in any order. Module 02 needs
the ArchR project produced by module 01 (H3K27ac, PCW4 + PCW6 merged). ArchR, Signac
and Pando are most stable when a script is run in a fresh R session with several GB of
RAM available, which is why the modules are separate scripts rather than one driver.

### 4. Inputs you have to provide

The repository contains code only — no sequencing data and no intermediate objects.
See each module README for the exact expected layout of its inputs. Processed data of
this study are deposited in [GEO](https://www.ncbi.nlm.nih.gov/geo/) (accession in the
manuscript); GSE168704 is public.

### 5. Outputs

Each script writes into `results/<module>/`:

- `figures/` — vector PDF and 300 dpi PNG of every panel, named `<module>_<panel>`;
- processed objects (`.rds`) and marker tables (`.csv`) used by the manuscript.

Large intermediate files (`results/`, `data/`, `*.rds`, Arrow files) are ignored by
git; see [`.gitignore`](.gitignore).

---

## Conventions

- **Parameters** that can change a result (thresholds, dimensions, resolutions, GREAT
  windows, …) are declared in a documented block at the top of each script and are
  repeated in the module README.
- **Seeds** are set from `random_seed` in `config/config.R` (`1`), matching the
  manuscript analysis.
- **Paths** never appear inside analysis code; add a new one to `config/config.R`.
- **Figures** are written through `save_fig()` in `config/config.R`, which pairs a PDF
  and a 300 dpi PNG with the same base name.

## Dependencies and reproducibility

[`docs/dependencies.md`](docs/dependencies.md) lists the direct R packages, their
sources, and how to record exact versions with `sessionInfo()` for an environment that
matches the manuscript. Package versions are *not* pinned in this repository; the
versions actually used in the analysis are being recorded together with the archived
code at acceptance.

Run [`config/check-environment.R`](config/check-environment.R) before the first
analysis to list which packages are present and to save a full `sessionInfo()` to
`results/sessionInfo.txt`:

```bash
Rscript config/check-environment.R
```

## Citation

The manuscript is currently under review, so no DOI is available yet. Until it is
published, please cite the preprint/repository as:

```bibtex
@misc{heoschma2026,
  title  = {A single-cell histone modification atlas reveals transcription factor
            programs in early human organogenesis},
  author = {The HEOSCHMA authors},
  year   = {2026},
  note   = {Code repository: https://github.com/summus-kong/HEOSCHMA}
}
```

`CITATION.cff` in this repository carries the same information and will be updated
with the journal reference once the manuscript is accepted.

## License

[MIT](LICENSE) for the code. The sequencing data and figures of the study are covered
by the terms of the manuscript and its data-availability statement.
