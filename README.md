# HEOSCHMA

**Code accompanying the manuscript**

### *A single-cell histone modification atlas reveals transcription factor programs in early human organogenesis*

[![Language: R](https://img.shields.io/badge/language-R-276DC3)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![Status](https://img.shields.io/badge/manuscript-under%20review-orange)](#citation)

---

## 1. What this study did

Histone modifications orchestrate cell fate progression. Unveiling the epigenetic
mechanisms underlying human early organogenesis has been difficult with single-cell
resolution. In this study, we present single-cell profiling of H3K27ac, H3K27me3,
H3K4me3 and H3K4me1 histone modifications in human embryos at 4–6 post-conception
weeks. By dissecting the dynamics of H3K27ac profiles, we identify the specific
regulatory elements activated by epigenetic switches, and motifs of key TFs required
for ChP and cardiac development; among these, RARB could target NUDC, and directly
upregulate its expression during cardiomyogenesis. By using cardiac-specific *Nudc*
deletion mice, we evidence that *Nudc* is essential for heart development by promoting
cell-cycle progression of cardiomyocytes. Together, we reveal the coordinated molecular
events among epigenetic switches, TFs, and the downstream targets underpinning
organogenesis, and highlight our developmental atlas of histone marks serves as a
valuable reference for understanding the epigenomic landscape, aiding future studies on
cell fate commitment and reprogramming.

---

## 2. What each script does

| Script | Analysis |
|--------|----------|
| [`scCUT&Tag_run.R`](scCUT&Tag_run.R) | Single-cell CUT&Tag of H3K27ac, H3K27me3, H3K4me3 and H3K4me1 in human embryos at PCW6 (three replicates per mark), processed with **ArchR**: Arrow files, doublet removal, IterativeLSI + Harmony, clustering, UMAP and gene-score marker features. |
| [`Pando_run.R`](Pando_run.R) | Gene regulatory network on the merged H3K27ac (PCW4 + PCW6) landscape: ArchR → Signac conversion, motif matching, `glmnet` GRN inference, TF module detection and the TF–gene subgraph — the step that nominates RARB → *NUDC*. |
| [`RARB_mut_scRNA_run.R`](RARB_mut_scRNA_run.R) | RARB-mutant / control single-cell RNA-seq with **Seurat**: QC, DoubletFinder, SCTransform, CCA integration, clustering and annotation of the cardiac cell types. |
| [`pcw11_snRNA+snATAC_run.R`](pcw11_snRNA+snATAC_run.R) | PCW11 snRNA-seq + snATAC-seq multiome: QC of both modalities, cell type annotation, marker heat map and a weighted nearest neighbour (WNN) embedding. |
| [`online_mouse_chp_run.R`](online_mouse_chp_run.R) | Public mouse choroid plexus scRNA-seq ([GSE168704](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168704)) re-analysed with Harmony as an independent reference for the ChP TF programme (OTX2, TEAD1). |

```
HEOSCHMA/
├── README.md                  # this file
├── CITATION.cff               # citation metadata for the manuscript
├── config.R                   # paths, sample sheets and parameters of all five scripts
├── scCUT&Tag_run.R            # single-cell CUT&Tag, four histone marks (ArchR)
├── Pando_run.R                # GRN inference (ArchR → Signac → Pando)
├── RARB_mut_scRNA_run.R       # RARB-mutant / control scRNA-seq (Seurat)
├── pcw11_snRNA+snATAC_run.R   # PCW11 multiome, WNN (Seurat / Signac)
├── online_mouse_chp_run.R     # public mouse ChP data (GSE168704)
├── .gitignore
└── LICENSE
```

---

## 3. Requirements

R 4.x with the packages used by the script you want to run:

| Script | Packages |
|--------|----------|
| `scCUT&Tag_run.R` | `ArchR`, `chromVAR`, `Seurat`, `tidyverse`, `parallel` |
| `Pando_run.R` | `ArchR`, `ArchRtoSignac`, `Pando`, `Signac`, `Seurat`, `chromVARmotifs`, `BSgenome.Hsapiens.UCSC.hg38`, `EnsDb.Hsapiens.v86`, `doParallel`, `ggraph`, `tidyverse` |
| `RARB_mut_scRNA_run.R` | `Seurat`, `DoubletFinder`, `harmony`, `tidyverse`, `patchwork` |
| `pcw11_snRNA+snATAC_run.R` | `Seurat`, `Signac`, `ArchR`, `Nebulosa`, `ggrastr`, `cowplot`, `pheatmap`, `tidyverse`, `patchwork` |
| `online_mouse_chp_run.R` | `Seurat`, `harmony`, `Nebulosa`, `ggrastr`, `cowplot`, `ggsci`, `tidyverse`, `magrittr`, `patchwork` |

`patchwork` is required because several figures stack Seurat `DimPlot()` panels with
`+`; `magrittr` provides the `%<>%` operator used in `online_mouse_chp_run.R`.

```r
# CRAN
install.packages(c("Seurat", "harmony", "tidyverse", "pheatmap", "cowplot",
                   "ggsci", "ggraph", "igraph", "doParallel", "glmnet",
                   "magrittr", "patchwork"))

# Bioconductor
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("chromVAR", "Signac", "Nebulosa", "ggrastr",
                       "BSgenome.Hsapiens.UCSC.hg38", "EnsDb.Hsapiens.v86"))

# GitHub
if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
devtools::install_github("GreenleafLab/ArchR", ref = "master", repos = BiocManager::repositories())
devtools::install_github("GreenleafLab/chromVARmotifs")
devtools::install_github("swaruplab/ArchRtoSignac")
devtools::install_github("aristoteleo/Pando")
devtools::install_github("chris-mcginnis-ucsf/DoubletFinder")
```

ArchR is not on CRAN or Bioconductor and has to be installed before `ArchRtoSignac` and
`Pando`. Genome/annotation data needed: `hg38` (`addArchRGenome("hg38")` in
`scCUT&Tag_run.R`, `BSgenome.Hsapiens.UCSC.hg38` + `EnsDb.Hsapiens.v86` in
`Pando_run.R`) and the mouse annotation for the public dataset.

[`config.R`](config.R) collects every input/output path, sample sheet and parameter of
the five scripts in one place, using the same names the scripts use.

Package versions are not pinned in this repository; record your own run with
`sink("sessionInfo.txt"); print(sessionInfo()); sink()`.

---

## 4. Citation

The manuscript is currently under review, so no DOI is available yet. Until it is
published, please cite the repository as:

```bibtex
@misc{heoschma2026,
  title  = {A single-cell histone modification atlas reveals transcription factor
            programs in early human organogenesis},
  author = {The HEOSCHMA authors},
  year   = {2026},
  note   = {Code repository: https://github.com/summus-kong/HEOSCHMA}
}
```

[`CITATION.cff`](CITATION.cff) carries the same information, so GitHub offers a
"Cite this repository" entry, and will be updated with the journal reference once the
manuscript is accepted.

## 5. License

[MIT](LICENSE) for the code. The sequencing data and figures of the study are covered by
the terms of the manuscript and its data-availability statement.
