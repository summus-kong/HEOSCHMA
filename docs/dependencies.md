# Dependencies

The analysis is written in R. Package versions are **not pinned** in this repository:
the analysis was run on shared Linux clusters with R 4.x and the versions recorded in
each session's `sessionInfo()`; those exact versions are archived together with the
code at acceptance. Treat every version below as *unavailable in this repository* and
record what your own run actually used (see [Recording versions](#recording-versions)).

## R packages

### Module 01 — ArchR

| Package | Source | Role |
|---|---|---|
| `ArchR` | GitHub `GreenleafLab/ArchR` | Arrow files, doublet scores, IterativeLSI, Harmony, clustering, UMAP, gene score markers |
| `chromVAR` | Bioconductor | motif deviation machinery used by ArchR |
| `Seurat` | CRAN | object classes shared with ArchR |
| `parallel` | base R | parallel execution |

ArchR requires `addArchRGenome("hg38")`; the genome annotation package is fetched by
ArchR itself, so no BSgenome package has to be installed explicitly for module 01.

### Module 02 — ArchR → Signac → Pando

| Package | Source | Role |
|---|---|---|
| `ArchR` | GitHub `GreenleafLab/ArchR` | source project |
| `ArchRtoSignac` | GitHub `swaruplab/ArchRtoSignac` | peak/gene score transfer to Seurat |
| `Signac` | Bioconductor | `ChromatinAssay` |
| `Pando` | GitHub `aristoteleo/Pando` | `initiate_grn`, `find_motifs`, `infer_grn`, `find_modules`, `get_network_graph` |
| `chromVARmotifs` | GitHub `GreenleafLab/chromVARmotifs` | `human_pwms_v2` motif database |
| `BSgenome.Hsapiens.UCSC.hg38` | Bioconductor | genome sequence for motif matching |
| `EnsDb.Hsapiens.v86` | Bioconductor | hg38 gene annotation for the peak annotation |
| `glmnet` | CRAN | penalized regression used by `infer_grn` |
| `ggraph`, `igraph` | CRAN | network layout and plotting |
| `doParallel` | CRAN | parallel backend |

`phastConsElements20Mammals.UCSC.hg38` is a data object shipped with
`ArchRtoSignac`/`Pando`; it is loaded with `data()` and needs no separate download.

### Module 03 — Seurat / DoubletFinder

| Package | Source | Role |
|---|---|---|
| `Seurat` (≥ 4) | CRAN | QC, SCTransform, CCA integration, clustering |
| `DoubletFinder` | GitHub `chris-mcginnis-ucsf/DoubletFinder` | per-library doublet detection |
| `harmony` | CRAN | loaded by the script; integration uses CCA |
| `tidyverse` | CRAN | data handling |

### Module 04 — multiome

| Package | Source | Role |
|---|---|---|
| `Seurat` (≥ 4.1 for WNN) | CRAN | multimodal analysis, `FindMultiModalNeighbors` |
| `Signac` | Bioconductor | ATAC assay handling |
| `ArchR` | GitHub `GreenleafLab/ArchR` | required by the object/utility functions |
| `Nebulosa` | Bioconductor | kernel density expression plots |
| `ggrastr` | CRAN | rasterised points |
| `cowplot` | CRAN | panel composition |
| `pheatmap` | CRAN | marker heat map |

### Module 05 — public ChP data

| Package | Source | Role |
|---|---|---|
| `Seurat` | CRAN | standard scRNA-seq workflow |
| `harmony` | CRAN | batch integration |
| `Nebulosa` | Bioconductor | density plots |
| `ggrastr`, `cowplot`, `ggsci`, `tidyverse` | CRAN | plotting |

### Shared

`ggplot2` (via tidyverse) provides `save_fig()` in `config/config.R`; `ggplot2`
≥ 3.4 is required because the helper passes `linewidth` in `element_rect()`/`element_line()`
inside the scripts.

## Installation sketch

```r
# CRAN
install.packages(c("Seurat", "harmony", "tidyverse", "pheatmap", "cowplot",
                   "ggsci", "ggraph", "igraph", "doParallel", "glmnet"))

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

ArchR is not on CRAN/Bioconductor; install it before `ArchRtoSignac` and `Pando`.

## Recording versions

For each module, run the script once and store the session next to the results:

```r
sink(file.path(results_root, "sessionInfo.txt"))
print(sessionInfo())
sink()
```

The direct packages of each module are listed above; `sessionInfo()` covers the
transitive dependencies as well. External data resources and their versions:

| Resource | Version / identifier | Access |
|---|---|---|
| Genome | `hg38` (ArchR annotation, BSgenome.Hsapiens.UCSC.hg38) | packaged |
| Gene annotation | `EnsDb.Hsapiens.v86` | Bioconductor |
| Motifs | `human_pwms_v2` (chromVARmotifs) | packaged |
| Candidate regulatory elements | `phastConsElements20Mammals.UCSC.hg38` | packaged |
| Public dataset | GEO **GSE168704** | downloaded by the user |
