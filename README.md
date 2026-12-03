# HEOSCHMA

**Code accompanying the manuscript**

### *A single-cell histone modification atlas reveals transcription factor programs in early human organogenesis*

[![Language: R](https://img.shields.io/badge/language-R-276DC3)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![Status](https://img.shields.io/badge/manuscript-under%20review-orange)](#citation)

---

## 1. What this study did

Histone modifications orchestrate cell fate progression, but the epigenomic programmes
that drive human early organogenesis have been difficult to resolve at single-cell
resolution. This study builds a **single-cell atlas of four histone modifications** in
human embryos at **post-conception weeks 4–6** and uses it to connect chromatin state to
transcription factor (TF) programmes and to a functionally validated target gene.

**Data generated**

- Single-cell CUT&Tag for **H3K27ac** (active enhancers/promoters), **H3K27me3**
  (Polycomb repression), **H3K4me3** (active promoters) and **H3K4me1** (primed
  enhancers), three replicates per mark, in human embryos at PCW6, with H3K27ac also
  profiled at PCW4.
- Single-cell RNA-seq of **RARB-mutant versus control** samples.
- A **PCW11 snRNA-seq + snATAC-seq multiome** dataset of the developing brain.

**Main findings**

1. **Mark-specific regulatory landscapes.** Dissecting the dynamics of H3K27ac profiles
   identifies the specific regulatory elements that are switched on by epigenetic
   switches during organogenesis, and separates active from primed and repressed
   chromatin at single-cell resolution.
2. **TF programmes for choroid plexus and heart.** Motif and regulatory-network analysis
   of the H3K27ac landscape recovers the key TFs required for choroid plexus (ChP) and
   cardiac development, and organises them into TF–gene modules.
3. **RARB → NUDC.** Among these, **RARB targets *NUDC*** and directly up-regulates its
   expression during cardiomyogenesis.
4. **Functional validation in vivo.** Using **cardiac-specific *Nudc* deletion mice**,
   the study shows that *Nudc* is essential for heart development by promoting
   cell-cycle progression of cardiomyocytes.
5. **A community resource.** Together the work reveals the coordinated molecular events
   — epigenetic switches, TFs and downstream targets — that underpin organogenesis, and
   provides a developmental atlas of histone marks as a reference for studying cell fate
   commitment and reprogramming.

---

## 2. What each script does

| Script | Analysis | Input | Output |
|--------|----------|-------|--------|
| [`scCUT&Tag_run.R`](scCUT&Tag_run.R) | Single-cell CUT&Tag processing | fragment files | ArchR projects, QC plots, gene-score markers |
| [`Pando_run.R`](Pando_run.R) | Gene regulatory network inference | ArchR project (H3K27ac) | GRN, TF modules, TF–gene subgraph |
| [`RARB_mut_scRNA_run.R`](RARB_mut_scRNA_run.R) | RARB-mutant / control scRNA-seq | CellRanger output | integrated, annotated Seurat object |
| [`pcw11_snRNA+snATAC_run.R`](pcw11_snRNA+snATAC_run.R) | PCW11 multiome (RNA + ATAC) | processed multiome RDS | WNN embedding, marker table |
| [`online_mouse_chp_run.R`](online_mouse_chp_run.R) | Public mouse ChP data (GSE168704) | GEO series | integrated object, ChP TF maps |

---

### `scCUT&Tag_run.R` — single-cell CUT&Tag for four histone marks

Processes the four scCUT&Tag libraries with **ArchR**, three replicates per mark, in a
single script with one block per histone modification.

Per mark:

1. `createArrowFiles` — `minTSS = 0` (TSS enrichment is not used as a filter for
   CUT&Tag), `minFrags = 200`, 5-kb tiles, promoter window `c(5000, 0)`, 5-kb TSS flank,
   gene score matrix enabled.
2. `addDoubletScores` (`k = 10`, UMAP kNN, LSI method 1) and `filterDoublets`.
3. QC: log10(nFrags) per sample, fragment size distribution, TSS enrichment.
4. `addIterativeLSI` on the tile matrix, `addHarmony` on `Sample`, `addClusters`,
   `addUMAP` (40 neighbours, `minDist = 0.7`).
5. `addImputeWeights` and `getMarkerFeatures` on the gene score matrix (Wilcoxon,
   `k = 100`, `maxCells = 500`, bias-corrected for TSS enrichment and coverage).

Settings that differ between marks (as in the manuscript):

| Mark | `scaleDims` | `varFeatures` | clustering `resolution` |
|------|:-----------:|:-------------:|:-----------------------:|
| H3K4me3 | TRUE | 25,000 | 0.5 |
| H3K27ac | FALSE | 50,000 | 0.5 |
| H3K27me3 | TRUE | 25,000 | 1.0 |
| H3K4me1 | TRUE | 25,000 | 1.0 |

This module establishes which cells and regulatory elements are marked by each
modification — the input to the organogenesis comparison and to the GRN.

---

### `Pando_run.R` — gene regulatory network (ArchR → Signac → Pando)

Infers the TF regulatory network that operates on the **H3K27ac-defined** landscape of
the human embryonic heart, on the pooled **PCW4 + PCW6** cells.

1. **ArchR → Signac.** A helper, `ArchR2Signac_us()`, rebuilds one `ChromatinAssay` per
   ArchR sample from the peak matrix (either from a CellRanger-ARC layout or from
   explicitly named fragment files), then merges the per-sample Seurat objects. Gene
   scores from `GeneIntegrationMatrix` become the `RNA` assay; the ArchR UMAP and LSI
   embeddings are carried over as `umap` and `IterativeLSI`.
2. **Pando GRN.**
   - `initiate_grn()` with `phastConsElements20Mammals.UCSC.hg38` as candidate
     regulatory regions;
   - `find_motifs()` with `human_pwms_v2` and `BSgenome.Hsapiens.UCSC.hg38`;
   - `infer_grn()` — `peak_to_gene_method = "GREAT"`, 100 kb upstream and downstream,
     `tf_cor = 0.03`, `method = "glmnet"`, parallel;
   - `find_modules()` — `p_thresh = 0.05`, `min_genes_per_module = 1`,
     `rsq_thresh = 0.1`.
3. **TF–gene subgraph.** `get_network_graph()` on the manuscript gene panel
   (`n_neighbors = 2`, `umap_method = "corr"`), drawn with `ggraph` (DRL layout, edge
   colour by correlation, node size by centrality).

This is the step that nominates the TFs and targets reported in the paper — including
**RARB → *NUDC***.

---

### `RARB_mut_scRNA_run.R` — RARB-mutant / control single-cell RNA-seq

Processes the 10x libraries of the RARB perturbation experiment with **Seurat**.

1. `Read10X` per library (`min.cells = 3`, `min.features = 200`); mitochondrial
   (`^MT-`), ribosomal (`^RP[SL]`) and haemoglobin (`^HB[^(P)]`) percentages.
2. Cell filtering: `nFeature_RNA` 200–8,000, `percent.mt < 30`, `percent.ribo < 25`,
   `nCount_RNA` above 600 and below its 97th percentile.
3. **DoubletFinder** per library (`paramSweep_v3` → `summarizeSweep` → `find.pK`,
   expected doublet rate 1.5 %, `pN = 0.25`); classification stored as `DF_hi.lo`.
4. `SCTransform` per library → `SelectIntegrationFeatures` → `PrepSCTIntegration` →
   `FindIntegrationAnchors` (CCA, 30 dims) → `IntegrateData` into a `CCA` assay.
5. PCA, UMAP/tSNE, neighbours and clustering (20 dims, resolution 0.5); re-embedded on
   30 dims after annotation.
6. Annotation into the cardiac cell types used in the manuscript (CMs, EC, fibroblast,
   Peric, EndoC, macrophages, blood).

This module provides the cellular context in which the RARB-dependent cardiomyocyte
programme — and *NUDC* as its direct target — is placed.

---

### `pcw11_snRNA+snATAC_run.R` — PCW11 snRNA + snATAC multiome (WNN)

Joint analysis of paired snRNA-seq and snATAC-seq from the developing human brain at
**post-conception week 11**.

1. QC of both modalities (mitochondrial/ribosomal percentages, RNA and ATAC counts,
   UMAP overview, marker `FeaturePlot`).
2. Cell filtering: `nFeature_RNA` 200–10,000, `percent.mt < 40`, `percent.ribo < 25`,
   `nCount_RNA` 200–40,000; UMI and gene count histograms.
3. Annotation into Epithelial, Mesenchymal, Endothelial, Immune and Neuronal/Glial
   compartments.
4. `FindAllMarkers` (`only.pos`, `min.pct = 0.2`, `logfc.threshold = 0.25`) and a
   top-50-marker average expression heat map.
5. `Nebulosa::plot_density` for OTX2 and TEAD1.
6. `FindMultiModalNeighbors` on `pca` (1:50) and `lsi` (2:50 — the first LSI component
   is skipped as it usually captures sequencing depth) and a `wnn.umap` embedding.

This module tests whether transcriptome and chromatin accessibility agree on the same
cell states, and supports the cross-tissue comparison of the TF programmes.

---

### `online_mouse_chp_run.R` — public mouse choroid plexus data (GSE168704)

Re-analyses a published mouse choroid plexus scRNA-seq dataset as an **independent
reference** for the ChP TF programme identified in the human atlas.

1. `Read10X` + `CreateSeuratObject`, then the published per-cell metadata is appended by
   barcode (`cellBC`).
2. Normalisation, variable features (`vst`, 2,000 genes), PCA, `harmony::RunHarmony` on
   `orig.ident`, UMAP and clustering (20 dims, resolution 0.2).
3. Cell type composition bar plot using the published `cell.id` labels (Epithelial,
   Mesenchymal, NeuroGlia, Endothelial, Immune).
4. `FeaturePlot` and `Nebulosa::plot_density` for **Otx2** and **Tead1**.
5. `FindAllMarkers` (`only.pos = TRUE`, `min.pct = 0.1`, `logfc.threshold = 0.25`).

This module confirms that the ChP TF signature recovered from the human histone
modification atlas is reproducible in an independent, publicly available dataset.

---

## 3. Repository layout

```
HEOSCHMA/
├── README.md                  # this file
├── config.R                   # paths, sample sheets and parameters of all five scripts
├── scCUT&Tag_run.R            # 01  single-cell CUT&Tag, four histone marks (ArchR)
├── Pando_run.R                # 02  GRN inference (ArchR → Signac → Pando)
├── RARB_mut_scRNA_run.R       # 03  RARB-mutant / control scRNA-seq (Seurat)
├── pcw11_snRNA+snATAC_run.R   # 04  PCW11 multiome, WNN (Seurat / Signac)
├── online_mouse_chp_run.R     # 05  public mouse ChP data (GSE168704)
├── .gitignore
└── LICENSE
```

---

## 4. Analysis flow

```mermaid
flowchart LR
    A["scCUT&Tag fragments<br/>H3K27ac · H3K27me3<br/>H3K4me3 · H3K4me1<br/>PCW6, 3 replicates"] --> B["01 scCUT&Tag_run.R<br/>ArchR: doublets, LSI + Harmony<br/>clusters, gene scores"]
    B --> C["02 Pando_run.R<br/>Signac + Pando<br/>motifs, glmnet GRN, modules"]
    C --> D["Candidate TFs and targets<br/>e.g. RARB → NUDC"]
    E["RARB-mutant / control<br/>scRNA-seq"] --> F["03 RARB_mut_scRNA_run.R<br/>SCTransform + CCA<br/>cell types"]
    D --> G["Functional validation<br/>(mouse Nudc deletion)"]
    F --> G
    H["PCW11 snRNA + snATAC"] --> I["04 pcw11_snRNA+snATAC_run.R<br/>WNN embedding"]
    J["Public mouse ChP<br/>GSE168704"] --> K["05 online_mouse_chp_run.R<br/>ChP TF signature"]
    G --> L["Manuscript"]
    I --> L
    K --> L
```

---

## 5. Requirements

R 4.x. Packages used by each script:

| Script | Packages |
|--------|----------|
| `scCUT&Tag_run.R` | `ArchR`, `chromVAR`, `Seurat`, `tidyverse`, `parallel` |
| `Pando_run.R` | `ArchR`, `ArchRtoSignac`, `Pando`, `Signac`, `Seurat`, `chromVARmotifs`, `BSgenome.Hsapiens.UCSC.hg38`, `EnsDb.Hsapiens.v86`, `doParallel`, `ggraph`, `tidyverse` |
| `RARB_mut_scRNA_run.R` | `Seurat`, `DoubletFinder`, `harmony`, `tidyverse` |
| `pcw11_snRNA+snATAC_run.R` | `Seurat`, `Signac`, `ArchR`, `Nebulosa`, `ggrastr`, `cowplot`, `pheatmap`, `tidyverse` |
| `online_mouse_chp_run.R` | `Seurat`, `harmony`, `Nebulosa`, `ggrastr`, `cowplot`, `ggsci`, `tidyverse` |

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

ArchR is not on CRAN or Bioconductor and has to be installed before `ArchRtoSignac` and
`Pando`. Genome/annotation data needed: `hg38` (via `addArchRGenome("hg38")` in
script 01, and `BSgenome.Hsapiens.UCSC.hg38` + `EnsDb.Hsapiens.v86` in script 02), plus
the mouse annotation for the public dataset in script 05.

Package versions are **not** pinned in this repository. Record the versions of your own
run with:

```r
sink("sessionInfo.txt"); print(sessionInfo()); sink()
```

---

## 6. Configuration

[`config.R`](config.R) is the reference for every path and every result-changing
parameter of the five scripts, grouped by script and using the same variable names the
scripts use (`fragments_dir`, `mark_params`, `grn_tf_cor`, `cellranger_dir`,
`pcw11_rds`, `chp_dir`, …). Edit the placeholder roots at the top of each block:

```r
data_root    <- "/path/to/raw_data"
results_root <- "/path/to/results"

fragments_dir     <- file.path(data_root, "scCUT_and_Tag", "fragments")   # 01
grn_fragments_dir <- file.path(data_root, "GRN_Pando", "fragments")       # 02
cellranger_dir    <- file.path(data_root, "RARB_mutant_scRNA")            # 03
pcw11_rds         <- file.path(data_root, "pcw11_multiome", "W11.rds")    # 04
chp_dir           <- file.path(data_root, "public_ChP_GSE168704")         # 05
```

The analysis scripts keep their settings inline and are run unchanged; `config.R`
documents those values and can be `source()`d in an interactive session if you prefer to
drive the individual steps yourself.

---

## 7. Inputs

The repository contains code only — no sequencing data and no intermediate objects.

| Script | Expected input |
|--------|----------------|
| `scCUT&Tag_run.R` | `*-fragmentsInCells.tsv.gz` per replicate (4 columns: chr, start, end, barcode), in the working directory |
| `Pando_run.R` | ArchR project with the peak set, `IterativeLSI`, `IterativeLSIUMAP` and `GeneIntegrationMatrix` (merged H3K27ac, PCW4 + PCW6); H3K27ac fragment files |
| `RARB_mut_scRNA_run.R` | CellRanger output — one sub-directory per library (name ending with a digit 1–9) containing `outs/filtered_feature_bc_matrix` |
| `pcw11_snRNA+snATAC_run.R` | processed Seurat object with `RNA` and `ATAC` assays, `umap` and `atacumap` embeddings, `orig.ident` column |
| `online_mouse_chp_run.R` | `./chp/gse168704/scrna/` with the 10x matrix files and `GSE168704_sc_metadata.tsv.gz` |

Processed data of this study are deposited in [GEO](https://www.ncbi.nlm.nih.gov/geo/)
(accession in the manuscript). GSE168704 is public:
<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168704>.

---

## 8. Running the scripts

Each script is standalone. Because the original scripts use paths relative to the
working directory, run them from the directory that holds their input:

```bash
# 01 - fragment files in the working directory
cd /path/to/scCUT_and_Tag/fragments
Rscript /path/to/HEOSCHMA/scCUT\&Tag_run.R

# 02 - ArchR project loaded in the session, fragment files next to the working directory
cd /path/to/GRN_Pando/fragments
Rscript /path/to/HEOSCHMA/Pando_run.R

# 03 - parent of the CellRanger output directories
cd /path/to
Rscript /path/to/HEOSCHMA/RARB_mut_scRNA_run.R

# 04 - set the input path in the first lines of the script, then run
Rscript /path/to/HEOSCHMA/pcw11_snRNA+snATAC_run.R

# 05 - expects ./chp/gse168704/scrna/ below the working directory
cd /path/to/data_root
Rscript /path/to/HEOSCHMA/online_mouse_chp_run.R
```

Two things to know about the original scripts:

- `Pando_run.R` continues from an ArchR project that is already loaded in the session
  (`scK27w46.1.proj_merge.rmdoub.card`). Load it first with
  `loadArchRProject("/path/to/k27ac_project")`, or replace that object name with your
  own project.
- `pcw11_snRNA+snATAC_run.R` reads its input from a path set in its first lines; point
  that at your processed multiome object.

---

## 9. Parameters used in the manuscript

Result-changing parameters are listed in [`config.R`](config.R). Summary:

- **Script 01** — `minFrags = 200`, `minTSS = 0` (TSS enrichment is not used as a
  CUT&Tag filter), 5-kb tiles, IterativeLSI on dims 1:30, Harmony on `Sample`,
  clustering and UMAP on dims 2:30, `maxClusters = 100`. Per-mark: `scaleDims` TRUE
  (FALSE for H3K27ac), `varFeatures` 25,000 (50,000 for H3K27ac), resolution 0.5 for
  H3K4me3/H3K27ac and 1.0 for H3K27me3/H3K4me1.
- **Script 02** — `peak_to_gene_method = "GREAT"`, 100 kb upstream and downstream,
  `tf_cor = 0.03`, `glmnet`, `find_modules(p_thresh = 0.05, min_genes_per_module = 1,
  rsq_thresh = 0.1)`, subgraph with `n_neighbors = 2` and `umap_method = "corr"`.
- **Script 03** — `nFeature_RNA` 200–8,000, `percent.mt < 30`, `percent.ribo < 25`,
  `nCount_RNA` from 600 to its 97th percentile; DoubletFinder with an expected doublet
  rate of 1.5 % and `pN = 0.25`; SCTransform + CCA on 30 dims; resolution 0.5.
- **Script 04** — `nFeature_RNA` 200–10,000, `percent.mt < 40`, `percent.ribo < 25`,
  `nCount_RNA` 200–40,000; WNN on `pca` 1:50 and `lsi` 2:50.
- **Script 05** — Harmony on `orig.ident`, 20 dims, resolution 0.2; the published
  `cell.id` labels are reused rather than re-derived.

`set.seed(1)` and 8 threads are used throughout, with 4 cores for the Pando step.

---

## 10. Notes and limitations

- The scripts were written as interactive analysis scripts and keep their settings
  inline; `config.R` documents rather than rewrites them.
- Cluster → cell type maps in scripts 03–05 are tied to the specified clustering
  resolutions. Changing a resolution requires updating the map.
- The gene panel used for the TF–gene subgraph in script 02 is assembled from the
  network output; the script refers to it as `cm_features`.
- Downstream statistics of the network, differential expression between genotypes and
  the *Nudc* mouse experiments are reported in the manuscript and are not reproduced by
  these scripts.

---

## 11. Citation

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

## 12. License

[MIT](LICENSE) for the code. The sequencing data and figures of the study are covered by
the terms of the manuscript and its data-availability statement.
