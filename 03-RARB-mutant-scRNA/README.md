# 03 · RARB-mutant / control single-cell RNA-seq

## Purpose

Process the 10x Genomics scRNA-seq libraries of the RARB perturbation experiment:
quality control, doublet removal, integration across libraries, clustering and
annotation of the cardiac cell types used to place *NUDC* in the RARB-dependent
cardiomyocyte programme.

## Inputs

`mod03_cellranger_dir` in [`config/config.R`](../config/config.R) is the parent
directory of the CellRanger output. Every sub-directory whose name ends with a digit
1–9 is treated as one library (this matches the original naming, e.g. `sample_1`,
`sample_2`):

```
<mod03_cellranger_dir>/
├── <library>1/outs/filtered_feature_bc_matrix/
└── <library>2/outs/filtered_feature_bc_matrix/
```

Override the location with `HEOSCHMA_MOD03_CELLRANGER`.

## Methods

1. `Read10X` + `CreateSeuratObject` per library (`min.cells = 3`,
   `min.features = 200`); mitochondrial (`^MT-`), ribosomal (`^RP[SL]`) and
   haemoglobin (`^HB[^(P)]`) percentages per cell.
2. Cell filtering: `nFeature_RNA` 200–8,000, `percent.mt < 30`, `percent.ribo < 25`,
   `nCount_RNA` above 600 and below its 97th percentile.
3. DoubletFinder per library: PCA/UMAP on 30 PCs, `paramSweep_v3` → `summarizeSweep`
   → `find.pK`, `pN = 0.25`, and `nExp` from an expected doublet rate of 1.5 % (the
   *unadjusted* expectation, as in the manuscript run; no homotypic correction). The
   per-cell classification is stored as `DF_hi.lo`.
4. `SCTransform` per library, `SelectIntegrationFeatures`, `PrepSCTIntegration`,
   `FindIntegrationAnchors` (`reduction = "cca"`, 30 dims) and `IntegrateData` into a
   `CCA` assay.
5. PCA on the `CCA` assay, then UMAP/tSNE, neighbours and clustering (20 dims,
   resolution 0.5); the same steps are repeated on 30 dims after annotation for the
   final embedding.
6. Annotation with the cluster → cell type map used in the manuscript (CMs, EC,
   fibroblast, Peric, EndoC, macrophages, blood), stored as `CellType`.

`set.seed(1)` is set from `config.R`.

## Software and data sources

- Seurat, DoubletFinder, harmony, tidyverse.
- CellRanger (10x Genomics) for the input matrices.
- Package versions: record with `sessionInfo()`; see
  [`docs/dependencies.md`](../docs/dependencies.md).

## Commands and scripts

```bash
cd HEOSCHMA
Rscript 03-RARB-mutant-scRNA/scripts/03_seurat_cca_integration.R
```

## Outputs

| Path (relative to `results/03_RARB_mutant_scRNA/`) | Content |
|---|---|
| `03_rarb_scrna_annotated.rds` | integrated, annotated Seurat object |
| `figures/03_QC_violin_before_filtering.pdf/.png` | QC metrics before filtering |
| `figures/03_QC_violin_after_filtering.pdf/.png` | QC metrics after filtering |
| `figures/03_UMAP_clusters_samples_doublets.pdf/.png` | clusters, libraries, doublet calls |
| `figures/03_UMAP_celltype.pdf/.png` | annotated UMAP |
| `figures/03_UMAP_sample.pdf/.png` | UMAP coloured by library |

## Limitations

- Library discovery relies on the directory-name pattern `[1-9]$`; rename-free
  reproduction assumes the original naming.
- The cluster → cell type map is fixed for resolution 0.5. Re-clustering at another
  resolution requires updating the map.
- Differential expression between genotypes and the *Nudc* mouse experiments are not
  part of this module.
