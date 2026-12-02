# 01 · Single-cell CUT&Tag processing (ArchR)

## Purpose

Process the single-cell CUT&Tag libraries of four histone modifications —
**H3K27ac, H3K27me3, H3K4me3 and H3K4me1** — in human embryos at post-conception
week 6 (three replicates per mark), remove doublets, embed the cells, cluster them and
compute cluster marker features on the gene score matrix. The merged H3K27ac project
of PCW4 + PCW6 is the input of module [02](../02-GRN-Pando).

## Inputs

Fragment files produced by the scCUT&Tag pipeline, one per replicate, with the names
declared in `mod01_samples` in [`config/config.R`](../config/config.R):

```
<mod01_fragments_dir>/
├── sck4me3-w6-e1-fragmentsInCells.tsv.gz
├── sck4me3-w6-e2-fragmentsInCells.tsv.gz
├── sck4me3-w6-e3-fragmentsInCells.tsv.gz
├── sck27ac-w6-e1-fragmentsInCells.tsv.gz   ... e3
├── sck27me3-w6-e1-fragmentsInCells.tsv.gz  ... e3
└── sck4me1-w6-e1-fragmentsInCells.tsv.gz   ... e3
```

Each file is a 4-column BED-style table (`chr`, `start`, `end`, `cell barcode`).
`mod01_fragments_dir` defaults to `<data>/01_scCUT_and_Tag/fragments` and can be
overridden with `HEOSCHMA_MOD01_FRAGMENTS`.

## Methods

Per histone mark the script runs the same ArchR sequence:

1. `createArrowFiles` — `minTSS = 0` (TSS enrichment is not used as a filter for
   CUT&Tag), `minFrags = 200`, 5-kb tiles, promoter window `c(5000, 0)`, TSS flank
   5 kb, gene score matrix on.
2. `addDoubletScores` (`k = 10`, UMAP kNN, LSI method 1) followed by `filterDoublets`.
3. QC panels: log10(nFrags) per sample, fragment size distribution, TSS enrichment.
4. `addIterativeLSI` on the tile matrix (2 iterations, `selectionMethod = "var"`,
   10,000 cells per iteration, `LSIMethod = 2`), then `addHarmony` on `Sample`,
   `addClusters`, `addUMAP` (40 neighbours, `minDist = 0.7`).
5. `addImputeWeights`, then `getMarkerFeatures` on `GeneScoreMatrix`
   (`k = 100`, `maxCells = 500`, bias `TSSEnrichment` and `log10(nFrags)`,
   Wilcoxon test).

Mark-specific settings from the manuscript analysis:

| Mark | `scaleDims` | `varFeatures` | clustering `resolution` |
|------|:-----------:|:-------------:|:-----------------------:|
| H3K4me3 | TRUE | 25,000 | 0.5 |
| H3K27ac | FALSE | 50,000 | 0.5 |
| H3K27me3 | TRUE | 25,000 | 1.0 |
| H3K4me1 | TRUE | 25,000 | 1.0 |

Global values used by every mark: `dimsToUse` `1:30` for the LSI, `2:30` for
clustering/UMAP, `maxClusters = 100`. `set.seed(1)` and 8 ArchR threads.

Cell type labels are not assigned in this module: each mark is clustered
independently, and clusters are annotated downstream against the RNA-based
annotations of the study.

## Software and data sources

- ArchR (addArchRGenome `hg38`), chromVAR, Seurat, tidyverse, parallel.
- Package versions: record with `sessionInfo()`; see
  [`docs/dependencies.md`](../docs/dependencies.md).

## Commands and scripts

```bash
cd HEOSCHMA
Rscript 01-scCUT-and-Tag-ArchR/scripts/01_archr_histone_marks_w6.R
```

Writes one ArchR project per mark into `<results>/01_scCUT_and_Tag/ArchR/<mark>/`
(`k4me3`, `k27ac`, `k27me3`, `k4me1`).

## Outputs

| Path (relative to `results/01_scCUT_and_Tag/`) | Content |
|---|---|
| `ArchR/<mark>/` | ArchR project (Arrow files, LSI/Harmony/UMAP, clusters, impute weights) |
| `ArchR/01_marker_features_<mark>.rds` | `getMarkerFeatures` result on the gene score matrix |
| `figures/01_QC_nFrags_<mark>.pdf/.png` | log10(nFrags) per sample after doublet removal |
| `figures/01_QC_fragment_sizes_<mark>.pdf/.png` | fragment size distribution |
| `figures/01_QC_TSS_enrichment_<mark>.pdf/.png` | TSS enrichment profile |
| `figures/01_UMAP_clusters_<mark>.pdf/.png` | UMAP coloured by cluster |
| `figures/01_UMAP_sample_<mark>.pdf/.png` | UMAP coloured by sample |

## Limitations

- Cluster labels are numeric; the mapping to cell types is defined in the downstream
  annotation and is therefore not reproducible from this module alone.
- The merged PCW4 + PCW6 H3K27ac ArchR project used by module 02 is built from the
  merged Arrow files and is not created by this script; point
  `HEOSCHMA_MOD02_ARCHR_PROJECT` at your merged project directory.
- CUT&Tag libraries are inherently low-complexity; `minTSS = 0` and a low fragment
  threshold are deliberate and should be re-examined for other datasets.
