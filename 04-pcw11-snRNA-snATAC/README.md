# 04 · PCW11 snRNA-seq + snATAC-seq multiome

## Purpose

Quality control and joint analysis of the paired snRNA-seq and snATAC-seq profile of
the developing human brain at post-conception week 11, including cell type annotation
and a weighted nearest neighbour (WNN) embedding that combines both modalities.

## Inputs

A processed Seurat object (`mod04_input_rds`, default
`<data>/04_pcw11_multiome/W11.rds`, override with `HEOSCHMA_MOD04_RDS`) containing:

- an `RNA` assay and an `ATAC` assay;
- the `pca` and `lsi` reductions;
- the `umap` and `atacumap` embeddings;
- an `orig.ident` metadata column (one value per sample/library).

## Methods

1. Percentage mitochondrial (`^MT-`) and ribosomal (`^RP[SL]`) reads; QC violins for
   RNA and ATAC metrics, UMAP overview and a marker `FeaturePlot`.
2. Cell filtering: `nFeature_RNA` 200–10,000, `percent.mt < 40`, `percent.ribo < 25`,
   `nCount_RNA` 200–40,000. UMI and gene count histograms with the mean marked.
3. Annotation with the cluster → cell type map of the manuscript (Epithelial,
   Mesenchymal, Endothelial, Immune, Neuronal/Glial).
4. `FindAllMarkers` (`only.pos`, `min.pct = 0.2`, `logfc.threshold = 0.25`,
   adjusted *P* < 0.05) and a top-50-marker average expression heat map
   (row-scaled, white → orange → dark red).
5. `Nebulosa::plot_density` for OTX2 / TEAD1.
6. `FindMultiModalNeighbors` on `pca` (1:50) and `lsi` (2:50; the first LSI component
   is skipped as it usually captures sequencing depth) and a `wnn.umap` embedding.

`set.seed(1)` is set from `config.R`.

## Software and data sources

- Seurat (multiome/WNN), Signac, ArchR, Nebulosa, ggrastr, cowplot, pheatmap,
  tidyverse.
- Package versions: record with `sessionInfo()`; see
  [`docs/dependencies.md`](../docs/dependencies.md).

## Commands and scripts

```bash
cd HEOSCHMA
Rscript 04-pcw11-snRNA-snATAC/scripts/04_wnn_multimodal.R
```

## Outputs

| Path (relative to `results/04_pcw11_multiome/`) | Content |
|---|---|
| `04_pcw11_wnn_annotated.rds` | annotated object with the `wnn.umap` embedding |
| `04_markers_by_celltype.csv` | `FindAllMarkers` table |
| `figures/04_QC_violin.pdf/.png` | RNA and ATAC QC metrics |
| `figures/04_UMAP_all_cells.pdf/.png` | UMAP before filtering |
| `figures/04_FeaturePlot_marker_genes.pdf/.png` | marker gene expression |
| `figures/04_hist_UMI_count_filtered.pdf/.png` | UMI distribution after filtering |
| `figures/04_hist_gene_count_all.pdf/.png` | gene count distribution |
| `figures/04_UMAP_RNA_ATAC_celltype.pdf/.png` | RNA and ATAC UMAPs by cell type |
| `figures/04_heatmap_top50_markers.pdf/.png` | top-50 markers, row-scaled |
| `figures/04_density_OTX2_RNA.pdf/.png` | OTX2 density on the RNA UMAP |
| `figures/04_density_TFs_WNN.pdf/.png` | OTX2 and TEAD1 density on the WNN UMAP |
| `figures/04_UMAP_RNA_ATAC_WNN.pdf/.png` | side-by-side RNA, ATAC and WNN UMAPs |

## Limitations

- The input `W11.rds` is a pre-processed object (including its `lsi` reduction); this
  repository does not document the upstream CellRanger-ARC/ArchR steps that produced
  it.
- The cluster → cell type map is tied to the clustering stored in the input object.
- Both filtered and unfiltered objects are used for plotting, exactly as in the
  original analysis; figures built from `pcw11_rna_atac` (all cells) and
  `pcw11_rna_atac1` (filtered) are labelled accordingly in the output names.
