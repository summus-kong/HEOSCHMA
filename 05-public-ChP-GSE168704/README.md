# 05 · Public mouse choroid plexus scRNA-seq (GSE168704)

## Purpose

Re-analyse a published mouse choroid plexus (ChP) scRNA-seq dataset as an independent
reference for the ChP transcription factor programme identified in the human histone
modification atlas (OTX2, TEAD1). The module reproduces the integration, the cell type
composition and the TF density plots of the manuscript panel.

## Inputs

Download [GSE168704](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168704)
into `mod05_data_dir` (default `<data>/05_public_ChP_GSE168704`, override with
`HEOSCHMA_MOD05_DIR`) with the published file layout:

```
<mod05_data_dir>/
└── scrna/
    ├── barcodes.tsv.gz        # 10x matrix of the ChP samples
    ├── features.tsv.gz
    ├── matrix.mtx.gz
    └── GSE168704_sc_metadata.tsv.gz
```

The metadata table is read with `read_table()` and matched to the Seurat object by
its `cellBC` column.

## Methods

1. `Read10X` + `CreateSeuratObject` (`min.cells = 3`, `min.features = 200`), then the
   published per-cell metadata is appended by barcode.
2. `NormalizeData`, `FindVariableFeatures` (`vst`, 2,000 genes), `ScaleData`, `PCA`,
   `harmony::RunHarmony` on `orig.ident`, UMAP and clustering (20 Harmony dimensions,
   resolution 0.2).
3. Cell type composition bar plot using the published `cell.id` labels
   (Epithelial, Mesenchymal, NeuroGlia, Endothelial, Immune).
4. `FeaturePlot` and `Nebulosa::plot_density` for Otx2 and Tead1.
5. `FindAllMarkers` (`only.pos`, `min.pct = 0.1`, `logfc.threshold = 0.25`,
   adjusted *P* < 0.05).

`set.seed(1)` is set from `config.R`.

## Software and data sources

- Seurat, harmony, Nebulosa, ggrastr, cowplot, ggsci, tidyverse.
- Data: GEO series **GSE168704** (public; not redistributed here).
- Package versions: record with `sessionInfo()`; see
  [`docs/dependencies.md`](../docs/dependencies.md).

## Commands and scripts

```bash
cd HEOSCHMA
Rscript 05-public-ChP-GSE168704/scripts/05_public_mouse_chp_GSE168704.R
```

The script uses mouse gene symbols (`Otx2`, `Tead1`), consistent with the species of
the public dataset; the human panels of the manuscript use upper-case symbols
(`OTX2`, `TEAD1`).

## Outputs

| Path (relative to `results/05_public_ChP_GSE168704/`) | Content |
|---|---|
| `05_gse168704_annotated.rds` | integrated, annotated Seurat object |
| `05_markers_by_celltype_GSE168704.csv` | `FindAllMarkers` table |
| `figures/05_UMAP_celltype_GSE168704.pdf/.png` | UMAP coloured by published cell type |
| `figures/05_FeaturePlot_TFs.pdf/.png` | Otx2 and Tead1 expression |
| `figures/05_density_Otx2.pdf/.png` | Otx2 density |
| `figures/05_density_TFs.pdf/.png` | Otx2 and Tead1 densities |
| `figures/05_cell_fraction_GSE168704.pdf/.png` | cell type composition |

## Limitations

- The cell type labels come from the published metadata; this module does not
  re-derive them.
- Cross-species comparison with the human atlas is qualitative (marker/TF level), not
  an orthology-based integration.
- Downstream quantitative comparison with the human ChP signature is reported in the
  manuscript and is not recomputed here.
