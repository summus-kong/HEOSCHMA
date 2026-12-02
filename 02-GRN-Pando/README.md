# 02 · Gene regulatory network inference (ArchR → Signac → Pando)

## Purpose

Infer the transcription factor (TF) regulatory network that operates on the
H3K27ac-defined regulatory landscape of the human embryonic heart, and extract the
TF–gene modules and the TF–gene subgraph reported in the manuscript (e.g. **RARB →
*NUDC***).

## Inputs

- `mod02_archr_project` — ArchR project of the **merged H3K27ac PCW4 + PCW6** cells
  (`<results>/01_scCUT_and_Tag/ArchR/k27ac_w4_w6` by default; override with
  `HEOSCHMA_MOD02_ARCHR_PROJECT`). It must contain the peak set, the `IterativeLSI`
  reduced dimensions, the `IterativeLSIUMAP` embedding and a
  `GeneIntegrationMatrix`.
- `mod02_fragments_dir` — directory holding the fragment files listed in
  `mod02_samples` in [`config/config.R`](../config/config.R):

```
<mod02_fragments_dir>/
├── sck27ac-w4-e1-fragmentsInCells.tsv.gz   ... e3
└── sck27ac-w6-e1-fragmentsInCells.tsv.gz   ... e3
```

- `HEOSCHMA_MOD02_FEATURES` (optional) — comma-separated gene panel used for the
  TF–gene subgraph, e.g. `RARB,NUDC,OTX2,TEAD1`. Without it the subgraph step is
  skipped and only the GRN object is saved.

## Methods

1. **ArchR → Signac.** `ArchR2Signac_us()` (in the script) rebuilds one
   `ChromatinAssay` per ArchR sample from the peak matrix, using the fragment files
   named through `keyvalue`, then merges the per-sample Seurat objects. Gene scores
   from `GeneIntegrationMatrix` become the `RNA` assay; the ArchR UMAP and LSI
   embeddings are transferred as `umap` and `IterativeLSI` reductions.
2. **Pando GRN.**
   - `initiate_grn()` with `phastConsElements20Mammals.UCSC.hg38` as the candidate
     regulatory regions;
   - `find_motifs()` with `human_pwms_v2` and `BSgenome.Hsapiens.UCSC.hg38`;
   - `infer_grn()` with `peak_to_gene_method = "GREAT"`, 100 kb upstream and
     downstream, TF–peak correlation threshold `tf_cor = 0.03`, `method = "glmnet"`,
     parallel execution on 4 cores;
   - `find_modules(p_thresh = 0.05, min_genes_per_module = 1, rsq_thresh = 0.1)`.
3. **Subgraph.** `get_network_graph(n_neighbors = 2, umap_method = "corr")` on the
   supplied gene panel; the graph is drawn with `ggraph` (DRL layout, edge colour by
   correlation, node size by centrality).

`options(scipen = 100)` is set at the top of the script.

## Software and data sources

- ArchR, ArchRtoSignac, Pando, Seurat, Signac, chromVARmotifs, ggraph, tidyverse.
- Data objects shipped with packages: `human_pwms_v2` (chromVARmotifs),
  `phastConsElements20Mammals.UCSC.hg38`.
- Genome/annotation: `BSgenome.Hsapiens.UCSC.hg38`, `EnsDb.Hsapiens.v86` (hg38).
- Package versions: record with `sessionInfo()`; see
  [`docs/dependencies.md`](../docs/dependencies.md).

## Commands and scripts

```bash
cd HEOSCHMA
Rscript 02-GRN-Pando/scripts/02_archr_to_signac_to_pando.R
```

## Outputs

| Path (relative to `results/02_GRN_Pando/`) | Content |
|---|---|
| `02_pando_grn_h3k27ac.rds` | Seurat object with the inferred GRN and modules |
| `figures/02_TF_gene_subgraph.pdf/.png` | TF–gene subgraph of the supplied panel (only when `HEOSCHMA_MOD02_FEATURES` is set) |

## Limitations

- The gene panel of the manuscript subgraph is not stored in this repository; the
  subgraph is therefore only reproduced when `HEOSCHMA_MOD02_FEATURES` is provided.
- The merged PCW4 + PCW6 ArchR project has to be produced beforehand from module 01
  Arrow files; it is not created by this repository.
- `infer_grn()` is computationally heavy (memory and wall time scale with the number
  of cells and peaks); run it in a dedicated R session with several GB of RAM.
- Downstream statistics of the network (module enrichment, TF rankings) are reported
  in the manuscript and are not recomputed here.
