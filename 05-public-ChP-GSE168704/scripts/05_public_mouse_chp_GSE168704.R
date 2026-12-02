# =============================================================================
# HEOSCHMA - Module 05
# Public mouse choroid plexus scRNA-seq data (GSE168704) used as a reference for
# the choroid plexus (ChP) transcription factor programme.
#
# Steps:
#   Read10X + published metadata -> Harmony integration -> clustering
#   -> cell type composition -> OTX2 / OTX2, TEAD1 density plots
#   -> cluster markers
#
# Run from the repository root:
#   Rscript 05-public-ChP-GSE168704/scripts/05_public_mouse_chp_GSE168704.R
#
# Download the series into `mod05_data_dir` (config/config.R) first, keeping the
# published layout:  <data>/scrna/  (matrix) and
#                     <data>/scrna/GSE168704_sc_metadata.tsv.gz
# =============================================================================

library(tidyverse)
library(harmony)
library(Seurat)
library(Nebulosa)
library(ggrastr)
library(cowplot)
library(ggsci)

source("config/config.R")

# -- Parameters (result-changing) ---------------------------------------------
min_cells    <- 3
min_features <- 200
n_variable   <- 2000
dims_use     <- 1:20
cluster_resolution <- 0.2
marker_min_pct <- 0.1
marker_logfc   <- 0.25
marker_padj    <- 0.05

tfs <- c("OTX2", "TEAD1")

cell_type_colours <- c(
  "Epithelial"   = "#183D68",
  "Mesenchymal"  = "#b2db87",
  "NeuroGlia"    = "#e187cb",
  "Endothelial"  = "#b24646",
  "Immune"       = "#64cccf"
)

set.seed(random_seed)

# =============================================================================
# Load counts and published metadata
# =============================================================================

chp_gse168704 <- CreateSeuratObject(
  counts = Read10X(mod05_counts_dir, gene.column = 1),
  min.cells = min_cells,
  min.features = min_features,
  project = "chp"
)

chp_meta <- read_table(
  gzfile(mod05_metadata_tsv),
  col_names = TRUE
) %>%
  column_to_rownames(var = "cellBC") %>%
  dplyr::slice(match(rownames(chp_gse168704@meta.data), rownames(.))) %>%
  as.data.frame()

chp_gse168704@meta.data <- cbind(chp_gse168704@meta.data, chp_meta)

# =============================================================================
# Normalization, Harmony integration and clustering
# =============================================================================

chp_gse168704 <- chp_gse168704 %>%
  NormalizeData() %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = n_variable) %>%
  ScaleData() %>%
  RunPCA() %>%
  RunHarmony(group.by.vars = "orig.ident") %>%
  RunUMAP(dims = dims_use, reduction = "harmony") %>%
  FindNeighbors(dims = dims_use, reduction = "harmony") %>%
  FindClusters(resolution = cluster_resolution)

save_fig(
  DimPlot(chp_gse168704, group.by = "cell.id", cols = cell_type_colours) +
    labs(title = "GSE168704"),
  "05_UMAP_celltype_GSE168704", mod05_figure_dir,
  width = 6, height = 5
)

# =============================================================================
# TF expression
# =============================================================================

save_fig(
  FeaturePlot(
    chp_gse168704,
    order = FALSE,
    features = str_to_title(tfs),
    reduction = "umap",
    ncol = 2
  ),
  "05_FeaturePlot_TFs", mod05_figure_dir,
  width = 10, height = 5
)

save_fig(
  Nebulosa::plot_density(
    chp_gse168704,
    features = "Otx2",
    reduction = "umap",
    pal = "cividis",
    size = 0.5,
    na.value = "#F6EEB3"
  ),
  "05_density_Otx2", mod05_figure_dir,
  width = 6, height = 5
)

density_plots <- lapply(seq_along(str_to_title(tfs)), function(i) {
  Nebulosa::plot_density(
    chp_gse168704,
    features = str_to_title(tfs)[i],
    pal = "cividis",
    raster = TRUE,
    size = 0.8
  ) &
    theme(legend.position = "none")
})

save_fig(
  plot_grid(plotlist = density_plots, ncol = 2),
  "05_density_TFs", mod05_figure_dir,
  width = 10, height = 5
)

# =============================================================================
# Cluster markers and cell type composition
# =============================================================================

Idents(chp_gse168704) <- chp_gse168704$cell.id

chp_gse168704.markers <- FindAllMarkers(
  chp_gse168704,
  only.pos = TRUE,
  min.pct = marker_min_pct,
  return.thresh = marker_padj,
  logfc.threshold = marker_logfc
)
write.csv(
  chp_gse168704.markers,
  file.path(mod05_output_dir, "05_markers_by_celltype_GSE168704.csv"),
  row.names = FALSE
)

cell_fraction <- table(chp_gse168704$cell.id) %>%
  as.data.frame() %>%
  mutate(frac = Freq / sum(Freq)) %>%
  mutate(Var1 = fct_reorder(Var1, frac, .desc = TRUE))

save_fig(
  ggplot(cell_fraction, aes(Var1, frac, fill = Var1)) +
    geom_col(color = "black", width = 0.7) +
    theme_classic() +
    scale_y_continuous(expand = c(0, 0)) +
    ggsci::scale_fill_jama() +
    labs(x = NULL, y = "Cell Fraction", title = "GSE168704") +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14),
      axis.line.x = element_line(color = "black", linewidth = 0.6),
      axis.line.y = element_line(color = "black", linewidth = 0.6),
      axis.title = element_text(color = "black", size = 12),
      axis.text.x = element_text(color = "black", size = 10, angle = 30, hjust = 1),
      axis.text.y = element_text(color = "black", size = 10),
      legend.position = "none"
    ),
  "05_cell_fraction_GSE168704", mod05_figure_dir,
  width = 5, height = 5
)

saveRDS(chp_gse168704, file.path(mod05_output_dir, "05_gse168704_annotated.rds"))
