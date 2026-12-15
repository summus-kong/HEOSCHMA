# =============================================================================
# Fig. 4 - choroid plexus (ChP) transcription factor programme
#
# Public mouse choroid plexus scRNA-seq (GSE168704) is re-analysed as an
# independent reference for the ChP TF programme.
#
# Inputs (relative to the working directory, set them in -- Paths -- below):
#   ./chp/gse168704/scrna/                              10x matrix
#   ./chp/gse168704/scrna/GSE168704_sc_metadata.tsv.gz  cell metadata
#
# Outputs: figures only (no object is written to disk).
#
# Steps:
#   1. build the Seurat object and attach the published cell metadata
#   2. normalise -> PCA -> Harmony (by sample) -> UMAP -> cluster
#   3. UMAP by published cell type, TF expression (FeaturePlot / Nebulosa)
#   4. marker genes per cell type and the cell fraction per cell type
# =============================================================================

# -- Libraries ----------------------------------------------------------------
library(tidyverse)   # dplyr / ggplot2 / stringr / readr
library(magrittr)
library(harmony)
library(Seurat)
library(patchwork)
library(Nebulosa)    # kernel density of a gene on the UMAP
library(ggrastr)
library(cowplot)     # plot_grid
library(ggsci)       # scale_fill_jama

# -- Paths --------------------------------------------------------------------
work_dir   <- "./chp/gse168704"                            # dataset folder
matrix_dir <- file.path(work_dir, "scrna")                 # 10x matrix
meta_file  <- file.path(matrix_dir, "GSE168704_sc_metadata.tsv.gz")
# Reference object written at the end of this script and read by fig4_chp.R.
chp_ref_rds <- file.path(work_dir, "chp_gse168704.rds")

# -- Parameters (result-changing) ---------------------------------------------
# ChP transcription factors shown in the panel (human symbols, converted to
# mouse title case where the mouse matrix needs it).
chp_tfs <- c("OTX2", "TEAD1")

# -- Seurat object ------------------------------------------------------------
chp_gse168704 <- CreateSeuratObject(
  counts = Read10X(matrix_dir, gene.column = 1),
  min.cells = 3,
  min.features = 200,
  project = "chp"
)

# Match metadata by cell barcode to prevent silent row misalignment.
chp_meta <- read_table(gzfile(meta_file), col_names = TRUE) %>% as.data.frame()
if (!"cellBC" %in% names(chp_meta) || anyDuplicated(chp_meta$cellBC)) {
  stop("Metadata must contain unique cellBC values.")
}
meta_idx <- match(rownames(chp_gse168704@meta.data), chp_meta$cellBC)
if (anyNA(meta_idx)) {
  stop(sum(is.na(meta_idx)), " cells are missing from the metadata table.")
}
chp_meta <- chp_meta[meta_idx, , drop = FALSE]
rownames(chp_meta) <- chp_meta$cellBC
chp_meta$cellBC <- NULL

# Keep Seurat's existing values for fields already present in the object.
new_meta_cols <- setdiff(names(chp_meta), names(chp_gse168704@meta.data))
chp_gse168704@meta.data <- cbind(
  chp_gse168704@meta.data,
  chp_meta[, new_meta_cols, drop = FALSE]
)

# -- Normalise, integrate, cluster --------------------------------------------
# Harmony removes the sample effect; UMAP and clustering use the top 20 Harmony
# dimensions and resolution 0.2.
chp_gse168704 %<>%
  NormalizeData() %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
  ScaleData() %>%
  RunPCA() %>%
  harmony::RunHarmony(group.by.vars = "orig.ident") %>%
  RunUMAP(dims = 1:20, reduction = "harmony") %>%
  FindNeighbors(dims = 1:20, reduction = "harmony") %>%
  FindClusters(resolution = 0.2)

# -- Colours ------------------------------------------------------------------
# One colour per published ChP cell type.
chp_pals <- c(
  "Epithelial"  = "#183D68",
  "Mesenchymal" = "#b2db87",
  "NeuroGlia"   = "#e187cb",
  "Endothelial" = "#b24646",
  "Immune"      = "#64cccf"
)

# -- UMAP ---------------------------------------------------------------------
# UMAP coloured by the published cell type annotation.
p_umap_celltype <- DimPlot(chp_gse168704, group.by = "cell.id", cols = chp_pals) +
  labs(title = "GSE168704")
print(p_umap_celltype)

# -- TF expression ------------------------------------------------------------
# Expression of the two ChP TFs (FeaturePlot, mouse gene symbols).
p_tf_feature <- FeaturePlot(
  chp_gse168704,
  order = FALSE,
  features = str_to_title(chp_tfs),
  reduction = "umap",
  ncol = 3
)
print(p_tf_feature)

# Single OTX2 density panel (kept from the original script).
Nebulosa::plot_density(
  chp_gse168704,
  features = str_to_title(chp_tfs)[1],
  reduction = "umap",
  pal = "cividis",
  size = 0.5,
  na.value = "#F6EEB3"
)

# Kernel density of the same TFs on the UMAP.
density_plots <- list()
for (i in seq_along(chp_tfs)) {
  density_plots[[i]] <- Nebulosa::plot_density(
    chp_gse168704,
    features = str_to_title(chp_tfs)[i],
    pal = "cividis",
    raster = TRUE,
    size = 0.8
  ) &
    theme(legend.position = "none")
}
plot_grid(plotlist = density_plots, ncol = 4)

# -- Marker genes -------------------------------------------------------------
# Markers are computed per published cell type.
Idents(chp_gse168704) <- chp_gse168704$cell.id
chp_gse168704.markers <- FindAllMarkers(
  chp_gse168704,
  only.pos = TRUE,
  min.pct = 0.1,
  return.thresh = 0.05,
  logfc.threshold = 0.25
)

# -- Cell fraction per cell type ----------------------------------------------
p_cell_fraction <- table(chp_gse168704$cell.id) %>%
  as.data.frame() %>%
  mutate(frac = Freq / sum(Freq)) %>%
  mutate(Var1 = fct_reorder(Var1, frac, .desc = TRUE)) %>%
  ggplot(aes(Var1, frac, fill = Var1)) +
  geom_col(color = "black", width = 0.7) +
  theme_classic() +
  scale_y_continuous(expand = c(0, 0)) +
  ggsci::scale_fill_jama() +
  labs(x = NULL, y = "Cell Fraction") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    axis.line.x = element_line(color = "black", linewidth = 0.6),
    axis.line.y = element_line(color = "black", linewidth = 0.6),
    axis.title = element_text(color = "black", size = 12),
    axis.text.x = element_text(
      color = "black",
      size = 10,
      angle = 30,
      hjust = 1
    ),
    axis.text.y = element_text(color = "black", size = 10),
    legend.position = "none"
  )
print(p_cell_fraction)

# -- Save the reference for fig4_chp.R ------------------------------------------
saveRDS(chp_gse168704, chp_ref_rds)
