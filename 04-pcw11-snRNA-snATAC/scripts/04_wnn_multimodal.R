# =============================================================================
# HEOSCHMA - Module 04
# PCW11 snRNA-seq + snATAC-seq multiome of the developing human brain.
#
# Steps:
#   QC of the RNA and ATAC assays -> cell filtering -> marker inspection
#   -> cell type annotation -> weighted nearest neighbour (WNN) embedding
#
# Run from the repository root:
#   Rscript 04-pcw11-snRNA-snATAC/scripts/04_wnn_multimodal.R
#
# The input object (mod04_input_rds in config/config.R) is a processed Seurat
# object holding an `RNA` and an `ATAC` assay, the `umap` and `atacumap`
# embeddings and the `orig.ident` metadata column.
# =============================================================================

options(scipen = 100)

library(Seurat)
library(Signac)
library(ArchR)
library(tidyverse)
library(Nebulosa)
library(ggrastr)
library(cowplot)
library(patchwork)

source("config/config.R")

# -- Parameters (result-changing) ---------------------------------------------
min_features_rna <- 200
max_features_rna <- 10000
max_percent_mt   <- 40
max_percent_ribo <- 25
min_counts_rna   <- 200
max_counts_rna   <- 40000
marker_min_pct   <- 0.2
marker_logfc     <- 0.25
marker_padj      <- 0.05

# Dimensions of the two modalities entering the WNN graph. The first LSI
# component is skipped because it typically captures sequencing depth.
wnn_dims_rna <- 1:50
wnn_dims_atac <- 2:50

# Cluster -> cell type mapping of the manuscript annotation.
identity_mappings <- c(
  "0" = "Epithelial",
  "1" = "Mesenchymal",
  "2" = "Epithelial",
  "3" = "Epithelial",
  "4" = "Endothelial",
  "5" = "Immune",
  "6" = "Epithelial",
  "7" = "Neuronal/Glial",
  "8" = "Mesenchymal"
)

cell_type_colours <- c(
  "Epithelial"      = "#183D68",
  "Mesenchymal"     = "#b2db87",
  "Neuronal/Glial"  = "#e187cb",
  "Endothelial"     = "#b24646",
  "Immune"          = "#64cccf"
)

marker_genes <- c(
  "HTR2C", "ENPP2", "KCNJ13", "AQP1", "COL1A1", "COL1A2", "COL3A1",
  "ADAM12", "DCN", "LUM", "PEAR1", "CXCL12", "FLT1", "PLVAP", "PECAM1",
  "PTPRC", "HMHA1", "P2RY6", "LY86", "SLC1A3"
)

tfs <- c("OTX2", "TEAD1")

set.seed(random_seed)

# =============================================================================
# Load and QC
# =============================================================================

pcw11_rna_atac <- readRDS(mod04_input_rds)
DefaultAssay(pcw11_rna_atac) <- "RNA"

pcw11_rna_atac[["percent.mt"]] <- PercentageFeatureSet(pcw11_rna_atac, pattern = "^MT-")
pcw11_rna_atac[["percent.ribo"]] <- PercentageFeatureSet(pcw11_rna_atac, pattern = "^RP[SL]")

save_fig(
  VlnPlot(
    pcw11_rna_atac,
    group.by = "orig.ident",
    ncol = 3,
    features = c("percent.mt", "nCount_RNA", "nFeature_RNA", "nCount_ATAC", "nFeature_ATAC"),
    pt.size = 0,
    cols = "red"
  ),
  "04_QC_violin", mod04_figure_dir,
  width = 10, height = 6
)

save_fig(
  DimPlot(pcw11_rna_atac, reduction = "umap"),
  "04_UMAP_all_cells", mod04_figure_dir,
  width = 6, height = 5
)

save_fig(
  FeaturePlot(pcw11_rna_atac, reduction = "umap", features = marker_genes, ncol = 5),
  "04_FeaturePlot_marker_genes", mod04_figure_dir,
  width = 15, height = 9
)

# =============================================================================
# Cell filtering
# =============================================================================

pcw11_rna_atac1 <- subset(
  pcw11_rna_atac,
  subset = nFeature_RNA > min_features_rna &
    nFeature_RNA < max_features_rna &
    percent.mt < max_percent_mt &
    percent.ribo < max_percent_ribo &
    nCount_RNA < max_counts_rna &
    nCount_RNA > min_counts_rna
)

# UMI and gene count distributions of the retained cells.
plot_count_hist <- function(values, xlab, binwidth, label_y, title) {
  ggplot(data.frame(value = values), aes(x = value)) +
    geom_histogram(binwidth = binwidth, fill = "#00DFFF", color = "black") +
    geom_vline(
      xintercept = mean(values),
      color = "red", linetype = "dashed", linewidth = 1
    ) +
    labs(title = title, x = xlab, y = "Cell frequency") +
    annotate(
      "text",
      x = mean(values), y = label_y,
      label = paste("mean =", round(mean(values))),
      color = "red", hjust = -0.1, size = 5
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14),
      axis.line.x = element_line(color = "black", linewidth = 0.6),
      axis.line.y = element_line(color = "black", linewidth = 0.6),
      axis.title = element_text(color = "black", size = 12),
      axis.text = element_text(color = "black", size = 10)
    )
}

save_fig(
  plot_count_hist(pcw11_rna_atac1$nCount_RNA,
                  "UMI count", 250, 500, "Number of UMI count per cell"),
  "04_hist_UMI_count_filtered", mod04_figure_dir,
  width = 6, height = 5
)

save_fig(
  plot_count_hist(pcw11_rna_atac$nFeature_RNA,
                  "Gene count", 150, 450, "Number of genes per cell"),
  "04_hist_gene_count_all", mod04_figure_dir,
  width = 6, height = 5
)

# =============================================================================
# Cell type annotation
# =============================================================================

pcw11_rna_atac <- RenameIdents(pcw11_rna_atac, identity_mappings)
pcw11_rna_atac$CellType <- Idents(pcw11_rna_atac)

pcw11_rna_atac1 <- RenameIdents(pcw11_rna_atac1, identity_mappings)
pcw11_rna_atac1$CellType <- Idents(pcw11_rna_atac1)

save_fig(
  (DimPlot(pcw11_rna_atac1, reduction = "umap", group.by = "CellType", cols = cell_type_colours) |
     DimPlot(pcw11_rna_atac1, reduction = "atacumap", group.by = "CellType",
             cols = cell_type_colours, order = TRUE)) +
    plot_layout(ncol = 2),
  "04_UMAP_RNA_ATAC_celltype", mod04_figure_dir,
  width = 12, height = 5
)

# =============================================================================
# Cluster markers and top-50 average expression heat map
# =============================================================================

Idents(pcw11_rna_atac) <- pcw11_rna_atac$CellType
DefaultAssay(pcw11_rna_atac) <- "RNA"

pcw11_rna_atac.markers <- FindAllMarkers(
  pcw11_rna_atac,
  only.pos = TRUE,
  min.pct = marker_min_pct,
  return.thresh = marker_padj,
  logfc.threshold = marker_logfc
)
write.csv(
  pcw11_rna_atac.markers,
  file.path(mod04_output_dir, "04_markers_by_celltype.csv"),
  row.names = FALSE
)

top50 <- pcw11_rna_atac.markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  slice_head(n = 50) %>%
  ungroup()

avg_exp <- AverageExpression(
  object = pcw11_rna_atac,
  features = unique(top50$gene),
  group.by = "CellType",
  assays = "RNA"
)

# pheatmap draws on a grid device, so it writes its own files.
pheatmap_args <- list(
  mat = avg_exp$RNA,
  scale = "row",
  color = colorRampPalette(c("white", "#FFE5B4", "orange", "darkred"))(100),
  show_rownames = FALSE,
  show_colnames = TRUE,
  fontsize_row = 8,
  main = "Top 50 Markers Average Expression",
  border_color = NULL,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  width = 6,
  height = 7
)
do.call(pheatmap::pheatmap, c(pheatmap_args,
  list(filename = file.path(mod04_figure_dir, "04_heatmap_top50_markers.pdf"))))
do.call(pheatmap::pheatmap, c(pheatmap_args,
  list(filename = file.path(mod04_figure_dir, "04_heatmap_top50_markers.png"), res = 300)))

# =============================================================================
# TF density plots and weighted nearest neighbour embedding
# =============================================================================

save_fig(
  Nebulosa::plot_density(
    pcw11_rna_atac,
    features = "OTX2",
    reduction = "umap",
    pal = "inferno",
    size = 0.5,
    na.value = "#F6EEB3"
  ),
  "04_density_OTX2_RNA", mod04_figure_dir,
  width = 6, height = 5
)

pcw11_rna_atac <- FindMultiModalNeighbors(
  pcw11_rna_atac,
  reduction.list = list("pca", "lsi"),
  dims.list = list(wnn_dims_rna, wnn_dims_atac)
)

pcw11_rna_atac <- RunUMAP(
  pcw11_rna_atac,
  nn.name = "weighted.nn",
  reduction.name = "wnn.umap",
  reduction.key = "wnnUMAP_"
)

density_plots <- lapply(tfs, function(tf) {
  Nebulosa::plot_density(
    pcw11_rna_atac,
    features = tf,
    reduction = "wnn.umap",
    pal = "inferno",
    raster = TRUE,
    size = 0.8,
    na.value = "#F6EEB3"
  ) &
    theme(legend.position = "none")
})

save_fig(
  plot_grid(plotlist = density_plots, ncol = 2),
  "04_density_TFs_WNN", mod04_figure_dir,
  width = 10, height = 5
)

save_fig(
  (DimPlot(pcw11_rna_atac, reduction = "umap", group.by = "CellType",
           cols = cell_type_colours) |
     DimPlot(pcw11_rna_atac, reduction = "atacumap", group.by = "CellType",
             cols = cell_type_colours) |
     DimPlot(pcw11_rna_atac, reduction = "wnn.umap", group.by = "CellType",
             cols = cell_type_colours, repel = TRUE) + ggtitle("WNN")) +
    plot_layout(ncol = 3),
  "04_UMAP_RNA_ATAC_WNN", mod04_figure_dir,
  width = 16, height = 5
)

saveRDS(pcw11_rna_atac, file.path(mod04_output_dir, "04_pcw11_wnn_annotated.rds"))
