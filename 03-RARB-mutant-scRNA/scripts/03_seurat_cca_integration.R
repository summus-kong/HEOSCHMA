# =============================================================================
# HEOSCHMA - Module 03
# RARB-mutant / control single-cell RNA-seq.
#
# Steps:
#   Read10X per library -> QC -> doublet removal (DoubletFinder)
#   -> SCTransform -> CCA integration -> clustering -> cell type annotation
#
# Run from the repository root:
#   Rscript 03-RARB-mutant-scRNA/scripts/03_seurat_cca_integration.R
#
# `mod03_cellranger_dir` in config/config.R must contain one sub-directory per
# library (name ending with a digit 1-9), each with an `outs/filtered_feature_bc_matrix`.
# =============================================================================

library(Seurat)
library(harmony)
library(DoubletFinder)
library(tidyverse)
library(patchwork)

source("config/config.R")

# -- Parameters (result-changing) ---------------------------------------------
min_cells      <- 3
min_features   <- 200
max_features   <- 8000
max_percent_mt <- 30
max_percent_ribo <- 25
min_counts     <- 600
counts_upper_quantile <- 0.97
dims_pca       <- 1:30
dims_use       <- 1:20
cluster_resolution <- 0.5
doublet_rate   <- 0.015
doublet_pN     <- 0.25

# Cluster -> cell type mapping of the manuscript annotation.
identity_mappings <- c(
  "0"  = "EC",
  "1"  = "fibroblast",
  "2"  = "CMs",
  "3"  = "fibroblast",
  "4"  = "fibroblast",
  "5"  = "Peric",
  "6"  = "CMs",
  "7"  = "EC",
  "8"  = "EndoC",
  "10" = "macrophages",
  "11" = "blood"
)

cell_type_colours <- c(
  "CMs"         = "#DC5153",
  "EC"          = "#396AA8",
  "fibroblast"  = "#EED01E",
  "Peric"       = "#62A9A1",
  "EndoC"       = "#4AA259",
  "macrophages" = "#F2C1BC",
  "blood"       = "#DE6830"
)

set.seed(random_seed)

# =============================================================================
# Load libraries
# =============================================================================

library_dirs <- list.dirs(mod03_cellranger_dir, recursive = FALSE, full.names = FALSE)
library_dirs <- library_dirs[grepl("[1-9]$", library_dirs)]

sclist <- lapply(library_dirs, function(x) {
  print(x)
  sce <- CreateSeuratObject(
    counts = Read10X(file.path(mod03_cellranger_dir, x, "outs", "filtered_feature_bc_matrix")),
    project = str_replace(x, "_", ""),
    min.cells = min_cells,
    min.features = min_features
  )
  sce[["percent.mt"]] <- PercentageFeatureSet(sce, pattern = "^MT-")
  sce[["percent.ribo"]] <- PercentageFeatureSet(sce, pattern = "^RP[SL]")
  sce[["percent.hb"]] <- PercentageFeatureSet(sce, pattern = "^HB[^(P)]")
  sce
})
names(sclist) <- str_replace(library_dirs, "_", "")

print(sclist[[1]])
print(summary(sclist[[1]]@meta.data$nFeature_RNA))

rarb_scrna <- if (length(sclist) > 1) {
  merge(sclist[[1]], sclist[2:length(sclist)],
        add.cell.ids = str_replace(library_dirs, "_", ""))
} else {
  sclist[[1]]
}

qc_features <- c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent.ribo", "percent.hb")

save_fig(
  VlnPlot(rarb_scrna, features = qc_features, pt.size = 0, group.by = "orig.ident", ncol = 3),
  "03_QC_violin_before_filtering", mod03_figure_dir,
  width = 10, height = 7
)

# =============================================================================
# Cell filtering
# =============================================================================

rarb_scrna1 <- subset(
  rarb_scrna,
  subset = nFeature_RNA > min_features &
    nFeature_RNA < max_features &
    percent.mt < max_percent_mt &
    percent.ribo < max_percent_ribo &
    nCount_RNA < quantile(nCount_RNA, counts_upper_quantile) &
    nCount_RNA > min_counts
)

print(table(rarb_scrna1$orig.ident))

save_fig(
  VlnPlot(rarb_scrna1, features = qc_features, pt.size = 0, group.by = "orig.ident", ncol = 3),
  "03_QC_violin_after_filtering", mod03_figure_dir,
  width = 10, height = 7
)

# =============================================================================
# DoubletFinder, per library
# =============================================================================

scRNAlist <- SplitObject(rarb_scrna1, split.by = "orig.ident")
scRNAlist <- lapply(
  X = scRNAlist,
  FUN = function(pbmc) {
    pbmc <- NormalizeData(pbmc)
    pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
    pbmc <- ScaleData(pbmc)
    pbmc <- RunPCA(pbmc)
    pbmc <- RunUMAP(pbmc, dims = dims_pca)
    pbmc <- FindNeighbors(pbmc, dims = dims_pca)
    pbmc <- FindClusters(pbmc, resolution = cluster_resolution)

    sweep.res.list_pbmc <- paramSweep_v3(pbmc, PCs = dims_pca, sct = FALSE)
    sweep.stats_pbmc <- summarizeSweep(sweep.res.list_pbmc, GT = FALSE)
    bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
    mpK <- as.numeric(as.vector(bcmvn_pbmc$pK[which.max(bcmvn_pbmc$BCmetric)]))

    # Expected doublet number as in the manuscript analysis: the homotypic
    # adjustment is not applied to nExp here.
    nExp_poi <- round(doublet_rate * nrow(pbmc@meta.data))

    pbmc <- doubletFinder_v3(
      pbmc,
      PCs = dims_pca,
      pN = doublet_pN,
      pK = mpK,
      nExp = nExp_poi,
      reuse.pANN = FALSE
    )
    pbmc@meta.data[, "DF_hi.lo"] <- pbmc@meta.data[, ncol(pbmc@meta.data)]
    pbmc
  }
)

# =============================================================================
# SCTransform + CCA integration
# =============================================================================

for (i in seq_along(scRNAlist)) {
  print(i)
  scRNAlist[[i]] <- SCTransform(scRNAlist[[i]])
}

features1 <- SelectIntegrationFeatures(object.list = scRNAlist)
scRNAlist <- PrepSCTIntegration(scRNAlist, anchor.features = features1)

sclist.anchors <- FindIntegrationAnchors(
  object.list = scRNAlist,
  dims = dims_pca,
  normalization.method = "SCT",
  reduction = "cca",
  anchor.features = features1
)

rarb_scrna_cca <- IntegrateData(
  anchorset = sclist.anchors,
  new.assay.name = "CCA",
  normalization.method = "SCT",
  dims = dims_pca
)

rarb_scrna_cca <- rarb_scrna_cca %>%
  RunPCA()

rarb_scrna_cca1 <- rarb_scrna_cca %>%
  RunUMAP(dims = dims_use) %>%
  RunTSNE(dims = dims_use) %>%
  FindNeighbors(dims = dims_use) %>%
  FindClusters(resolution = cluster_resolution)

DefaultAssay(rarb_scrna_cca1) <- "RNA"
rarb_scrna_cca1 <- NormalizeData(rarb_scrna_cca1) %>%
  FindVariableFeatures(nfeatures = 2000) %>%
  ScaleData(features = VariableFeatures(.))

save_fig(
  (DimPlot(rarb_scrna_cca1, reduction = "umap", label = TRUE, group.by = "seurat_clusters") |
     DimPlot(rarb_scrna_cca1, reduction = "umap", group.by = "orig.ident") |
     DimPlot(rarb_scrna_cca1, reduction = "umap", group.by = "DF_hi.lo")) +
    plot_layout(ncol = 3),
  "03_UMAP_clusters_samples_doublets", mod03_figure_dir,
  width = 15, height = 4.5
)

# =============================================================================
# Cell type annotation
# =============================================================================

rarb_scrna_cca1 <- RenameIdents(rarb_scrna_cca1, identity_mappings)
rarb_scrna_cca1$CellType <- Idents(rarb_scrna_cca1)

# Re-embed on the integrated CCA assay after annotation.
DefaultAssay(rarb_scrna_cca1) <- "CCA"
rarb_scrna_cca1 <- rarb_scrna_cca1 %>%
  RunPCA()

rarb_scrna_cca1 <- rarb_scrna_cca1 %>%
  RunUMAP(dims = dims_pca) %>%
  RunTSNE(dims = dims_pca) %>%
  FindNeighbors(dims = dims_pca) %>%
  FindClusters(resolution = cluster_resolution)

DefaultAssay(rarb_scrna_cca1) <- "RNA"
rarb_scrna_cca1 <- rarb_scrna_cca1 %>%
  NormalizeData() %>%
  FindVariableFeatures(nfeatures = 2000) %>%
  ScaleData(features = VariableFeatures(.))

print(unique(rarb_scrna_cca1$CellType))

save_fig(
  DimPlot(
    rarb_scrna_cca1,
    reduction = "umap",
    label = FALSE,
    group.by = "CellType",
    cols = cell_type_colours
  ),
  "03_UMAP_celltype", mod03_figure_dir,
  width = 6, height = 5
)

save_fig(
  DimPlot(
    rarb_scrna_cca1,
    reduction = "umap",
    group.by = "orig.ident",
    pt.size = 0.3
  ),
  "03_UMAP_sample", mod03_figure_dir,
  width = 6, height = 5
)

saveRDS(rarb_scrna_cca1, file.path(mod03_output_dir, "03_rarb_scrna_annotated.rds"))
