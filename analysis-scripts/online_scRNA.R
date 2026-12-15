# =============================================================================
# online scRNA (Shiweiyang et al. human prenatal atlas, GSE157329)
#
# Inputs (public): GSE157329 matrix, cell_annotate.txt, tf288.txt, features.tsv.gz,
#        41556_2023_1108_MOESM4_ESM.xlsx (UMAP coordinates)
# =============================================================================

# -- Paths -------------------------------------------------------------------
# Directory with the GSE157329 matrix and the annotation files.
dirsc   <- "./shiweiyang-NCB-all_tissue-human/newreformat/"
diranno <- "./shiweiyang-NCB-all_tissue-human/"
library(Seurat)
library(tidyverse)
library(magrittr)

# Shared palettes and helpers (pals_celltype, downsample_seurat, ...).
source("functions_server.R")

## 01 data loading: GSE157329 (Shiweiyang et al. human prenatal scRNA atlas)
list.files(dirsc)
mat <- Read10X(dirsc)
anyDuplicated(colnames(mat))
head(colnames(mat)[duplicated(colnames(mat))])
rownames(mat) <- make.unique(rownames(mat))
colnames(mat) <- make.unique(colnames(mat), sep = "-")
shiweiyang4.6scRNA <- CreateSeuratObject(
  counts = mat,
  min.cells = 3,
  min.features = 200,
  project = 'atissuescRNA'
)

head(shiweiyang4.6scRNA@meta.data)
rm(mat)
shiweiyang4.6scRNA
cellinform <- read.table(paste0(diranno, 'cell_annotate.txt'), sep = '\t', header = T)
if (!"cell_id" %in% names(cellinform) || anyDuplicated(cellinform$cell_id)) {
  stop("cell_annotate.txt must contain unique cell_id values.")
}
meta_idx <- match(colnames(shiweiyang4.6scRNA), cellinform$cell_id)
if (anyNA(meta_idx)) {
  stop(sum(is.na(meta_idx)), " cells are missing from cell_annotate.txt.")
}
cellinform <- cellinform[meta_idx, , drop = FALSE]
cellinform <- cellinform[, setdiff(names(cellinform),
                                   names(shiweiyang4.6scRNA@meta.data)),
                         drop = FALSE]
shiweiyang4.6scRNA@meta.data <- cbind(shiweiyang4.6scRNA@meta.data, cellinform)
shiweiyang4.6scRNA@meta.data$stage_tissue <- paste(shiweiyang4.6scRNA@meta.data$stage, '_', shiweiyang4.6scRNA@meta.data$dissection_part)
shiweiyang4.6scRNA[['orig.ident']] <- shiweiyang4.6scRNA[['stage_tissue']]

# basic QC metrics
length(grep('^MT-', rownames(shiweiyang4.6scRNA)))
shiweiyang4.6scRNA[['percent.mt']] <- PercentageFeatureSet(shiweiyang4.6scRNA, pattern = "^MT-")
# ribosomal gene fraction
length(grep('^RP[SL]', rownames(shiweiyang4.6scRNA)))
shiweiyang4.6scRNA[['percent.ribo']] <- PercentageFeatureSet(shiweiyang4.6scRNA, pattern = '^RP[SL]')
# haemoglobin gene fraction
### method 1
grep('^HB[^(P)]', rownames(shiweiyang4.6scRNA))
length(grep('^HB[^(P)]', rownames(shiweiyang4.6scRNA)))
shiweiyang4.6scRNA[['percent.hb']] <- PercentageFeatureSet(shiweiyang4.6scRNA, pattern = '^HB[^(P)]')

features <- colnames(shiweiyang4.6scRNA@meta.data)[c(1, 2, 16)]
VlnPlot(shiweiyang4.6scRNA, features = c('total_UMIs', 'percent.mt', 'nCount_RNA'),
        group.by = 'stage_tissue',
        pt.size = 0, ncol = 3) + NoLegend()

# normalise and score the cell cycle
shiweiyang4.6scRNA %<>% NormalizeData()
s.genes <- Seurat::cc.genes.updated.2019$s.genes
g2m.genes <- Seurat::cc.genes.updated.2019$g2m.genes
shiweiyang4.6scRNA %<>% CellCycleScoring(s.features = s.genes,
                                         g2m.features = g2m.genes,
                                         set.ident = TRUE)

# variable features -> HVG (transcription factors) -> scale -> PCA -> neighbours
hvg_tf <- scan(paste0(dirsc, 'tf288.txt'), what = character(0)) # 288
ensmeblid <- read.table(gzfile(paste0(dirsc, 'features.tsv.gz')), header = F)
hvg_tf_id <- ensmeblid[ensmeblid$V1 %in% hvg_tf, ]$V2
features <- hvg_tf_id
# tSNE (not used): shiweiyang4.6scRNA %<>% RunTSNE(npcs = 30, n.neighbors = 20,
#                                                   min.dist = 0.1)
shiweiyang4.6scRNA %<>%
  FindVariableFeatures() %>%
  ScaleData(features = features,
            vars.to.regress = c("nFeature_RNA", "percent.mt")) %>%
  RunPCA(npcs = 50, features = features) %>%
  FindNeighbors(dims = 1:30) %>%
  FindClusters(resolution = 0.5, k.param = 30) %>%
  RunUMAP(dims = 1:30, n.neighbors = 20, min.dist = 0.1)

# read the UMAP coordinates from the supplementary file
swy_umap_loc <- readxl::read_xlsx(paste0(diranno, '41556_2023_1108_MOESM4_ESM.xlsx')) %>%
  as.data.frame()
# only 184,138 cells overlap with the published object
# keep these cells
shiweiyang4.6scRNA <- subset(shiweiyang4.6scRNA, subset =
                               cell_id %in% swy_umap_loc$cell)

# order the coordinates according to the Seurat object
# 1. extract the coordinates and make sure UMAP_1/UMAP_2 are numeric
umap_coords <- swy_umap_loc[, c("UMAP_1", "UMAP_2")]
umap_coords$UMAP_1 <- as.numeric(as.character(umap_coords$UMAP_1))
umap_coords$UMAP_2 <- as.numeric(as.character(umap_coords$UMAP_2))

# 2. align cells by match() on cell_id
# row index of each cell_id in swy_umap_loc$cell
idx <- match(shiweiyang4.6scRNA$cell_id, swy_umap_loc$cell)

if (anyDuplicated(swy_umap_loc$cell)) {
  stop("The supplementary UMAP table contains duplicated cell IDs.")
}

# 3. check for unmatched cells (NA means the loc file lacks them)
if(any(is.na(idx))) {
  print(paste("warning:", sum(is.na(idx)), "cells not found in the coordinate file!"))
} else {
  print("all cell names matched, no NA.")
}

# 4. aligned coordinates, rownames forced to the Seurat cell names
aligned_matrix <- as.matrix(umap_coords[idx, ])
rownames(aligned_matrix) <- colnames(shiweiyang4.6scRNA)

# 5. check the matrix for NA
if(any(is.na(aligned_matrix))) {
  stop("NA in the coordinate matrix - check swy_umap_loc for missing entries!")
}

new_umap <- CreateDimReducObject(
  embeddings = aligned_matrix,
  key = "UMAP_",
  assay = DefaultAssay(shiweiyang4.6scRNA)
)

# 7. replace the old "umap" with the rebuilt embedding
shiweiyang4.6scRNA[["umap"]] <- new_umap

# ---------- end of the core edit ----------

# 8. add the colour information as well
shiweiyang4.6scRNA$color <- swy_umap_loc$color[idx]

DimPlot(shiweiyang4.6scRNA, reduction = "umap", group.by = 'developmental.system', raster = T)
