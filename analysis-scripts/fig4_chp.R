# =============================================================================
# Fig. 4 - choroid plexus (ChP), own PCW11 multiome data
#
# One donor (PCW11) profiled with 10x multiome (snRNA + snATAC); the same cell
# barcodes carry both modalities, so RNA and ATAC are analysed jointly (WNN).
#
# Part A - Seurat / Signac (the results):
#   1. QC of the multiome object (percent.mt, percent.ribo, RNA / ATAC counts)
#   2. cell-type transfer from the public mouse ChP reference (GSE168704)
#      + clustering + manual labels (Epithelial / Mesenchymal / Endothelial /
#      Immune / Neuronal-Glial)
#   3. marker genes -> average-expression heat map of the top 50 per cell type
#   4. TF density plots (OTX2, TEAD1) and the cell-type fractions
#   5. WNN (RNA PCA + ATAC LSI) UMAP
#   6. gene activity per cell type (Signac GeneActivity)
#
# Part B - ArchR (visualisation only; no peak calling, no LSI/clustering):
#   7. load the existing ArchR project, put the WNN UMAP and the Seurat
#      cell-type labels on it
#   8. gene-score plots of the TFs and the marker panel, browser tracks
#   9. motif deviations of the ChP TFs, per-cell-type motif activity
#
# Inputs  (set in -- Paths -- below):
#   W11.rds                  Seurat multiome object (RNA + ATAC assays)
#   W11_A_fragments.tsv.gz   ATAC fragments of the same cells
#   pcw11_chp_atac           ArchR project (fragments, gene scores, motifs)
#   chp_gse168704.rds        mouse ChP reference, saved by fig4_online_mouse_chp.R
# =============================================================================

options(scipen = 100)

# -- Libraries ----------------------------------------------------------------
library(patchwork)
library(Seurat)
library(Signac)
library(ArchR)
library(tidyverse)
library(magrittr)      # %<>%
library(Nebulosa)
library(ggrastr)
library(cowplot)
library(ggsci)
library(pheatmap)
library(ggrepel)

# -- Paths --------------------------------------------------------------------
work_dir <- "./pcw11_mailuocong_scrnaatac"   # W11.rds, fragments, ArchR project
rds_file <- file.path(work_dir, "W11.rds")
frag_file <- file.path(work_dir, "W11_A_fragments.tsv.gz")
archr_dir <- work_dir                        # ArchR project lives in the same folder
chp_ref_rds <- file.path(work_dir, "..", "chp", "gse168704", "chp_gse168704.rds")

# -- Parameters (result-changing) ---------------------------------------------
# ChP transcription factors shown on the density / track / motif panels.
tfs_finals <- c("OTX2", "TEAD1")
# Marker genes of the five cell types.
markers <- c("HTR2C", "ENPP2", "KCNJ13", "AQP1",
             "COL1A1", "COL1A2", "COL3A1", "ADAM12", "DCN", "LUM",
             "PEAR1", "CXCL12",
             "FLT1", "PLVAP", "PECAM1",
             "PTPRC", "P2RY6", "LY86",
             "TSPAN5", "SLC1A3")

# -- Colours ------------------------------------------------------------------
# Cell-type colours of the PCW11 ChP object.
chp_pals <- c("Epithelial" = "#183D68", "Mesenchymal" = "#b2db87",
              "Neuronal/Glial" = "#e187cb", "Endothelial" = "#b24646",
              "Immune" = "#64cccf")

# =============================================================================
# Part A - Seurat / Signac
# =============================================================================

# -- 1. Multiome object and QC -------------------------------------------------
pcw11_multiome <- readRDS(rds_file)
DefaultAssay(pcw11_multiome) <- "RNA"

pcw11_multiome[["percent.mt"]] <- PercentageFeatureSet(pcw11_multiome, pattern = "^MT-")
pcw11_multiome[["percent.ribo"]] <- PercentageFeatureSet(pcw11_multiome, pattern = "^RP[SL]")

VlnPlot(pcw11_multiome, group.by = "orig.ident", ncol = 3,
        features = c("percent.mt", "nCount_RNA", "nFeature_RNA",
                     "nCount_ATAC", "nFeature_ATAC"),
        pt.size = 0, cols = "red")

# Filtered object using the manuscript QC thresholds.
pcw11_multiome_qc <- subset(
  pcw11_multiome,
  subset = nFeature_RNA > 200 & nFeature_RNA < 40000 &
    nCount_RNA > 200 & nCount_RNA < 40000 &
    nCount_ATAC > 200 &
    TSS.enrichment > 2 &
    percent.mt < 40 &
    percent.ribo < 25
)

# QC histograms: UMI count and detected genes.
p_umi <- pcw11_multiome_qc$nCount_RNA %>%
  as.data.frame() %>%
  rename("nCount_RNA" = ".") %>%
  ggplot(aes(x = nCount_RNA)) +
  geom_histogram(binwidth = 250, fill = "#00DFFF", color = "black") +
  geom_vline(aes(xintercept = mean(nCount_RNA)), color = "red",
             linetype = "dashed", linewidth = 1) +
  labs(title = "Number of UMI per cell", x = "UMI count", y = "Cell frequency") +
  annotate("text", x = mean(pcw11_multiome_qc$nCount_RNA), y = 500,
           label = paste("mean =", round(mean(pcw11_multiome_qc$nCount_RNA))),
           color = "red", hjust = -0.1, size = 5) +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, size = 14),
        axis.line.x = element_line(color = "black", linewidth = 0.6),
        axis.line.y = element_line(color = "black", linewidth = 0.6),
        axis.title = element_text(color = "black", size = 12),
        axis.text = element_text(color = "black", size = 10))
print(p_umi)

p_gene <- pcw11_multiome_qc$nFeature_RNA %>%
  as.data.frame() %>%
  rename("nFeature_RNA" = ".") %>%
  ggplot(aes(x = nFeature_RNA)) +
  geom_histogram(binwidth = 150, fill = "#00DFFF", color = "black") +
  geom_vline(aes(xintercept = mean(nFeature_RNA)), color = "red",
             linetype = "dashed", linewidth = 1) +
  labs(title = "Number of genes per cell", x = "Gene count", y = "Cell frequency") +
  annotate("text", x = mean(pcw11_multiome_qc$nFeature_RNA), y = 450,
           label = paste("mean =", round(mean(pcw11_multiome_qc$nFeature_RNA))),
           color = "red", hjust = -0.1, size = 5) +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, size = 14),
        axis.line.x = element_line(color = "black", linewidth = 0.6),
        axis.line.y = element_line(color = "black", linewidth = 0.6),
        axis.title = element_text(color = "black", size = 12),
        axis.text = element_text(color = "black", size = 10))
print(p_gene)

# -- 2. Cell-type transfer from the public mouse ChP reference (GSE168704) ------
# The reference object is saved by fig4_online_mouse_chp.R. Mouse symbols are
# upper-cased so that they match the human gene names.
chp_gse168704 <- readRDS(chp_ref_rds)
counts_mouse <- GetAssayData(chp_gse168704, assay = "RNA", layer = "counts")
rownames(counts_mouse) <- str_to_upper(rownames(counts_mouse))
chp_gse168704[["RNA_human"]] <- CreateAssayObject(counts = counts_mouse)
chp_gse168704 %<>%
  NormalizeData(assay = "RNA_human") %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000,
                       assay = "RNA_human") %>%
  ScaleData(assay = "RNA_human") %>%
  RunPCA(assay = "RNA_human") %>%
  harmony::RunHarmony(group.by.vars = "orig.ident")

chp.anchors <- FindTransferAnchors(
  reference = chp_gse168704,
  query = pcw11_multiome,
  dims = 1:20,
  k.anchor = 5,
  k.score = 8,
  npcs = 30,
  k.filter = NA,
  max.features = 3000,
  reference.assay = "RNA_human",
  query.assay = "RNA",
  reduction = "pcaproject",
  reference.reduction = "harmony"
)
predictions <- TransferData(anchorset = chp.anchors,
                            refdata = chp_gse168704$cell.id, dims = 1:20)
pcw11_multiome <- AddMetaData(pcw11_multiome, metadata = predictions)
print(table(pcw11_multiome$predicted.id))

# Manual labels of the RNA clusters (resolution 0.2) -> the five cell types.
pcw11_multiome <- FindClusters(pcw11_multiome, resolution = 0.2)
identitymappings <- c(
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
pcw11_multiome <- RenameIdents(pcw11_multiome, identitymappings)
pcw11_multiome$CellType <- Idents(pcw11_multiome)

# The QC subset was created before the labels existed; copy them over so the
# UMAPs and the cell-type fraction plot below can group by CellType.
pcw11_multiome_qc$CellType <- pcw11_multiome$CellType[colnames(pcw11_multiome_qc)]

# UMAPs by cell type for the RNA and ATAC embeddings.
DimPlot(pcw11_multiome_qc, reduction = "umap", label = FALSE,
        group.by = "CellType", cols = chp_pals) +
  DimPlot(pcw11_multiome_qc, reduction = "atacumap", label = FALSE,
          group.by = "CellType", cols = chp_pals, order = TRUE)

# -- 3. Markers and the average-expression heat map ----------------------------
Idents(pcw11_multiome) <- pcw11_multiome$CellType
DefaultAssay(pcw11_multiome) <- "RNA"
pcw11_rna_atac.markers <- FindAllMarkers(
  pcw11_multiome,
  only.pos = TRUE,
  min.pct = 0.2,
  return.thresh = 0.05,
  logfc.threshold = 0.25
)

# Top 50 markers per cell type, averaged per cell type.
top50 <- pcw11_rna_atac.markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  slice_head(n = 50) %>%
  ungroup()
avg_exp <- AverageExpression(
  object = pcw11_multiome,
  features = unique(top50$gene),
  group.by = "CellType",
  assays = "RNA",
  slot = "data"
)
avg_matrix <- avg_exp$RNA
my_colors <- colorRampPalette(c("white", "white", "#FFE5B4", "orange", "darkred"))(100)
pheatmap(avg_matrix,
         scale = "row",
         color = my_colors,
         show_rownames = FALSE,
         show_colnames = TRUE,
         fontsize_row = 8,
         main = "Top 50 Markers Average Expression",
         border_color = NULL,
         cluster_rows = FALSE,
         cluster_cols = FALSE)

# -- 4. TF expression and cell-type fractions ---------------------------------
FeaturePlot(pcw11_multiome, features = tfs_finals, order = FALSE, ncol = 3)

# Kernel density of the four ChP TFs on the WNN UMAP.
density_plots <- list()
for (i in seq_along(tfs_finals)) {
  density_plots[[i]] <- Nebulosa::plot_density(
    pcw11_multiome,
    features = tfs_finals[i],
    reduction = "wnn.umap",
    pal = "inferno",
    raster = TRUE,
    size = 0.8,
    na.value = "#F6EEB3"
  ) &
    theme(legend.position = "none")
}
plot_grid(plotlist = density_plots, ncol = 4)

# Percentage of each cell type.
p_fraction <- table(pcw11_multiome_qc$CellType) %>%
  as.data.frame() %>%
  mutate(frac = Freq / sum(Freq)) %>%
  ggplot(aes(Var1, frac, fill = Var1)) +
  geom_col(color = "black", width = 0.7) +
  theme_classic() +
  scale_y_continuous(expand = c(0, 0)) +
  ggsci::scale_fill_jama() +
  labs(x = NULL, y = "Cell Fraction") +
  theme(plot.title = element_text(hjust = 0.5, size = 14),
        axis.line.x = element_line(color = "black", linewidth = 0.6),
        axis.line.y = element_line(color = "black", linewidth = 0.6),
        axis.title = element_text(color = "black", size = 12),
        axis.text.x = element_text(color = "black", size = 10, angle = 30, hjust = 1),
        axis.text.y = element_text(color = "black", size = 10),
        legend.position = "none")
print(p_fraction)

# -- 5. WNN: joint RNA (PCA) + ATAC (LSI) embedding ---------------------------
pcw11_multiome %<>%
  FindMultiModalNeighbors(
    reduction.list = list("pca", "lsi"),
    dims.list = list(1:50, 2:50)
  ) %>%
  RunUMAP(
    nn.name = "weighted.nn",
    reduction.name = "wnn.umap",
    reduction.key = "wnnUMAP_"
  )
DimPlot(pcw11_multiome, reduction = "umap", label = FALSE,
        group.by = "CellType", cols = chp_pals) +
  DimPlot(pcw11_multiome, reduction = "atacumap", label = FALSE,
          group.by = "CellType", cols = chp_pals) +
  DimPlot(pcw11_multiome, reduction = "wnn.umap", group.by = "CellType",
          label = FALSE, cols = chp_pals, repel = TRUE) +
  ggtitle("WNN")

# -- 6. Chromatin activity (Signac GeneActivity) ------------------------------
fragment_obj <- CreateFragmentObject(
  path = frag_file,
  cells = colnames(pcw11_multiome),
  validate.fragments = TRUE
)
Fragments(pcw11_multiome@assays$ATAC) <- NULL
Fragments(pcw11_multiome@assays$ATAC) <- fragment_obj

gene_scores <- GeneActivity(pcw11_multiome, assay = "ATAC",
                            extend.upstream = 5000,
                            extend.downstream = 500)
pcw11_multiome[["GeneActivity"]] <- CreateAssayObject(counts = gene_scores)

DefaultAssay(pcw11_multiome) <- "GeneActivity"
pcw11_multiome %<>%
  NormalizeData(
    assay = "GeneActivity",
    normalization.method = "LogNormalize",
    scale.factor = median(pcw11_multiome$nCount_ATAC)
  )

FeaturePlot(pcw11_multiome, reduction = "atacumap", order = FALSE,
            max.cutoff = "q95", min.cutoff = "q05",
            features = markers, ncol = 5)

# =============================================================================
# Part B - ArchR (visualisation and motifs only)
# =============================================================================
set.seed(1)
addArchRThreads(threads = 12)
addArchRGenome("hg38")

# The ArchR project (Arrow file, gene score matrix, motif deviations) was
# created separately; only its matrices are used here. No peak calling and no
# LSI / clustering is done in this script.
pcw11_chp_atac <- loadArchRProject(archr_dir)

# -- 7. Put the WNN UMAP and the Seurat cell-type labels on the project --------
# Cell-type labels by barcode (<sample>#<barcode>).
archr_barcodes <- sapply(pcw11_chp_atac$cellNames,
                         function(x) strsplit(x, "#")[[1]][2])
seurat_celltype <- pcw11_multiome$CellType
names(seurat_celltype) <- colnames(pcw11_multiome)
pcw11_chp_atac <- addCellColData(
  ArchRProj = pcw11_chp_atac,
  data = as.character(seurat_celltype[archr_barcodes]),
  name = "celltype",
  cells = pcw11_chp_atac$cellNames
)

# Replace the ArchR embedding with the WNN UMAP of the same cells.
wnn_umap <- Embeddings(pcw11_multiome, reduction = "wnn.umap")
colnames(wnn_umap) <- colnames(getEmbedding(pcw11_chp_atac, "IterativeLSIUMAP"))
rownames(wnn_umap) <- paste0("pcw11_chp#", rownames(wnn_umap))
wnn_umap <- wnn_umap[pcw11_chp_atac$cellNames, ]
pcw11_chp_atac@embeddings@listData[["IterativeLSIUMAP"]]@listData[["df"]] <- wnn_umap

plotEmbedding(ArchRProj = pcw11_chp_atac, colorBy = "cellColData",
              name = "celltype", embedding = "IterativeLSIUMAP",
              log2Norm = FALSE, rastr = FALSE, size = 0.5, labelMeans = TRUE)

pcw11_chp_atac <- addImputeWeights(pcw11_chp_atac)

# -- 8. Gene-score plots and browser tracks ------------------------------------
plotEmbedding(pcw11_chp_atac, rastr = FALSE, size = 0.5, name = "OTX2",
              colorBy = "GeneScoreMatrix",
              pal = Archrpals(set = "whitePurple"),
              embedding = "IterativeLSIUMAP")

p_markers <- plotEmbedding(pcw11_chp_atac, rastr = TRUE, size = 0.5,
                           name = markers, colorBy = "GeneScoreMatrix",
                           plotAs = "point",
                           pal = Archrpals(set = "whitePurple"),
                           embedding = "IterativeLSIUMAP")
p_markers <- lapply(p_markers, function(x) {
  x + guides(color = "none", fill = "none") +
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_blank(), axis.ticks.y = element_blank())
})
do.call(cowplot::plot_grid, c(list(ncol = 5), p_markers))

# -- 9. Motif deviations of the ChP TFs ----------------------------------------
# The motif deviations are stored in the project's MotifMatrix; the TFs are
# looked up by name.
motif_features <- getFeatures(pcw11_chp_atac,
                              select = paste(tfs_finals, collapse = "|"),
                              useMatrix = "MotifMatrix")
p_motif <- plotEmbedding(pcw11_chp_atac, colorBy = "MotifMatrix",
                         name = sort(motif_features[1:4]),
                         embedding = "IterativeLSIUMAP",
                         imputeWeights = getImputeWeights(pcw11_chp_atac))
p_motif <- lapply(p_motif, function(x) {
  x + guides(color = "none", fill = "none") +
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_blank(), axis.ticks.y = element_blank())
})
do.call(cowplot::plot_grid, c(list(ncol = 4), p_motif[c(2, 4, 3, 1)]))

# Mean motif deviation per cell type and the rank of the TFs.
motif_mat <- getMatrixFromProject(pcw11_chp_atac, useMatrix = "MotifMatrix")
motif_mat <- assay(motif_mat)
cell_groups <- pcw11_chp_atac$celltype
motif_mean <- sapply(unique(cell_groups), function(ct) {
  rowMeans(motif_mat[, cell_groups == ct, drop = FALSE], na.rm = TRUE)
})
motif_mean <- as.data.frame(motif_mean) %>%
  rownames_to_column("motif") %>%
  mutate(tf = str_split_fixed(motif, "_", 2)[, 1])

# Epithelial (ChP) rank of the four TFs.
motif_mean <- motif_mean %>%
  arrange(desc(Epithelial)) %>%
  mutate(rank = row_number())
motif_rank <- motif_mean %>% dplyr::filter(tf %in% tfs_finals)
ggplot(motif_mean, aes(x = rank, y = Epithelial)) +
  geom_point(color = "grey70", size = 1.5) +
  geom_point(data = motif_rank, color = "red", size = 3) +
  ggrepel::geom_text_repel(data = motif_rank, aes(label = tf),
                           color = "red", size = 4) +
  theme_classic() +
  labs(x = "Motif rank (Epithelial)", y = "Motif deviation score")
