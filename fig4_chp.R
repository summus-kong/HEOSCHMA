# =============================================================================
# Fig. 4 - choroid plexus (ChP), own PCW11 multiome data
#
# PCW11 ChP profiled with 10x multiome (snRNA + snATAC); the same cell
# barcodes carry both modalities, so RNA and ATAC are analysed jointly (WNN).
# W11.rds must contain RNA, ATAC, and the processed ATAC LSI (at least 50 axes).
# The ArchR project must provide matching cells, QC, GeneScoreMatrix, and MotifMatrix.
# =============================================================================

options(scipen = 100)

# Libraries
library(patchwork)
library(Seurat)
library(Signac)
library(ArchR)
library(tidyverse)
library(magrittr)      
library(Nebulosa)
library(ggrastr)
library(cowplot)
library(ggsci)
library(pheatmap)
library(ggrepel)
library(homologene)
source("functions_server.R")
set.seed(1)
addArchRThreads(threads = 12)
addArchRGenome("hg38")

# Paths
work_dir <- "./pcw11_mailuocong_scrnaatac"   # W11.rds, fragments, ArchR project
rds_file <- file.path(work_dir, "W11.rds")
archr_dir <- work_dir                        # ArchR project lives in the same folder
chp_ref_rds <- file.path(work_dir, "..", "chp", "gse168704", "chp_gse168704.rds")
ortholog_map_file <- file.path(work_dir, "human_mouse_orthologs_used.csv")

# Parameters

tfs_finals <- c("OTX2", "TEAD1")

markers <- c("HTR2C", "ENPP2", "KCNJ13", "AQP1",
             "COL1A1", "COL1A2", "COL3A1", "ADAM12", "DCN", "LUM",
             "PEAR1", "CXCL12",
             "FLT1", "PLVAP", "PECAM1",
             "PTPRC", "P2RY6", "LY86",
             "TSPAN5", "SLC1A3")

# Colours

chp_pals <- c("Epithelial" = "#183D68", "Mesenchymal" = "#b2db87",
              "Neuronal/Glial" = "#e187cb", "Endothelial" = "#b24646",
              "Immune" = "#64cccf")

# Part A - Seurat / Signac

# 1. Multiome object and QC
pcw11_multiome <- readRDS(rds_file)
DefaultAssay(pcw11_multiome) <- "RNA"

pcw11_multiome[["percent.mt"]] <- PercentageFeatureSet(pcw11_multiome, pattern = "^MT-")
pcw11_multiome[["percent.ribo"]] <- PercentageFeatureSet(pcw11_multiome, pattern = "^RP[SL]")

VlnPlot(pcw11_multiome, group.by = "orig.ident", ncol = 3,
        features = c("percent.mt", "nCount_RNA", "nFeature_RNA",
                     "nCount_ATAC", "nFeature_ATAC"),
        pt.size = 0, cols = "red")

pcw11_chp_atac <- loadArchRProject(archr_dir)
archr_qc <- as.data.frame(getCellColData(pcw11_chp_atac, c("nFrags", "TSSEnrichment")))
archr_barcodes <- sub("^[^#]+#", "", rownames(archr_qc))
qc_index <- match(colnames(pcw11_multiome), archr_barcodes)
stopifnot(!anyDuplicated(archr_barcodes), !anyNA(qc_index))
pcw11_multiome$nFrags <- archr_qc$nFrags[qc_index]
pcw11_multiome$TSS.enrichment <- archr_qc$TSSEnrichment[qc_index]

pcw11_multiome_qc <- subset(
  pcw11_multiome,
  subset = nFeature_RNA >= 200 & nFeature_RNA <= 40000 &
    nCount_RNA >= 200 & nCount_RNA <= 40000 &
    nFrags >= 200 &
    TSS.enrichment >= 2 &
    percent.mt <= 40 &
    percent.ribo <= 25
)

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

pcw11_multiome <- pcw11_multiome_qc
pcw11_multiome %<>%
  NormalizeData() %>%
  FindVariableFeatures(nfeatures = 2000) %>%
  ScaleData() %>%
  RunPCA(npcs = 50) %>%
  RunUMAP(reduction = "pca", dims = 1:20,
          reduction.name = "umap", reduction.key = "rnaUMAP_")

pcw11_multiome <- RunUMAP(
  pcw11_multiome, reduction = "lsi", dims = 2:50,
  reduction.name = "atacumap", reduction.key = "atacUMAP_"
)

pcw11_multiome %<>%
  FindMultiModalNeighbors(
    reduction.list = list("pca", "lsi"),
    dims.list = list(1:50, 2:50)
  ) %>%
  RunUMAP(
    nn.name = "weighted.nn",
    reduction.name = "wnn.umap",
    reduction.key = "wnnUMAP_"
  ) %>%
  FindClusters(graph.name = "wsnn", resolution = 0.2, random.seed = 1)
pcw11_multiome$wnn_clusters <- Idents(pcw11_multiome)

# 2. Cell-type transfer from the public mouse ChP reference (GSE168704)

chp_gse168704 <- readRDS(chp_ref_rds)
DefaultAssay(chp_gse168704) <- "RNA"
counts_mouse <- GetAssayData(chp_gse168704, assay = "RNA", slot = "counts")
counts_human <- GetAssayData(pcw11_multiome, assay = "RNA", slot = "counts")
ortholog_map <- homologene::homologene(
  rownames(counts_human), inTax = 9606, outTax = 10090
) %>%
  transmute(human = .data[["9606"]], mouse = .data[["10090"]]) %>%
  filter(!is.na(human), !is.na(mouse), human != "", mouse != "") %>%
  distinct()

one_to_one <- !duplicated(ortholog_map$human) &
  !duplicated(ortholog_map$human, fromLast = TRUE) &
  !duplicated(ortholog_map$mouse) &
  !duplicated(ortholog_map$mouse, fromLast = TRUE)
ortholog_map <- ortholog_map[
  one_to_one & ortholog_map$mouse %in% rownames(counts_mouse), , drop = FALSE
]
write.csv(ortholog_map, ortholog_map_file, row.names = FALSE)
message("Label transfer uses ", nrow(ortholog_map), " one-to-one HomoloGene symbol pairs; homologene ",
        as.character(packageVersion("homologene")))

transfer_counts <- counts_human[ortholog_map$human, , drop = FALSE]
rownames(transfer_counts) <- ortholog_map$mouse
chp_transfer_query <- CreateSeuratObject(
  counts = transfer_counts, project = "PCW11_ortholog_transfer",
  min.cells = 0, min.features = 0
)
chp_transfer_query %<>%
  NormalizeData() %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000)
chp_transfer_ref <- subset(chp_gse168704, features = ortholog_map$mouse)
chp_transfer_ref %<>%
  NormalizeData(assay = "RNA") %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000, assay = "RNA") %>%
  ScaleData(assay = "RNA") %>%
  RunPCA(assay = "RNA") %>%
  harmony::RunHarmony(group.by.vars = "orig.ident", assay.use = "RNA",
                      project.dim = TRUE)

chp.anchors <- FindTransferAnchors(
  reference = chp_transfer_ref,
  query = chp_transfer_query,
  dims = 1:20,
  k.anchor = 5,
  k.score = 8,
  npcs = 30,
  k.filter = NA,
  max.features = 3000,
  reference.assay = "RNA",
  query.assay = "RNA",
  reduction = "pcaproject",
  reference.reduction = "harmony"
)
predictions <- TransferData(anchorset = chp.anchors,
                            refdata = chp_transfer_ref$cell.id, dims = 1:20)
pcw11_multiome <- AddMetaData(pcw11_multiome, metadata = predictions)
print(table(pcw11_multiome$predicted.id))

DimPlot(pcw11_multiome, reduction = "wnn.umap", group.by = "wnn_clusters", label = TRUE)
DotPlot(pcw11_multiome, features = markers, group.by = "wnn_clusters") + RotatedAxis()
print(table(pcw11_multiome$wnn_clusters, pcw11_multiome$predicted.id))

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
stopifnot(all(as.character(pcw11_multiome$wnn_clusters) %in% names(identitymappings)))
pcw11_multiome <- RenameIdents(pcw11_multiome, identitymappings)
pcw11_multiome$CellType <- Idents(pcw11_multiome)

DimPlot(pcw11_multiome, reduction = "umap", label = FALSE,
        group.by = "CellType", cols = chp_pals) +
  DimPlot(pcw11_multiome, reduction = "atacumap", label = FALSE,
          group.by = "CellType", cols = chp_pals, order = TRUE)

# 3. Markers and the average-expression heat map
Idents(pcw11_multiome) <- pcw11_multiome$CellType
DefaultAssay(pcw11_multiome) <- "RNA"
pcw11_rna_atac.markers <- FindAllMarkers(
  pcw11_multiome,
  only.pos = TRUE,
  min.pct = 0.2,
  return.thresh = 0.05,
  logfc.threshold = 0.25
)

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

# RNA, ATAC, and WNN UMAPs
DimPlot(pcw11_multiome, reduction = "umap", label = FALSE,
        group.by = "CellType", cols = chp_pals) +
  DimPlot(pcw11_multiome, reduction = "atacumap", label = FALSE,
          group.by = "CellType", cols = chp_pals) +
  DimPlot(pcw11_multiome, reduction = "wnn.umap", group.by = "CellType",
          label = FALSE, cols = chp_pals, repel = TRUE) +
  ggtitle("WNN")

# 4. TF expression and cell-type fractions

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
plot_grid(plotlist = density_plots, ncol = 2)

p_fraction <- table(pcw11_multiome$CellType) %>%
  as.data.frame() %>%
  mutate(frac = Freq / sum(Freq)) %>%
  ggplot(aes(Var1, frac, fill = Var1)) +
  geom_col(color = "black", width = 0.7) +
  theme_classic() +
  scale_y_continuous(expand = c(0, 0)) +
  scale_fill_manual(values = chp_pals) +
  labs(x = NULL, y = "Cell Fraction") +
  theme(plot.title = element_text(hjust = 0.5, size = 14),
        axis.line.x = element_line(color = "black", linewidth = 0.6),
        axis.line.y = element_line(color = "black", linewidth = 0.6),
        axis.title = element_text(color = "black", size = 12),
        axis.text.x = element_text(color = "black", size = 10, angle = 30, hjust = 1),
        axis.text.y = element_text(color = "black", size = 10),
        legend.position = "none")
print(p_fraction)

# Part B - ArchR

# 5. WNN coordinates and cell types

archr_barcodes <- sub("^[^#]+#", "", pcw11_chp_atac$cellNames)
keep_ids <- pcw11_chp_atac$cellNames[archr_barcodes %in% colnames(pcw11_multiome)]
pcw11_chp_atac <- pcw11_chp_atac[keep_ids, ]
archr_barcodes <- sub("^[^#]+#", "", pcw11_chp_atac$cellNames)
seurat_celltype <- pcw11_multiome[[]][archr_barcodes, "CellType"]
pcw11_chp_atac <- addCellColData(
  ArchRProj = pcw11_chp_atac,
  data = as.character(seurat_celltype),
  name = "celltype", cells = pcw11_chp_atac$cellNames, force = TRUE
)

wnn_umap <- Embeddings(pcw11_multiome, reduction = "wnn.umap")[archr_barcodes, , drop = FALSE]
rownames(wnn_umap) <- pcw11_chp_atac$cellNames
colnames(wnn_umap) <- paste0("WNN#UMAP_Dimension_", seq_len(ncol(wnn_umap)))
pcw11_chp_atac@embeddings[["WNN"]] <- S4Vectors::SimpleList(
  df = as.data.frame(wnn_umap),
  params = list(source = "Seurat weighted.nn UMAP")
)

plotEmbedding(ArchRProj = pcw11_chp_atac, colorBy = "cellColData",
              name = "celltype", embedding = "WNN", pal = chp_pals,
              log2Norm = FALSE, rastr = FALSE, size = 0.5, labelMeans = TRUE)

pcw11_chp_atac <- addImputeWeights(pcw11_chp_atac)

# 6. Gene-score plots
p_tf_scores <- plotEmbedding(
  pcw11_chp_atac, rastr = FALSE, size = 0.5, name = tfs_finals,
  colorBy = "GeneScoreMatrix", plotAs = "points",
  pal = Archrpals(set = "whitePurple"), embedding = "WNN"
)
cowplot::plot_grid(plotlist = p_tf_scores, ncol = 2)

p_markers <- plotEmbedding(pcw11_chp_atac, rastr = TRUE, size = 0.5,
                           name = markers, colorBy = "GeneScoreMatrix",
                           plotAs = "points",
                           pal = Archrpals(set = "whitePurple"),
                           embedding = "WNN")
p_markers <- lapply(p_markers, function(x) {
  x + guides(color = "none", fill = "none") +
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_blank(), axis.ticks.y = element_blank())
})
do.call(cowplot::plot_grid, c(list(ncol = 5), p_markers))

# 7. CIS-BP v2 motif deviations
pcw11_chp_atac <- addMotifAnnotations(
  ArchRProj = pcw11_chp_atac, motifSet = "cisbp", version = 2,
  name = "Motif", force = TRUE
)
pcw11_chp_atac <- addBgdPeaks(pcw11_chp_atac, force = TRUE)
pcw11_chp_atac <- addDeviationsMatrix(
  ArchRProj = pcw11_chp_atac, peakAnnotation = "Motif", force = TRUE
)

motif_features <- getFeatures(pcw11_chp_atac,
                              select = paste0("^(", paste(tfs_finals, collapse = "|"), ")_"),
                              useMatrix = "MotifMatrix")
motif_features <- grep("^z:", motif_features, value = TRUE)
p_motif <- plotEmbedding(pcw11_chp_atac, colorBy = "MotifMatrix",
                         name = sort(motif_features),
                         embedding = "WNN",
                         imputeWeights = getImputeWeights(pcw11_chp_atac))
p_motif <- lapply(p_motif, function(x) {
  x + guides(color = "none", fill = "none") +
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_blank(), axis.ticks.y = element_blank())
})
do.call(cowplot::plot_grid, c(list(ncol = 2), p_motif))

motif_mat <- getMatrixFromProject(pcw11_chp_atac, useMatrix = "MotifMatrix")
motif_mat <- SummarizedExperiment::assay(motif_mat, "z")
motif_metadata <- as.data.frame(getCellColData(pcw11_chp_atac, select = "celltype"))
cell_groups <- motif_metadata[colnames(motif_mat), "celltype"]
motif_mean <- sapply(unique(cell_groups), function(ct) {
  Matrix::rowMeans(motif_mat[, cell_groups == ct, drop = FALSE], na.rm = TRUE)
})
motif_mean <- as.data.frame(motif_mean) %>%
  rownames_to_column("motif") %>%
  mutate(tf = str_split_fixed(motif, "_", 2)[, 1])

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
