# =============================================================================
# Fig. 7 - single-cell RNA-seq of the Nudc cKO mouse embryo (E8.5 / E9.5)
#
# Four 10x libraries: E9.5 WT / KO and E8.5 WT / KO. Genome: mouse (mm10), so
# the gene symbols use "mt-", "Rp" and "Hbb-y".
#
# Steps:
#   1. read the four libraries and merge them
#   2. cell cycle scoring and QC filtering
#   3. standard Seurat workflow (all cells): normalise -> PCA -> Harmony ->
#      UMAP -> clusters
#   4. lineage markers and the mesoderm subset
#   5. standard Seurat workflow on the mesoderm
#   6. QC images: the four excluded-lineage UMAPs and the QC histograms
#   7. marker genes of the seven mesodermal cell types
#   8. cell type labels: UMAP and marker dot plot
#   9. cell type composition (alluvial plot)
#  10. Nudc expression in myocardium: violin plot and tests
#  11. differential expression in myocardium: volcano plot
#  12. GO enrichment bar plot
#
# Inputs (set in -- Paths -- below):
#   the four CellRanger filtered_feature_bc_matrix folders
#   GOenrichment.csv  (GO enrichment table exported from the online tool)
# =============================================================================

# -- Libraries -----------------------------------------------------------------
library(Seurat)
library(DoubletFinder)
library(harmony)
library(magrittr)     # %<>%
library(dplyr)
library(homologene)
library(ggplot2)
library(ggrepel)
library(ggalluvial)

# -- Paths ---------------------------------------------------------------------
# Parent folder with the four CellRanger matrices below it.
data_dir <- "./mousee8.5_e9.5possesedrds/10x"
matrix_subdir <- "filtered_feature_bc_matrix"

# Folder name -> sample id (used for `project`, `orig.ident` and the barcode
# prefix of the merged object).
samples <- c(
  E9_5_WT = "e9.5wt",
  E9_5_KO = "e9.5ko",
  E8_5_WT = "e8.5wt",
  E8_5_KO = "e8.5ko"
)

# GO enrichment table exported from the online tool (used for the GO bar plot).
go_file <- "./mousee8.5_e9.5possesedrds/GOenrichment.csv"

# Differential table of the myocardium cKO vs WT comparison (used in section 11).
de_file <- "./mousee8.5_e9.5possesedrds/wt_cko_de.csv"

set.seed(1234)
# Expected 10x doublet rate used by the DoubletFinder workflow.
doublet_rate <- 0.075

# =============================================================================
# 1. Read the four libraries and merge them
# =============================================================================

# One Seurat object per library (min.cells = 3, min.features = 200).
sc_list <- lapply(names(samples), function(s) {
  counts <- Read10X(data.dir = file.path(data_dir, s, matrix_subdir))
  CreateSeuratObject(counts = counts, project = samples[[s]],
                     min.cells = 3, min.features = 200)
})

# The barcode prefix of each library is its sample id (e9.5wt, e9.5ko, ...).
combine <- merge(x = sc_list[[1]],
                 y = sc_list[-1],
                 add.cell.ids = unname(samples),
                 project = "combine")

# =============================================================================
# 2. Cell cycle scoring and QC filtering
# =============================================================================

# Human cell cycle genes mapped to mouse orthologues (tax 9606 -> 10090).
g2m_genes_h <- homologene(cc.genes$g2m.genes, inTax = 9606, outTax = 10090)
g2m_genes_m <- g2m_genes_h[["10090"]]

s_genes_h <- homologene(cc.genes$s.genes, inTax = 9606, outTax = 10090)
s_genes_m <- s_genes_h[["10090"]]

combine %<>%
  CellCycleScoring(g2m.features = g2m_genes_m,
                   s.features = s_genes_m)

combine[["percent.mt"]] <- PercentageFeatureSet(combine, pattern = "^mt-")
combine[["percent.Rp"]] <- PercentageFeatureSet(combine, pattern = "^Rp")

# QC metric violins before filtering.
print(VlnPlot(combine,
              features = c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent.Rp"),
              pt.size = 0, ncol = 4))

# Cell filter used in the manuscript analysis.
keep_cells <- rownames(combine@meta.data)[
  combine$nFeature_RNA < 9000  &
  combine$nFeature_RNA > 1500
]
combine <- subset(combine, cells = keep_cells)

# Remove doublets after the manuscript gene-count filter.
combine %<>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData(features = VariableFeatures(.)) %>%
  RunPCA(npcs = 30) %>%
  FindNeighbors(dims = 1:30) %>%
  FindClusters(resolution = 0.5)

doublet_sweep <- paramSweep_v3(combine, PCs = 1:30, sct = FALSE)
doublet_stats <- summarizeSweep(doublet_sweep, GT = FALSE)
doublet_pk <- find.pK(doublet_stats)
best_pk <- as.numeric(as.character(doublet_pk$pK[which.max(doublet_pk$BCmetric)]))
expected_doublets <- round(doublet_rate * ncol(combine))
combine <- doubletFinder_v3(
  combine,
  PCs = 1:30,
  pN = 0.25,
  pK = best_pk,
  nExp = expected_doublets,
  reuse.pANN = FALSE,
  sct = FALSE
)
classification_col <- tail(grep("^DF.classifications", colnames(combine@meta.data), value = TRUE), 1)
combine <- subset(
  combine,
  cells = rownames(combine@meta.data)[combine@meta.data[[classification_col]] == "Singlet"]
)

# =============================================================================
# 3. Standard Seurat workflow, Harmony and clustering (all cells)
# =============================================================================

set.seed(1234)
combine %<>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData(features = VariableFeatures(.),
            vars.to.regress = c("percent.mt", "Phase")) %>%
  RunPCA() %>%
  harmony::RunHarmony(reduction = "pca", group.by.vars = "orig.ident",
                      reduction.save = "harmony") %>%
  RunUMAP(dims = 1:15, reduction = "harmony") %>%
  FindNeighbors(dims = 1:15, reduction = "harmony") %>%
  FindClusters(resolution = 10)

print(DimPlot(combine, reduction = "umap", label = TRUE))
print(DimPlot(combine, reduction = "umap", group.by = "seurat_clusters", label = TRUE))
print(DimPlot(combine, reduction = "umap", group.by = "Phase", label = TRUE))

# =============================================================================
# 4. Lineage markers and the mesoderm subset
# =============================================================================

# Markers of the lineages that are removed.
lineage_markers <- list(
  endoderm = c("Epcam", "Foxa2"),
  ectoderm = c("Pou3f1", "Sox2"),
  blood    = c("Hbb-y")
)

for (lineage in names(lineage_markers)) {
  genes <- lineage_markers[[lineage]]
  print(FeaturePlot(combine, features = genes))
  print(DotPlot(combine, features = genes))
}

# Mesodermal clusters kept for the rest of the analysis.
mes_clusters <- c("0", "2", "3", "4", "5", "7", "10", "14")
mes <- subset(combine, cells = colnames(combine)[combine$seurat_clusters %in% mes_clusters])

# =============================================================================
# 5. Standard Seurat workflow on the mesoderm
# =============================================================================

set.seed(1234)
mes %<>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData(features = VariableFeatures(.),
            vars.to.regress = c("percent.mt", "Phase")) %>%
  RunPCA() %>%
  harmony::RunHarmony(reduction = "pca", group.by.vars = "orig.ident",
                      reduction.save = "harmony") %>%
  RunUMAP(dims = 1:15, reduction = "harmony") %>%
  FindNeighbors(dims = 1:15, reduction = "harmony") %>%
  FindClusters(resolution = 10)

# =============================================================================
# 6. QC images: excluded lineages and QC metrics
# =============================================================================

# Embedding of one gene with the lineage label: the same theme for all panels.
qc_embedding <- function(gene, label, x, y, min_cutoff, max_cutoff = NA) {
  FeaturePlot(combine, features = gene, cols = c("#37BEDC", "#FE6500"),
              min.cutoff = min_cutoff, max.cutoff = max_cutoff,
              order = TRUE, pt.size = 0.3) +
    theme(axis.line = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          axis.title = element_blank(),
          plot.title = element_blank()) +
    annotate("text", x = x, y = y, label = label,
             color = "black", size = 6, fontface = "bold.italic") +
    coord_fixed(ratio = 1) + theme(aspect.ratio = 1)
}

print(qc_embedding("Hbb-y",  "Hbb-y+Blood",    -1,   13, "q40"))
print(qc_embedding("Sox2",   "Sox2+Ectoderm",   0,   13, "q35", max_cutoff = "q70"))
print(qc_embedding("Pou3f1", "Pou3f1+Ectoderm", 1.5, 12, "q80", max_cutoff = "q85"))
print(qc_embedding("Epcam",  "Epcam+Endoderm",  1.5, 12, "q50", max_cutoff = "q70"))

# Shared theme of the two QC histograms.
theme_hist <- theme(plot.title = element_text(hjust = 0.5, size = 30),
                    axis.line.x = element_line(color = "black", linewidth = 0.6),
                    axis.line.y = element_line(color = "black", linewidth = 0.6),
                    axis.title = element_text(color = "black", size = 30),
                    axis.text = element_text(color = "black", size = 14))

# UMI count per cell.
umi_counts <- combine@meta.data$nCount_RNA

p_umi_hist <- ggplot(data = combine@meta.data, aes(x = nCount_RNA)) +
  geom_histogram(binwidth = 1200, fill = "#00DFFF", color = "black") +
  geom_vline(aes(xintercept = mean(nCount_RNA)), color = "red",
             linetype = "dashed", linewidth = 1) +
  labs(title = "Number of UMI count per cell",
       x = "UMI count",
       y = "Cell frequency") +
  annotate("text", x = mean(umi_counts), y = 900,
           label = paste("mean =", round(mean(umi_counts))),
           color = "red", hjust = -0.1, size = 5) +
  theme_classic() + theme_hist
print(p_umi_hist)

# Detected genes per cell.
umi_features <- combine@meta.data$nFeature_RNA

p_gene_hist <- ggplot(data = combine@meta.data, aes(x = nFeature_RNA)) +
  geom_histogram(binwidth = 120, fill = "#00DFFF", color = "black") +
  geom_vline(aes(xintercept = mean(nFeature_RNA)), color = "red",
             linetype = "dashed", linewidth = 1) +
  labs(title = "Number of detected genes per cell",
       x = "Gene count",
       y = "Cell frequency") +
  annotate("text", x = 5600, y = 700,
           label = paste("mean =", round(mean(umi_features))),
           color = "red", hjust = -0.1, size = 5) +
  theme_classic() + theme_hist
print(p_gene_hist)

# =============================================================================
# 8. Cell type labels: UMAP and marker dot plot
# =============================================================================

# The seven cell types, in panel order, and their colours.
celltype_levels <- c("Epicardium", "PM", "LPM",
                     "Neural crest-derived mesenchymecell",
                     "Myocardium", "Endothelium", "MP")

celltype_colors <- c(
  "Epicardium"  = "#ea5c6f",
  "PM"          = "#e187cb",
  "LPM"         = "#6a3d9a",
  "Neural crest-derived mesenchymecell" = "#4974a4",
  "Myocardium"  = "#64cccf",
  "Endothelium" = "#f7905a",
  "MP"          = "#b2db87"
)

mes$celltypes <- factor(mes$celltypes, levels = celltype_levels)

p_celltypes <- DimPlot(mes, group.by = "celltypes",
                       cols = celltype_colors, pt.size = 0.5) +
  coord_fixed(ratio = 1) + NoLegend()
print(p_celltypes)

p_marker_dot <- DotPlot(mes,
                        features = c("Isl1", "Irx3", "Tbx1", "Emcn", "Plvap", "Cdh5",
                                     "Actc1", "Acta2", "Tnnt2", "Crabp1", "Dlx2", "Dlx5",
                                     "Foxf1", "Hoxb6", "Fst", "Meox1", "Wt1", "Tbx18"),
                        group.by = "celltypes") +
  scale_size_continuous(name = "Percent Expressed",
                        breaks = c(20, 40, 60, 80, 100)) +
  scale_color_gradient(low = "white", high = "red") +
  theme_bw() +
  theme(axis.title = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "black", linewidth = 0.5),
        panel.border = element_rect(color = "black", linewidth = 1),
        axis.text = element_text(color = "black"),
        axis.ticks = element_line(color = "black"))
print(p_marker_dot)

# =============================================================================
# 9. Cell type composition (alluvial plot)
# =============================================================================

# WT / cKO label per library.
group_map <- c(e8.5wt = "WT", e8.5ko = "cKO", e9.5wt = "WT", e9.5ko = "cKO")

mes$group <- unname(group_map[as.character(mes$orig.ident)])

# Relative abundance of the seven cell types in the two groups. Only the
# proportions are kept (no cell number in the figure or in the output).
comp_prop <- prop.table(table(mes$group, mes$celltypes), margin = 1)

group_data <- as.data.frame(comp_prop, stringsAsFactors = FALSE)
names(group_data) <- c("group", "subgroup", "percent")
group_data$group    <- factor(group_data$group, levels = c("WT", "cKO"))
group_data$subgroup <- factor(group_data$subgroup, levels = celltype_levels)
group_data <- group_data[order(group_data$group, group_data$subgroup), ]
group_data$rates    <- 100 * group_data$percent

p_composition <- ggplot(group_data, aes(x = group,
                                        stratum = subgroup,
                                        alluvium = subgroup,
                                        y = percent,
                                        fill = subgroup,
                                        label = subgroup)) +
  scale_y_continuous(label = scales::percent_format(), expand = c(0, 0)) +
  scale_fill_manual(values = celltype_colors) +
  geom_flow() +
  geom_stratum(width = 0.6, colour = "grey40") +
  theme(axis.title = element_blank(),
        axis.text.x.bottom = element_text(angle = 0, hjust = 1, vjust = 1),
        panel.background = element_blank(),
        axis.line = element_line(color = "black"),
        axis.ticks = element_line(color = "black"),
        axis.text = element_text(size = 12, color = "black"),
        legend.position = "right") +
  labs(fill = "Major") +
  geom_text(aes(label = paste0(round(rates, 1), "%")),
            position = position_stack(vjust = 0.5), size = 3.5)
print(p_composition)

# =============================================================================
# 10. Nudc expression in myocardium: violin plot and tests
# =============================================================================

# Log-normalised Nudc expression of the myocardium cells, both stages together.
myo_cells <- colnames(mes)[mes$celltypes %in% "Myocardium"]

nudc_df <- data.frame(
  Nudc  = as.numeric(GetAssayData(mes, layer = "data", assay = "RNA")["Nudc", myo_cells]),
  group = unname(group_map[as.character(mes$orig.ident[myo_cells])]),
  stage = ifelse(grepl("e9.5", mes$orig.ident[myo_cells]), "E9.5", "E8.5")
)
nudc_df$group <- factor(nudc_df$group, levels = c("WT", "cKO"))

nudc_df$stage <- factor(nudc_df$stage, levels = c("E9.5", "E8.5"))

# Both stages in one figure: two facets share the same y axis (Nudc expression)
# and the same x axis (WT / cKO).
p_nudc <- ggplot(nudc_df, aes(x = group, y = Nudc, fill = group)) +
  geom_violin(alpha = 0.65, width = 1) +
  geom_boxplot(width = 0.15, position = position_dodge(0.9),
               color = "black", outlier.shape = NA) +
  facet_wrap(~ stage) +
  theme_classic() +
  ggsci::scale_color_jama() +
  ggsci::scale_fill_jama() +
  theme(axis.text = element_text(color = "black", size = 20))
print(p_nudc)

# =============================================================================
# 11. Differential expression in myocardium: volcano plot (saved table)
# =============================================================================

# Read the differential table of the myocardium cKO vs WT comparison. Columns:
# gene_name, avg_log2FC, p_val (same table that was saved after FindMarkers).
de <- read.csv(de_file, stringsAsFactors = FALSE)

# Use adjusted P values when available; otherwise use raw P values and label the
# axis accordingly. Clamp zero values to avoid infinite -log10 values.
p_value_column <- if ("p_val_adj" %in% names(de)) "p_val_adj" else "p_val"
if (!p_value_column %in% names(de)) {
  stop("Differential table must contain `p_val` or `p_val_adj`.")
}
de$plot_p_value <- pmax(de[[p_value_column]], .Machine$double.xmin)
de$log10p <- -log10(de$plot_p_value)
de$Sig <- factor(
  ifelse(de$plot_p_value <= 0.05 & abs(de$avg_log2FC) >= 0.25,
         ifelse(de$avg_log2FC <= -0.25, "Down", "up"), "no"),
  levels = c("no", "up", "Down")
)

# Genes labelled in the volcano plot.
genelist <- c("Tnnt1", "Nppb", "Nppa", "Actc1", "Myl2", "Myl3",
              "Foxc1", "Tnni3k", "Hopx", "Tnni3")
label_df <- de[de$gene_name %in% genelist, ]

p_volcano <- ggplot(de, aes(x = avg_log2FC, y = log10p, colour = Sig)) +
  geom_point(size = 2, alpha = 0.65) +
  geom_point(data = label_df, colour = "black", size = 2.5) +
  scale_colour_manual(values = c(no = "#d2dae2", up = "#CC3333", Down = "#0066CC")) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = 4, colour = "black", linewidth = 0.8) +
  geom_hline(yintercept = -log10(0.05), linetype = 4, colour = "black", linewidth = 0.8) +
  geom_label_repel(data = label_df, aes(label = gene_name),
                   size = 3, fill = "#CCFFFF", alpha = 0.65, colour = "black",
                   max.overlaps = 100, force = 8) +
  xlim(-4, 4) + ylim(0, 10) +
  labs(y = if (p_value_column == "p_val_adj") "-Log10(adjusted P)" else "-Log10(P)") +
  theme_classic() +
  theme(axis.text = element_text(color = "black", size = 20))
print(p_volcano)

# =============================================================================
# 12. GO enrichment bar plot
# =============================================================================

go <- read.csv(go_file)

p_go <- ggplot(go, aes(x = -log10(P.Value), y = reorder(X.Term, -log10(P.Value)))) +
  geom_col(fill = "#4974a4", color = "black") +
  geom_text(aes(label = X.Term, x = 0), hjust = 0, size = 8) +
  theme_classic() +
  labs(x = "-Log10(P value)") +
  theme(axis.title.y = element_blank(),
        axis.title.x = element_text(color = "black"),
        axis.text.y = element_blank(),
        axis.text.x = element_text(color = "black"),
        axis.line = element_line(color = "black", linewidth = 0.8),
        axis.ticks = element_line(color = "black"))
print(p_go)
