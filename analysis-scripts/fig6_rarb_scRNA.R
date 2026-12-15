# =============================================================================
# Fig. 6 - RARB-mutant heart scRNA-seq (24 PCW human heart, two samples)
#
# Two of the five 10x libraries are used, as in the manuscript: S1 (mutant)
# and S2 (control). Sample identifiers are anonymised (S1 / S2).
# The other three libraries in the data folder are read only for the initial
# QC panel and are then dropped, so the downstream analysis contains exactly
# two samples.
#
# Inputs (set in -- Paths -- below):
#   <data_dir>/<sample>/outs/filtered_feature_bc_matrix   Cell Ranger output
#   <out_dir>/RARB_mut_diff_analysis.csv                  differential table
#
# Outputs:
#   <backup_dir>/rarb_mut_scRNA.rds   integrated object of the two samples
#
# Steps:
#   1. read the 5 libraries, QC, merge                    (for the QC panel only)
#   2. keep the 2 samples used in the paper, QC each, merge
#   3. DoubletFinder per sample -> SCTransform -> CCA integration
#   4. cluster and annotate the QC-passing cells
#   5. cell-type markers; volcano plot from the saved differential table
#   6. NUDC density plots, GO module scores per sample
# =============================================================================

# -- Libraries ----------------------------------------------------------------
# Seurat's `DimPlot(a) + DimPlot(b)` panel composition needs patchwork.
library(patchwork)
library(Seurat)
library(harmony)
library(DoubletFinder)
library(tidyverse)
library(magrittr)      # %<>%
library(Nebulosa)
library(ggrastr)
library(ggrepel)
library(ggpubr)
library(ggsci)
library(GO.db)
library(org.Hs.eg.db)

# -- Paths --------------------------------------------------------------------
data_dir   <- "./human_heart_scrna/"
backup_dir <- "./2026back_up"   # cached RDS objects
out_dir    <- "./2026back_up"   # tables

# -- Parameters (result-changing) ---------------------------------------------
# The two libraries of the manuscript: S1 = mutant, S2 = control.
# Order matters: [[1]] = S1 (mutant), [[2]] = S2 (control), as in the merge.
samples_used <- c("S1", "S2")
# Doublet rate passed to DoubletFinder (nExp_poi = doublet_rate * n_cells).
doublet_rate <- 0.075

# Cached objects.
integrated_rds <- file.path(backup_dir, "rarb_mut_scRNA.rds")
de_csv         <- file.path(out_dir, "RARB_mut_diff_analysis.csv")

# -- Read the five libraries (QC panel only) ----------------------------------
all_dirs <- list.dirs(data_dir, full.names = FALSE, recursive = FALSE)

sclist <- lapply(all_dirs, function(x) {
  print(x)
  sce <- CreateSeuratObject(
    counts = Read10X(file.path(data_dir, x, "outs", "filtered_feature_bc_matrix")),
    project = str_replace(x, "_", ""),
    min.cells = 3,
    min.features = 200
  )
  # Cell Ranger V9 writes gene names as GRCh38-<name>; strip the prefix.
  rownames(sce) <- str_replace_all(rownames(sce), "GRCh38-", "")
  sce[["percent.mt"]] <- PercentageFeatureSet(sce, pattern = "^MT-")
  sce[["percent.ribo"]] <- PercentageFeatureSet(sce, pattern = "^RP[SL]")
  sce[["percent.hb"]] <- PercentageFeatureSet(sce, pattern = "^HB[^(P)]")
  sce
})
names(sclist) <- all_dirs

# Merge all five libraries for QC plots instead of showing only the first one.
feats <- c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent.ribo", "percent.hb")
qc_all_samples <- merge(
  x = sclist[[1]],
  y = sclist[-1],
  add.cell.ids = names(sclist),
  project = "RARB_scRNA_QC"
)
VlnPlot(qc_all_samples, features = feats, pt.size = 0,
        group.by = "orig.ident", ncol = 3)

# -- Keep the two samples of the manuscript ------------------------------------
sclist_two <- sclist[samples_used]

# Apply the manuscript QC thresholds to both libraries.
sclist_two <- lapply(sclist_two, function(obj) {
  subset(
    obj,
    subset = nFeature_RNA > 300 &
      nFeature_RNA < 8000 &
      percent.mt < 20
  )
})
rarb_scrna <- merge(sclist_two[[2]], sclist_two[[1]],
                    add.cell.ids = samples_used[c(2, 1)])
print(table(rarb_scrna$orig.ident))

# -- Doublet detection + CCA integration (the only CCA run) -------------------
scRNAlist_round1 <- SplitObject(rarb_scrna, split.by = "orig.ident")
scRNAlist_round1 <- lapply(scRNAlist_round1, function(pbmc) {
  pbmc %<>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
    ScaleData() %>%
    RunPCA() %>%
    RunUMAP(dims = 1:30) %>%
    FindNeighbors(dims = 1:30) %>%
    FindClusters(resolution = 0.5)

  # Optimal pK from the paramSweep / find.pK routine.
  sweep.res.list_pbmc <- paramSweep_v3(pbmc, PCs = 1:30, sct = FALSE)
  sweep.stats_pbmc <- summarizeSweep(sweep.res.list_pbmc, GT = FALSE)
  bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
  mpK <- as.numeric(as.vector(bcmvn_pbmc$pK[which.max(bcmvn_pbmc$BCmetric)]))

  # Expected doublets at the configured per-library rate.
  nExp_poi <- round(doublet_rate * nrow(pbmc@meta.data))
  pbmc <- doubletFinder_v3(pbmc, PCs = 1:30, pN = 0.25, pK = mpK,
                           nExp = nExp_poi, reuse.pANN = FALSE)
  pbmc@meta.data[, "DF_hi.lo"] <- pbmc@meta.data[, ncol(pbmc@meta.data)]
  pbmc
})

for (i in seq_along(scRNAlist_round1)) {
  print(i)
  scRNAlist_round1[[i]] <- SCTransform(scRNAlist_round1[[i]])
}
anchor_features1 <- SelectIntegrationFeatures(object.list = scRNAlist_round1,
                                              nfeatures = 2000)
scRNAlist_round1 <- PrepSCTIntegration(scRNAlist_round1, anchor.features = anchor_features1)

anchors_round1 <- FindIntegrationAnchors(object.list = scRNAlist_round1, dims = 1:30,
                                   normalization.method = "SCT",
                                   reduction = "cca",
                                   anchor.features = anchor_features1)
rarb_scrna_cca <- IntegrateData(anchorset = anchors_round1,
                                new.assay.name = "CCA",
                                normalization.method = "SCT", dims = 1:30)

# -- First clustering (RNA assay) ---------------------------------------------
rarb_scrna_cca %<>% RunPCA()
rarb_scrna_round1 <- rarb_scrna_cca %>%
  RunUMAP(dims = 1:20) %>%
  RunTSNE(dims = 1:20) %>%
  FindNeighbors(dims = 1:20) %>%
  FindClusters(resolution = 0.5)

DefaultAssay(rarb_scrna_round1) <- "RNA"
rarb_scrna_round1 %<>%
  NormalizeData() %>%
  FindVariableFeatures(nfeatures = 2000) %>%
  ScaleData(features = VariableFeatures(.))

DimPlot(rarb_scrna_round1, reduction = "umap", label = TRUE,
        group.by = "seurat_clusters") +
  DimPlot(rarb_scrna_round1, reduction = "umap", group.by = "orig.ident") +
  DimPlot(rarb_scrna_round1, reduction = "umap", group.by = "DF_hi.lo")

# Continue with the single QC-filtered, integrated object.
rarb_scrna_round2 <- rarb_scrna_round1

# Marker genes per cluster: CMs, fibroblast-like, EC, macrophages, EndoC,
# pericytes, blood.
marker_features <- c(
  "TNNT2", "ACTN2", "MYH7",            # cardiomyocytes
  "COL1A1", "DCN", "ABCA6",            # fibroblast-like
  "PECAM1", "VWF", "BTNL9", "NOSTRIN", # endothelial
  "RBM47", "CSF1R", "CD163",           # macrophages
  "SMOC1",                             # endocardial
  "EGFLAM", "RGS5", "GUCY1A2",         # pericytes
  "HBA1", "HBA2", "HBM"                # blood
)
FeaturePlot(rarb_scrna_round2, ncol = 5, features = marker_features, reduction = "umap")
FeaturePlot(rarb_scrna_round2, features = "NUDC", order = TRUE, split.by = "orig.ident")
print(table(rarb_scrna_round2$orig.ident, rarb_scrna_round2$seurat_clusters))

# -- Cell-type labels ---------------------------------------------------------
# Keep every QC-passing cell and retain cluster 9 as unassigned.
identitymappings <- c(
  "0" = "EC",
  "1" = "fibroblast-like",
  "2" = "CMs",
  "3" = "fibroblast-like",
  "4" = "fibroblast-like",
  "5" = "Peric",
  "6" = "CMs",
  "7" = "EC",
  "8" = "EndoC",
  "9" = "unassigned",
  "10" = "macrophages",
  "11" = "blood"
)
rarb_scrna_round2 <- RenameIdents(rarb_scrna_round2, identitymappings)
rarb_scrna_round2$CellType <- Idents(rarb_scrna_round2)

# Colour per cell type.
colsab <- c(
  "#DC5153",  # CMs
  "#396AA8",  # EC
  "#EED01E",  # fibroblast-like
  "#62A9A1",  # Peric
  "#4AA259",  # EndoC
  "#F2C1BC",  # macrophages
  "#DE6830",  # blood
  "#BDBDBD"   # unassigned
)
names(colsab) <- c("CMs", "EC", "fibroblast-like", "Peric", "EndoC",
                   "macrophages", "blood", "unassigned")

DimPlot(rarb_scrna_round2, reduction = "umap", label = FALSE,
        group.by = "CellType", cols = colsab)
DimPlot(rarb_scrna_round2, reduction = "umap", group.by = "orig.ident", pt.size = 0.3)

saveRDS(rarb_scrna_round2, integrated_rds)

# -- Cell-type markers --------------------------------------------------------
rarb_scrna_round2 <- readRDS(integrated_rds)
DefaultAssay(rarb_scrna_round2) <- "RNA"
Idents(rarb_scrna_round2) <- rarb_scrna_round2$CellType
rarb_scrna_cca2.markers <- FindAllMarkers(
  rarb_scrna_round2,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

# -- Differential expression in cardiomyocytes (S1 vs S2) ---------------------
# The differential table was computed once and is read from disk.
seuratmarkers <- read_csv(de_csv) %>%
  mutate(color = case_when(
    Sig == "up" ~ "#CC3333",
    Sig == "Down" ~ "#0066CC",
    Sig == "no" ~ "#d2dae2",
    TRUE ~ NA
  ))

# Heart genes highlighted on the volcano.
genes <- c(
  "GJA1", "MEF2C", "KCNJ2", "MYL3", "PKP2", "SLC8A1",
  "TNNT3", "PROX1", "FGF12", "DMD", "BMP7", "TBX20"
)

ggplot(seuratmarkers, aes(x = avg_log2FC, y = log10fdr, colour = Sig)) +
  geom_point(aes(color = color), alpha = 0.65, size = 2) +
  geom_point(data = seuratmarkers %>% filter(gene_name %in% genes),
             size = 2, fill = "black", color = "black") +
  scale_color_identity() +
  geom_vline(xintercept = c(-0.25, 0.25), lty = 2, col = "black", lwd = 0.8) +
  geom_hline(yintercept = -log10(0.05), lty = 2, col = "black", lwd = 0.8) +
  annotate(geom = "text", x = -3, y = 180, label = "1504", size = 5) +
  annotate(geom = "text", x = 2, y = 180, label = "684", size = 5) +
  theme_classic() +
  theme(axis.text.y = element_text(color = "black", size = 20),
        axis.text.x = element_text(color = "black", size = 20)) +
  xlim(-4, 4) +
  ggrepel::geom_label_repel(
    data = seuratmarkers %>% filter(gene_name %in% genes),
    aes(label = gene_name),
    size = 3, fill = "#CCFFFF", alpha = 0.65, color = "black",
    max.overlaps = 100, force = 8
  )

# -- NUDC density on the UMAP -------------------------------------------------
ggrastr::rasterize(
  Nebulosa::plot_density(rarb_scrna_round2, c("NUDC"),
                         reduction = "umap", pal = "magma", size = 0.5),
  dpi = 300
)
# Per sample, same colour limits so the panels are comparable.
Nebulosa::plot_density(
  subset(rarb_scrna_round2, orig.ident == "S2"),
  c("NUDC"),
  reduction = "umap", pal = "magma",
  limits = c(0.0, 0.025), size = 0.5, na.value = "#F6EEB3"
) +
  annotate(geom = "text", x = 5, y = 13, label = "S2")
Nebulosa::plot_density(
  subset(rarb_scrna_round2, orig.ident == "S1"),
  c("NUDC"),
  reduction = "umap", pal = "magma",
  limits = c(0.0, 0.025), size = 0.5, na.value = "#F6EEB3"
) +
  annotate(geom = "text", x = 5, y = 13, label = "S1")

# -- GO module scores per sample ----------------------------------------------
go_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = keys(org.Hs.eg.db, "SYMBOL"),
  columns = c("GO"),
  keytype = "SYMBOL"
)
go_info <- AnnotationDbi::select(
  GO.db,
  keys = unique(go_map$GO),
  columns = c("TERM"),
  keytype = "GOID"
)
all_go_terms <- go_map %>%
  filter(!is.na(GO)) %>%
  group_by(GO) %>%
  summarise(geneID = paste(unique(SYMBOL), collapse = "/"), .groups = "drop") %>%
  left_join(go_info, by = c("GO" = "GOID")) %>%
  rename(ID = GO, Description = TERM)

# Six heart-related GO terms used for the module score panel.
terms <- c("GO:0002027", "GO:0007507", "GO:0008016",
           "GO:0061337", "GO:0060048", "GO:0086004")
goterms_heart <- all_go_terms[all_go_terms$ID %in% terms, ]
gene_list <- strsplit(goterms_heart$geneID, "/")
names(gene_list) <- make.names(goterms_heart$Description)

for (i in seq_along(gene_list)) {
  nm <- names(gene_list)[i]
  rarb_scrna_round2 <- AddModuleScore(
    rarb_scrna_round2,
    features = list(gene_list[[i]]),
    name = paste0("GO_", nm)
  )
}
terms <- grep("^GO_", colnames(rarb_scrna_round2@meta.data), value = TRUE)
FeaturePlot(rarb_scrna_round2, features = terms)

df <- subset(rarb_scrna_round2, CellType == "CMs")@meta.data %>%
  dplyr::select(orig.ident, all_of(terms)) %>%
  pivot_longer(cols = -orig.ident, names_to = "GO", values_to = "Score")
go_order <- df %>%
  group_by(GO) %>%
  summarise(mean_score = mean(Score, na.rm = TRUE)) %>%
  arrange(desc(mean_score)) %>%
  pull(GO)
df$GO <- factor(df$GO, levels = go_order)

df %>%
  ggplot(aes(GO, Score, fill = factor(orig.ident, levels = c("S2", "S1")))) +
  geom_violin(width = 0.5, scale = "width", trim = TRUE,
              position = position_dodge(0.7), alpha = 0.8) +
  geom_boxplot(width = 0.08, position = position_dodge(0.7),
               outlier.shape = NA, color = "black", linewidth = 0.3) +
  ggpubr::stat_compare_means(aes(group = orig.ident),
                             method = "wilcox.test",
                             label = "p.signif", hide.ns = TRUE) +
  theme_test() +
  ggsci::scale_fill_jama() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.title = element_blank())
