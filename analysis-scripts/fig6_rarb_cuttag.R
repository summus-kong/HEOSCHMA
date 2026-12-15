# =============================================================================
# Fig. 6 - RARB scCUT&Tag
#
# Steps:
#   1. Arrow files -> doublet scores -> ArchR project -> filterDoublets
#   2. QC: log10(nFrags) violins per sample, fragment size distribution
#   3. IterativeLSI -> clusters -> UMAP
#   4. gene-score plots on the UMAP (GATA6 / ISL1 / NUDC)
#
# Input: scRARB-w6-e1-fragmentsInCells.tsv.gz (fragments_dir)
# =============================================================================

# -- Libraries ----------------------------------------------------------------
library(ArchR)
library(cowplot)

# -- Paths --------------------------------------------------------------------
work_dir      <- "./sccuttag-embryo"
fragments_dir <- work_dir

# Shared palettes and helper functions (pals_celltype, Archrpals, ...).
source("functions_server.R")

# -- Parameters (result-changing) ---------------------------------------------
set.seed(1)
addArchRThreads(threads = 8)
addArchRGenome("hg38")

# TF genes shown on the gene-score panels.
tfs <- c("GATA6", "ISL1", "NUDC")
# Cluster -> cell type of the whole project.
cluster_labels <- c(
  "C1" = "cardiomyocytes",
  "C2" = "Epicardial cells",
  "C3" = "Endocardium",
  "C4" = "SHF"
)

# -- Small helpers ------------------------------------------------------------
# Strip the axes and legend of an embedding panel (used in the panel grids).
style_embedding <- function(x, base_size = 6.5) {
  x +
    guides(color = "none", fill = "none") +
    theme_ArchR(baseSize = base_size) +
    theme(
      plot.margin = unit(c(0, 0, 0, 0), "cm"),
      axis.text.x = element_blank(), axis.ticks.x = element_blank(),
      axis.text.y = element_blank(), axis.ticks.y = element_blank()
    )
}

# Plot several embedding panels in a grid.
grid_panels <- function(plots, ncol) {
  do.call(cowplot::plot_grid, c(list(ncol = ncol), lapply(plots, style_embedding)))
}

# =============================================================================
# 1. Arrow files, doublets, project
# =============================================================================
input_files <- setNames(
  file.path(fragments_dir, "scRARB-w6-e1-fragmentsInCells.tsv.gz"),
  "humanw6_rarb"
)

arrow_files <- createArrowFiles(
  inputFiles = input_files,
  sampleNames = names(input_files),
  minTSS = 0,
  minFrags = 200,
  addTileMat = TRUE,
  TileMatParams = list(tileSize = 5000),
  promoterRegion = c(5000, 0),
  TSSParams = list(flank = 5000),
  force = TRUE,
  addGeneScoreMat = TRUE,
  threads = 8
)

doublet_scores <- addDoubletScores(
  input = arrow_files,
  k = 10,
  knnMethod = "UMAP",
  LSIMethod = 1,
  threads = 8,
  force = TRUE
)

# Standard ArchR project creation: no custom peak or motif matrices are built.
proj_rarb <- ArchRProject(
  ArrowFiles = arrow_files,
  outputDirectory = file.path(work_dir, "humanw6_rarb"),
  copyArrows = TRUE
)
proj_rarb$`log10(nFrags)` <- log10(proj_rarb$nFrags)
getAvailableMatrices(proj_rarb)

# Drop the predicted doublets.
proj_rarb <- filterDoublets(ArchRProj = proj_rarb)

# =============================================================================
# 2. QC plots
# =============================================================================

# log10(nFrags) per sample, fragment size distribution.
plotGroups(proj_rarb, groupBy = "Sample", colorBy = "cellColData",
           name = "log10(nFrags)", plotAs = "violin", alpha = 0.4,
           addBoxPlot = TRUE)
plotFragmentSizes(ArchRProj = proj_rarb)

# =============================================================================
# 3. IterativeLSI, clusters, UMAP
# =============================================================================
proj_rarb <- addIterativeLSI(
  ArchRProj = proj_rarb,
  useMatrix = "TileMatrix",
  name = "IterativeLSI",
  threads = 8,
  iterations = 4,
  clusterParams = list(resolution = 0.5, sampleCells = 10000, n.start = 10),
  force = TRUE,
  LSIMethod = 2,
  scaleDims = TRUE,
  nPlot = 10000,
  varFeatures = 25000,
  dimsToUse = 1:30
)
proj_rarb <- addClusters(
  input = proj_rarb,
  reducedDims = "IterativeLSI",
  force = TRUE,
  resolution = 0.5,
  maxClusters = 100,
  dimsToUse = 2:30
)
proj_rarb <- addUMAP(
  ArchRProj = proj_rarb,
  reducedDims = "IterativeLSI",
  name = "IterativeLSIUMAP",
  force = TRUE,
  threads = 8,
  dimsToUse = 2:30,
  minDist = 1,
  nNeighbors = 70
)

plotEmbedding(ArchRProj = proj_rarb, colorBy = "cellColData",
              name = "Clusters", embedding = "IterativeLSIUMAP",
              log2Norm = FALSE, rastr = FALSE, size = 1, labelMeans = TRUE)

# =============================================================================
# 4. Gene-score plots on the UMAP
# =============================================================================
# Gene-score panels of the three TFs (GATA6, ISL1, NUDC).
p_tfs <- plotEmbedding(proj_rarb, name = tfs, colorBy = "GeneScoreMatrix",
                       rastr = FALSE, plotAs = "points", size = 1,
                       pal = Archrpals(set = "ccols"),
                       embedding = "IterativeLSIUMAP")
grid_panels(p_tfs, ncol = 3)
