# =============================================================================
# Figure 1 - histone modification atlas (W6, four marks): ArchR processing
#
# For each mark (H3K4me3, H3K27ac, H3K27me3, H3K4me1):
#   arrow files -> doublet scores -> ArchR project -> filter doublets -> QC
#   -> IterativeLSI -> Harmony -> clusters -> UMAP
#
# Output: ./2026back_up/{w6sck4me3,w6sck27ac,w6sck27me3,w6sck4me1}/
#         (the ArchR projects that fig1_plotting.R loads)
# =============================================================================

# -- Paths -------------------------------------------------------------------
work_dir   <- "."
backup_dir <- file.path(work_dir, "2026back_up")

library(chromVAR)
library(tidyverse)
library(ArchR)
library(parallel)
library(Seurat)

# Shared palettes and helper functions (pals_celltype, Archrpals, ...).
source("functions_server.R")

set.seed(1)
addArchRThreads(threads = 8)
addArchRGenome("hg38")

setwd(work_dir)

# -- Sample names of each mark -----------------------------------------------
samples_w6_k4me3  <- c("humanw6-k4me3-1", "humanw6-k4me3-2", "humanw6-k4me3-3")
samples_w6_k27ac  <- c("humanw6-1", "humanw6-2", "humanw6-3")
samples_w6_k27me3 <- c("humanw6-k27me3-1", "humanw6-k27me3-2", "humanw6-k27me3-3")
samples_w6_k4me1  <- c("humanw6-k4me1-1", "humanw6-k4me1-2", "humanw6-k4me1-3")

# =============================================================================
# 1. H3K4me3
# =============================================================================
frag_files_w6_k4me3 <- setNames(
  c("sck4me3-w6-e1-fragmentsInCells.tsv.gz",
    "sck4me3-w6-e2-fragmentsInCells.tsv.gz",
    "sck4me3-w6-e3-fragmentsInCells.tsv.gz"),
  samples_w6_k4me3
)

w6_k4me3_arrows <- createArrowFiles(
  inputFiles = frag_files_w6_k4me3,
  sampleNames = samples_w6_k4me3,
  minTSS = 0,
  minFrags = 200,
  addTileMat = TRUE,
  TileMatParams = list(tileSize = 5000),
  promoterRegion = c(5000, 0),
  TSSParams = list(flank = 5000),
  force = FALSE,
  addGeneScoreMat = TRUE,
  threads = 8
)

w6_k4me3_doublet_scores <- addDoubletScores(
  input = w6_k4me3_arrows,
  k = 10,
  knnMethod = "UMAP",
  LSIMethod = 1,
  threads = 8,
  force = FALSE
)

w6_k4me3_raw <- ArchRProject(
  ArrowFiles = w6_k4me3_arrows,
  outputDirectory = file.path(backup_dir, "w6sck4me3"),
  copyArrows = TRUE
)

w6_k4me3_raw$`log10(nFrags)` <- log10(w6_k4me3_raw$nFrags)
getAvailableMatrices(w6_k4me3_raw)
w6_k4me3 <- filterDoublets(ArchRProj = w6_k4me3_raw)

# QC
plotGroups(
  w6_k4me3,
  groupBy = "Sample",
  colorBy = "cellColData",
  name = "log10(nFrags)",
  plotAs = "violin",
  alpha = 0.4,
  addBoxPlot = TRUE
) +
  labs(x = NULL, y = "nFrags") +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    panel.border = element_rect(linewidth = 0.7),
    legend.position = "none"
  )
plotFragmentSizes(ArchRProj = w6_k4me3, maxSize = 2000) +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    panel.border = element_rect(linewidth = 0.7),
    legend.position = c(.7, .7),
    legend.text = element_text(size = 10)
  )

# Embedding and clustering
w6_k4me3 <- addIterativeLSI(
  ArchRProj = w6_k4me3,
  useMatrix = "TileMatrix",
  name = "IterativeLSI",
  threads = 8,
  iterations = 4,
  clusterParams = list(
    resolution = 0.5,
    sampleCells = 10000,
    n.start = 10
  ),
  force = TRUE,
  LSIMethod = 2,
  scaleDims = TRUE,
  nPlot = 10000,
  varFeatures = 25000,
  selectionMethod = "var",
  dimsToUse = 1:30
)
w6_k4me3 <- addHarmony(
  ArchRProj = w6_k4me3,
  reducedDims = "IterativeLSI",
  name = "Harmony",
  force = TRUE,
  groupBy = "Sample"
)
w6_k4me3 <- addClusters(
  input = w6_k4me3,
  reducedDims = "Harmony",
  force = TRUE,
  resolution = 0.5,
  maxClusters = 100,
  dimsToUse = 2:30
)
w6_k4me3 <- addUMAP(
  ArchRProj = w6_k4me3,
  reducedDims = "Harmony",
  name = "IterativeLSIUMAP",
  force = TRUE,
  threads = 8,
  dimsToUse = 2:30,
  nNeighbors = 40,
  minDist = 0.7
)

plotEmbedding(
  w6_k4me3,
  name = "cellname",
  colorBy = "cellColData",
  embedding = "IterativeLSIUMAP",
  labelMeans = TRUE
) +
  labs(title = NULL)
plotEmbedding(
  w6_k4me3,
  name = "Sample",
  colorBy = "cellColData",
  rastr = TRUE,
  size = 0.15,
  randomize = TRUE,
  seed = 404,
  bins = 1000,
  embedding = "IterativeLSIUMAP",
  labelMeans = FALSE
)

# =============================================================================
# 2. H3K27ac
# =============================================================================
frag_files_w6_k27ac <- setNames(
  c("./sck27ac-w6-e1-fragmentsInCells.tsv.gz",
    "./sck27ac-w6-e2-fragmentsInCells.tsv.gz",
    "./sck27ac-w6-e3-fragmentsInCells.tsv.gz"),
  samples_w6_k27ac
)

w6_k27ac_arrows <- createArrowFiles(
  inputFiles = frag_files_w6_k27ac,
  sampleNames = samples_w6_k27ac,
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

w6_k27ac_doublet_scores <- addDoubletScores(
  input = w6_k27ac_arrows,
  k = 10,
  knnMethod = "UMAP",
  LSIMethod = 1,
  threads = 8,
  force = TRUE
)

w6_k27ac_raw <- ArchRProject(
  ArrowFiles = w6_k27ac_arrows,
  outputDirectory = file.path(backup_dir, "w6sck27ac"),
  copyArrows = TRUE
)

w6_k27ac_raw$`log10(nFrags)` <- log10(w6_k27ac_raw$nFrags)
getAvailableMatrices(w6_k27ac_raw)
w6_k27ac <- filterDoublets(ArchRProj = w6_k27ac_raw)

# QC
plotFragmentSizes(ArchRProj = w6_k27ac)

# Embedding and clustering
w6_k27ac <- addIterativeLSI(
  ArchRProj = w6_k27ac,
  useMatrix = "TileMatrix",
  name = "IterativeLSI",
  threads = 8,
  iterations = 4,
  clusterParams = list(
    resolution = 0.5,
    sampleCells = 10000,
    n.start = 10
  ),
  force = TRUE,
  LSIMethod = 2,
  scaleDims = FALSE,
  nPlot = 10000,
  varFeatures = 25000,
  selectionMethod = "var",
  dimsToUse = 1:30
)
w6_k27ac <- addHarmony(
  ArchRProj = w6_k27ac,
  reducedDims = "IterativeLSI",
  name = "Harmony",
  force = TRUE,
  groupBy = "Sample"
)
w6_k27ac <- addClusters(
  input = w6_k27ac,
  reducedDims = "Harmony",
  force = TRUE,
  resolution = 0.5,
  maxClusters = 100,
  dimsToUse = 2:30
)
w6_k27ac <- addUMAP(
  ArchRProj = w6_k27ac,
  reducedDims = "Harmony",
  name = "IterativeLSIUMAP",
  force = TRUE,
  threads = 8,
  dimsToUse = 2:30,
  nNeighbors = 40,
  minDist = 0.7
)

p_clusters <- plotEmbedding(
  ArchRProj = w6_k27ac,
  colorBy = "cellColData",
  name = "cellname",
  embedding = "IterativeLSIUMAP",
  log2Norm = FALSE,
  rastr = FALSE,
  size = 0.5,
  labelMeans = TRUE
)
p_clusters
p_sample <- plotEmbedding(
  ArchRProj = w6_k27ac,
  colorBy = "cellColData",
  name = "Sample",
  embedding = "IterativeLSIUMAP",
  log2Norm = FALSE,
  rastr = FALSE,
  size = 0.5,
  labelMeans = TRUE
)
p_sample

# =============================================================================
# 3. H3K27me3
# =============================================================================
frag_files_w6_k27me3 <- setNames(
  c("sck27me3-w6-e1-fragmentsInCells.tsv.gz",
    "sck27me3-w6-e2-fragmentsInCells.tsv.gz",
    "sck27me3-w6-e3-fragmentsInCells.tsv.gz"),
  samples_w6_k27me3
)

w6_k27me3_arrows <- createArrowFiles(
  inputFiles = frag_files_w6_k27me3,
  sampleNames = samples_w6_k27me3,
  minTSS = 0,
  minFrags = 200,
  addTileMat = TRUE,
  TileMatParams = list(tileSize = 5000),
  promoterRegion = c(5000, 0),
  TSSParams = list(flank = 5000),
  force = FALSE,
  addGeneScoreMat = TRUE,
  threads = 8
)

w6_k27me3_doublet_scores <- addDoubletScores(
  input = w6_k27me3_arrows,
  k = 10,
  knnMethod = "UMAP",
  LSIMethod = 1,
  threads = 8,
  force = FALSE
)

w6_k27me3_raw <- ArchRProject(
  ArrowFiles = w6_k27me3_arrows,
  outputDirectory = file.path(backup_dir, "w6sck27me3"),
  copyArrows = TRUE
)

w6_k27me3_raw$`log10(nFrags)` <- log10(w6_k27me3_raw$nFrags)
getAvailableMatrices(w6_k27me3_raw)
w6_k27me3 <- filterDoublets(ArchRProj = w6_k27me3_raw)

# QC
plotGroups(
  w6_k27me3,
  groupBy = "Sample",
  colorBy = "cellColData",
  name = "log10(nFrags)",
  plotAs = "violin",
  alpha = 0.4,
  addBoxPlot = TRUE
) +
  labs(x = NULL, y = "nFrags") +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    panel.border = element_rect(linewidth = 0.7),
    legend.position = "none"
  )
plotFragmentSizes(ArchRProj = w6_k27me3, maxSize = 2000) +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    panel.border = element_rect(linewidth = 0.7),
    legend.position = c(.7, .7),
    legend.text = element_text(size = 10)
  )

# Embedding and clustering
w6_k27me3 <- addIterativeLSI(
  ArchRProj = w6_k27me3,
  useMatrix = "TileMatrix",
  name = "IterativeLSI",
  threads = 8,
  iterations = 4,
  clusterParams = list(
    resolution = 0.5,
    sampleCells = 10000,
    n.start = 10
  ),
  force = TRUE,
  LSIMethod = 2,
  scaleDims = TRUE,
  nPlot = 10000,
  varFeatures = 25000,
  selectionMethod = "var",
  dimsToUse = 1:30
)
w6_k27me3 <- addHarmony(
  ArchRProj = w6_k27me3,
  reducedDims = "IterativeLSI",
  name = "Harmony",
  force = TRUE,
  groupBy = "Sample"
)
w6_k27me3 <- addClusters(
  input = w6_k27me3,
  reducedDims = "Harmony",
  force = TRUE,
  resolution = 0.5,
  maxClusters = 100,
  dimsToUse = 2:30
)
w6_k27me3 <- addUMAP(
  ArchRProj = w6_k27me3,
  reducedDims = "Harmony",
  name = "IterativeLSIUMAP",
  force = TRUE,
  threads = 8,
  dimsToUse = 2:30,
  nNeighbors = 40,
  minDist = 0.7
)

p_clusters <- plotEmbedding(
  ArchRProj = w6_k27me3,
  colorBy = "cellColData",
  name = "cellname",
  embedding = "IterativeLSIUMAP",
  log2Norm = FALSE,
  rastr = FALSE,
  size = 0.5,
  labelMeans = TRUE
)
p_clusters

p_sample <- plotEmbedding(
  ArchRProj = w6_k27me3,
  colorBy = "cellColData",
  name = "Sample",
  embedding = "IterativeLSIUMAP",
  log2Norm = FALSE,
  rastr = FALSE,
  size = 0.5,
  labelMeans = TRUE
)
p_sample

# =============================================================================
# 4. H3K4me1
# =============================================================================
frag_files_w6_k4me1 <- setNames(
  c("sck4me1-w6-e1-fragmentsInCells.tsv.gz",
    "sck4me1-w6-e2-fragmentsInCells.tsv.gz",
    "sck4me1-w6-e3-fragmentsInCells.tsv.gz"),
  samples_w6_k4me1
)

w6_k4me1_arrows <- createArrowFiles(
  inputFiles = frag_files_w6_k4me1,
  sampleNames = samples_w6_k4me1,
  minTSS = 0,
  minFrags = 200,
  addTileMat = TRUE,
  TileMatParams = list(tileSize = 5000),
  promoterRegion = c(5000, 0),
  TSSParams = list(flank = 5000),
  force = FALSE,
  addGeneScoreMat = TRUE,
  threads = 8
)

w6_k4me1_doublet_scores <- addDoubletScores(
  input = w6_k4me1_arrows,
  k = 10,
  knnMethod = "UMAP",
  LSIMethod = 1,
  threads = 8,
  force = FALSE
)

w6_k4me1_raw <- ArchRProject(
  ArrowFiles = w6_k4me1_arrows,
  outputDirectory = file.path(backup_dir, "w6sck4me1"),
  copyArrows = TRUE
)

w6_k4me1_raw$`log10(nFrags)` <- log10(w6_k4me1_raw$nFrags)
getAvailableMatrices(w6_k4me1_raw)
w6_k4me1 <- filterDoublets(ArchRProj = w6_k4me1_raw)

# QC
plotGroups(
  w6_k4me1,
  groupBy = "Sample",
  colorBy = "cellColData",
  name = "log10(nFrags)",
  plotAs = "violin",
  alpha = 0.4,
  addBoxPlot = TRUE
) +
  labs(x = NULL, y = "nFrags") +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    panel.border = element_rect(linewidth = 0.7),
    legend.position = "none"
  )
plotFragmentSizes(ArchRProj = w6_k4me1, maxSize = 2000) +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    panel.border = element_rect(linewidth = 0.7),
    legend.position = c(.7, .7),
    legend.text = element_text(size = 10)
  )

# Embedding and clustering
w6_k4me1 <- addIterativeLSI(
  ArchRProj = w6_k4me1,
  useMatrix = "TileMatrix",
  name = "IterativeLSI",
  threads = 8,
  iterations = 4,
  clusterParams = list(
    resolution = 0.5,
    sampleCells = 10000,
    n.start = 10
  ),
  force = TRUE,
  LSIMethod = 2,
  scaleDims = TRUE,
  nPlot = 10000,
  varFeatures = 25000,
  selectionMethod = "var",
  dimsToUse = 1:30
)
w6_k4me1 <- addHarmony(
  ArchRProj = w6_k4me1,
  reducedDims = "IterativeLSI",
  name = "Harmony",
  force = TRUE,
  groupBy = "Sample"
)
w6_k4me1 <- addClusters(
  input = w6_k4me1,
  reducedDims = "Harmony",
  force = TRUE,
  resolution = 0.5,
  maxClusters = 100,
  dimsToUse = 2:30
)
w6_k4me1 <- addUMAP(
  ArchRProj = w6_k4me1,
  reducedDims = "Harmony",
  name = "IterativeLSIUMAP",
  force = TRUE,
  threads = 8,
  dimsToUse = 2:30,
  nNeighbors = 40,
  minDist = 0.7
)

p_clusters <- plotEmbedding(
  ArchRProj = w6_k4me1,
  colorBy = "cellColData",
  name = "cellname",
  embedding = "IterativeLSIUMAP",
  log2Norm = FALSE,
  rastr = FALSE,
  size = 0.5,
  labelMeans = TRUE
)
p_clusters

p_sample <- plotEmbedding(
  ArchRProj = w6_k4me1,
  colorBy = "cellColData",
  name = "Sample",
  embedding = "IterativeLSIUMAP",
  log2Norm = FALSE,
  rastr = FALSE,
  size = 0.5,
  labelMeans = TRUE
)
p_sample
