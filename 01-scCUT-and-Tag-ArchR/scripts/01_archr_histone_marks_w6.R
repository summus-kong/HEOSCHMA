# =============================================================================
# HEOSCHMA - Module 01
# Single-cell CUT&Tag for H3K27ac, H3K27me3, H3K4me3 and H3K4me1 in human
# embryos at post-conception week 6 (three replicates per histone mark).
#
# Per mark, with ArchR:
#   createArrowFiles -> addDoubletScores -> filterDoublets -> QC plots
#   -> addIterativeLSI -> addHarmony -> addClusters -> addUMAP
#   -> addImputeWeights -> getMarkerFeatures (GeneScoreMatrix)
#
# Run from the repository root:
#   Rscript 01-scCUT-and-Tag-ArchR/scripts/01_archr_histone_marks_w6.R
#
# Input fragment files and output directories are defined in config/config.R.
# =============================================================================

library(chromVAR)
library(tidyverse)
library(ArchR)
library(parallel)
library(Seurat)

source("config/config.R")

# -- Parameters (result-changing) ---------------------------------------------
min_frags    <- 200          # minimum fragments per cell
min_tss      <- 0            # TSS enrichment is not used as a CUT&Tag filter
tile_size    <- 5000
promoter_win <- c(5000, 0)
tss_flank    <- 5000
doublet_k    <- 10
dims_lsi     <- 1:30         # dimensions of IterativeLSI
dims_cluster <- 2:30         # dimensions used for clustering / UMAP
max_clusters <- 100
n_neighbors  <- 40
min_dist     <- 0.7
n_plot_cells <- 10000
marker_k     <- 100
marker_cells <- 500

# Per-mark settings that differ in the manuscript analysis.
mark_params <- list(
  k4me3  = list(scale_dims = TRUE,  var_features = 25000, resolution = 0.5),
  k27ac  = list(scale_dims = FALSE, var_features = 50000, resolution = 0.5),
  k27me3 = list(scale_dims = TRUE,  var_features = 25000, resolution = 1.0),
  k4me1  = list(scale_dims = TRUE,  var_features = 25000, resolution = 1.0)
)

set.seed(random_seed)
addArchRThreads(threads = n_threads)
addArchRGenome(genome_human)

# -- Helpers ------------------------------------------------------------------

# Fragment files of one mark, prefixed with the fragment directory.
fragments_of <- function(mark) {
  files <- file.path(mod01_fragments_dir, mod01_samples[[mark]])
  names(files) <- names(mod01_samples[[mark]])
  files
}

# Arrow files + doublet scores for one mark; returns the arrow file paths.
# Arrow files are written inside the ArchR output directory (ArchR writes them to
# the working directory), so nothing is created in the repository root.
arrow_files_of <- function(mark, force = FALSE) {
  samples <- names(mod01_samples[[mark]])
  out_dir <- file.path(mod01_archr_dir, mark)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  old_wd <- setwd(out_dir)
  on.exit(setwd(old_wd), add = TRUE)

  arrow_files <- createArrowFiles(
    inputFiles = fragments_of(mark),
    sampleNames = samples,
    minTSS = min_tss,
    minFrags = min_frags,
    addTileMat = TRUE,
    TileMatParams = list(tileSize = tile_size),
    promoterRegion = promoter_win,
    TSSParams = list(flank = tss_flank),
    force = force,
    addGeneScoreMat = TRUE,
    threads = n_threads
  )
  # createArrowFiles returns paths relative to the working directory; make them
  # absolute so the project can be built after the working directory is restored.
  arrow_files <- normalizePath(arrow_files, winslash = "/", mustWork = TRUE)

  addDoubletScores(
    input = arrow_files,
    k = doublet_k,
    knnMethod = "UMAP",
    LSIMethod = 1,
    threads = n_threads,
    force = force
  )

  arrow_files
}

# QC panels of one filtered ArchR project.
plot_qc <- function(proj, mark) {
  save_fig(
    plotGroups(
      proj,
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
      ),
    paste0("01_QC_nFrags_", mark), mod01_figure_dir,
    width = 5, height = 4
  )

  save_fig(
    plotFragmentSizes(ArchRProj = proj, maxSize = 2000) +
      theme(
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12),
        panel.border = element_rect(linewidth = 0.7),
        legend.position = c(.7, .7),
        legend.text = element_text(size = 10)
      ),
    paste0("01_QC_fragment_sizes_", mark), mod01_figure_dir,
    width = 5, height = 4
  )

  save_fig(
    plotTSSEnrichment(ArchRProj = proj) +
      theme(
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12),
        panel.border = element_rect(linewidth = 0.7),
        legend.text = element_text(size = 10)
      ),
    paste0("01_QC_TSS_enrichment_", mark), mod01_figure_dir,
    width = 5, height = 4
  )
}

# Doublet filtering, dimension reduction, clustering and UMAP of one mark.
reduce_and_cluster <- function(proj, mark, force = FALSE) {
  params <- mark_params[[mark]]

  proj <- addIterativeLSI(
    ArchRProj = proj,
    useMatrix = "TileMatrix",
    name = "IterativeLSI",
    threads = n_threads,
    iterations = 2,
    clusterParams = list(
      resolution = 0.5,
      sampleCells = 10000,
      n.start = 10
    ),
    force = TRUE,
    LSIMethod = 2,
    scaleDims = params$scale_dims,
    nPlot = n_plot_cells,
    varFeatures = params$var_features,
    selectionMethod = "var",
    dimsToUse = dims_lsi
  )

  proj <- addHarmony(
    ArchRProj = proj,
    reducedDims = "IterativeLSI",
    name = "Harmony",
    force = TRUE,
    groupBy = "Sample"
  )

  proj <- addClusters(
    input = proj,
    reducedDims = "Harmony",
    force = TRUE,
    resolution = params$resolution,
    maxClusters = max_clusters,
    dimsToUse = dims_cluster
  )

  addUMAP(
    ArchRProj = proj,
    reducedDims = "Harmony",
    name = "IterativeLSIUMAP",
    force = TRUE,
    threads = n_threads,
    dimsToUse = dims_cluster,
    nNeighbors = n_neighbors,
    minDist = min_dist
  )
}

# -- Per-mark analysis --------------------------------------------------------

run_mark <- function(mark, force = FALSE) {

  message("== ", mark, " ==")
  proj <- ArchRProject(
    ArrowFiles = arrow_files_of(mark, force = force),
    outputDirectory = file.path(mod01_archr_dir, mark),
    copyArrows = TRUE
  )

  proj$`log10(nFrags)` <- log10(proj$nFrags)
  print(getAvailableMatrices(proj))
  print(proj)

  proj <- filterDoublets(ArchRProj = proj)
  print(proj)
  plot_qc(proj, mark)

  proj <- reduce_and_cluster(proj, mark, force = force)

  save_fig(
    plotEmbedding(
      ArchRProj = proj,
      colorBy = "cellColData",
      name = "Clusters",
      embedding = "IterativeLSIUMAP",
      log2Norm = FALSE,
      rastr = FALSE,
      size = 0.5,
      labelMeans = TRUE
    ),
    paste0("01_UMAP_clusters_", mark), mod01_figure_dir,
    width = 6, height = 5
  )

  save_fig(
    plotEmbedding(
      ArchRProj = proj,
      colorBy = "cellColData",
      name = "Sample",
      embedding = "IterativeLSIUMAP",
      log2Norm = FALSE,
      rastr = TRUE,
      randomize = TRUE,
      seed = 404,
      bins = 1000,
      size = 0.15,
      labelMeans = FALSE
    ),
    paste0("01_UMAP_sample_", mark), mod01_figure_dir,
    width = 6, height = 5
  )

  proj <- addImputeWeights(proj)
  print(table(proj$Clusters, useNA = "ifany"))

  # Cluster markers on the gene score matrix; keep them for the manuscript
  # panels and for the cross-mark comparisons.
  markers <- getMarkerFeatures(
    ArchRProj = proj,
    useMatrix = "GeneScoreMatrix",
    groupBy = "Clusters",
    k = marker_k,
    maxCells = marker_cells,
    bias = c("TSSEnrichment", "log10(nFrags)"),
    testMethod = "wilcoxon",
    threads = n_threads
  )
  saveRDS(markers, file.path(mod01_archr_dir, paste0("01_marker_features_", mark, ".rds")))

  proj
}

projects <- lapply(names(mod01_samples), run_mark)
names(projects) <- names(mod01_samples)
