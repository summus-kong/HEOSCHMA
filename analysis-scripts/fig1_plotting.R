# =============================================================================
# Figure 1 - histone modification atlas (W6, four marks) plotting
#
# Panels:
#   - sample origin UMAP for H3K27ac, H3K4me3, H3K4me1, H3K27me3
#   - fig 1F-I: HBA1 tracks, gene score violins / marker embeddings
#   - fig S3A: differential analysis and marker heat maps per mark
#
# Input: ./2026back_up/{w6sck27ac_new,w6sck4me3_new,w6sck27me3,w6sck4me1_new}/
# =============================================================================

# -- Paths -------------------------------------------------------------------
work_dir   <- "."
backup_dir <- file.path(work_dir, "2026back_up")

library(chromVAR)
library(tidyverse)
library(ArchR)
library(parallel)
library(Seurat)
library(rhdf5)

# Shared palettes and helper functions (pals_celltype, Archrpals, ...).
source("functions_server.R")

set.seed(1)
addArchRThreads(threads = 12)
addArchRGenome('hg38')

setwd(work_dir)

##### 1. load data #####

# histone modifications
w6_k27ac <- loadArchRProject(path = file.path(backup_dir, "w6sck27ac"))
w6_k4me3 <- loadArchRProject(path = file.path(backup_dir, "w6sck4me3"))
w6_k27me3 <- loadArchRProject(path = file.path(backup_dir, "w6sck27me3"))
w6_k4me1 <- loadArchRProject(path = file.path(backup_dir, "w6sck4me1"))

##### sample origin UMAP #####
plotEmbedding(
  w6_k27ac,
  name = 'Sample',
  colorBy = "cellColData",
  title = 'W6 H3K27ac',
  embedding = 'IterativeLSIUMAP',
  pal = c(
    "humanw6-3" = '#ea5c6f',
    #C0A68A
    "humanw6-2" = '#f7905a',
    "humanw6-1" = '#6a3d9a'
  ),
  alpha = 0.5,
  randomize = T,
  rastr = T,
  size = 0.1,
  labelMeans = T
)
plotEmbedding(
  w6_k4me3,
  name = 'Sample',
  colorBy = "cellColData",
  title = 'w6_k4me3',
  embedding = 'IterativeLSIUMAP',
  pal = c(
    "humanw6-k4me3-3" = '#ea5c6f',
    #C0A68A
    "humanw6-k4me3-2" = '#f7905a',
    "humanw6-k4me3-1" = '#6a3d9a'
  ),
  alpha = 0.5,
  randomize = T,
  rastr = T,
  size = 0.1,
  labelMeans = T
)
plotEmbedding(
  w6_k4me1,
  name = 'Sample',
  colorBy = "cellColData",
  title = 'w6_k4me1',
  embedding = 'IterativeLSIUMAP',
  pal = c(
    "humanw6-k4me1-3" = '#ea5c6f',
    #C0A68A
    "humanw6-k4me1-2" = '#f7905a',
    "humanw6-k4me1-1" = '#6a3d9a'
  ),
  alpha = 0.5,
  randomize = T,
  rastr = T,
  size = 0.1,
  labelMeans = T
)
plotEmbedding(
  w6_k27me3,
  name = 'Sample',
  colorBy = "cellColData",
  title = 'w6_k27me3',
  embedding = 'IterativeLSIUMAP',
  pal = c(
    "humanw6-k27me3-3" = '#ea5c6f',
    #C0A68A
    "humanw6-k27me3-2" = '#f7905a',
    "humanw6-k27me3-1" = '#6a3d9a'
  ),
  alpha = 0.5,
  randomize = T,
  rastr = T,
  size = 0.1,
  labelMeans = T
)

##### figure 1F-I #####
# HBA1
## k27ac
p <- plotBrowserTrack(
  ArchRProj = w6_k27ac,
  groupBy = "cellname",
  geneSymbol = c('HBA1'),
  upstream = 100000,
  downstream = 250000,
  tileSize = 500,
  ylim = c(0, 0.997),
  minCells = 0, pal = pals_celltype, loops = NULL, features = NULL
  # normMethod = 'None'
)
grid::grid.newpage()
grid::grid.draw(p$HBA1)

## k4me3
p <- plotBrowserTrack(
  ArchRProj = w6_k4me3,
  groupBy = "cellname",
  geneSymbol = c('HBA1'),
  upstream = 100000, # 30000
  downstream = 250000, # 6000
  tileSize = 500,
  ylim = c(0, 0.997),
  minCells = 0, pal = pals_celltype, loops = NULL, features = NULL
  # normMethod = 'None'
)
grid::grid.newpage()
grid::grid.draw(p$HBA1)

## k4me1
p <- plotBrowserTrack(
  ArchRProj = w6_k4me1,
  groupBy = "cellname",
  geneSymbol = c('HBA1'),
  upstream = 100000,
  downstream = 250000,
  tileSize = 500,
  ylim = c(0, 0.997),
  minCells = 0, pal = pals_celltype, loops = NULL, features = NULL
  # normMethod = 'None'
)
grid::grid.newpage()
grid::grid.draw(p$HBA1)

## k27me3
p <- plotBrowserTrack(
  ArchRProj = w6_k27me3,
  groupBy = "cellname",
  geneSymbol = c('HBA1'),
  upstream = 100000,
  downstream = 250000,
  tileSize = 500,
  ylim = c(0, 0.997),
  minCells = 0, pal = pals_celltype, loops = NULL, features = NULL
  # normMethod = 'nCells'
)
grid::grid.newpage()
grid::grid.draw(p$HBA1)

# LHX5
## h3k27ac
p <- plotBrowserTrack(
  ArchRProj = w6_k27ac,
  groupBy = "cellname",
  geneSymbol = c('LHX5'),
  upstream = 25000,
  downstream = 30000,
  tileSize = 500,
  ylim = c(0, 0.997),
  minCells = 0, pal = pals_celltype, loops = NULL, features = NULL
  # normMethod = 'None'
)
grid::grid.newpage()
grid::grid.draw(p$LHX5)

## h3k4me3
p <- plotBrowserTrack(
  ArchRProj = w6_k4me3,
  groupBy = "cellname",
  geneSymbol = c('LHX5'),
  upstream = 25000,
  downstream = 30000,
  tileSize = 500,
  ylim = c(0, 0.997),
  minCells = 0, pal = pals_celltype, loops = NULL, features = NULL
  # normMethod = 'None'
)
grid::grid.newpage()
grid::grid.draw(p$LHX5)

## h3k4me1
p <- plotBrowserTrack(
  ArchRProj = w6_k4me1,
  groupBy = "cellname",
  geneSymbol = c('LHX5'),
  upstream = 25000,
  downstream = 30000,
  tileSize = 500,
  ylim = c(0, 0.997),
  minCells = 0, pal = pals_celltype, loops = NULL, features = NULL
  # normMethod = 'None'
)
grid::grid.newpage()
grid::grid.draw(p$LHX5)

## h3k27me3
p <- plotBrowserTrack(
  ArchRProj = w6_k27me3,
  groupBy = "cellname",
  geneSymbol = c('LHX5'),
  upstream = 25000,
  downstream = 30000,
  tileSize = 500,
  ylim = c(0, 0.997),
  minCells = 0, pal = pals_celltype, loops = NULL, features = NULL
  # normMethod = 'None'
)
grid::grid.newpage()
grid::grid.draw(p$LHX5)

##### Gene activity #####
# histone modifications
w6_k27ac <- addImputeWeights(w6_k27ac)
w6_k4me3 <- addImputeWeights(w6_k4me3)
w6_k27me3 <- addImputeWeights(w6_k27me3)
w6_k4me1 <- addImputeWeights(w6_k4me1)

p <- plotGroups(
  w6_k27ac,
  groupBy = "cellname",
  colorBy = "GeneScoreMatrix",
  name = c("HBM", "LHX5", "SOX2", "TNNT2", 'PRRX1'),
  plotAs = "violin",
  addBoxPlot = TRUE
)

p1 <- lapply(p, function(x){

  # keep only the boxplot layer
  keep <- sapply(
    x$layers,
    function(y) inherits(y$geom, "GeomBoxplot")
  )

  x$layers <- x$layers[keep]

  x <- x +
    scale_fill_manual(values = pals_celltype) +
    theme_classic() +
    theme(
      axis.title.x = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      # axis.text.x = element_blank(),
      # axis.ticks.x = element_blank(),
      # plot.title = element_blank(),
      legend.position = "none"
    )

  x
})

# Draw the H3K27ac panel before the plots for the other marks are created.
cowplot::plot_grid(
  plotlist = p1,
  ncol = 5
)

p <- plotGroups(
  w6_k4me3,
  groupBy = "cellname",
  colorBy = "GeneScoreMatrix",
  name = c("HBM", "LHX5", "SOX2", "TNNT2", 'PRRX1'),
  plotAs = "violin",
  addBoxPlot = TRUE
)

p1 <- lapply(p, function(x){

  # keep only the boxplot layer
  keep <- sapply(
    x$layers,
    function(y) inherits(y$geom, "GeomBoxplot")
  )

  x$layers <- x$layers[keep]

  x <- x +
    scale_fill_manual(values = pals_celltype) +
    theme_classic() +
    theme(
      axis.title.x = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      # axis.text.x = element_blank(),
      # axis.ticks.x = element_blank(),
      # plot.title = element_blank(),
      legend.position = "none"
    )

  x
})

cowplot::plot_grid(
  plotlist = c(p1),
  ncol = 5
)

p <- plotGroups(
  w6_k27me3,
  groupBy = "cellname",
  colorBy = "GeneScoreMatrix",
  name = c("HBM", "LHX5", "SOX2", "TNNT2", 'PRRX1'),
  plotAs = "violin",
  addBoxPlot = TRUE
)

p1 <- lapply(p, function(x){

  # keep only the boxplot layer
  keep <- sapply(
    x$layers,
    function(y) inherits(y$geom, "GeomBoxplot")
  )

  x$layers <- x$layers[keep]

  x <- x +
    scale_fill_manual(values = pals_celltype) +
    theme_classic() +
    theme(
      axis.title.x = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      # axis.text.x = element_blank(),
      # axis.ticks.x = element_blank(),
      # plot.title = element_blank(),
      legend.position = "none"
    )

  x
})

cowplot::plot_grid(
  plotlist = c(p1),
  ncol = 5
)

p <- plotGroups(
  w6_k4me1,
  groupBy = "cellname",
  colorBy = "GeneScoreMatrix",
  name = c("HBM", "LHX5", "SOX2", "TNNT2", 'PRRX1'),
  plotAs = "violin",
  addBoxPlot = TRUE
)

p1 <- lapply(p, function(x){

  # keep only the boxplot layer
  keep <- sapply(
    x$layers,
    function(y) inherits(y$geom, "GeomBoxplot")
  )

  x$layers <- x$layers[keep]

  x <- x +
    scale_fill_manual(values = pals_celltype) +
    theme_classic() +
    theme(
      axis.title.x = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      # axis.text.x = element_blank(),
      # axis.ticks.x = element_blank(),
      # plot.title = element_blank(),
      legend.position = "none"
    )

  x
})

cowplot::plot_grid(
  plotlist = c(p1),
  ncol = 5
)

##### marker gene visualisation #####
mgenes <- c('HBA1', 'PECAM1', 'LHX5', 'SOX2', 'TNNT2', 'WT1', 'PRRX1')
p <- plotEmbedding(w6_k27ac,
                   name = mgenes,
                   colorBy = "GeneScoreMatrix",
                   pal = Archrpals(set = 'ccols'),
                   embedding = 'IterativeLSIUMAP')
p2 <- lapply(p, function(x){
  x + guides(color = FALSE, fill = FALSE) +
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(),
      axis.ticks.x=element_blank(),
      axis.text.y=element_blank(),
      axis.ticks.y=element_blank()
    )
})
do.call(cowplot::plot_grid, c(list(ncol = 7), p2))

p <- plotEmbedding(w6_k4me3,
                   name = mgenes,
                   colorBy = "GeneScoreMatrix",
                   pal = Archrpals(set = 'ccols'),
                   embedding = 'IterativeLSIUMAP')
p2 <- lapply(p, function(x){
  x + guides(color = FALSE, fill = FALSE) +
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(),
      axis.ticks.x=element_blank(),
      axis.text.y=element_blank(),
      axis.ticks.y=element_blank()
    )
})
do.call(cowplot::plot_grid, c(list(ncol = 7), p2))

p <- plotEmbedding(w6_k27me3,
                   name = mgenes,
                   colorBy = "GeneScoreMatrix",
                   pal = Archrpals(set = 'ccols'),
                   embedding = 'IterativeLSIUMAP')
p2 <- lapply(p, function(x){
  x + guides(color = FALSE, fill = FALSE) +
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(),
      axis.ticks.x=element_blank(),
      axis.text.y=element_blank(),
      axis.ticks.y=element_blank()
    )
})
do.call(cowplot::plot_grid, c(list(ncol = 7), p2))

p <- plotEmbedding(w6_k4me1,
                   name = mgenes,
                   colorBy = "GeneScoreMatrix",
                   pal = Archrpals(set = 'ccols'),
                   embedding = 'IterativeLSIUMAP')
p2 <- lapply(p, function(x){
  x + guides(color = FALSE, fill = FALSE) +
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(),
      axis.ticks.x=element_blank(),
      axis.text.y=element_blank(),
      axis.ticks.y=element_blank()
    )
})
do.call(cowplot::plot_grid, c(list(ncol = 7), p2))
