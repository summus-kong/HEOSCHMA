# =============================================================================
# Figure 3 - H3K27ac at PCW4: QC and peak annotations
#
# Panels:
#   - fragment-length distribution of the W4 H3K27ac project
#   - UMAP coloured by cell type
#   - peak annotations (type and peaktype) of the W6 get-peaks object
#
# Input: ArchR project of W4 H3K27ac and ./2026back_up/w6_get_peaks.rds
# =============================================================================

library(chromVAR)
library(tidyverse)
library(ArchR)
library(parallel)
library(Seurat)
library(rhdf5)
library(purrr)

source("config.R")
source("functions_server.R")

set.seed(random_seed)
addArchRThreads(threads = n_threads)
addArchRGenome(genome)

# -- Load the W4 H3K27ac project ----------------------------------------------
w4_k27ac <- loadArchRProject(archr_w4_k27ac)
w4_k27ac <- addImputeWeights(w4_k27ac)

# -- UMAP coloured by cell type -----------------------------------------------
plotEmbedding(
  w4_k27ac,
  name = "cellname",
  colorBy = "cellColData",
  pal = pals_celltype,
  embedding = "IterativeLSIUMAP",
  labelMeans = TRUE
)

# -- Fragment-length distribution ---------------------------------------------
frag <- getFragmentsFromProject(w4_k27ac)
frag_len_df <- map_dfr(names(frag@listData), function(s) {
  data.frame(
    sample = s,
    fragment_length = as.numeric(frag@listData[[s]]@ranges@width)
  )
})

p_frag_len_hist <- ggplot(frag_len_df, aes(x = fragment_length)) +
  geom_histogram(aes(y = after_stat(count / sum(count) * 100)),
                 binwidth = 100, fill = "#67A4CC", color = "black") +
  facet_wrap(~sample, ncol = 2, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0.05))) +
  theme_test() +
  labs(x = "Fragment length (bp)", y = "Percentage (%)") +
  theme(axis.text = element_text(colour = "black", size = 10),
        panel.border = element_rect(colour = "black", linewidth = 0.7))
print(p_frag_len_hist)

# -- Peak annotations of the W6 get-peaks object ------------------------------
w6_peaks <- readRDS("./2026back_up/w6_get_peaks.rds")

state_cols <- c("#454746", "#D16053", "#FDB409", "green4", "sienna",
                "#31686E", "#4900FFFF", "hotpink", "#EF4E22")

DimPlot(w6_peaks, raster = FALSE, label = TRUE, group.by = "types",
        cols = state_cols)

DimPlot(w6_peaks, group.by = "peaktype",
        cols = c("#454746", "green4", "#FDB409", "#D16053"),
        raster = FALSE)
