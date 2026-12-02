# =============================================================================
# HEOSCHMA - central configuration
#
# Every analysis script starts with
#
#     source("config/config.R")
#
# from the repository root, i.e.
#
#     cd HEOSCHMA
#     Rscript 01-scCUT-and-Tag-ArchR/scripts/01_archr_histone_marks_w6.R
#
# No absolute path from an analysis server is hard-coded in any script. Any
# value below can be overridden without editing this file by setting an
# environment variable first, e.g.
#
#     Sys.setenv(HEOSCHMA_DATA_ROOT    = "/path/to/raw/data")
#     Sys.setenv(HEOSCHMA_RESULTS_ROOT = "/path/to/results")
#     source("config/config.R")
#
# Thresholds, dimensions, resolutions and other result-changing parameters are
# deliberately NOT collected here: they stay in a "Parameters" block at the top
# of the script that uses them, so the code remains readable next to the
# manuscript methods. Each module README repeats them.
# =============================================================================

if (!file.exists(file.path("config", "config.R"))) {
  stop("Please run from the repository root: config/config.R not found.", call. = FALSE)
}

# -- helpers ------------------------------------------------------------------

# Use the environment variable `var` if set, otherwise `default`.
cfg_path <- function(var, default) {
  value <- Sys.getenv(var, unset = "")
  if (nzchar(value)) normalizePath(value, winslash = "/", mustWork = FALSE) else default
}

# Build a path and make sure the directory exists.
cfg_dir <- function(...) {
  path <- normalizePath(file.path(...), winslash = "/", mustWork = FALSE)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

# Save a ggplot / ArchR plot object as vector PDF plus 300 dpi PNG and return
# the object invisibly, so `save_fig(p, ...)` can be used mid-pipeline.
save_fig <- function(plot, name, dir, width = 6, height = 5, dpi = 300) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(dir, paste0(name, ".pdf")), plot,
                  width = width, height = height, units = "in")
  ggplot2::ggsave(file.path(dir, paste0(name, ".png")), plot,
                  width = width, height = height, units = "in", dpi = dpi)
  invisible(plot)
}

# -- roots --------------------------------------------------------------------

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

# Raw data: fragment files, CellRanger output, downloaded series, processed RDS.
data_root    <- cfg_path("HEOSCHMA_DATA_ROOT",    file.path(repo_root, "data"))
# Everything a script writes: ArchR projects, figures, tables.
results_root <- cfg_path("HEOSCHMA_RESULTS_ROOT", file.path(repo_root, "results"))

# -- global settings ----------------------------------------------------------

genome_human <- "hg38"
genome_mouse <- "mm10"
n_threads    <- 8L
random_seed  <- 1L

# =============================================================================
# Module 01 - single-cell CUT&Tag (ArchR)
#   01-scCUT-and-Tag-ArchR/scripts/01_archr_histone_marks_w6.R
# =============================================================================

# Directory holding the `*-fragmentsInCells.tsv.gz` files.
mod01_fragments_dir <- cfg_path(
  "HEOSCHMA_MOD01_FRAGMENTS",
  file.path(data_root, "01_scCUT_and_Tag", "fragments")
)

mod01_archr_dir  <- cfg_dir(results_root, "01_scCUT_and_Tag", "ArchR")
mod01_figure_dir <- cfg_dir(results_root, "01_scCUT_and_Tag", "figures")

# Sample sheet: ArchR sample ID -> fragment file name, three replicates per
# histone mark, human embryos at post-conception week 6.
mod01_samples <- list(
  k4me3 = c(
    humanw6_k4me3_1 = "sck4me3-w6-e1-fragmentsInCells.tsv.gz",
    humanw6_k4me3_2 = "sck4me3-w6-e2-fragmentsInCells.tsv.gz",
    humanw6_k4me3_3 = "sck4me3-w6-e3-fragmentsInCells.tsv.gz"
  ),
  k27ac = c(
    humanw6_k27ac_1 = "sck27ac-w6-e1-fragmentsInCells.tsv.gz",
    humanw6_k27ac_2 = "sck27ac-w6-e2-fragmentsInCells.tsv.gz",
    humanw6_k27ac_3 = "sck27ac-w6-e3-fragmentsInCells.tsv.gz"
  ),
  k27me3 = c(
    humanw6_k27me3_1 = "sck27me3-w6-e1-fragmentsInCells.tsv.gz",
    humanw6_k27me3_2 = "sck27me3-w6-e2-fragmentsInCells.tsv.gz",
    humanw6_k27me3_3 = "sck27me3-w6-e3-fragmentsInCells.tsv.gz"
  ),
  k4me1 = c(
    humanw6_k4me1_1 = "sck4me1-w6-e1-fragmentsInCells.tsv.gz",
    humanw6_k4me1_2 = "sck4me1-w6-e2-fragmentsInCells.tsv.gz",
    humanw6_k4me1_3 = "sck4me1-w6-e3-fragmentsInCells.tsv.gz"
  )
)

# =============================================================================
# Module 02 - gene regulatory network inference (ArchR -> Signac -> Pando)
#   02-GRN-Pando/scripts/02_archr_to_signac_to_pando.R
# =============================================================================

# ArchR project of the merged H3K27ac (PCW4 + PCW6) analysis used for the GRN.
mod02_archr_project <- cfg_path(
  "HEOSCHMA_MOD02_ARCHR_PROJECT",
  file.path(mod01_archr_dir, "k27ac_w4_w6")
)

# Directory that holds the fragment files listed in the sample sheet below.
mod02_fragments_dir <- cfg_path(
  "HEOSCHMA_MOD02_FRAGMENTS",
  file.path(data_root, "02_GRN_Pando", "fragments")
)

# Sample sheet of the merged H3K27ac project: ArchR sample ID -> fragment file.
# The GRN is inferred on the pooled PCW4 + PCW6 H3K27ac cells.
mod02_samples <- c(
  humanw4_k27ac_1 = "sck27ac-w4-e1-fragmentsInCells.tsv.gz",
  humanw4_k27ac_2 = "sck27ac-w4-e2-fragmentsInCells.tsv.gz",
  humanw4_k27ac_3 = "sck27ac-w4-e3-fragmentsInCells.tsv.gz",
  humanw6_k27ac_1 = "sck27ac-w6-e1-fragmentsInCells.tsv.gz",
  humanw6_k27ac_2 = "sck27ac-w6-e2-fragmentsInCells.tsv.gz",
  humanw6_k27ac_3 = "sck27ac-w6-e3-fragmentsInCells.tsv.gz"
)

mod02_output_dir <- cfg_dir(results_root, "02_GRN_Pando")
mod02_figure_dir <- cfg_dir(results_root, "02_GRN_Pando", "figures")

# Genes used for the TF-gene network subgraph of the manuscript panel. The final
# gene list is not stored in this repository; provide it as a comma-separated
# environment variable, e.g. HEOSCHMA_MOD02_FEATURES="RARB,NUDC,OTX2,TEAD1".
mod02_subgraph_features <- {
  features <- Sys.getenv("HEOSCHMA_MOD02_FEATURES", unset = "")
  if (nzchar(features)) trimws(strsplit(features, ",")[[1]]) else NULL
}

# =============================================================================
# Module 03 - RARB-mutant / control single-cell RNA-seq (Seurat)
#   03-RARB-mutant-scRNA/scripts/03_seurat_cca_integration.R
# =============================================================================

# Parent directory of the CellRanger output. Every sub-directory whose name ends
# with a digit 1-9 is treated as one library.
mod03_cellranger_dir <- cfg_path(
  "HEOSCHMA_MOD03_CELLRANGER",
  file.path(data_root, "03_RARB_mutant_scRNA")
)

mod03_output_dir <- cfg_dir(results_root, "03_RARB_mutant_scRNA")
mod03_figure_dir <- cfg_dir(results_root, "03_RARB_mutant_scRNA", "figures")

# =============================================================================
# Module 04 - PCW11 snRNA-seq + snATAC-seq multiome (Seurat / Signac WNN)
#   04-pcw11-snRNA-snATAC/scripts/04_wnn_multimodal.R
# =============================================================================

# Processed multiome object with an RNA and an ATAC assay, the `umap` and
# `atacumap` embeddings and the `orig.ident` metadata column.
mod04_input_rds <- cfg_path(
  "HEOSCHMA_MOD04_RDS",
  file.path(data_root, "04_pcw11_multiome", "W11.rds")
)

mod04_output_dir <- cfg_dir(results_root, "04_pcw11_multiome")
mod04_figure_dir <- cfg_dir(results_root, "04_pcw11_multiome", "figures")

# =============================================================================
# Module 05 - public mouse choroid plexus scRNA-seq (GSE168704)
#   05-public-ChP-GSE168704/scripts/05_public_mouse_chp_GSE168704.R
# =============================================================================

mod05_data_dir     <- cfg_path("HEOSCHMA_MOD05_DIR", file.path(data_root, "05_public_ChP_GSE168704"))
mod05_counts_dir   <- file.path(mod05_data_dir, "scrna")
mod05_metadata_tsv <- file.path(mod05_data_dir, "scrna", "GSE168704_sc_metadata.tsv.gz")

mod05_output_dir <- cfg_dir(results_root, "05_public_ChP_GSE168704")
mod05_figure_dir <- cfg_dir(results_root, "05_public_ChP_GSE168704", "figures")
