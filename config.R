# =============================================================================
# HEOSCHMA - configuration reference
#
# The five analysis scripts in this repository were written as standalone
# scripts and keep their settings inline. This file is the single place that
# documents and centralises those values, grouped by script and using the same
# names the scripts use.
#
# Two ways to use it:
#   1. Reference: look up the path or threshold of any step here instead of
#      searching through the scripts.
#   2. Override: `source("config.R")` in an interactive R session and use the
#      variables in your own driver code.
#
# All paths below are placeholders. Replace them with the locations of your own
# data; nothing here points to a specific server.
# =============================================================================


# -----------------------------------------------------------------------------
# Global
# -----------------------------------------------------------------------------

genome_human <- "hg38"
genome_mouse <- "mm10"
n_threads    <- 8L      # ArchR threads; also addDoubletScores / addUMAP
random_seed  <- 1L

# Root directories
data_root    <- "/path/to/raw_data"
results_root <- "/path/to/results"


# =============================================================================
# 01  scCUT&Tag_run.R - single-cell CUT&Tag, four histone marks (ArchR)
# =============================================================================

# Directory holding the fragment files (4 columns: chr, start, end, barcode).
# The script reads them from the working directory, so either cd into this
# directory or prefix the file names below with it.
fragments_dir <- file.path(data_root, "scCUT_and_Tag", "fragments")

# Sample sheet: ArchR sample ID -> fragment file name (three replicates/mark).
samples_k4me3 <- c(
  humanw6_k4me3_1 = "sck4me3-w6-e1-fragmentsInCells.tsv.gz",
  humanw6_k4me3_2 = "sck4me3-w6-e2-fragmentsInCells.tsv.gz",
  humanw6_k4me3_3 = "sck4me3-w6-e3-fragmentsInCells.tsv.gz"
)
samples_k27ac <- c(
  humanw6_k27ac_1 = "sck27ac-w6-e1-fragmentsInCells.tsv.gz",
  humanw6_k27ac_2 = "sck27ac-w6-e2-fragmentsInCells.tsv.gz",
  humanw6_k27ac_3 = "sck27ac-w6-e3-fragmentsInCells.tsv.gz"
)
samples_k27me3 <- c(
  humanw6_k27me3_1 = "sck27me3-w6-e1-fragmentsInCells.tsv.gz",
  humanw6_k27me3_2 = "sck27me3-w6-e2-fragmentsInCells.tsv.gz",
  humanw6_k27me3_3 = "sck27me3-w6-e3-fragmentsInCells.tsv.gz"
)
samples_k4me1 <- c(
  humanw6_k4me1_1 = "sck4me1-w6-e1-fragmentsInCells.tsv.gz",
  humanw6_k4me1_2 = "sck4me1-w6-e2-fragmentsInCells.tsv.gz",
  humanw6_k4me1_3 = "sck4me1-w6-e3-fragmentsInCells.tsv.gz"
)

# createArrowFiles / addDoubletScores settings (identical for all four marks)
arrow_min_tss      <- 0        # TSS enrichment is not used as a CUT&Tag filter
arrow_min_frags    <- 200
arrow_tile_size    <- 5000
arrow_promoter     <- c(5000, 0)
arrow_tss_flank    <- 5000
doublet_k          <- 10
doublet_knn_method <- "UMAP"
doublet_lsi_method <- 1

# IterativeLSI / Harmony / clustering / UMAP settings
lsi_iterations   <- 2
lsi_method       <- 2
lsi_n_plot       <- 10000
lsi_sample_cells <- 10000
lsi_var_method   <- "var"
dims_lsi         <- 1:30
dims_cluster     <- 2:30
max_clusters     <- 100
umap_n_neighbors <- 40
umap_min_dist    <- 0.7

# Per-mark settings that differ in the manuscript analysis
mark_params <- list(
  k4me3  = list(scale_dims = TRUE,  var_features = 25000, resolution = 0.5, output_dir = "w6k4me3"),
  k27ac  = list(scale_dims = FALSE, var_features = 50000, resolution = 0.5, output_dir = "humanw8"),
  k27me3 = list(scale_dims = TRUE,  var_features = 25000, resolution = 1.0, output_dir = "w6k27me3"),
  k4me1  = list(scale_dims = TRUE,  var_features = 25000, resolution = 1.0, output_dir = "w6k4me1")
)

# getMarkerFeatures on the gene score matrix
marker_k     <- 100
marker_cells <- 500
marker_bias  <- c("TSSEnrichment", "log10(nFrags)")
marker_test  <- "wilcoxon"

# Parent folder for the ArchR projects (the script creates them relative to the
# working directory)
archr_out_root <- file.path(results_root, "01_scCUT_and_Tag")


# =============================================================================
# 02  Pando_run.R - gene regulatory network (ArchR -> Signac -> Pando)
# =============================================================================

# The script continues from an ArchR project that is already in the session:
#   scK27w46.1.proj_merge.rmdoub.card    (merged H3K27ac, PCW4 + PCW6)
# Load it before running, e.g.
#   scK27w46.1.proj_merge.rmdoub.card <- loadArchRProject("/path/to/project")

# Fragment files for the ArchR -> Signac conversion. The script reads the PCW6
# files from "../" and the PCW4 files from "./", i.e. two directories; keep that
# layout or edit the `inputFiles` block.
grn_fragments_dir <- file.path(data_root, "GRN_Pando", "fragments")

grn_samples <- c(
  humanw6_1       = "sck27ac-w6-e1-fragmentsInCells.tsv.gz",
  humanw6_2       = "sck27ac-w6-e2-fragmentsInCells.tsv.gz",
  humanw6_3       = "sck27ac-w6-e3-fragmentsInCells.tsv.gz",
  humanw4_k27ac_1 = "sck27ac-w4-e1-fragmentsInCells.tsv.gz",
  humanw4_k27ac_2 = "sck27ac-w4-e2-fragmentsInCells.tsv.gz",
  humanw4_k27ac_3 = "sck27ac-w4-e3-fragmentsInCells.tsv.gz"
)

# Pando parameters
grn_regions        <- "phastConsElements20Mammals.UCSC.hg38"  # from ArchRtoSignac
grn_motifs         <- "human_pwms_v2"                          # from chromVARmotifs
grn_peak_to_gene   <- "GREAT"
grn_upstream_bp    <- 1e5
grn_downstream_bp  <- 1e5
grn_tf_cor         <- 0.03
grn_method         <- "glmnet"
grn_n_cores        <- 4
module_p_thresh    <- 0.05
module_min_genes   <- 1
module_rsq_thresh  <- 0.1
graph_n_neighbors  <- 2
graph_umap_method  <- "corr"

# Gene panel for the TF-gene subgraph of the manuscript panel. The script refers
# to this object as `cm_features`; define it before running that block.
grn_subgraph_features <- c("RARB", "NUDC")


# =============================================================================
# 03  RARB_mut_scRNA_run.R - RARB-mutant / control scRNA-seq (Seurat)
# =============================================================================

# Parent directory of the CellRanger output. Every sub-directory whose name ends
# with a digit 1-9 is treated as one library and must contain
# outs/filtered_feature_bc_matrix.
cellranger_dir <- file.path(data_root, "RARB_mutant_scRNA")

qc_min_features          <- 200
qc_max_features          <- 8000
qc_max_percent_mt        <- 30
qc_max_percent_ribo      <- 25
qc_min_counts            <- 600
qc_counts_upper_quantile <- 0.97

doublet_rate <- 0.015   # expected doublet rate
doublet_pN   <- 0.25

dims_pca           <- 1:30   # PCA / anchors / DoubletFinder PCs
dims_use           <- 1:20   # UMAP / tSNE / clustering, first pass
cluster_resolution <- 0.5

# Cluster -> cell type mapping used in the manuscript
rarb_identity_mappings <- c(
  "0"  = "EC",
  "1"  = "fibroblast",
  "2"  = "CMs",
  "3"  = "fibroblast",
  "4"  = "fibroblast",
  "5"  = "Peric",
  "6"  = "CMs",
  "7"  = "EC",
  "8"  = "EndoC",
  "10" = "macrophages",
  "11" = "blood"
)

rarb_cell_type_colours <- c(
  "CMs"         = "#DC5153",
  "EC"          = "#396AA8",
  "fibroblast"  = "#EED01E",
  "Peric"       = "#62A9A1",
  "EndoC"       = "#4AA259",
  "macrophages" = "#F2C1BC",
  "blood"       = "#DE6830"
)


# =============================================================================
# 04  pcw11_snRNA+snATAC_run.R - PCW11 snRNA + snATAC multiome (WNN)
# =============================================================================

# Processed multiome object with an RNA and an ATAC assay, the `umap` and
# `atacumap` embeddings, and the `orig.ident` metadata column. The script reads
# the path set in its first lines; point that at this file.
pcw11_rds <- file.path(data_root, "pcw11_multiome", "W11.rds")

qc_pcw11_min_features     <- 200
qc_pcw11_max_features     <- 10000
qc_pcw11_max_percent_mt   <- 40
qc_pcw11_max_percent_ribo <- 25
qc_pcw11_min_counts       <- 200
qc_pcw11_max_counts       <- 40000

wnn_dims_rna  <- 1:50    # pca
wnn_dims_atac <- 2:50    # lsi; the first component is skipped

pcw11_identity_mappings <- c(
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

pcw11_cell_type_colours <- c(
  "Epithelial"     = "#183D68",
  "Mesenchymal"    = "#b2db87",
  "Neuronal/Glial" = "#e187cb",
  "Endothelial"    = "#b24646",
  "Immune"         = "#64cccf"
)

pcw11_marker_min_pct <- 0.2
pcw11_marker_logfc   <- 0.25
pcw11_marker_padj    <- 0.05
pcw11_tfs            <- c("OTX2", "TEAD1")


# =============================================================================
# 05  online_mouse_chp_run.R - public mouse choroid plexus data (GSE168704)
# =============================================================================

# Download the series from GEO keeping the published layout below the working
# directory of the script:
#   <chp_dir>/scrna/{barcodes.tsv.gz,features.tsv.gz,matrix.mtx.gz}
#   <chp_dir>/scrna/GSE168704_sc_metadata.tsv.gz
chp_dir <- file.path(data_root, "public_ChP_GSE168704")

chp_min_cells      <- 3
chp_min_features   <- 200
chp_n_variable     <- 2000
chp_dims_use       <- 1:20
chp_resolution     <- 0.2
chp_marker_min_pct <- 0.1
chp_marker_logfc   <- 0.25
chp_marker_padj    <- 0.05

chp_tfs <- c("OTX2", "TEAD1")   # mouse symbols in the script: Otx2, Tead1

chp_cell_type_colours <- c(
  "Epithelial"  = "#183D68",
  "Mesenchymal" = "#b2db87",
  "NeuroGlia"   = "#e187cb",
  "Endothelial" = "#b24646",
  "Immune"      = "#64cccf"
)
