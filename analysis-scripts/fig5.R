# =============================================================================
# Fig. 5 - heart H3K27ac gene regulatory network (GRN)
#
# The ArchR project already carries the peak set and the PeakMatrix, so no peak
# calling is run here. The GRN section follows the published Pando pipeline
# (repo/Pando_run.R): initiate_grn -> find_motifs -> infer_grn -> find_modules
# -> get_network_graph -> NetworkGraph -> ggraph.
#
# Steps:
#   1. merged heart H3K27ac ArchR project (W4 + W6)
#   2. peak overlap with the published human fetal heart ATAC peaks
#   3. ArchR -> Signac conversion (peak matrix + gene integration matrix)
#   4. Pando GRN + network figure + Pando object (rds)
#
# Inputs (all under -- Paths -- below):
#   2026back_up/scK27acw46_merge_heart   merged heart H3K27ac project
#   2026back_up/GSE181346_new_card       public human fetal heart ATAC project
# =============================================================================

# -- Libraries -----------------------------------------------------------------
library(ArchR)
library(ArchRtoSignac)
library(EnsDb.Hsapiens.v86)
library(tidyverse)
library(Seurat)
library(Pando)
library(doParallel)
library(BSgenome.Hsapiens.UCSC.hg38)
library(chromVARmotifs)

# -- Paths ---------------------------------------------------------------------
work_dir   <- normalizePath("./sccuttag-embryo/202506_newadd", winslash = "/")
backup_dir <- file.path(work_dir, "2026back_up")       # ArchR projects, cached objects

# -- Parameters (result-changing) ----------------------------------------------
# TF panels of the two GRNs, read from text files (one gene symbol per line).
# shf_features: SHF panel; cm_features: CM panel, used for the network graph.
shf_features <- scan("shf_features", what = character(0), quiet = TRUE)
cm_features  <- scan("cm_features",  what = character(0), quiet = TRUE)

# -- Settings ------------------------------------------------------------------
options(scipen = 100)
registerDoParallel(4)

# Pando input data (loaded once, before any use).
data("human_pwms_v2")
data("phastConsElements20Mammals.UCSC.hg38")

# Shared palettes and helper functions (pals_celltype, Archrpals, ...).
source("functions_server.R")
# Pando helpers (run_pando_grn() etc.).
source("fig5_pando_functions.R")

# =============================================================================
# 1. Merged heart H3K27ac ArchR project
# =============================================================================

scK27w46.1.proj_merge.rmdoub.card <- loadArchRProject(file.path(backup_dir, "scK27acw46_merge_heart"))
scK27w46.1.proj_merge.rmdoub.card <- addImputeWeights(scK27w46.1.proj_merge.rmdoub.card)

plotEmbedding(ArchRProj = scK27w46.1.proj_merge.rmdoub.card, colorBy = "cellColData",
              embedding = "IterativeLSIUMAP", name = "cellname",
              log2Norm = FALSE, rastr = TRUE, size = 0.5, labelMeans = TRUE)

# =============================================================================
# 2. Peak overlap with the published human fetal heart ATAC peaks
# =============================================================================

heart_k27ac_peaks <- getPeakSet(scK27w46.1.proj_merge.rmdoub.card)
fetal_heart       <- loadArchRProject(file.path(backup_dir, "GSE181346_new_card"))
fetal_heart_peaks <- getPeakSet(fetal_heart)

peak_overlap <- findOverlaps(query = heart_k27ac_peaks,
                             subject = fetal_heart_peaks, minoverlap = 0)
heart_hit <- length(unique(queryHits(peak_overlap))) / length(heart_k27ac_peaks)

pie(c(1 - heart_hit, heart_hit),
    labels = c(paste("Non-overlap", round(1 - heart_hit, 4)),
               paste("overlap", round(heart_hit, 4))),
    init.angle = 90, clockwise = TRUE, main = "heart overlap peaks")

# =============================================================================
# 3. ArchR -> Signac conversion
# =============================================================================

# ArchR to Signac conversion (same function as Pando_run.R).
ArchR2Signac_us <- function(ArchRProject,
                            refversion,
                            samples = NULL,
                            fragments_dir = NULL,
                            pm,
                            fragments_fromcellranger = NULL,
                            fragments_file_extension = NULL,
                            keyvalue = NULL,
                            annotation) {
  if (is.null(samples)) {
    samples <- unique(ArchRProject@cellColData$Sample)
  }

  if (fragments_fromcellranger == "YES" |
      fragments_fromcellranger == "Y" |
      fragments_fromcellranger == "Yes") {
    print("In Progress:")
    print("Prepare Seurat list for each sample")

    output_dir = "/outs/"

    seurat_list <- lapply(samples, function(cur_sample) {
      print(cur_sample)
      cur_fragments <- ifelse(
        is.list(fragments_dir),
        paste0(fragments_dir[[which(samples == cur_sample)]], output_dir, "fragments.tsv.gz"),
        paste0(
          fragments_dir,
          cur_sample,
          output_dir,
          "fragments.tsv.gz"
        )
      )

      cur_pm <- pm[, grepl(paste0("^", cur_sample, "#"), colnames(pm))]
      cur_meta <- ArchRProject@cellColData %>% as.data.frame %>% subset(Sample == cur_sample)

      colnames(cur_pm) <- do.call(rbind, str_split(colnames(cur_pm), "#"))[, 2]
      rownames(cur_meta) <- do.call(rbind, str_split(rownames(cur_meta), "#"))[, 2]
      print(dim(cur_pm))
      cur_chromatin <- Signac::CreateChromatinAssay(
        counts = cur_pm,
        sep = c("-", "-"),
        fragments = cur_fragments,
        ranges = ArchRProject@peakSet,
        genome = refversion,
        annotation = annotation
      )

      cur_atac <- Seurat::CreateSeuratObject(cur_chromatin, assay = "peaks", meta.data = cur_meta)

    })
  }

  if (fragments_fromcellranger == "NO" |
      fragments_fromcellranger == "N" |
      fragments_fromcellranger == "No") {
    print("Using the per-sample fragment files supplied through fragments_dir/keyvalue.")
    print("In Progress:")
    print("Prepare Seurat list for each sample")

    seurat_list <- lapply(samples, function(cur_sample) {
      print(cur_sample)
      cur_sample_value <- basename(keyvalue[cur_sample])
      print(cur_sample_value)
      cur_fragments <- if (!is.null(names(fragments_dir)) &&
                           cur_sample %in% names(fragments_dir)) {
        fragments_dir[[cur_sample]]
      } else if (is.list(fragments_dir)) {
        paste0(fragments_dir[[which(samples == cur_sample)]], fragments_file_extension)
      } else {
        paste0(fragments_dir, cur_sample_value, fragments_file_extension)
      }
      print(cur_fragments)
      if (!file.exists(cur_fragments)) {
        stop("Fragment file not found: ", cur_fragments)
      }
      cur_pm <- pm[, grepl(paste0("^", cur_sample, "#"), colnames(pm))]
      cur_meta <- ArchRProject@cellColData %>% as.data.frame %>% subset(Sample == cur_sample)

      colnames(cur_pm) <- do.call(rbind, str_split(colnames(cur_pm), "#"))[, 2]
      rownames(cur_meta) <- do.call(rbind, str_split(rownames(cur_meta), "#"))[, 2]
      print(dim(cur_pm))
      cur_chromatin <- Signac::CreateChromatinAssay(
        counts = cur_pm,
        sep = c("-", "-"),
        fragments = cur_fragments,
        ranges = ArchRProject@peakSet,
        genome = refversion,
        annotation = annotation
      )

      cur_atac <- Seurat::CreateSeuratObject(cur_chromatin, assay = "peaks", meta.data = cur_meta)

    })

  }


  print("In Progress:")
  print("Merge Seurat list")
  SeuratObject <- if (length(seurat_list) > 1) {
    merge(x = seurat_list[[1]],
          y = seurat_list[2:length(seurat_list)],
          add.cell.ids = samples)
  } else {
    seurat_list[[1]]
  }

  print("Return SeuratObject")
  SeuratObject

}

annotations <- getAnnotation(reference = EnsDb.Hsapiens.v86, refversion = "hg38")

pkm <- getPeakMatrix(scK27w46.1.proj_merge.rmdoub.card)

# Fragment files of the two H3K27ac stages. The W6 files sit one level above
# this script, the W4 files in its own directory.
fragments_dir <- setNames(
  file.path(work_dir, c(
    "../sck27ac-w6-e1-fragmentsInCells.tsv.gz",
    "../sck27ac-w6-e2-fragmentsInCells.tsv.gz",
    "../sck27ac-w6-e3-fragmentsInCells.tsv.gz",
    "sck27ac-w4-e1-fragmentsInCells.tsv.gz",
    "sck27ac-w4-e2-fragmentsInCells.tsv.gz",
    "sck27ac-w4-e3-fragmentsInCells.tsv.gz"
  )),
  c("humanw6-1me", "humanw6-2me", "humanw6-3me",
    "humanw4-k27ac-1me", "humanw4-k27ac-2me", "humanw4-k27ac-3me")
)
inputFiles <- c(
  "../sck27ac-w6-e1-fragmentsInCells.tsv.gz",
  "../sck27ac-w6-e2-fragmentsInCells.tsv.gz",
  "../sck27ac-w6-e3-fragmentsInCells.tsv.gz",
  "sck27ac-w4-e1-fragmentsInCells.tsv.gz",
  "sck27ac-w4-e2-fragmentsInCells.tsv.gz",
  "sck27ac-w4-e3-fragmentsInCells.tsv.gz"
)
names(inputFiles) <- c(
  "humanw6-1me",
  "humanw6-2me",
  "humanw6-3me",
  "humanw4-k27ac-1me",
  "humanw4-k27ac-2me",
  "humanw4-k27ac-3me"
)

seurat_atac_card2507 <- ArchR2Signac_us(
  ArchRProject = scK27w46.1.proj_merge.rmdoub.card,
  refversion = "hg38",
  fragments_dir = fragments_dir,
  pm = pkm,
  fragments_fromcellranger = "NO",
  fragments_file_extension = NULL,
  keyvalue = inputFiles,
  annotation = annotations
)

# RNA assay: gene integration matrix of the same ArchR project.
gsm.card2507 <- getGeneScoreMatrix_us(ArchRProject = scK27w46.1.proj_merge.rmdoub.card,
                                      SeuratObject = seurat_atac_card2507,
                                      useMatrix = "GeneIntegrationMatrix")
seurat_atac_card2507[["RNA"]] <- CreateAssayObject(counts = gsm.card2507)

# ArchR UMAP and LSI on the Seurat object (Pando and the network plot use the
# same embedding as the ArchR project).
umap_df <- scK27w46.1.proj_merge.rmdoub.card@embeddings[["IterativeLSIUMAP"]]$df %>% as.matrix
rownames(umap_df) <- colnames(seurat_atac_card2507)
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
seurat_atac_card2507@reductions$umap <- Seurat::CreateDimReducObject(embeddings = umap_df, assay = "peaks")

LSI_matrix <- scK27w46.1.proj_merge.rmdoub.card@reducedDims[["IterativeLSI"]][[1]]
LSI_matrix <- LSI_matrix[rownames(LSI_matrix) %in% str_replace_all(colnames(seurat_atac_card2507), "_", "#"), ]
rownames(LSI_matrix) <- colnames(seurat_atac_card2507)
colnames(LSI_matrix) <- paste0("LSI_", 1:ncol(LSI_matrix))
seurat_atac_card2507@reductions$IterativeLSI <- Seurat::CreateDimReducObject(embeddings = LSI_matrix, assay = "peaks")

# =============================================================================
# 4. Pando GRN (repo/Pando_run.R) + network figure
# =============================================================================

# Speed up Pando's aggregation with the version from fig5_pando_functions.R.
unlockBinding("fast_aggregate", asNamespace("Pando"))
assign("fast_aggregate", fast_aggregate, envir = asNamespace("Pando"))
lockBinding("fast_aggregate", asNamespace("Pando"))

# initiate_grn -> find_motifs -> infer_grn -> find_modules -> get_network_graph
# -> NetworkGraph -> ggraph (see run_pando_grn() in fig5_pando_functions.R).
# The TF-gene subgraph of the manuscript panel uses cm_features.
grn_out_dir <- file.path(backup_dir, "fig5_pando_GRN")
pando_heart <- run_pando_grn(
  seurat_atac_card2507,
  gene_features = cm_features,
  output_dir = grn_out_dir,
  prefix = "heart",
  n_neighbors = 2,
  peak_to_gene_method = "GREAT",
  upstream = 1e+05,
  downstream = 1e+05,
  tf_cor = 0.03,
  method = "glmnet",
  p_thresh = 0.05,
  min_genes_per_module = 1,
  rsq_thresh = 0.1,
  umap_method = "corr"
)

# The fitted Pando object and the network figure (written by run_pando_grn()).
seurat_atac_card2507_grn <- pando_heart$object
p_network <- pando_heart$plot
print(p_network)
