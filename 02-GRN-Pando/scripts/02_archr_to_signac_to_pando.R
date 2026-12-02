# =============================================================================
# HEOSCHMA - Module 02
# Gene regulatory network inference on the merged H3K27ac (PCW4 + PCW6) data.
#
# Steps:
#   1. ArchR -> Signac conversion (peaks + gene scores, UMAP and LSI carried over)
#   2. Pando: initiate_grn -> find_motifs -> infer_grn -> find_modules
#   3. TF-gene subgraph of the manuscript panel
#
# The ArchR project is produced by module 01 (H3K27ac) after merging the PCW4 and
# PCW6 cells; set HEOSCHMA_MOD02_ARCHR_PROJECT to that project directory.
#
# Run from the repository root:
#   Rscript 02-GRN-Pando/scripts/02_archr_to_signac_to_pando.R
# Inputs and output directories come from config/config.R.
# =============================================================================

options(scipen = 100)

library(ArchR)
library(ArchRtoSignac)
library(Pando)
library(Seurat)
library(tidyverse)
library(chromVARmotifs)
library(BSgenome.Hsapiens.UCSC.hg38)
library(doParallel)
library(EnsDb.Hsapiens.v86)
library(ggraph)

source("config/config.R")

# -- Parameters (result-changing) ---------------------------------------------
peak_to_gene_method <- "GREAT"
upstream_bp         <- 1e5     # GREAT window upstream of the TSS
downstream_bp       <- 1e5     # GREAT window downstream of the gene body
tf_cor              <- 0.03    # minimum TF-peak correlation retained
module_p_thresh     <- 0.05
min_genes_per_module <- 1
module_rsq_thresh   <- 0.1
graph_n_neighbors   <- 2
graph_umap_method   <- "corr"

registerDoParallel(cores = min(4L, n_threads))

data("human_pwms_v2")
data("phastConsElements20Mammals.UCSC.hg38")

# =============================================================================
# ArchR -> Signac
# =============================================================================

# Convert an ArchR project into a merged Seurat object carrying a `peaks`
# ChromatinAssay. `pm` is the peak matrix of the ArchR project.
#
# fragments_fromcellranger:
#   "YES" - per-sample CellRanger-ARC layout: <fragments_dir>/<sample>/outs/fragments.tsv.gz
#   "NO"  - fragment files are named through `keyvalue` (ArchR sample ID -> file)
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

  from_cellranger <- fragments_fromcellranger %in% c("YES", "Y", "Yes")

  if (from_cellranger) {
    print("In Progress:")
    print("Prepare Seurat list for each sample")

    seurat_list <- lapply(samples, function(cur_sample) {
      print(cur_sample)
      cur_fragments <- if (is.list(fragments_dir)) {
        file.path(fragments_dir[[which(samples == cur_sample)]], "outs", "fragments.tsv.gz")
      } else {
        file.path(fragments_dir, cur_sample, "outs", "fragments.tsv.gz")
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

      Seurat::CreateSeuratObject(cur_chromatin, assay = "peaks", meta.data = cur_meta)
    })
  } else {
    print("IF selecting NO, please make sure to provide fragments_file_extension")
    print("In Progress:")
    print("Prepare Seurat list for each sample")

    seurat_list <- lapply(samples, function(cur_sample) {
      print(cur_sample)
      # `keyvalue` maps ArchR sample IDs to fragment files; when the entries are
      # bare file names they are resolved against `fragments_dir`.
      cur_fragments <- keyvalue[cur_sample]
      if (!is.null(fragments_dir) && !grepl("^(/|[A-Za-z]:|~)", cur_fragments)) {
        cur_fragments <- if (is.list(fragments_dir)) {
          file.path(fragments_dir[[which(samples == cur_sample)]],
                    paste0(cur_fragments, fragments_file_extension))
        } else {
          file.path(fragments_dir, paste0(cur_fragments, fragments_file_extension))
        }
      }
      print(cur_fragments)

      cur_pm <- pm[, grepl(paste0("^", cur_sample, "#"), colnames(pm))]
      cur_meta <- ArchRProject@cellColData %>% as.data.frame %>% subset(Sample == cur_sample)

      colnames(cur_pm) <- do.call(rbind, str_split(colnames(cur_pm), "#"))[, 2]
      rownames(cur_meta) <- do.call(rbind, str_split(rownames(cur_meta), "#"))[, 2]
      print(dim(cur_pm))

      cur_chromatin <- Signac::CreateChromatinAssay(
        counts = cur_pm,
        sep = c("-", "-"),
        ranges = ArchRProject@peakSet,
        genome = refversion,
        annotation = annotation
      )

      Seurat::CreateSeuratObject(cur_chromatin, assay = "peaks", meta.data = cur_meta)
    })
  }

  print("In Progress:")
  print("Merge Seurat list")
  seurat_object <- if (length(seurat_list) > 1) {
    merge(
      x = seurat_list[[1]],
      y = seurat_list[2:length(seurat_list)],
      add.cell.ids = samples
    )
  } else {
    seurat_list[[1]]
  }

  print("Return SeuratObject")
  seurat_object
}

# =============================================================================
# Load the ArchR project and convert it
# =============================================================================

annotations <- getAnnotation(reference = EnsDb.Hsapiens.v86, refversion = genome_human)

# The project is loaded from the directory given in config/config.R so that no
# object has to exist in the workspace before running this script.
archr_proj <- loadArchRProject(path = mod02_archr_project)
archr_proj <- addImputeWeights(archr_proj)
pkm <- getPeakMatrix(archr_proj)

# ArchR sample ID -> fragment file, resolved against mod02_fragments_dir.
inputFiles <- file.path(mod02_fragments_dir, mod02_samples)
names(inputFiles) <- names(mod02_samples)

seurat_atac_card <- ArchR2Signac_us(
  ArchRProject = archr_proj,
  refversion = genome_human,
  fragments_dir = mod02_fragments_dir,
  pm = pkm,
  fragments_fromcellranger = "NO",
  fragments_file_extension = NULL,
  keyvalue = inputFiles,
  annotation = annotations
)

# Gene scores as the RNA assay used by Pando.
gsm_card <- getGeneScoreMatrix_us(
  ArchRProject = archr_proj,
  SeuratObject = seurat_atac_card,
  useMatrix = "GeneIntegrationMatrix"
)
print(dim(gsm_card))
seurat_atac_card[["RNA"]] <- CreateAssayObject(counts = gsm_card)

# Carry the ArchR UMAP and LSI embeddings over to the Seurat object.
umap_df <- archr_proj@embeddings[["IterativeLSIUMAP"]]$df %>% as.matrix()
rownames(umap_df) <- colnames(seurat_atac_card)
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
seurat_atac_card@reductions$umap <- Seurat::CreateDimReducObject(
  embeddings = umap_df, assay = "peaks"
)

lsi_matrix <- archr_proj@reducedDims[["IterativeLSI"]][[1]]
lsi_matrix <- lsi_matrix[
  rownames(lsi_matrix) %in% str_replace_all(colnames(seurat_atac_card), "_", "#"), ,
  drop = FALSE
]
rownames(lsi_matrix) <- colnames(seurat_atac_card)
colnames(lsi_matrix) <- paste0("LSI_", 1:ncol(lsi_matrix))
seurat_atac_card@reductions$IterativeLSI <- Seurat::CreateDimReducObject(
  embeddings = lsi_matrix, assay = "peaks"
)

# =============================================================================
# Pando
# =============================================================================

seurat_atac_card <- initiate_grn(
  seurat_atac_card,
  rna_assay = "RNA",
  peak_assay = "peaks",
  regions = phastConsElements20Mammals.UCSC.hg38
)
print(GetGRN(seurat_atac_card))
print(NetworkRegions(seurat_atac_card)@ranges)

seurat_atac_card <- find_motifs(
  seurat_atac_card,
  pfm = human_pwms_v2,
  genome = BSgenome.Hsapiens.UCSC.hg38
)

seurat_atac_card <- infer_grn(
  seurat_atac_card,
  peak_to_gene_method = peak_to_gene_method,
  downstream = downstream_bp,
  upstream = upstream_bp,
  tf_cor = tf_cor,
  method = "glmnet",
  parallel = TRUE
)
print(coef(seurat_atac_card))

seurat_atac_card <- find_modules(
  seurat_atac_card,
  p_thresh = module_p_thresh,
  min_genes_per_module = min_genes_per_module,
  rsq_thresh = module_rsq_thresh
)

saveRDS(
  seurat_atac_card,
  file.path(mod02_output_dir, "02_pando_grn_h3k27ac.rds")
)

# =============================================================================
# TF-gene subgraph of the manuscript panel
# =============================================================================

# The gene panel is supplied through HEOSCHMA_MOD02_FEATURES (comma separated);
# the subgraph is skipped when the panel is not set.
if (!is.null(mod02_subgraph_features)) {
  seurat_atac_card <- get_network_graph(
    seurat_atac_card,
    rna_assay = "RNA",
    n_neighbors = graph_n_neighbors,
    features = mod02_subgraph_features,
    umap_method = graph_umap_method
  )

  subgraph_card <- NetworkGraph(seurat_atac_card)
  print(subgraph_card)
  print(igraph::as_long_data_frame(subgraph_card))

  save_fig(
    ggraph(subgraph_card, layout = "drl") +
      geom_edge_parallel(
        aes(color = corr, alpha = after_stat(index)),
        width = 0.8,
        sep = grid::unit(0.8, "mm")
      ) +
      geom_node_point(
        aes(size = centrality),
        color = "black",
        fill = "#778899",
        shape = 21,
        stroke = 0.2
      ) +
      geom_node_text(aes(label = name), size = 4, repel = TRUE) +
      scale_edge_colour_gradient2(
        low = "grey",
        high = "#cac0e1",
        mid = "#f3dac0"
      ) +
      theme_test(),
    "02_TF_gene_subgraph", mod02_figure_dir,
    width = 7, height = 6
  )
} else {
  message("HEOSCHMA_MOD02_FEATURES is not set; skipping the TF-gene subgraph.")
}
