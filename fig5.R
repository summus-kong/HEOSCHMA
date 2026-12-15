# Figure 5: independent SHF and cardiomyocyte H3K27ac GRNs (PCW4 + PCW6).
# Requires precomputed PeakMatrix and GeneIntegrationMatrix in the ArchR project.

library(ArchR)
library(Signac)
library(Seurat)
library(EnsDb.Hsapiens.v86)
library(Pando)
library(BSgenome.Hsapiens.UCSC.hg38)

source("fig5_pando_functions.R")

work_dir <- normalizePath("./sccuttag-embryo/202506_newadd", winslash = "/")
backup_dir <- file.path(work_dir, "2026back_up")

graph_features <- NULL

grn_celltypes <- c("SHF", "cardiomyocytes")
random_seed <- 123
n_cores <- 4
run_robustness <- TRUE
robustness_repeats <- 2

options(scipen = 100)
set.seed(random_seed)
addArchRThreads(threads = n_cores)
addArchRGenome("hg38")

# 1. Heart project
heart <- loadArchRProject(file.path(backup_dir, "scK27acw46_merge_heart"))
plotEmbedding(heart, colorBy = "cellColData", name = "cellname",
              embedding = "IterativeLSIUMAP", log2Norm = FALSE,
              rastr = TRUE, size = 0.5, labelMeans = TRUE)

# 2. Fetal-heart peak overlap

heart_peaks <- getPeakSet(heart)
fetal_heart <- loadArchRProject(file.path(backup_dir, "GSE181346_new_card"))
fetal_peaks <- getPeakSet(fetal_heart)
heart_hit <- mean(GenomicRanges::overlapsAny(
  heart_peaks, fetal_peaks, minoverlap = 1L, ignore.strand = TRUE
))
pie(c(1 - heart_hit, heart_hit),
    labels = sprintf(c("Non-overlap %.2f%%", "Overlap %.2f%%"),
                     100 * c(1 - heart_hit, heart_hit)),
    init.angle = 90, clockwise = TRUE, main = "Heart peak overlap")

# 3. ArchR-to-Seurat matrices

peak_se <- getMatrixFromProject(heart, useMatrix = "PeakMatrix")
peak_counts <- SummarizedExperiment::assay(peak_se, "PeakMatrix")
peak_ranges <- SummarizedExperiment::rowRanges(peak_se)
cell_ids <- colnames(peak_counts)
metadata <- as.data.frame(getCellColData(heart))[cell_ids, , drop = FALSE]
stopifnot(identical(rownames(metadata), cell_ids))

fragment_files <- setNames(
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
sample_ids <- unique(as.character(metadata$Sample))
stopifnot(all(sample_ids %in% names(fragment_files)))
fragment_objects <- lapply(sample_ids, function(sample_id) {
  cells <- cell_ids[as.character(metadata$Sample) == sample_id]

  barcodes <- setNames(sub("^[^#]+#", "", cells), cells)
  Signac::CreateFragmentObject(path = fragment_files[[sample_id]], cells = barcodes)
})

annotations <- Signac::GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
GenomeInfoDb::seqlevelsStyle(annotations) <- "UCSC"
GenomeInfoDb::genome(annotations) <- "hg38"
peak_assay <- Signac::CreateChromatinAssay(
  counts = peak_counts, ranges = peak_ranges,
  fragments = fragment_objects, genome = "hg38", annotation = annotations
)
heart_seurat <- CreateSeuratObject(peak_assay, assay = "peaks", meta.data = metadata)

rna_se <- getMatrixFromProject(heart, useMatrix = "GeneIntegrationMatrix")
rna_matrix <- SummarizedExperiment::assay(rna_se, "GeneIntegrationMatrix")
gene_symbols <- as.character(SummarizedExperiment::rowData(rna_se)$name)
stopifnot(length(gene_symbols) == nrow(rna_matrix),
          !anyNA(gene_symbols), !anyDuplicated(gene_symbols),
          all(cell_ids %in% colnames(rna_matrix)))
rownames(rna_matrix) <- gene_symbols
heart_seurat[["RNA"]] <- CreateAssayObject(counts = rna_matrix[, cell_ids, drop = FALSE])

heart_seurat <- NormalizeData(heart_seurat, assay = "RNA", scale.factor = 10000)
DefaultAssay(heart_seurat) <- "RNA"
heart_seurat@misc$rna_source <- "ArchR GeneIntegrationMatrix: transferred scRNA expression"

umap <- as.matrix(getEmbedding(heart, embedding = "IterativeLSIUMAP"))
lsi <- getReducedDims(heart, reducedDims = "IterativeLSI",
                       scaleDims = FALSE, corCutOff = 1)
stopifnot(all(cell_ids %in% rownames(umap)), all(cell_ids %in% rownames(lsi)))
umap <- umap[cell_ids, , drop = FALSE]
lsi <- lsi[cell_ids, , drop = FALSE]
colnames(umap) <- paste0("UMAP_", seq_len(ncol(umap)))
colnames(lsi) <- paste0("LSI_", seq_len(ncol(lsi)))
heart_seurat[["umap"]] <- CreateDimReducObject(umap, key = "UMAP_", assay = "peaks")
heart_seurat[["lsi"]] <- CreateDimReducObject(lsi, key = "LSI_", assay = "peaks")

# 4. Cell-type GRNs

grn_out_dir <- file.path(backup_dir, "fig5_pando_GRN")
grn_parameters <- list(
  gene_features = graph_features,
  seed = random_seed,
  cores = n_cores,
  n_neighbors = 2,
  peak_to_gene_method = "GREAT",
  upstream = 1e5,
  downstream = 1e5,
  tf_cor = 0.03,
  method = "glmnet",
  p_thresh = 0.05,
  min_genes_per_module = 1,
  rsq_thresh = 0.1,
  umap_method = "corr"
)
stopifnot(all(grn_celltypes %in% as.character(heart_seurat$cellname)))

pando_heart <- setNames(vector("list", length(grn_celltypes)), grn_celltypes)
seurat_atac_card2507_grn <- pando_heart
for (celltype in grn_celltypes) {
  cells <- colnames(heart_seurat)[as.character(heart_seurat$cellname) %in% celltype]
  celltype_obj <- subset(heart_seurat, cells = cells)
  celltype_out_dir <- file.path(grn_out_dir, celltype)
  message("Fitting ", celltype, " GRN with ", ncol(celltype_obj), " cells")

  if (run_robustness) {

    pando_heart[[celltype]] <- do.call(run_pando_subsampling, c(list(
      seurat_obj = celltype_obj, output_dir = celltype_out_dir, prefix = celltype,
      fractions = c(1, 0.8, 0.6), n_repeat = robustness_repeats
    ), grn_parameters))
    seurat_atac_card2507_grn[[celltype]] <- pando_heart[[celltype]]$full_object
  } else {
    pando_heart[[celltype]] <- do.call(run_pando_grn, c(list(
      seurat_obj = celltype_obj, output_dir = celltype_out_dir, prefix = celltype
    ), grn_parameters))
    seurat_atac_card2507_grn[[celltype]] <- pando_heart[[celltype]]$object
    print(pando_heart[[celltype]]$plot)
  }
}
writeLines(capture.output(sessionInfo()), file.path(grn_out_dir, "sessionInfo.txt"))
