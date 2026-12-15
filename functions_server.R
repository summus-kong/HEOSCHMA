# =============================================================================
# Shared helper functions for the HEOSCHMA analysis scripts.
#
# Contents:
#   - palettes and colour vectors (pals_celltype, pals_rna; the extra
#     continuous palettes ccols / cols1 / cols2 registered in ArchRPalettes)
#   - Archrpals()              palette helper for plotEmbedding(pal = ...)
#   - getGeneScoreMatrix_us()  gene score matrix from an ArchR project
#
# Used by: fig1_scCUT&Tag_run.R, fig1_plotting.R, fig3.R, fig4_chp.R,
#          fig6_rarb_cuttag.R
# =============================================================================

# -- Palettes -----------------------------------------------------------------
# Cell type colours used for ArchR groups.
pals_celltype <- c(
  'blood' = '#ea5c6f',
  'splanchnic LPM' = '#f7905a',
  'endothelial cells' = '#e187cb',
  'immune T cells' = '#b24646',
  'Epithelial cell' = '#e2b159',
  'cardiomyocytes' = '#6a3d9a',
  'neuron' = '#b2db87',
  'Prof.neuron' = '#4974a4',
  'neural progenitor' = '#64cccf',
  'limb' = '#183D68',
  'somatic LPM' = '#008585',
  'somite' = '#eac4d5'
)

pals_rna <- c(
  'blood' = '#ea5c6f',
  'splanchnic LPM' = '#f7905a',
  'endothelium' = '#e187cb',
  'immune T cells' = '#b24646',
  'epithelium' = '#e2b159',
  'cardiomyocyte' = '#6a3d9a',
  'neuron' = '#b2db87',
  'Prof.neuron' = '#4974a4',
  'neural progenitor' = '#64cccf',
  'limb' = '#183D68',
  'somatic LPM' = '#008585',
  'somite' = '#eac4d5'
)
# Functions
ccols <- c("#8c96c6",
           "#9ebcda",
           "#C1D5DC",
           "#EAD397",
           "#FDB31A",
           "#E42A2A",
           "#A31D1D")
cols1 <- c('#4b474d',
           '#b3adb5',
           '#e6dee8',
           '#dac9e8',
           '#c0a3d1',
           '#ad66d4',
           '#9c0ee3')
cols2 <- c('#c4bdc7',
           "grey",
           '#968e99',
           "#FB8861FF",
           "#B63679FF",
           "#51127CFF",
           "#000004FF")
ArchRPalettes <- ArchR::ArchRPalettes
ArchRPalettes[['ccols']] <- ccols
names(ArchRPalettes[['ccols']]) <- seq_len(length(ArchRPalettes[['ccols']]))
ArchRPalettes[['cols1']] <- cols1
names(ArchRPalettes[['cols1']]) <- seq_len(length(ArchRPalettes[['cols1']]))
ArchRPalettes[['cols2']] <- cols2
names(ArchRPalettes[['cols2']]) <- seq_len(length(ArchRPalettes[['cols2']]))

colsss <- ArchRPalettes

Archrpals <- function (set = "solarExtra",
                       n = 256,
                       reverse = FALSE)
{
  if (!is.character(set) || length(set) != 1L || is.na(set)) {
    stop("`set` must be one non-missing character value.", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n != as.integer(n)) {
    stop("`n` must be one positive integer.", call. = FALSE)
  }
  if (!is.logical(reverse) || length(reverse) != 1L || is.na(reverse)) {
    stop("`reverse` must be TRUE or FALSE.", call. = FALSE)
  }
  pal <- colsss[[set]]
  if (is.null(pal)) {
    stop("Unknown palette: ", set, call. = FALSE)
  }
  palOut <- colorRampPalette(pal)(n)
  if (reverse) {
    palOut <- rev(palOut)
  }
  return(palOut)
}

getGeneScoreMatrix_us <- function(ArchRProject, SeuratObject,
                                  useMatrix = 'GeneScoreMatrix') {
  gene_se <- ArchR::getMatrixFromProject(ArchRProject, useMatrix = useMatrix)
  gsm <- SummarizedExperiment::assay(gene_se, useMatrix)
  gene_symbols <- as.character(SummarizedExperiment::rowData(gene_se)$name)
  ix <- match(colnames(SeuratObject), colnames(gsm))
  stopifnot(!anyNA(ix), length(gene_symbols) == nrow(gsm),
            !anyNA(gene_symbols), !anyDuplicated(gene_symbols))
  gsm <- gsm[, ix, drop = FALSE]
  rownames(gsm) <- gene_symbols
  gsm
}
