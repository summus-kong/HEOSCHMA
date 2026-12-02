# =============================================================================
# HEOSCHMA - environment check
#
# Reports, for a given R session, which of the packages used by this repository
# are installed and at which version, writes config/config.R values, and saves a
# full sessionInfo() next to the results.
#
# Run from the repository root:
#   Rscript config/check-environment.R
#
# It does not install anything and does not run any analysis.
# =============================================================================

source("config/config.R")

packages <- list(
  "01-scCUT-and-Tag-ArchR" = c(
    "ArchR", "chromVAR", "Seurat", "tidyverse", "parallel"
  ),
  "02-GRN-Pando" = c(
    "ArchR", "ArchRtoSignac", "Pando", "Signac", "Seurat", "chromVARmotifs",
    "BSgenome.Hsapiens.UCSC.hg38", "EnsDb.Hsapiens.v86", "glmnet", "ggraph",
    "igraph", "doParallel", "tidyverse"
  ),
  "03-RARB-mutant-scRNA" = c(
    "Seurat", "DoubletFinder", "harmony", "tidyverse", "patchwork"
  ),
  "04-pcw11-snRNA-snATAC" = c(
    "Seurat", "Signac", "ArchR", "Nebulosa", "ggrastr", "cowplot", "pheatmap",
    "patchwork", "tidyverse"
  ),
  "05-public-ChP-GSE168704" = c(
    "Seurat", "harmony", "Nebulosa", "ggrastr", "cowplot", "ggsci", "tidyverse"
  )
)

cat("R version:", as.character(getRversion()), "\n")
cat("Platform :", R.version$platform, "\n\n")

cat("Repository root :", repo_root, "\n")
cat("Data root       :", data_root, "\n")
cat("Results root    :", results_root, "\n\n")

missing <- character(0)
installed <- list()

for (module in names(packages)) {
  cat("==", module, "==\n")
  for (pkg in packages[[module]]) {
    version <- tryCatch(
      as.character(utils::packageVersion(pkg)),
      error = function(e) NA_character_
    )
    if (is.na(version)) {
      missing <- union(missing, pkg)
      cat(sprintf("  %-28s MISSING\n", pkg))
    } else {
      installed[[pkg]] <- version
      cat(sprintf("  %-28s %s\n", pkg, version))
    }
  }
  cat("\n")
}

if (length(missing) > 0) {
  cat("Missing packages:", paste(sort(missing), collapse = ", "), "\n")
  cat("Install them as described in docs/dependencies.md.\n\n")
} else {
  cat("All packages used by this repository are installed.\n\n")
}

session_file <- file.path(results_root, "sessionInfo.txt")
dir.create(dirname(session_file), recursive = TRUE, showWarnings = FALSE)
writeLines(
  c(
    paste("R version:", as.character(getRversion())),
    paste("Platform :", R.version$platform),
    paste("Checked  :", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "",
    "Installed package versions:",
    sprintf("%-30s %s", names(installed), unlist(installed)),
    "",
    capture.output(utils::sessionInfo())
  ),
  session_file
)
cat("Full session written to", session_file, "\n")
