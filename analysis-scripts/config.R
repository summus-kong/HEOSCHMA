# Shared settings for Figure 3. Set HEART_ANALYSIS_DIR to override the analysis root.
# The current working directory is used by default.
project_dir <- normalizePath(
  Sys.getenv("HEART_ANALYSIS_DIR", unset = "."),
  winslash = "/",
  mustWork = FALSE
)

archr_w4_k27ac <- file.path(project_dir, "2026back_up", "w4k27ac")
random_seed <- 1L
n_threads <- 12L
genome <- "hg38"
