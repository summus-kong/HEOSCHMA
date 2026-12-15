# =============================================================================
# Pando helper functions sourced by fig5.R
#
#   recover_Pando_to_Seurat()  rebuild a Seurat object from a cached Pando object
#   fast_aggregate()           faster aggregation, injected into Pando's namespace
#   run_pando_grn()            one GRN run on one Seurat object: initiate_grn ->
#                              find_motifs -> infer_grn -> find_modules ->
#                              get_network_graph -> NetworkGraph -> ggraph;
#                              writes the network PDF and the fitted object rds
#   pando_edges()              edge table of the network graph
#   run_pando_subsampling()    full dataset + random cell subsets, used to score
#                              how robust the network is (Jaccard, RARB targets)
# =============================================================================

# -- recover_Pando_to_Seurat ---------------------------------------------------
# Rebuild a Seurat object from a cached Pando object that lost its class
# (its slots are held in attributes()).
recover_Pando_to_Seurat <- function(old_obj) {
  library(Seurat)
  att <- attributes(old_obj)
  message("Creating Seurat object...")
  # RNA assay (required)
  if (!"RNA" %in% names(att$assays)) {
    stop("RNA assay not found!")
  }
  seu <- CreateSeuratObject(
    counts = att$assays$RNA,
    meta.data = att$meta.data,
    project = att$project.name
  )
  # peaks assay (optional)
  if ("peaks" %in% names(att$assays)) {
    message("Adding peaks assay...")
    seu[["peaks"]] <- att$assays$peaks
  }
  # metadata
  if (!is.null(att$meta.data)) {
    seu@meta.data <- att$meta.data
  }
  # cell identities
  if (!is.null(att$active.ident)) {
    Idents(seu) <- att$active.ident
  }
  # reductions, one at a time: a failure is a warning, not an error
  if (!is.null(att$reductions)) {
    for (i in names(att$reductions)) {
      tryCatch({
        seu[[i]] <- att$reductions[[i]]
        message("Recovered reduction: ", i)
      }, error = function(e) {
        warning("Failed reduction: ", i)
      })
    }
  }
  # graphs, neighbours and misc
  if (!is.null(att$graphs)) {
    seu@graphs <- att$graphs
  }
  if (!is.null(att$neighbors)) {
    seu@neighbors <- att$neighbors
  }
  if (!is.null(att$misc)) {
    seu@misc <- att$misc
  }
  message("Done!")
  return(seu)
}


# -- fast_aggregate ------------------------------------------------------------
# Aggregate a matrix by one or several grouping columns. Written to replace
# Pando's (slow) internal version; see the unlockBinding() block in fig5.R.
fast_aggregate <- function(x,
                           groupings = NULL,
                           form = NULL,
                           fun = "sum",
                           ...) {
  if (!inherits(x, "Matrix")) {
    x <- Matrix::Matrix(as.matrix(x), sparse = TRUE)
  }
  if (fun == "count") {
    x <- x != 0
  }
  groupings2 <- groupings
  if (!is.data.frame(groupings2)) {
    groupings2 <- as.data.frame(groupings2)
  }
  groupings2 <- data.frame(lapply(groupings2, as.factor))
  groupings2 <- data.frame(A = interaction(groupings2, sep = "_"))
  if (is.null(form)) {
    form <- ~ 0 + .
  }
  mapping <- Matrix::sparse.model.matrix(as.formula(form), data = groupings2)
  colnames(mapping) <- substring(colnames(mapping), 2)
  result <- t(mapping) %*% x
  if (fun == "mean") {
    result@x <- result@x / fast_aggregate(x, groupings2, fun = "count")@x
  }
  idx <- match(rownames(result), groupings2$A)
  if (is.data.frame(groupings) || is.matrix(groupings)) {
    attr(result, "crosswalk") <- groupings[idx, , drop = FALSE]
  } else {
    attr(result, "crosswalk") <- groupings[idx]
  }
  return(result)
}


# -- run_pando_grn -------------------------------------------------------------
# Run the Pando GRN on one object and draw its network.
#
# initiate_grn -> find_motifs -> infer_grn -> find_modules -> get_network_graph
# -> NetworkGraph -> ggraph.
#
# Outputs (in output_dir):
#   <prefix>network.pdf   the network figure (one figure, no edge tables)
#   <prefix>Pando.rds     the fitted Pando object
#
# Returns a list with the fitted object, the network, the igraph graph and the
# ggplot.
run_pando_grn <- function(seurat_obj,
                          gene_features = NULL,
                          output_dir = NULL,
                          seed = 123,
                          cores = 4,
                          prefix = NULL,
                          n_neighbors = 10,
                          peak_to_gene_method = "GREAT",
                          upstream = 1e6,
                          downstream = 0,
                          extend = 1e6,
                          method = "glmnet",
                          tf_cor = 0.1,
                          p_thresh = 0.05,
                          nvar_thresh = 10,
                          min_genes_per_module = 2,
                          rsq_thresh = 0.1,
                          umap_method = "weighted") {
  library(Pando)
  library(stringr)
  library(doParallel)
  library(ggraph)
  library(igraph)
  library(ggplot2)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(chromVARmotifs)
  library(Seurat)
  library(grid)

  if (is.null(output_dir)) {
    output_dir <- "fig5_pando_GRN"
  }
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  prefix <- if (is.null(prefix)) "" else paste0(prefix, "_")

  data("phastConsElements20Mammals.UCSC.hg38")
  data("human_pwms_v2")
  registerDoParallel(cores)

  # -- GRN: initiate -> motifs -> infer -> modules ----------------------------
  obj <- initiate_grn(seurat_obj,
                      rna_assay = "RNA",
                      peak_assay = "peaks",
                      regions = phastConsElements20Mammals.UCSC.hg38)
  obj <- find_motifs(obj, pfm = human_pwms_v2,
                     genome = BSgenome.Hsapiens.UCSC.hg38)
  obj <- infer_grn(obj,
                   genes = str_split_fixed(names(human_pwms_v2), "_", 5)[, 3],
                   peak_to_gene_method = peak_to_gene_method,
                   upstream = upstream,
                   downstream = downstream,
                   extend = extend,
                   method = method,
                   scale = TRUE,
                   parallel = TRUE,
                   tf_cor = tf_cor)
  obj <- find_modules(obj,
                      p_thresh = p_thresh,
                      nvar_thresh = nvar_thresh,
                      min_genes_per_module = min_genes_per_module,
                      rsq_thresh = rsq_thresh)

  # the fitted Pando object
  saveRDS(obj, file.path(output_dir, paste0(prefix, "Pando.rds")))

  # -- network graph and figure ------------------------------------------------
  net <- get_network_graph(obj,
                           rna_assay = "RNA",
                           n_neighbors = n_neighbors,
                           features = gene_features,
                           umap_method = umap_method)
  subgraph <- NetworkGraph(net)

  set.seed(seed)
  p <- ggraph(subgraph, layout = "drl") +
    geom_edge_parallel(aes(color = corr, alpha = after_stat(index)),
                       width = 0.8, sep = unit(0.8, "mm")) +
    geom_node_point(aes(size = centrality), color = "black",
                    fill = "#778899", shape = 21, stroke = 0.2) +
    geom_node_text(aes(label = name), size = 4, repel = TRUE) +
    scale_edge_colour_gradient2(low = "grey", high = "#cac0e1", mid = "#f3dac0") +
    theme_test()

  ggsave(file.path(output_dir, paste0(prefix, "network.pdf")),
         p, width = 8, height = 8)

  return(list(object = obj,
              network = net,
              graph = subgraph,
              plot = p))
}


# -- pando_edges ---------------------------------------------------------------
# Edge table of the network graph, used for the robustness scores below.
pando_edges <- function(obj,
                        gene_features = NULL,
                        n_neighbors = 10,
                        umap_method = "weighted") {
  net <- get_network_graph(obj,
                           rna_assay = "RNA",
                           n_neighbors = n_neighbors,
                           features = gene_features,
                           umap_method = umap_method)
  igraph::as_long_data_frame(NetworkGraph(net))
}


# -- run_pando_subsampling -----------------------------------------------------
# Full dataset + random cell subsets (one run per fraction and replicate) to
# score how robust the network is: Jaccard of the edge sets and recovery of the
# RARB target genes.
#
# Outputs (in output_dir):
#   <prefix>full_Pando.rds / <prefix>full_network.pdf
#   <prefix><fraction>percent_rep<i>_Pando.rds / _network.pdf / _edges.csv
#   <prefix>full_network_edges.csv
#   <prefix>Pando_subsampling_robustness.csv
#   <prefix>Network_Jaccard.pdf
#   <prefix>RARB_target_recovery.pdf
#
# Returns a list with the full-dataset edges, the robustness table and the
# full-dataset Pando object.
run_pando_subsampling <- function(
    seurat_obj,
    fractions = c(0.8, 0.6),
    n_repeat = 5,
    gene_features = NULL,
    output_dir = NULL,
    seed = 123,
    cores = 4,
    prefix = NULL,
    n_neighbors = 10,
    peak_to_gene_method = "GREAT",
    upstream = 1e6,
    downstream = 0,
    extend = 1e6,
    method = "glmnet",
    tf_cor = 0.1,
    p_thresh = 0.05,
    nvar_thresh = 10,
    min_genes_per_module = 2,
    rsq_thresh = 0.1,
    umap_method = "weighted") {
  library(doParallel)
  library(ggplot2)
  library(Pando)

  if (is.null(output_dir)) {
    output_dir <- "Pando_subsampling"
  }
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  if (is.null(prefix)) {
    prefix <- ""
  } else {
    prefix <- paste0(prefix, "_")
  }

  # -- full dataset ------------------------------------------------------------
  message("Running full dataset")
  full_res <- run_pando_grn(
    seurat_obj,
    gene_features = gene_features,
    output_dir = output_dir,
    seed = seed,
    cores = cores,
    prefix = paste0(prefix, "full"),
    n_neighbors = n_neighbors,
    peak_to_gene_method = peak_to_gene_method,
    upstream = upstream,
    downstream = downstream,
    extend = extend,
    method = method,
    tf_cor = tf_cor,
    p_thresh = p_thresh,
    nvar_thresh = nvar_thresh,
    min_genes_per_module = min_genes_per_module,
    rsq_thresh = rsq_thresh,
    umap_method = umap_method
  )
  full_obj <- full_res$object
  full_edges <- pando_edges(full_obj,
                            gene_features = gene_features,
                            n_neighbors = n_neighbors,
                            umap_method = umap_method)
  write.csv(full_edges,
            file.path(output_dir, paste0(prefix, "full_network_edges.csv")),
            row.names = FALSE)
  full_edge_id <- paste(full_edges$from_node, full_edges$to_node, sep = "_")
  full_targets <- subset(full_edges, from_node == "RARB")$to_node

  # -- subsets -----------------------------------------------------------------
  results <- data.frame()
  for (frac in fractions) {
    for (i in 1:n_repeat) {
      set.seed(seed + i)
      cells <- colnames(seurat_obj)
      sub_cells <- sample(cells,
                          size = round(length(cells) * frac),
                          replace = FALSE)
      sub_obj <- subset(seurat_obj, cells = sub_cells)
      name <- paste0(frac * 100, "percent_rep", i)
      message("Running ", name)

      sub_res <- run_pando_grn(
        sub_obj,
        gene_features = gene_features,
        output_dir = output_dir,
        seed = seed,
        cores = cores,
        prefix = paste0(prefix, name),
        n_neighbors = n_neighbors,
        peak_to_gene_method = peak_to_gene_method,
        upstream = upstream,
        downstream = downstream,
        extend = extend,
        method = method,
        tf_cor = tf_cor,
        p_thresh = p_thresh,
        nvar_thresh = nvar_thresh,
        min_genes_per_module = min_genes_per_module,
        rsq_thresh = rsq_thresh,
        umap_method = umap_method
      )
      sub_edges <- pando_edges(sub_res$object,
                               gene_features = gene_features,
                               n_neighbors = n_neighbors,
                               umap_method = umap_method)
      write.csv(sub_edges,
                file.path(output_dir, paste0(prefix, name, "_edges.csv")),
                row.names = FALSE)

      # Jaccard of the edge sets
      sub_edge_id <- paste(sub_edges$from_node, sub_edges$to_node, sep = "_")
      jaccard <- length(intersect(full_edge_id, sub_edge_id)) /
        length(union(full_edge_id, sub_edge_id))

      # recovery of the RARB target genes
      sub_targets <- subset(sub_edges, from_node == "RARB")$to_node
      recovery <- if (length(full_targets) == 0) {
        NA
      } else {
        length(intersect(full_targets, sub_targets)) / length(full_targets)
      }

      results <- rbind(results, data.frame(
        fraction = frac,
        replicate = i,
        Jaccard = jaccard,
        RARB_recovery = recovery,
        n_cells = length(sub_cells),
        n_edges = nrow(sub_edges)
      ))
    }
    gc(verbose = FALSE)
  }

  # -- summary tables and figures ----------------------------------------------
  write.csv(results,
            file.path(output_dir, paste0(prefix, "Pando_subsampling_robustness.csv")),
            row.names = FALSE)

  p1 <- ggplot(results, aes(factor(fraction), Jaccard)) +
    geom_boxplot() +
    theme_classic() +
    xlab("Fraction of cells") +
    ylab("Network Jaccard similarity")
  ggsave(file.path(output_dir, paste0(prefix, "Network_Jaccard.pdf")),
         p1, width = 5, height = 4)

  p2 <- ggplot(results, aes(factor(fraction), RARB_recovery)) +
    geom_boxplot() +
    theme_classic() +
    xlab("Fraction of cells") +
    ylab("RARB target recovery")
  ggsave(file.path(output_dir, paste0(prefix, "RARB_target_recovery.pdf")),
         p2, width = 5, height = 4)

  return(list(full_network = full_edges,
              robustness = results,
              full_object = full_obj))
}
