#' KNetL map (kNN graph embedding)
#'
#' Classic iCellR KNetL: each cell is linked to its \code{zoom} nearest
#' neighbors, then the graph is laid out in 2D. The \eqn{n \times n} distance
#' matrix is not built. Neighbors come from \pkg{FNN} on an existing
#' reduction (\code{aligned_pca} when present, otherwise \code{pca}).
#'
#' The default layout is UMAP on that neighborhood (\code{do.redux = TRUE}),
#' which is the fast stand-in for \code{layout_nicely} plus a second UMAP.
#' An igraph layout is used only when \code{do.redux = FALSE} and the graph
#' is small enough to hold in memory.
#'
#' Embeddings are written to \code{reductions/knetl}, or
#' \code{reductions/aligned_knetl} when the source reduction is aligned.
#' \code{zoom} is the neighborhood size (classic \code{2:zoom}). Lower zoom
#' zooms in. A starting point is about 15 under 1,000 cells, 50-200 around
#' a few thousand, and 200-400 above 30,000.
#'
#' @param x An \code{iCellR2} object after \code{\link{run.pca}} (or \code{\link{iba}}).
#' @param dist.method \code{"euclidean"} (default). Other distances are
#'   only used for small objects (\code{n <= 5000}).
#' @param zoom Neighbors per cell, classic default \code{300}.
#' @param data.type Source family: \code{"pca"} (default) or \code{"umap"}.
#'   Ignored when \code{use} names a reduction.
#' @param use \code{"auto"} (default) prefers \code{aligned_pca} /
#'   \code{aligned_umap}. Or \code{"pca"}, \code{"aligned_pca"},
#'   \code{"reductions/aligned_pca"}.
#' @param dims Columns of the source embedding. Default \code{1:20}.
#' @param joint If \code{TRUE}, take \code{zoom} neighbors inside every
#'   condition (\code{condition_id}), as in CPCA. Default \code{FALSE}.
#' @param my.seed RNG seed for the layout.
#' @param n_components \code{2} (default). \code{add.3d = TRUE} sets this to 3.
#' @param add.3d Store a 3-column KNetL as well as the 2D map.
#' @param do.redux If \code{TRUE} (default), embed with UMAP on the KNetL
#'   neighborhood. If \code{FALSE}, use an igraph layout.
#' @param min_dist,spread Passed to \pkg{uwot} when \code{do.redux = TRUE}.
#' @param n_threads UMAP threads. Default \code{1}.
#' @param max.graph.edges Largest igraph (\code{do.redux = FALSE}) that will
#'   be built. Default \code{2e6} edges.
#' @param return.graph If \code{TRUE}, return the igraph (small graphs only)
#'   instead of writing a reduction.
#' @param col.by Vertex color when \code{return.graph = TRUE}:
#'   \code{"clusters"} or \code{"conditions"}.
#' @param run.iclust If \code{TRUE}, Louvain-cluster the KNetL map
#'   (\code{k = 30}). Default \code{FALSE}.
#' @param condition.by Condition column for \code{joint = TRUE}.
#' @param modality Modality. Default \code{"rna"}.
#' @param verbose Progress style.
#' @param layout.2d,layout.3d,dim.redux Kept for classic calls.
#'   \code{dim.redux = "umap"} is the default redux. \code{"pca"} runs PCA
#'   on a 2D igraph layout (small graphs only).
#'
#' @return Updated \code{iCellR2} with a \code{knetl} (or \code{aligned_knetl})
#'   reduction, or an igraph if \code{return.graph = TRUE}.
#'
#' @examples
#' \dontrun{
#' obj <- run.knetl(obj)                         # auto PCA, zoom 300
#' obj <- run.knetl(obj, zoom = 80, dims = 1:15)
#' obj <- run.knetl(obj, use = "pca")            # ignore aligned_pca
#' cluster.plot(obj, plot.type = "knetl")
#' }
#'
#' @export
run.knetl <- function(
    x = NULL,
    dist.method = "euclidean",
    zoom = 300,
    data.type = "pca",
    use = "auto",
    dims = 1:20,
    joint = FALSE,
    col.by = c("clusters", "conditions"),
    my.seed = 1,
    layout.2d = "layout_nicely",
    layout.3d = "layout_with_fr",
    add.3d = FALSE,
    dim.redux = c("umap", "pca"),
    do.redux = TRUE,
    run.iclust = FALSE,
    return.graph = FALSE,
    min_dist = 0.01,
    spread = 1,
    n_components = 2L,
    n_threads = 1L,
    max.graph.edges = 2e6,
    condition.by = "condition_id",
    modality = "rna",
    verbose = TRUE
) {
  .ic2_require_object(x)
  if (!requireNamespace("FNN", quietly = TRUE)) {
    stop("Package 'FNN' is required for run.knetl().")
  }
  modality <- tolower(modality)
  col.by <- match.arg(col.by)
  dim.redux <- match.arg(dim.redux)
  dist.method <- match.arg(dist.method, c(
    "euclidean", "maximum", "manhattan", "canberra", "binary", "minkowski"
  ))
  zoom <- as.integer(zoom)
  if (!is.finite(zoom) || zoom < 3L) stop("'zoom' must be >= 3 (classic neighbors are 2:zoom).")
  k_nn <- zoom - 1L
  if (isTRUE(add.3d)) n_components <- 3L
  n_components <- as.integer(n_components)
  if (!n_components %in% c(2L, 3L)) stop("'n_components' must be 2 or 3.")

  family <- if (identical(tolower(data.type), "umap")) "umap" else "pca"
  src <- .ic2_resolve_use(x, modality, family, use)
  out_name <- .ic2_aligned_out_name("knetl", src$aligned)
  out_3d <- .ic2_aligned_out_name("knetl_3d", src$aligned)

  rep <- .ic2_new_reporter("run.knetl", verbose, soda_root = x@storage$root_dir)
  rep <- .ic2_banner_start(rep, c(
    paste0("Source: ", src$name, if (isTRUE(src$aligned)) "   |   Aligned" else ""),
    paste0("zoom = ", zoom, " neighbors (2:", zoom, ")   |   joint = ", isTRUE(joint))
  ))

  .ic2_step(rep, paste0("[1/3] Loading ", src$name))
  emb <- .ic2_get_plot_embedding(x, modality, src$name)
  dims <- as.integer(dims)
  dims <- dims[is.finite(dims) & dims >= 1L & dims <= ncol(emb)]
  if (length(dims) < 2L) stop("Need at least 2 source dimensions.")
  emb <- emb[, dims, drop = FALSE]
  cell_ids <- rownames(emb)
  n_cells <- nrow(emb)
  if (k_nn >= n_cells) k_nn <- n_cells - 1L
  X <- emb
  if (any(!is.finite(X))) stop("Source embedding has non-finite values.")

  .ic2_step(rep, paste0(
    "[2/3] kNN  k = ", k_nn, "   |   ", .ic2_fmt_num(n_cells), " cells"
  ))
  nn <- .ic2_knetl_neighbors(
    X, k = k_nn, joint = isTRUE(joint), dist.method = dist.method,
    conditions = if (isTRUE(joint)) .ic2_iba_conditions(x, cell_ids, condition.by) else NULL
  )

  if (isTRUE(return.graph)) {
    g <- .ic2_knetl_graph(nn$idx, nn$dist, cell_ids, max.graph.edges)
    g <- .ic2_knetl_color_graph(g, x, cell_ids, col.by)
    .ic2_finish(rep, extra_lines = "Returned igraph (not written to SODA).")
    return(g)
  }

  .ic2_step(rep, if (isTRUE(do.redux) && identical(dim.redux, "umap")) {
    "[3/3] UMAP on the KNetL neighborhood"
  } else {
    "[3/3] Graph layout"
  })
  set.seed(my.seed)
  lay <- .ic2_knetl_layout(
    X, nn, cell_ids,
    do.redux = isTRUE(do.redux),
    dim.redux = dim.redux,
    n_components = n_components,
    min_dist = min_dist,
    spread = spread,
    n_threads = as.integer(n_threads),
    my.seed = as.integer(my.seed),
    max.graph.edges = max.graph.edges,
    layout.2d = layout.2d
  )
  lay <- scale(lay)
  rownames(lay) <- cell_ids
  colnames(lay) <- paste0("V", seq_len(ncol(lay)))

  x <- .ic2_knetl_store(
    x, modality, lay, out_name, src,
    zoom = zoom, k = k_nn, dims = dims, joint = isTRUE(joint)
  )
  if (isTRUE(add.3d) && ncol(lay) < 3L) {
    lay3 <- .ic2_knetl_layout(
      X, nn, cell_ids,
      do.redux = TRUE, dim.redux = "umap", n_components = 3L,
      min_dist = min_dist, spread = spread,
      n_threads = as.integer(n_threads), my.seed = as.integer(my.seed),
      max.graph.edges = max.graph.edges, layout.2d = layout.3d
    )
    lay3 <- scale(lay3)
    rownames(lay3) <- cell_ids
    colnames(lay3) <- paste0("V", seq_len(ncol(lay3)))
    x <- .ic2_knetl_store(
      x, modality, lay3, out_3d, src,
      zoom = zoom, k = k_nn, dims = dims, joint = isTRUE(joint)
    )
  }

  if (isTRUE(run.iclust)) {
    .ic2_step(rep, "Clustering on KNetL")
    x <- run.clustering(
      x, modality = modality, data.type = out_name, dims = 1:2,
      k = 30L, seed = my.seed, verbose = verbose
    )
  }

  x <- .ic2_log_command(
    x, "run.knetl",
    arguments = list(
      zoom = as.integer(zoom), source = src$name, dims = as.integer(dims),
      joint = isTRUE(joint), do.redux = isTRUE(do.redux)
    ),
    outputs = list(reduction = file.path(x@storage$root_dir, "reductions", out_name))
  )
  try(.ic2_soda_write_manifest(x), silent = TRUE)
  .ic2_finish(rep, extra_lines = paste0(
    out_name, "   |   ", .ic2_fmt_num(n_cells), " cells   |   zoom = ", zoom,
    if (isTRUE(src$aligned)) "   |   Aligned" else ""
  ))
  x
}


#' kNN index (rows = cells, 1-based positions into X). Self excluded.
#' @keywords internal
.ic2_knetl_neighbors <- function(X, k, joint = FALSE, dist.method = "euclidean", conditions = NULL) {
  X <- as.matrix(X)
  n <- nrow(X)
  k <- as.integer(min(k, n - 1L))
  if (!identical(dist.method, "euclidean") && n > 5000L) {
    stop("dist.method '", dist.method, "' needs a full distance matrix. Use 'euclidean', or downsample below 5,000 cells.")
  }
  if (!isTRUE(joint)) {
    if (!identical(dist.method, "euclidean")) {
      D <- as.matrix(stats::dist(X, method = dist.method))
      idx <- matrix(0L, n, k)
      dist <- matrix(0, n, k)
      for (i in seq_len(n)) {
        o <- order(D[i, ])
        o <- o[o != i][seq_len(k)]
        idx[i, ] <- o
        dist[i, ] <- D[i, o]
      }
      return(list(idx = idx, dist = dist))
    }
    kn <- FNN::get.knn(X, k = k)
    return(list(idx = kn$nn.index, dist = kn$nn.dist))
  }
  blocks_i <- vector("list", length(unique(conditions)))
  blocks_d <- vector("list", length(unique(conditions)))
  lev <- unique(as.character(conditions))
  for (j in seq_along(lev)) {
    sel <- which(conditions == lev[[j]])
    kk <- min(k, length(sel))
    data <- X[sel, , drop = FALSE]
    if (kk == 1L) {
      idx <- matrix(sel[[1L]], n, 1L)
      dist <- sqrt(rowSums((X - data[rep(1L, n), , drop = FALSE])^2))
      dist <- matrix(dist, n, 1L)
    } else {
      kn <- FNN::get.knnx(data, query = X, k = kk)
      idx <- matrix(sel[kn$nn.index], n, kk)
      dist <- kn$nn.dist
    }
    blocks_i[[j]] <- idx
    blocks_d[[j]] <- dist
  }
  idx <- do.call(cbind, blocks_i)
  dist <- do.call(cbind, blocks_d)
  ## drop self hits (distance 0 on the diagonal of a cell's own condition)
  keep <- !(idx == seq_len(n) | dist <= 0)
  ## rectangularise: keep up to k * n_cond non-self, pad with nearest
  list(idx = idx, dist = dist, self = keep)
}


#' @keywords internal
.ic2_knetl_graph <- function(idx, dist, cell_ids, max.graph.edges) {
  if (!requireNamespace("igraph", quietly = TRUE)) stop("Package 'igraph' is required.")
  n_edges <- length(idx)
  if (n_edges > max.graph.edges) {
    stop(
      "KNetL graph has ", n_edges, " edges (cap ", max.graph.edges,
      "). Lower zoom, or leave do.redux = TRUE."
    )
  }
  from <- rep(seq_len(nrow(idx)), ncol(idx))
  to <- as.integer(idx)
  ok <- is.finite(to) & to >= 1L & to != from
  el <- data.frame(
    from = cell_ids[from[ok]],
    to = cell_ids[to[ok]],
    weight = as.numeric(dist[ok]),
    stringsAsFactors = FALSE
  )
  igraph::graph_from_data_frame(el, directed = FALSE, vertices = cell_ids)
}


#' @keywords internal
.ic2_knetl_color_graph <- function(g, x, cell_ids, col.by) {
  if (!requireNamespace("igraph", quietly = TRUE)) return(g)
  if (identical(col.by, "clusters") && "cluster_id" %in% colnames(x@cell_data)) {
    labs <- x@cell_data[cell_ids, "cluster_id"]
  } else if ("condition_id" %in% colnames(x@cell_data)) {
    labs <- x@cell_data[cell_ids, "condition_id"]
  } else {
    return(g)
  }
  labs <- as.integer(factor(labs))
  n <- max(labs, na.rm = TRUE)
  hues <- seq(15, 375, length.out = n + 1L)
  cols <- grDevices::hcl(h = hues, l = 65, c = 100)[seq_len(n)]
  igraph::V(g)$color <- cols[labs]
  g
}


#' @keywords internal
.ic2_knetl_layout <- function(
    X, nn, cell_ids, do.redux, dim.redux, n_components, min_dist, spread,
    n_threads, my.seed, max.graph.edges, layout.2d
) {
  k <- ncol(nn$idx)
  if (isTRUE(do.redux) && identical(dim.redux, "umap")) {
    if (!requireNamespace("uwot", quietly = TRUE)) {
      stop("Package 'uwot' is required for KNetL UMAP layout.")
    }
    nn_idx <- nn$idx
    nn_dist <- nn$dist
    self_hit <- nn_idx == seq_len(nrow(nn_idx))
    if (any(self_hit)) {
      nn_dist[self_hit] <- max(nn_dist, na.rm = TRUE) + 1
    }
    uwot::umap(
      X = X,
      n_neighbors = ncol(nn_idx),
      n_components = n_components,
      nn_method = list(idx = nn_idx, dist = nn_dist),
      min_dist = min_dist,
      spread = spread,
      metric = "euclidean",
      n_threads = n_threads,
      n_sgd_threads = 0L,
      verbose = isTRUE(getOption("iCellR2.uwot.verbose", FALSE))
    )
  } else {
    g <- .ic2_knetl_graph(nn$idx, nn$dist, cell_ids, max.graph.edges)
    fn <- tryCatch(get(layout.2d, mode = "function", envir = asNamespace("igraph")), error = function(e) NULL)
    if (is.null(fn)) fn <- igraph::layout_nicely
    lay <- fn(g)
    if (isTRUE(do.redux) && identical(dim.redux, "pca")) {
      lay <- stats::prcomp(lay, center = TRUE, scale. = FALSE)$x
    }
    lay
  }
}


#' @keywords internal
.ic2_knetl_store <- function(x, modality, lay, name, src, zoom, k, dims, joint) {
  root <- x@storage$root_dir
  red_dir <- file.path(root, "reductions", name)
  dir.create(red_dir, recursive = TRUE, showWarnings = FALSE)
  emb_path <- file.path(red_dir, "cell_embeddings.h5")
  meta_path <- file.path(red_dir, "reduction.json")
  .ic2_h5_write_dense(lay, emb_path)
  meta <- list(
    name = name,
    mark = src$mark,
    aligned = isTRUE(src$aligned),
    source = src$name,
    based_on = src$name,
    zoom = as.integer(zoom),
    k = as.integer(k),
    dims = as.integer(dims),
    joint = isTRUE(joint),
    n_cells = nrow(lay),
    n_components = ncol(lay),
    created = as.character(Sys.time()),
    paths = list(embeddings = emb_path)
  )
  .ic2_soda_write_json(meta, meta_path)
  x@modalities[[modality]]$reductions[[name]] <- list(
    cell_embeddings = emb_path,
    meta_path = meta_path,
    aligned = isTRUE(src$aligned),
    mark = src$mark,
    source = src$name,
    based_on = src$name,
    n_components = ncol(lay)
  )
  x@storage$reduction_paths[[name]] <- red_dir
  x@modalities[[modality]]$active_reduction <- name
  x
}
