#' KNetL map (kNN graph embedding)
#'
#' Classic iCellR KNetL math: build a kNN graph on a source embedding
#' (default PCA / \code{aligned_pca}), lay it out with igraph
#' (\code{layout_nicely} by default), then optionally unpack that 2D layout
#' with UMAP or PCA (\code{do.redux = TRUE}).
#'
#' Neighbor sets match classic iCellR: full \eqn{n \times n}
#' \code{stats::dist}, then per-cell \code{order(...)[2:zoom]} (non-joint)
#' or top \code{zoom} per condition including self (joint). Edge weights
#' follow the classic linear-index form \code{D[MyOrd]}.
#'
#' Embeddings are written to \code{reductions/knetl}, or
#' \code{reductions/aligned_knetl} when the source reduction is aligned.
#' \code{use} / aligned PCA resolution are iCellR2 API extras; core embedding
#' math matches classic.
#'
#' @param x An \code{iCellR2} object after \code{\link{run.pca}} (or \code{\link{iba}}).
#' @param dist.method Distance for the classic full matrix
#'   (\code{stats::dist}). Default \code{"euclidean"}.
#' @param zoom Neighborhood size, classic default \code{300}
#'   (non-joint edges are \code{2:zoom}).
#' @param data.type Source family: \code{"pca"} (default) or \code{"umap"}.
#'   Ignored when \code{use} names a reduction.
#' @param use \code{"auto"} (default) prefers \code{aligned_pca} /
#'   \code{aligned_umap}. Or \code{"pca"}, \code{"aligned_pca"},
#'   \code{"reductions/aligned_pca"}.
#' @param dims Columns of the source embedding. Default \code{1:20}.
#' @param joint If \code{TRUE}, take \code{zoom} neighbors inside every
#'   condition (\code{condition.by}), including self, as in classic CPCA.
#'   Default \code{FALSE}.
#' @param my.seed RNG seed for the igraph layout (classic). The nested UMAP
#'   unpack uses seed \code{0} to match classic \code{run.umap} defaults.
#' @param n_components UMAP components when \code{do.redux = TRUE}.
#'   Default \code{2}. \code{add.3d} stores a separate 3D igraph layout.
#' @param add.3d Store a 3-column KNetL from \code{layout.3d} on the same
#'   graph (classic), independent of the 2D / UMAP unpack.
#' @param do.redux If \code{TRUE} (default), UMAP (or PCA) on the scaled
#'   igraph layout. If \code{FALSE}, keep the scaled layout as KNetL.
#' @param min_dist,spread Passed to \pkg{uwot} when unpacking with UMAP
#'   (classic defaults \code{0.01} / \code{1}).
#' @param n_threads UMAP threads. Default \code{1}.
#' @param max.graph.edges Cap on graph edges. Default \code{2e6}.
#' @param return.graph If \code{TRUE}, return the igraph instead of writing
#'   a reduction.
#' @param col.by Vertex color when \code{return.graph = TRUE}:
#'   \code{"clusters"} or \code{"conditions"}.
#' @param run.iclust If \code{TRUE}, Louvain-cluster the KNetL map
#'   (\code{k = 30}). Default \code{FALSE}.
#' @param condition.by Condition column for \code{joint = TRUE}.
#' @param modality Modality. Default \code{"rna"}.
#' @param verbose Progress style.
#' @param layout.2d,layout.3d,dim.redux Classic layout / unpack choices.
#'   \code{dim.redux = "umap"} (default) or \code{"pca"}.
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
  modality <- tolower(modality)
  col.by <- match.arg(col.by)
  dim.redux <- match.arg(dim.redux)
  dist.method <- match.arg(dist.method, c(
    "euclidean", "maximum", "manhattan", "canberra", "binary", "minkowski"
  ))
  zoom <- as.integer(zoom)
  if (!is.finite(zoom) || zoom < 3L) {
    stop("'zoom' must be >= 3 (classic neighbors are 2:zoom).")
  }
  n_components <- as.integer(n_components)
  if (!n_components %in% c(2L, 3L)) stop("'n_components' must be 2 or 3.")

  family <- if (identical(tolower(data.type), "umap")) "umap" else "pca"
  src <- .ic2_resolve_use(x, modality, family, use)
  out_name <- .ic2_aligned_out_name("knetl", src$aligned)
  out_3d <- .ic2_aligned_out_name("knetl_3d", src$aligned)

  rep <- .ic2_new_reporter("run.knetl", verbose, soda_root = x@storage$root_dir)
  rep <- .ic2_banner_start(rep, c(
    paste0("Source: ", src$name, if (isTRUE(src$aligned)) "   |   Aligned" else ""),
    paste0(
      "zoom = ", zoom, " (classic 2:", zoom, ")   |   joint = ", isTRUE(joint),
      "   |   do.redux = ", isTRUE(do.redux)
    )
  ))

  .ic2_step(rep, paste0("[1/4] Loading ", src$name))
  emb <- .ic2_get_plot_embedding(x, modality, src$name)
  dims <- as.integer(dims)
  dims <- dims[is.finite(dims) & dims >= 1L & dims <= ncol(emb)]
  if (length(dims) < 2L) stop("Need at least 2 source dimensions.")
  emb <- emb[, dims, drop = FALSE]
  cell_ids <- rownames(emb)
  n_cells <- nrow(emb)
  if (zoom >= n_cells) {
    stop("'zoom' (", zoom, ") must be < number of cells (", n_cells, ").")
  }
  X <- as.matrix(emb)
  if (any(!is.finite(X))) stop("Source embedding has non-finite values.")

  .ic2_step(rep, paste0(
    "[2/4] Classic kNN via full ", dist.method, " dist   |   ",
    .ic2_fmt_num(n_cells), " cells"
  ))
  conditions <- if (isTRUE(joint)) {
    .ic2_iba_conditions(x, cell_ids, condition.by)
  } else {
    NULL
  }
  nn <- .ic2_knetl_neighbors(
    X, zoom = zoom, joint = isTRUE(joint),
    dist.method = dist.method, conditions = conditions
  )

  .ic2_step(rep, "[3/4] Building kNN graph")
  g <- .ic2_knetl_graph(nn$from, nn$to, nn$weight, cell_ids, max.graph.edges)
  if (isTRUE(return.graph)) {
    g <- .ic2_knetl_color_graph(g, x, cell_ids, col.by)
    .ic2_finish(rep, extra_lines = "Returned igraph (not written to SODA).")
    return(g)
  }

  .ic2_step(rep, paste0("[4/4] ", layout.2d, if (isTRUE(do.redux)) {
    paste0(" → ", dim.redux, " unpack")
  } else {
    " (no redux)"
  }))
  set.seed(as.integer(my.seed))
  lay2 <- .ic2_knetl_igraph_layout(g, layout.2d, dim = 2L)
  rownames(lay2) <- cell_ids
  colnames(lay2) <- paste0("V", seq_len(ncol(lay2)))
  ## Classic scales the igraph layout before (optional) UMAP/PCA unpack.
  lay2 <- as.matrix(scale(lay2))
  rownames(lay2) <- cell_ids
  colnames(lay2) <- paste0("V", seq_len(ncol(lay2)))

  if (isTRUE(do.redux)) {
    lay <- .ic2_knetl_unpack(
      lay2,
      dim.redux = dim.redux,
      n_components = n_components,
      min_dist = min_dist,
      spread = spread,
      n_threads = as.integer(n_threads)
    )
    rownames(lay) <- cell_ids
    colnames(lay) <- paste0("V", seq_len(ncol(lay)))
  } else {
    lay <- lay2
  }

  x <- .ic2_knetl_store(
    x, modality, lay, out_name, src,
    zoom = zoom, k = zoom - 1L, dims = dims, joint = isTRUE(joint)
  )

  if (isTRUE(add.3d)) {
    ## Classic: separate 3D igraph layout on the same graph (not UMAP unpack).
    set.seed(as.integer(my.seed))
    lay3 <- .ic2_knetl_igraph_layout(g, layout.3d, dim = 3L)
    lay3 <- as.matrix(scale(lay3))
    rownames(lay3) <- cell_ids
    colnames(lay3) <- paste0("V", seq_len(ncol(lay3)))
    x <- .ic2_knetl_store(
      x, modality, lay3, out_3d, src,
      zoom = zoom, k = zoom - 1L, dims = dims, joint = isTRUE(joint)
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
      joint = isTRUE(joint), do.redux = isTRUE(do.redux),
      dim.redux = dim.redux, layout.2d = layout.2d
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


#' Classic-equivalent KNetL neighbor edges (full dist matrix).
#'
#' Non-joint: \code{order(D[, i])[2:zoom]} with classic weights \code{D[MyOrd]}.
#' Joint: top \code{zoom} per condition including self, same weight form.
#'
#' @keywords internal
.ic2_knetl_neighbors <- function(
    X, zoom, joint = FALSE, dist.method = "euclidean", conditions = NULL
) {
  X <- as.matrix(X)
  n <- nrow(X)
  zoom <- as.integer(zoom)
  if (zoom >= n) stop("'zoom' must be < number of cells.")

  D <- as.matrix(stats::dist(X, method = dist.method))
  ## Preserve classic colnames/rownames for joint filtering by id.
  if (is.null(rownames(D))) rownames(D) <- as.character(seq_len(n))
  if (is.null(colnames(D))) colnames(D) <- rownames(D)
  ids <- rownames(D)

  if (!isTRUE(joint)) {
    ## Classic: MyOrd <- order(My.distances[, findKNN])[2:cell.num]
    ##          MyDist <- My.distances[MyOrd]   # linear index quirk
    ##          MyRoot <- rep(findKNN, cell.num - 1)
    from <- integer(n * (zoom - 1L))
    to <- integer(n * (zoom - 1L))
    weight <- numeric(n * (zoom - 1L))
    pos <- 0L
    for (i in seq_len(n)) {
      MyOrd <- order(D[, i])[2:zoom]
      MyDist <- D[MyOrd]
      idx <- (pos + 1L):(pos + zoom - 1L)
      from[idx] <- i
      to[idx] <- as.integer(MyOrd)
      weight[idx] <- as.numeric(MyDist)
      pos <- pos + zoom - 1L
    }
    return(list(from = from, to = to, weight = weight))
  }

  if (is.null(conditions) || length(conditions) != n) {
    stop("'joint = TRUE' requires a condition label per cell.")
  }
  conditions <- as.character(conditions)
  lev <- unique(conditions)
  ## Classic: for each condition, take top `zoom` (incl. self) among that
  ## condition's cells in the global distance order.
  edge_list <- vector("list", n)
  for (i in seq_len(n)) {
    CellOrd <- ids[order(D[, i])]
    blocks <- vector("list", length(lev))
    for (j in seq_along(lev)) {
      hit <- CellOrd[conditions[match(CellOrd, ids)] == lev[[j]]]
      if (length(hit) < 1L) next
      take <- hit[seq_len(min(zoom, length(hit)))]
      MyOrd <- match(take, ids)
      blocks[[j]] <- data.frame(
        from = i,
        to = as.integer(MyOrd),
        weight = as.numeric(D[MyOrd]),
        stringsAsFactors = FALSE
      )
    }
    edge_list[[i]] <- do.call(rbind, blocks[!vapply(blocks, is.null, logical(1))])
  }
  edges <- do.call(rbind, edge_list)
  rownames(edges) <- NULL
  list(
    from = as.integer(edges$from),
    to = as.integer(edges$to),
    weight = as.numeric(edges$weight)
  )
}


#' @keywords internal
.ic2_knetl_graph <- function(from, to, weight, cell_ids, max.graph.edges) {
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("Package 'igraph' is required for run.knetl().")
  }
  n_edges <- length(from)
  if (n_edges > max.graph.edges) {
    stop(
      "KNetL graph has ", n_edges, " edges (cap ", max.graph.edges,
      "). Lower zoom or raise max.graph.edges."
    )
  }
  ok <- is.finite(to) & to >= 1L & to <= length(cell_ids) &
    is.finite(from) & from >= 1L & from <= length(cell_ids)
  el <- data.frame(
    from = cell_ids[from[ok]],
    to = cell_ids[to[ok]],
    weight = as.numeric(weight[ok]),
    stringsAsFactors = FALSE
  )
  igraph::graph_from_data_frame(
    el, directed = FALSE,
    vertices = data.frame(name = cell_ids, stringsAsFactors = FALSE)
  )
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
.ic2_knetl_igraph_layout <- function(g, layout_name, dim = 2L) {
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("Package 'igraph' is required for run.knetl().")
  }
  fn <- tryCatch(
    get(layout_name, mode = "function", envir = asNamespace("igraph")),
    error = function(e) NULL
  )
  if (is.null(fn)) {
    fn <- if (as.integer(dim) >= 3L) igraph::layout_with_fr else igraph::layout_nicely
  }
  ## layout_nicely ignores dim; FR / others accept dim when requested.
  lay <- tryCatch(
    fn(g, dim = as.integer(dim)),
    error = function(e) fn(g)
  )
  as.matrix(lay)
}


#' Classic unpack: UMAP/PCA on the scaled 2D igraph layout.
#' UMAP uses classic run.umap defaults (n_neighbors = 15, seed 0).
#' @keywords internal
.ic2_knetl_unpack <- function(
    lay2, dim.redux, n_components, min_dist, spread, n_threads
) {
  if (identical(dim.redux, "pca")) {
    return(stats::prcomp(lay2, center = TRUE, scale. = FALSE)$x[, seq_len(min(as.integer(n_components), ncol(lay2))), drop = FALSE])
  }
  if (!requireNamespace("uwot", quietly = TRUE)) {
    stop("Package 'uwot' is required for KNetL UMAP unpack (do.redux = TRUE).")
  }
  ## Classic: y <- run.umap(y, dims = 1:2) with run.umap my.seed = 0 default.
  set.seed(0L)
  n_neighbors <- min(15L, nrow(lay2) - 1L)
  if (n_neighbors < 2L) stop("Need at least 3 cells for UMAP unpack.")
  uwot::umap(
    X = lay2,
    n_neighbors = n_neighbors,
    n_components = as.integer(n_components),
    metric = "euclidean",
    min_dist = min_dist,
    spread = spread,
    scale = FALSE,
    n_threads = n_threads,
    n_sgd_threads = 0L,
    verbose = isTRUE(getOption("iCellR2.uwot.verbose", FALSE))
  )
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
    pipeline = "classic_layout_then_redux",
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
