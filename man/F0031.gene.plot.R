#' Plot gene expression (feature plot / violin)
#'
#' Slim plotting helper in the spirit of \code{\link{cluster.plot}}:
#' \itemize{
#'   \item \code{plot.type = "scatter"} — color cells on UMAP/PCA/… by expression
#'   \item \code{plot.type = "violin"} — expression by \code{cluster_id}
#' }
#' Genes are streamed from the on-disk assay for the plotted cell sample
#' only (\code{max.cells}); the full matrix is never densified.
#'
#' @param x An \code{iCellR2} object.
#' @param gene Gene id(s). Multiple genes → faceted scatter / faceted violin.
#' @param modality Modality. Default \code{"rna"}.
#' @param assay.name Assay to read. Default: \code{"data"} if present,
#'   else active.
#' @param transform \code{"auto"} (default): \code{log2p1} when assay is
#'   not \code{"scale.data"}, else \code{"none"}. Or set explicitly.
#' @param scale.rows If \code{TRUE} (default), z-score each gene across
#'   plotted cells after \code{transform} (stronger feature-plot contrast).
#'   Ignored when assay is already \code{"scale.data"}.
#' @param reduction Reduction for scatter: \code{"umap"}, \code{"pca"},
#'   \code{"cgmap"}, \code{"cgpca"}, \code{"cgumap"}. Default \code{"umap"}.
#' @param dims Dimensions for scatter (length 2). Default \code{1:2}.
#' @param plot.type \code{"scatter"} (default) or \code{"violin"}.
#' @param cell.size Point size for scatter. Default \code{0.2}.
#' @param cell.transparency Point alpha. Default \code{0.7}.
#' @param back.col Panel background. Default \code{"white"}.
#' @param max.cells Max cells to draw / sample for gene fetch.
#'   Default \code{500000}.
#' @param scale.color Clip expression color scale to quantiles
#'   \code{c(low, high)} in \eqn{[0,1]}. Default \code{c(0.01, 0.99)}.
#'   Set \code{NULL} to disable.
#' @param colors Two-color gradient for scatter (low, high).
#'   Default \code{c("grey90", "#B2182B")}.
#' @param interactive If \code{TRUE}, return plotly (scatter only).
#' @param out.name Optional HTML stem when interactive.
#' @param chunk.size Cells per HDF5 read when fetching genes.
#' @param seed Downsample seed.
#' @param verbose Progress style.
#'
#' @return A ggplot or plotly widget.
#'
#' @examples
#' \dontrun{
#' gene.plot(obj, gene = "CD3D")
#' gene.plot(obj, gene = c("CD3D", "MS4A1"), reduction = "umap")
#' gene.plot(obj, gene = "CD3D", plot.type = "violin")
#' }
#'
#' @importFrom rlang .data
#' @export
gene.plot <- function(
    x,
    gene = NULL,
    modality = "rna",
    assay.name = NULL,
    transform = c("auto", "none", "log2p1", "log1p"),
    scale.rows = TRUE,
    reduction = c("umap", "pca", "cgmap", "cgpca", "cgumap"),
    dims = 1:2,
    plot.type = c("scatter", "violin"),
    cell.size = 0.2,
    cell.transparency = 0.7,
    back.col = "white",
    max.cells = 500000L,
    scale.color = c(0.01, 0.99),
    colors = c("grey90", "#B2182B"),
    interactive = FALSE,
    out.name = NULL,
    chunk.size = 50000L,
    seed = 1,
    verbose = TRUE
) {
  .ic2_require_object(x)
  transform <- match.arg(transform)
  reduction <- match.arg(reduction)
  plot.type <- match.arg(plot.type)
  modality <- tolower(modality)
  dims <- as.integer(dims)
  chunk.size <- as.integer(chunk.size)

  if (is.null(gene) || !length(gene) || !any(nzchar(as.character(gene)))) {
    stop("Provide at least one gene id in 'gene'.")
  }
  gene <- unique(as.character(gene))
  gene <- gene[nzchar(gene)]

  if (identical(plot.type, "scatter") && length(dims) != 2L) {
    stop("Scatter gene.plot requires dims of length 2.")
  }
  if (isTRUE(interactive) && identical(plot.type, "violin")) {
    warning("interactive violin not supported; using static ggplot.")
    interactive <- FALSE
  }

  rep <- .ic2_new_reporter("gene.plot", verbose, soda_root = x@storage$root_dir)

  ## Assay
  assay.names <- names(x@modalities[[modality]]$assays %||% list())
  if (is.null(assay.name)) {
    assay.name <- if ("data" %in% assay.names) "data" else NULL
  }
  assay.name <- .ic2_resolve_assay_name(x, modality, assay.name)
  if (identical(transform, "auto")) {
    transform <- if (identical(assay.name, "scale.data")) "none" else "log2p1"
  }

  .ic2_step(rep, paste0("[1/3] Preparing cells + ", plot.type))

  meta <- x@cell_data
  cell_ids <- rownames(meta)
  if (length(cell_ids) < 2L) stop("cell_data has fewer than 2 cells.")

  emb <- NULL
  if (identical(plot.type, "scatter")) {
    emb <- .ic2_get_plot_embedding(x, modality, reduction)
    common <- intersect(cell_ids, rownames(emb))
    if (length(common) < 2L) {
      stop("Embedding rownames do not match cell_data.")
    }
    if (max(dims) > ncol(emb)) {
      stop("Requested dims exceed available ", reduction, " columns.")
    }
    emb <- emb[common, dims, drop = FALSE]
    colnames(emb) <- c("Dim1", "Dim2")
    meta <- meta[common, , drop = FALSE]
    cell_ids <- common
  }

  ## Downsample before gene fetch
  keep <- seq_along(cell_ids)
  n_all <- length(cell_ids)
  if (!is.null(max.cells) && is.finite(max.cells) && n_all > as.integer(max.cells)) {
    set.seed(seed)
    keep <- sort(sample.int(n_all, as.integer(max.cells)))
    .ic2_step(rep, paste0(
      "  Downsampled ", .ic2_fmt_num(length(keep)),
      " / ", .ic2_fmt_num(n_all), " cells"
    ))
  }
  cell_ids <- cell_ids[keep]
  meta <- meta[cell_ids, , drop = FALSE]
  if (!is.null(emb)) emb <- emb[cell_ids, , drop = FALSE]

  .ic2_step(rep, paste0(
    "[2/3] Fetching ", length(gene), " gene(s) from assay '", assay.name, "'",
    " (transform=", transform, ")"
  ))
  handles <- .ic2_get_assay_handles(x, modality, assay.name)
  size_factors <- .ic2_assay_size_factors(x, modality, assay.name)
  expr <- .ic2_load_features_for_cells(
    handles = handles,
    features = gene,
    cell_ids = cell_ids,
    chunk.size = chunk.size,
    transform = transform,
    size_factors = size_factors
  )
  found <- intersect(gene, colnames(expr))
  missing <- setdiff(gene, found)
  if (length(missing)) {
    warning(
      "Gene(s) not found in assay: ", paste(missing, collapse = ", ")
    )
  }
  if (length(found) < 1L) stop("None of the requested genes were found.")
  expr <- expr[, found, drop = FALSE]
  gene <- found

  ## Default: z-score each gene across plotted cells (after log2p1)
  do_z <- isTRUE(scale.rows) && !identical(assay.name, "scale.data")
  if (do_z && ncol(expr) > 0L && nrow(expr) > 1L) {
    expr <- scale(expr)
    expr[!is.finite(expr)] <- 0
    expr[expr > 2.5] <- 2.5
    expr[expr < -2.5] <- -2.5
  }

  rep <- .ic2_banner_start(rep, c(
    paste0("Genes: ", paste(gene, collapse = ", ")),
    paste0(
      "Assay: ", assay.name, "  ·  transform: ", transform,
      if (do_z) " + z" else "",
      "  ·  plot: ", plot.type,
      if (identical(plot.type, "scatter")) paste0("  ·  ", reduction) else ""
    ),
    paste0("Cells plotted: ", .ic2_fmt_num(length(cell_ids)))
  ))

  .ic2_step(rep, "[3/3] Building plot")

  if (identical(plot.type, "scatter")) {
    ## Long format for facet when multi-gene (preserve request order)
    dfs <- lapply(gene, function(g) {
      data.frame(
        Dim1 = emb[, 1L],
        Dim2 = emb[, 2L],
        cell = cell_ids,
        gene = g,
        expression = as.numeric(expr[, g]),
        stringsAsFactors = FALSE
      )
    })
    df <- do.call(rbind, dfs)
    df$gene <- factor(df$gene, levels = gene)
    color_name <- if (do_z) "z" else "expr"
    lims <- NULL
    if (do_z) {
      ## Per-gene positive-z rescale to [0,1] so sparse markers still saturate
      df$expression <- ave(df$expression, df$gene, FUN = function(v) {
        v <- pmax(as.numeric(v), 0)
        hi <- as.numeric(stats::quantile(v, probs = 0.98, na.rm = TRUE, names = FALSE))
        hi <- max(hi, 0.75, na.rm = TRUE)
        pmin(v / hi, 1)
      })
      lims <- c(0, 1)
      color_name <- "z"
    } else if (!is.null(scale.color) && length(scale.color) == 2L) {
      qs <- as.numeric(stats::quantile(
        df$expression, probs = scale.color, na.rm = TRUE, names = FALSE
      ))
      if (all(is.finite(qs)) && qs[1] < qs[2]) {
        lims <- qs
        df$expression <- pmin(pmax(df$expression, lims[1]), lims[2])
      }
    }
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(x = .data$Dim1, y = .data$Dim2, colour = .data$expression, text = .data$cell)
    ) +
      ggplot2::geom_point(size = cell.size, alpha = cell.transparency) +
      ggplot2::scale_colour_gradientn(
        colours = colors,
        name = color_name,
        limits = lims
      ) +
      ggplot2::labs(
        title = if (length(gene) == 1L) gene else "Gene expression",
        x = paste0(reduction, dims[1]),
        y = paste0(reduction, dims[2])
      ) +
      ggplot2::theme_bw(base_size = 13) +
      ggplot2::theme(
        panel.background = ggplot2::element_rect(fill = back.col, colour = "grey30"),
        panel.grid.major = ggplot2::element_blank(),
        panel.grid.minor = ggplot2::element_blank()
      )
    if (length(gene) > 1L) {
      p <- p + ggplot2::facet_wrap(~gene)
    }
  } else {
    if (!"cluster_id" %in% colnames(meta)) {
      stop("Violin plot needs 'cluster_id' in cell_data.")
    }
    dfs <- lapply(gene, function(g) {
      data.frame(
        cluster = .ic2_factor_sorted(meta$cluster_id),
        gene = g,
        expression = as.numeric(expr[, g]),
        stringsAsFactors = FALSE
      )
    })
    df <- do.call(rbind, dfs)
    df$gene <- factor(df$gene, levels = gene)
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(x = .data$cluster, y = .data$expression, fill = .data$cluster)
    ) +
      ggplot2::geom_violin(scale = "width", trim = TRUE, colour = "grey30") +
      ggplot2::labs(
        title = if (length(gene) == 1L) gene else "Gene expression",
        x = "cluster", y = paste0("expression (", assay.name, ")")
      ) +
      ggplot2::theme_bw(base_size = 13) +
      ggplot2::theme(
        panel.background = ggplot2::element_rect(fill = back.col, colour = "grey30"),
        panel.grid.major = ggplot2::element_blank(),
        panel.grid.minor = ggplot2::element_blank(),
        legend.position = "none"
      )
    if (length(gene) > 1L) {
      p <- p + ggplot2::facet_wrap(~gene, scales = "free_y")
    }
  }

  if (isTRUE(interactive)) {
    if (!requireNamespace("plotly", quietly = TRUE)) {
      stop("Package 'plotly' is required for interactive = TRUE.")
    }
    pw <- plotly::ggplotly(p, tooltip = c("text", "colour", "x", "y"))
    if (!is.null(out.name) && nzchar(out.name)) {
      htmlwidgets::saveWidget(pw, paste0(out.name, ".html"), selfcontained = TRUE)
    }
    .ic2_finish(rep, extra_lines = "Returned interactive plotly widget")
    return(pw)
  }

  .ic2_finish(rep, extra_lines = paste0(
    "ggplot  ·  ", plot.type, "  ·  genes: ", length(gene),
    "  ·  cells: ", .ic2_fmt_num(length(cell_ids))
  ))
  invisible(p)
}

#' Load selected features for selected cells from assay handles
#'
#' Returns a dense cells × features matrix. Missing genes in a sample
#' are filled with zeros. Values are optionally transformed.
#'
#' @keywords internal
.ic2_load_features_for_cells <- function(
    handles,
    features,
    cell_ids,
    chunk.size = 50000L,
    transform = c("none", "log2p1", "log1p"),
    size_factors = NULL
) {
  transform <- match.arg(transform)
  features <- as.character(features)
  cell_ids <- as.character(cell_ids)
  n_cells <- length(cell_ids)
  n_feat <- length(features)
  if (n_cells < 1L || n_feat < 1L) {
    stop("Need at least one cell and one feature.")
  }

  out <- matrix(0, nrow = n_cells, ncol = n_feat,
                dimnames = list(cell_ids, features))
  remaining <- cell_ids

  for (h in handles) {
    if (length(remaining) < 1L) break
    h <- .ic2_enrich_handle(h, load_dimnames = TRUE)
    local <- intersect(remaining, h$cell_ids)
    if (length(local) < 1L) next
    row_idx <- match(features, h$feature_ids)
    present <- which(!is.na(row_idx))
    if (length(present) < 1L) {
      remaining <- setdiff(remaining, local)
      next
    }
    col_idx <- match(local, h$cell_ids)
    ord <- order(col_idx)
    local <- local[ord]
    col_idx <- col_idx[ord]
    runs <- .ic2_contig_runs(col_idx)
    for (run in runs) {
      starts <- seq.int(1L, length(run), by = as.integer(chunk.size))
      for (s in starts) {
        e <- min(s + as.integer(chunk.size) - 1L, length(run))
        cols <- run[s:e]
        raw <- .ic2_read_cols(h, cols)
        cn <- colnames(raw)
        if (is.null(cn)) cn <- h$cell_ids[cols]
        block <- matrix(0, nrow = length(features), ncol = length(cols),
                        dimnames = list(features, cn))
        sub <- raw[row_idx[present], , drop = FALSE]
        if (inherits(sub, "Matrix")) {
          sub <- as.matrix(.ic2_to_dgCMatrix(sub))
        } else {
          sub <- as.matrix(sub)
        }
        storage.mode(sub) <- "double"
        block[present, ] <- sub
        block[!is.finite(block)] <- 0
        if (!is.null(size_factors)) {
          block <- .ic2_scale_cols_by_sf(block, size_factors)
        }
        block <- .ic2_assay_transform_block(block, transform = transform)
        ## cells × features into out
        out[cn, ] <- t(block)
      }
    }
    remaining <- setdiff(remaining, local)
  }
  if (length(remaining) > 0L) {
    warning(
      length(remaining), " cells had no assay data for gene fetch ",
      "(left as 0)."
    )
  }
  out
}
