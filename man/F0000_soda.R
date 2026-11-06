#' SODA portable I/O + open.soda()
#'
#' Professional layout (schema 1.0.0) — \strong{no \code{.rds} in the archive}:
#' \itemize{
#'   \item Assays / embeddings: HDF5 (\code{.h5})
#'   \item Tables (\code{cell_data}, maps, \ldots): TSV (\code{.tsv})
#'   \item Nested metadata / manifests: JSON (\code{.json}) + \code{soda.info}
#'   \item Logs / KPIs: \code{.txt} / \code{.log}
#'   \item UMAP models: \code{.uwot} via \code{uwot::save_uwot}
#'   \item Optional interchange: Parquet (\code{.parquet}) when \pkg{arrow} is available
#' }
#' Legacy \code{.rds} files are still \emph{readable} once, then should be removed.
#'
#' @name soda_portable
NULL

#' Unlink legacy .rds path(s) under a SODA archive
#' @keywords internal
.ic2_soda_unlink_rds <- function(...) {
  paths <- unlist(list(...), use.names = FALSE)
  paths <- as.character(paths)
  paths <- paths[nzchar(paths) & !is.na(paths)]
  if (!length(paths)) return(invisible(0L))
  ## Only delete paths that look like .rds files (never wipe dirs)
  paths <- paths[grepl("\\.rds$", paths, ignore.case = TRUE) & file.exists(paths)]
  if (!length(paths)) return(invisible(0L))
  unlink(paths, force = TRUE)
  invisible(length(paths))
}

#' Write tenx_h5 sidecar meta as JSON (never .rds)
#' @keywords internal
.ic2_soda_write_tenx_meta <- function(meta, path) {
  path <- as.character(path)[1L]
  path <- sub("\\.rds$", ".json", path, ignore.case = TRUE)
  if (!grepl("\\.json$", path, ignore.case = TRUE)) {
    path <- paste0(tools::file_path_sans_ext(path), ".json")
  }
  .ic2_soda_write_json(meta, path)
}

#' Read tenx_h5 sidecar meta (JSON preferred; legacy .rds fallback)
#' @keywords internal
.ic2_soda_read_tenx_meta <- function(path) {
  if (is.null(path) || !nzchar(as.character(path)[1L])) return(NULL)
  path <- as.character(path)[1L]
  if (!file.exists(path)) {
    alt <- c(
      sub("\\.rds$", ".json", path, ignore.case = TRUE),
      sub("\\.json$", ".rds", path, ignore.case = TRUE)
    )
    path <- alt[file.exists(alt)][1L]
    if (is.na(path)) return(NULL)
  }
  if (grepl("\\.json$", path, ignore.case = TRUE)) {
    return(jsonlite::fromJSON(path, simplifyVector = TRUE, simplifyDataFrame = FALSE))
  }
  tryCatch(readRDS(path), error = function(e) NULL)
}

#' Write a portable JSON metadata file
#' @keywords internal
.ic2_soda_write_json <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (!grepl("\\.json$", path, ignore.case = TRUE)) {
    path <- paste0(path, ".json")
  }
  jsonlite::write_json(x, path, auto_unbox = TRUE, pretty = TRUE, null = "null")
  ## Drop legacy RDS sibling
  .ic2_soda_unlink_rds(sub("\\.json$", ".rds", path, ignore.case = TRUE))
  invisible(path)
}

#' Persist a uwot model with save_uwot (not RDS)
#' @keywords internal
.ic2_soda_write_uwot_model <- function(model, path) {
  if (is.null(model)) return(invisible(NULL))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ## Official uwot archive (Annoy index + embedding params); not R serialize
  if (file.exists(path)) unlink(path, force = TRUE)
  uwot::save_uwot(model, file = path, unload = TRUE, verbose = FALSE)
  ## Drop legacy RDS sibling if present
  unlink(sub("\\.uwot$", ".rds", path, ignore.case = TRUE), force = TRUE)
  unlink(file.path(dirname(path), "umap_model.rds"), force = TRUE)
  invisible(path)
}

#' Load a uwot model (prefers .uwot; falls back to legacy .rds)
#' @keywords internal
.ic2_soda_load_uwot_model <- function(path) {
  if (is.null(path) || !nzchar(as.character(path)[1L])) return(NULL)
  path <- as.character(path)[1L]
  if (!file.exists(path)) {
    alt <- c(
      sub("\\.rds$", ".uwot", path, ignore.case = TRUE),
      sub("\\.uwot$", ".rds", path, ignore.case = TRUE),
      file.path(dirname(path), "umap_model.uwot"),
      file.path(dirname(path), "umap_model.rds")
    )
    path <- alt[file.exists(alt)][1L]
    if (is.na(path)) return(NULL)
  }
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    return(readRDS(path))
  }
  uwot::load_uwot(file = path, verbose = FALSE)
}

#' Read reduction / clustering meta (JSON preferred, legacy RDS fallback)
#' @keywords internal
.ic2_soda_read_meta <- function(path) {
  if (is.null(path) || !nzchar(as.character(path)[1L]) || !file.exists(path)) {
    return(NULL)
  }
  if (grepl("\\.json$", path, ignore.case = TRUE)) {
    return(jsonlite::fromJSON(path, simplifyVector = TRUE, simplifyDataFrame = FALSE))
  }
  readRDS(path)
}

#' Resolve meta path: prefer reduction.json / *.json over *_meta.rds
#' @keywords internal
.ic2_soda_find_meta <- function(..., dir = NULL) {
  cands <- c(...)
  if (!is.null(dir)) {
    cands <- c(
      file.path(dir, "reduction.json"),
      file.path(dir, "clustering.json"),
      list.files(dir, pattern = "\\.json$", full.names = TRUE),
      list.files(dir, pattern = "_meta\\.rds$", full.names = TRUE),
      cands
    )
  }
  cands <- unique(as.character(cands))
  hit <- cands[nzchar(cands) & file.exists(cands)]
  if (length(hit)) hit[[1L]] else NA_character_
}

.ic2_soda_find_table <- function(stem) {
  cands <- c(
    paste0(stem, ".tsv"),
    paste0(stem, ".parquet"),
    paste0(stem, ".rds"), ## legacy read-only
    stem
  )
  hit <- cands[file.exists(cands)]
  if (length(hit)) hit[[1L]] else NA_character_
}

.ic2_soda_try_table <- function(stem) {
  path <- .ic2_soda_find_table(stem)
  if (is.na(path)) return(NULL)
  tryCatch(.ic2_soda_read_table(path), error = function(e) NULL)
}

.ic2_soda_read_table <- function(path_or_stem) {
  path <- if (file.exists(path_or_stem)) {
    path_or_stem
  } else {
    .ic2_soda_find_table(path_or_stem)
  }
  if (is.na(path) || !file.exists(path)) stop("Table not found: ", path_or_stem)
  if (grepl("\\.parquet$", path, ignore.case = TRUE)) {
    if (!requireNamespace("arrow", quietly = TRUE)) {
      stop("Legacy Parquet table found but package 'arrow' is not installed: ", path,
           ". Re-save as TSV or install arrow.")
    }
    df <- as.data.frame(arrow::read_parquet(path))
  } else if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    df <- readRDS(path)
    if (is.matrix(df)) df <- as.data.frame(df, stringsAsFactors = FALSE)
    if (!is.data.frame(df)) stop("Expected a table in: ", path)
  } else {
    df <- utils::read.delim(path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  }
  if ("cell_id" %in% names(df)) {
    rn <- as.character(df$cell_id)
    if (!anyDuplicated(rn) && !anyNA(rn)) rownames(df) <- rn
  } else if ("feature_id" %in% names(df)) {
    rownames(df) <- as.character(df$feature_id)
  }
  attr(df, "soda_path") <- path
  df
}

.ic2_soda_write_table <- function(df, path_stem, id_col = NULL) {
  dir.create(dirname(path_stem), recursive = TRUE, showWarnings = FALSE)
  out <- df
  if (!is.null(rownames(df)) && !"cell_id" %in% names(out) &&
      !"feature_id" %in% names(out) && !"gene" %in% names(out)) {
    if ("feature_name" %in% names(out) || "feature_type" %in% names(out)) {
      out <- cbind(feature_id = rownames(df), out, stringsAsFactors = FALSE)
    } else {
      out <- cbind(cell_id = rownames(df), out, stringsAsFactors = FALSE)
    }
  }
  path <- paste0(path_stem, ".tsv")
  utils::write.table(
    out, file = path, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = TRUE
  )
  ## Never keep .rds twins in SODA; parquet optional later
  .ic2_soda_unlink_rds(paste0(path_stem, ".rds"))
  invisible(path)
}

#' Write a character / id vector as a one-column TSV (no .rds)
#' @keywords internal
.ic2_soda_write_ids <- function(ids, path_stem, col = "id") {
  dir.create(dirname(path_stem), recursive = TRUE, showWarnings = FALSE)
  df <- data.frame(stats::setNames(list(as.character(ids)), col), stringsAsFactors = FALSE)
  .ic2_soda_write_table(df, path_stem)
}

#' Flatten a list of per-sample map data.frames and write as one table
#' @keywords internal
.ic2_soda_write_map_list <- function(map_list, path_stem) {
  if (is.null(map_list) || length(map_list) < 1L) {
    return(invisible(NA_character_))
  }
  ## already a single data.frame
  if (is.data.frame(map_list)) {
    return(.ic2_soda_write_table(map_list, path_stem))
  }
  parts <- lapply(seq_along(map_list), function(i) {
    df <- map_list[[i]]
    if (is.null(df) || !is.data.frame(df) || nrow(df) < 1L) return(NULL)
    if (!"map_index" %in% names(df)) {
      df$map_index <- as.integer(i)
    }
    ## preserve list name as sample hint when sample_id missing
    nm <- names(map_list)[i]
    if (!is.null(nm) && nzchar(nm) && !"sample_id" %in% names(df)) {
      df$sample_id <- nm
    }
    df
  })
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) < 1L) return(invisible(NA_character_))
  ## align columns
  cols <- unique(unlist(lapply(parts, names), use.names = FALSE))
  parts <- lapply(parts, function(df) {
    miss <- setdiff(cols, names(df))
    for (m in miss) df[[m]] <- NA
    df[cols]
  })
  big <- do.call(rbind, parts)
  rownames(big) <- NULL
  .ic2_soda_write_table(big, path_stem)
}

#' Read a flattened map table; optionally split back into a list by sample_id
#' @keywords internal
.ic2_soda_read_map_list <- function(path_stem, split = TRUE) {
  df <- .ic2_soda_try_table(path_stem)
  if (is.null(df)) return(NULL)
  if (!isTRUE(split)) return(df)
  if ("sample_id" %in% names(df)) {
    ids <- unique(as.character(df$sample_id))
    out <- lapply(ids, function(sid) {
      sub <- df[as.character(df$sample_id) == sid, , drop = FALSE]
      rownames(sub) <- NULL
      if ("map_index" %in% names(sub)) sub$map_index <- NULL
      sub
    })
    names(out) <- ids
    return(out)
  }
  if ("map_index" %in% names(df)) {
    ids <- sort(unique(as.integer(df$map_index)))
    out <- lapply(ids, function(i) {
      sub <- df[as.integer(df$map_index) == i, , drop = FALSE]
      rownames(sub) <- NULL
      sub$map_index <- NULL
      sub
    })
    return(out)
  }
  list(df)
}

.ic2_soda_try_json_or_rds <- function(stem) {
  cands <- c(paste0(stem, ".json"), paste0(stem, ".rds"), stem)
  path <- cands[file.exists(cands)][1L]
  if (is.na(path)) return(NULL)
  tryCatch({
    if (grepl("\\.json$", path, ignore.case = TRUE)) {
      jsonlite::fromJSON(path, simplifyVector = TRUE, simplifyDataFrame = FALSE)
    } else {
      ## legacy .rds — read once
      readRDS(path)
    }
  }, error = function(e) NULL)
}

.ic2_write_kv_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  keys <- names(x)
  vals <- vapply(keys, function(k) {
    v <- x[[k]]
    if (is.null(v)) return("null")
    if (is.logical(v)) return(if (isTRUE(v)) "true" else "false")
    if (is.list(v) || length(v) > 1L) {
      return(as.character(jsonlite::toJSON(v, auto_unbox = TRUE, null = "null")))
    }
    as.character(v)
  }, character(1))
  utils::write.table(
    data.frame(key = keys, value = vals, stringsAsFactors = FALSE),
    file = path, sep = "\t", quote = FALSE, row.names = FALSE
  )
  invisible(path)
}

.ic2_read_kv_tsv <- function(path) {
  df <- utils::read.delim(path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("key", "value") %in% names(df))) stop("Expected key/value TSV: ", path)
  out <- as.list(stats::setNames(df$value, df$key))
  for (k in names(out)) {
    v <- out[[k]]
    if (identical(v, "null") || identical(v, "NULL")) out[[k]] <- NULL
    else if (identical(v, "true")) out[[k]] <- TRUE
    else if (identical(v, "false")) out[[k]] <- FALSE
    else if (grepl("^\\[|^\\{", v)) {
      out[[k]] <- tryCatch(jsonlite::fromJSON(v), error = function(e) v)
    } else {
      num <- suppressWarnings(as.numeric(v))
      if (!is.na(num) && identical(as.character(num), v)) out[[k]] <- num
    }
  }
  out
}

.ic2_h5_write_dense <- function(mat, path, group = "data", overwrite = TRUE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(path) && isTRUE(overwrite)) file.remove(path)
  mat <- as.matrix(mat)
  storage.mode(mat) <- "double"
  h5 <- hdf5r::H5File$new(path, mode = "w")
  on.exit(try(h5$close_all(), silent = TRUE), add = TRUE)
  g <- if (h5$exists(group)) h5[[group]] else h5$create_group(group)
  ## Explicit 2-D dataset (avoid compound / ambiguous assign).
  ## hdf5r stores R matrices with dims reversed vs h5py; Python write_dense_h5
  ## matches that on-disk layout. Readers auto-orient via row_ids/col_ids.
  g$create_dataset(
    "matrix",
    robj = mat,
    dtype = hdf5r::h5types$H5T_NATIVE_DOUBLE,
    chunk_dims = pmin(dim(mat), c(10000L, ncol(mat)))
  )
  if (!is.null(rownames(mat))) {
    g[["row_ids"]] <- as.character(rownames(mat))
  }
  if (!is.null(colnames(mat))) {
    g[["col_ids"]] <- as.character(colnames(mat))
  }
  h5$flush()
  invisible(path)
}

.ic2_h5_read_dense <- function(path, group = "data") {
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    return(as.matrix(readRDS(path)))
  }
  h5 <- hdf5r::H5File$new(path, mode = "r")
  on.exit(try(h5$close_all(), silent = TRUE), add = TRUE)
  g <- if (nzchar(group) && h5$exists(group)) h5[[group]] else h5
  if (!g$exists("matrix")) {
    if (h5$exists("matrix")) g <- h5 else stop("No 'matrix' dataset in: ", path)
  }
  ds <- g[["matrix"]]
  ## hdf5r: 2-D datasets must be subset with [,] not [] ("1 vs 2" error)
  nd <- length(ds$dims)
  if (nd >= 2L) {
    mat <- ds[, ]
  } else if (nd == 1L) {
    mat <- ds[]
  } else {
    mat <- ds$read()
  }
  mat <- as.matrix(mat)
  rn <- NULL
  cn <- NULL
  if (g$exists("row_ids")) {
    rid <- g[["row_ids"]]
    rn <- as.character(if (length(rid$dims) >= 1L) rid[] else rid$read())
  }
  if (g$exists("col_ids")) {
    cid <- g[["col_ids"]]
    cn <- as.character(if (length(cid$dims) >= 1L) cid[] else cid$read())
  }
  ## Orient so nrow == length(row_ids), ncol == length(col_ids)
  ## (handles legacy archives + Python-written files).
  if (!is.null(rn) && !is.null(cn)) {
    if (nrow(mat) == length(cn) && ncol(mat) == length(rn) &&
        !(nrow(mat) == length(rn) && ncol(mat) == length(cn))) {
      mat <- t(mat)
    }
  } else if (!is.null(rn) && nrow(mat) != length(rn) && ncol(mat) == length(rn)) {
    mat <- t(mat)
  }
  if (!is.null(rn) && length(rn) == nrow(mat)) rownames(mat) <- rn
  if (!is.null(cn) && length(cn) == ncol(mat)) colnames(mat) <- cn
  mat
}

#' Write soda.json (+ soda.info) from an iCellR2 object
#' @keywords internal
.ic2_soda_write_manifest <- function(x) {
  root <- x@storage$root_dir
  if (is.null(root) || !nzchar(root)) return(invisible(NULL))
  mods <- list()
  for (mod in names(x@modalities %||% list())) {
    m <- x@modalities[[mod]]
    assays <- list()
    for (an in names(m$assays %||% list())) {
      ar <- m$assays[[an]]
      assays[[an]] <- list(
        active = identical(m$active_assay, an),
        aggregation = ar$aggregation_type %||% "single",
        path = ar$handle$path %||% ar$path %||% NULL
      )
    }
    reductions <- list()
    for (rn in names(m$reductions %||% list())) {
      rr <- m$reductions[[rn]]
      reductions[[rn]] <- list(
        embeddings = rr$cell_embeddings %||% NULL,
        loadings = rr$feature_loadings %||% NULL
      )
    }
    mods[[mod]] <- list(
      active_assay = m$active_assay %||% NULL,
      active_reduction = m$active_reduction %||% NULL,
      assays = assays,
      reductions = reductions
    )
  }
  man <- list(
    format = "SODA",
    format_name = "Single Omics Data Archive",
    soda_version = "1.0.0",
    schema_version = "1.0.0",
    package_version = as.character(utils::packageVersion("iCellR2")),
    root_dir = root,
    project_name = x@project_info$project_name %||% NA_character_,
    modalities = mods,
    metadata_paths = x@storage$metadata_paths %||% list(),
    created = as.character(Sys.time())
  )
  path <- file.path(root, "soda.json")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(man, path, auto_unbox = TRUE, pretty = TRUE, null = "null")
  .ic2_write_kv_tsv(list(
    format = "SODA",
    soda_version = man$soda_version,
    schema_version = man$schema_version,
    package_version = man$package_version,
    project_name = man$project_name,
    root_dir = root
  ), file.path(root, "soda.info"))
  ## Drop legacy twin if present
  legacy <- file.path(root, "soda.tsv")
  if (file.exists(legacy)) unlink(legacy)
  .ic2_soda_write_architecture(root)
  invisible(path)
}

#' Copy package architecture.txt into a SODA root
#' @keywords internal
.ic2_soda_write_architecture <- function(root) {
  if (is.null(root) || !nzchar(as.character(root)[1L])) return(invisible(FALSE))
  root <- as.character(root)[1L]
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(root, "architecture.txt")
  src <- system.file("soda", "architecture.txt", package = "iCellR2")
  if (!nzchar(src) || !file.exists(src)) {
    roots <- unique(c(
      getwd(),
      file.path(getwd(), "..", "iCellR2"),
      file.path(getwd(), "iCellR2")
    ))
    for (r in roots) {
      p <- normalizePath(
        file.path(r, "inst", "soda", "architecture.txt"),
        mustWork = FALSE
      )
      if (file.exists(p)) {
        src <- p
        break
      }
    }
  }
  if (!nzchar(src) || !file.exists(src)) return(invisible(FALSE))
  ok <- tryCatch({
    file.copy(src, dest, overwrite = TRUE)
  }, error = function(e) FALSE)
  invisible(isTRUE(ok))
}

#' Rebuild assay handle list from a SODA assay directory
#' @keywords internal
.ic2_soda_load_assay_ref <- function(assay_dir, assay.name) {
  if (!dir.exists(assay_dir)) return(NULL)

  sample_dirs <- list.dirs(assay_dir, recursive = FALSE, full.names = TRUE)
  top_h5 <- list.files(assay_dir, pattern = "\\.(h5|hdf5)$", full.names = TRUE, ignore.case = TRUE)
  has_sample_h5 <- any(vapply(sample_dirs, function(sd) {
    length(list.files(sd, pattern = "\\.(h5|hdf5)$", full.names = FALSE, ignore.case = TRUE)) > 0L
  }, logical(1)))
  has_matrix <- length(top_h5) > 0L || isTRUE(has_sample_h5)

  ## Lazy norm: size factors only (no matrix written under this assay dir)
  sf_path <- file.path(assay_dir, "size_factors.tsv")
  assay_json <- file.path(assay_dir, "assay.json")
  if (file.exists(sf_path) && !has_matrix) {
    meta <- list()
    if (file.exists(assay_json)) {
      meta <- tryCatch(
        jsonlite::fromJSON(assay_json, simplifyVector = TRUE, simplifyDataFrame = FALSE),
        error = function(e) list()
      )
    }
    fu <- meta$feature_universe %||% character(0)
    if (is.list(fu)) fu <- unlist(fu, use.names = FALSE)
    return(list(
      aggregation_type = "lazy_norm",
      source_assay = as.character(meta$source_assay %||% "counts")[1L],
      size_factors_path = normalizePath(sf_path, winslash = "/", mustWork = FALSE),
      feature_universe = as.character(fu),
      n_cells = as.integer(meta$n_cells %||% NA_integer_),
      n_features = as.integer(
        meta$n_features %||% length(as.character(fu))
      )
    ))
  }

  handles <- list()
  paths <- list()

  ## Single-file assay (non-virtual)
  if (length(sample_dirs) < 1L && length(top_h5) >= 1L) {
    h <- .ic2_assay_handle(path = top_h5[[1L]], backend = "hdf5_sparse", group = "counts")
    return(list(
      aggregation_type = "single",
      handle = h,
      path = top_h5[[1L]]
    ))
  }

  if (length(sample_dirs) < 1L) {
    ## Maybe files are directly named sample*.h5 under assay_dir
    sample_dirs <- assay_dir
  }

  for (sd in sample_dirs) {
    sid <- basename(sd)
    h5s <- list.files(sd, pattern = "\\.(h5|hdf5)$", full.names = TRUE, ignore.case = TRUE)
    json_ptr <- file.path(sd, "tenx_pointer.json")
    rds_ptr <- file.path(sd, "tenx_pointer.rds")
    ptr_file <- if (file.exists(json_ptr)) json_ptr else if (file.exists(rds_ptr)) rds_ptr else NA_character_
    if (!is.na(ptr_file)) {
      meta <- if (grepl("\\.json$", ptr_file, ignore.case = TRUE)) {
        jsonlite::fromJSON(ptr_file, simplifyVector = TRUE, simplifyDataFrame = FALSE)
      } else {
        readRDS(ptr_file)
      }
      sh <- list(
        type = "iCellR2_assay_handle",
        backend = "tenx_h5",
        path = meta$source %||% meta$path,
        group = meta$group %||% "matrix",
        n_features = meta$n_features,
        n_cells = meta$n_cells,
        sample_id = sid,
        meta_path = meta$meta_path
      )
      class(sh) <- c("iCellR2_assay_handle", "list")
      handles[[length(handles) + 1L]] <- sh
      paths[[length(paths) + 1L]] <- sh$path
      next
    }
    if (length(h5s) < 1L) next
    ## Prefer sample-named h5
    pref <- file.path(sd, paste0(sid, ".h5"))
    hp <- if (file.exists(pref)) pref else h5s[[1L]]
    ## Detect tenx vs icellr2 csc by structure
    backend <- "hdf5_sparse"
    group <- "counts"
    try({
      hh <- hdf5r::H5File$new(hp, mode = "r")
      on.exit(try(hh$close_all(), silent = TRUE), add = TRUE)
      if (hh$exists("matrix")) {
        backend <- "tenx_h5"
        group <- "matrix"
      }
      try(hh$close_all(), silent = TRUE)
    }, silent = TRUE)
    meta_path <- NULL
    if (identical(backend, "tenx_h5")) {
      meta_cands <- c(
        file.path(dirname(hp), "tenx_meta.json"),
        file.path(dirname(hp), "tenx_meta.rds"),
        file.path(sd, "tenx_meta.json"),
        file.path(sd, "tenx_meta.rds")
      )
      meta_hit <- meta_cands[file.exists(meta_cands)]
      if (length(meta_hit)) meta_path <- meta_hit[[1L]]
    }
    sh <- list(
      type = "iCellR2_assay_handle",
      backend = backend,
      path = normalizePath(hp, winslash = "/", mustWork = FALSE),
      group = group,
      sample_id = sid,
      meta_path = meta_path
    )
    class(sh) <- c("iCellR2_assay_handle", "list")
    handles[[length(handles) + 1L]] <- sh
    paths[[length(paths) + 1L]] <- sh$path
  }

  if (length(handles) < 1L) return(NULL)
  if (length(handles) == 1L) {
    return(list(
      aggregation_type = "single",
      handle = handles[[1L]],
      path = paths[[1L]]
    ))
  }
  list(
    aggregation_type = "virtual",
    sample_handles = handles,
    sample_assay_paths = paths
  )
}

#' Load reduction refs from a reductions directory
#' @keywords internal
.ic2_soda_load_reductions <- function(red_root) {
  out <- list()
  if (!dir.exists(red_root)) return(out)
  ## Support both modalities/<mod>/reductions and legacy <soda>/reductions
  dirs <- list.dirs(red_root, recursive = FALSE, full.names = TRUE)
  for (d in dirs) {
    name <- basename(d)
    emb <- c(
      file.path(d, "cell_embeddings.h5"),
      file.path(d, "cell_embeddings.rds")
    )
    emb <- emb[file.exists(emb)][1L]
    loadp <- c(
      file.path(d, "feature_loadings.h5"),
      file.path(d, "feature_loadings.rds")
    )
    loadp <- loadp[file.exists(loadp)][1L]
    stdev <- c(file.path(d, "stdev.tsv"), file.path(d, "stdev.rds"))
    stdev <- stdev[file.exists(stdev)][1L]
    meta <- c(file.path(d, "reduction.json"),
              file.path(d, paste0(name, "_meta.rds")), file.path(d, "pca_meta.rds"),
              file.path(d, "umap_meta.rds"))
    meta <- meta[file.exists(meta)][1L]
    if (is.na(emb) && is.na(meta)) next
    ref <- list(
      cell_embeddings = if (!is.na(emb)) emb else NULL,
      feature_loadings = if (!is.na(loadp)) loadp else NULL,
      meta_path = if (!is.na(meta)) meta else NULL
    )
    if (!is.na(stdev) && grepl("\\.rds$", stdev)) {
      ref$stdev <- tryCatch(readRDS(stdev), error = function(e) NULL)
    } else if (!is.na(stdev) && grepl("\\.tsv$", stdev)) {
      ref$stdev <- tryCatch({
        df <- utils::read.delim(stdev, sep = "\t", stringsAsFactors = FALSE)
        as.numeric(df$stdev %||% df[[ncol(df)]])
      }, error = function(e) NULL)
    }
    if (!is.na(meta)) {
      mm <- tryCatch(.ic2_soda_read_meta(meta), error = function(e) NULL)
      if (is.list(mm)) {
        if (!is.null(mm$opt.pcs)) ref$opt.pcs <- mm$opt.pcs
        if (!is.null(mm$npcs)) ref$npcs <- mm$npcs
        if (!is.null(mm$assay.name) || !is.null(mm$assay)) {
          ref$assay <- mm$assay.name %||% mm$assay
        }
        if (!is.null(mm$stdev)) ref$stdev <- mm$stdev
        if (!is.null(mm$paths$embeddings) && is.null(ref$cell_embeddings)) {
          ref$cell_embeddings <- mm$paths$embeddings
        }
      }
    }
    out[[name]] <- ref
  }
  out
}

#' Open a SODA archive as an iCellR2 object
#'
#' Rebuilds a handle-only \code{iCellR2} object from an on-disk SODA folder.
#' Prefers schema 1.0.0 (JSON + TSV + HDF5) and falls back to legacy
#' \code{.rds} metadata.
#'
#' @param path Path to a \code{*.soda} directory (or stem without \code{.soda}).
#' @param modality Preferred modality to activate. Default first available / \code{"rna"}.
#' @param verbose Progress style.
#'
#' @return An S4 \code{iCellR2} object (metadata + on-disk handles only).
#'
#' @examples
#' \dontrun{
#' obj <- open.soda("project.soda")
#' obj <- open.soda("/path/to/project")
#' }
#'
#' @export
open.soda <- function(path, modality = NULL, verbose = TRUE) {
  if (missing(path) || is.null(path) || !nzchar(as.character(path)[1L])) {
    stop("'path' must be a SODA directory.")
  }
  path <- as.character(path)[1L]
  if (!dir.exists(path) && dir.exists(paste0(path, ".soda"))) {
    path <- paste0(path, ".soda")
  }
  if (!dir.exists(path)) stop("SODA directory not found: ", path)
  root <- normalizePath(path, winslash = "/", mustWork = TRUE)

  rep <- .ic2_new_reporter("open.soda", verbose, soda_root = root, persist = FALSE)
  .ic2_step(rep, paste0("[1/3] Reading manifest from ", root))

  man <- NULL
  soda_json <- file.path(root, "soda.json")
  soda_info <- file.path(root, "soda.info")
  soda_tsv_legacy <- file.path(root, "soda.tsv")
  man_rds <- file.path(root, "manifest.rds")
  if (file.exists(soda_json)) {
    man <- jsonlite::fromJSON(soda_json, simplifyVector = TRUE, simplifyDataFrame = FALSE)
  } else if (file.exists(soda_info)) {
    man <- .ic2_read_kv_tsv(soda_info)
  } else if (file.exists(soda_tsv_legacy)) {
    man <- .ic2_read_kv_tsv(soda_tsv_legacy)
  } else if (file.exists(man_rds)) {
    man <- readRDS(man_rds)
  } else {
    man <- list(
      format = "SODA",
      soda_version = "0.2.0",
      schema_version = "0.2.0",
      root_dir = root,
      project_name = basename(root)
    )
  }

  meta.dir <- file.path(root, "metadata")
  .ic2_step(rep, "[2/3] Loading metadata tables")

  cell_data <- .ic2_soda_try_table(file.path(meta.dir, "cell_data"))
  sample_data <- .ic2_soda_try_table(file.path(meta.dir, "sample_data"))
  project_info <- .ic2_soda_try_json_or_rds(file.path(meta.dir, "project_info"))
  version <- .ic2_soda_try_json_or_rds(file.path(meta.dir, "version"))
  params <- .ic2_soda_try_json_or_rds(file.path(meta.dir, "params"))
  commands <- .ic2_soda_try_json_or_rds(file.path(meta.dir, "commands"))

  if (is.null(project_info)) {
    project_info <- list(
      project_id = make.names(basename(root)),
      project_name = man$project_name %||% basename(root),
      date_created = man$created %||% NA_character_,
      package_version = man$package_version %||% NA_character_
    )
  }
  if (is.null(version)) {
    version <- list(
      object_version = "0.2.0",
      schema_version = man$schema_version %||% "1.0.0",
      package_version = as.character(utils::packageVersion("iCellR2")),
      soda_version = man$soda_version %||% "1.0.0"
    )
  }
  if (is.null(params)) params <- list()
  if (is.null(commands)) {
    commands <- list(command_log = list())
  } else if (is.null(commands$command_log)) {
    ## legacy may store log at top level
    if (!is.null(commands$make.obj) || length(commands) > 0L) {
      commands <- list(command_log = commands)
    } else {
      commands$command_log <- list()
    }
  }
  if (is.null(cell_data)) cell_data <- data.frame(row.names = character(0))
  if (is.null(sample_data)) {
    sample_data <- data.frame(sample_id = character(0), stringsAsFactors = FALSE)
  }

  .ic2_step(rep, "[3/3] Rebuilding modality handles")
  modalities <- list()

  mod_names <- names(man$modalities %||% list())
  mod_disk <- character(0)
  mods_root <- file.path(root, "modalities")
  if (dir.exists(mods_root)) {
    mod_disk <- list.dirs(mods_root, recursive = FALSE, full.names = FALSE)
  }
  mod_names <- unique(c(mod_names, mod_disk))
  if (length(mod_names) < 1L) mod_names <- "rna"

  for (mod in mod_names) {
    mdir <- file.path(root, "modalities", mod)
    assays <- list()
    active_assay <- NULL
    assay_root <- file.path(mdir, "assays")
    assay_names <- if (dir.exists(assay_root)) {
      list.dirs(assay_root, recursive = FALSE, full.names = FALSE)
    } else {
      character(0)
    }
    ## Also from manifest
    man_assays <- names(man$modalities[[mod]]$assays %||% list())
    assay_names <- unique(c(assay_names, man_assays))
    for (an in assay_names) {
      aref <- .ic2_soda_load_assay_ref(file.path(assay_root, an), an)
      if (!is.null(aref)) {
        assays[[an]] <- aref
        if (is.null(active_assay)) active_assay <- an
      }
    }
    if (!is.null(man$modalities[[mod]]$active_assay) &&
        man$modalities[[mod]]$active_assay %in% names(assays)) {
      active_assay <- man$modalities[[mod]]$active_assay
    }
    ## Prefer normalized / lazy data when present (manifest may still say counts)
    if ("data" %in% names(assays) &&
        (is.null(active_assay) || identical(active_assay, "counts"))) {
      active_assay <- "data"
    } else if (is.null(active_assay) && length(assays)) {
      active_assay <- names(assays)[[1L]]
    }

    ## feature_data
    fd <- .ic2_soda_try_table(file.path(meta.dir, paste0(mod, "_feature_data")))
    if (is.null(fd)) {
      fd <- .ic2_soda_try_table(file.path(mdir, "feature_data"))
    }

    ## reductions: modality-local first, then legacy soda/reductions
    reds <- .ic2_soda_load_reductions(file.path(mdir, "reductions"))
    if (length(reds) < 1L) {
      reds <- .ic2_soda_load_reductions(file.path(root, "reductions"))
    }

    modalities[[mod]] <- list(
      assays = assays,
      active_assay = active_assay,
      active_reduction = man$modalities[[mod]]$active_reduction %||%
        if ("umap" %in% names(reds)) "umap" else if ("pca" %in% names(reds)) "pca" else NULL,
      reductions = reds,
      feature_data = fd,
      sketches = list(),
      graphs = list()
    )
  }

  if (is.null(modality)) {
    modality <- if ("rna" %in% names(modalities)) "rna" else names(modalities)[[1L]]
  }
  modality <- tolower(modality)
  if (!modality %in% names(modalities)) {
    stop("Modality '", modality, "' not found in SODA. Available: ",
         paste(names(modalities), collapse = ", "))
  }

  ## metadata paths registry
  cd_path <- .ic2_soda_find_table(file.path(meta.dir, "cell_data"))
  sd_path <- .ic2_soda_find_table(file.path(meta.dir, "sample_data"))
  metadata_paths <- list(
    cell_data = if (!is.na(cd_path)) cd_path else file.path(meta.dir, "cell_data.tsv"),
    sample_data = if (!is.na(sd_path)) sd_path else file.path(meta.dir, "sample_data.tsv"),
    project_info = file.path(meta.dir, "project_info.json"),
    commands = file.path(meta.dir, "commands.json"),
    params = file.path(meta.dir, "params.json"),
    version = file.path(meta.dir, "version.json"),
    manifest = if (file.exists(soda_json)) soda_json else man_rds
  )
  if (!is.null(man$metadata_paths) && is.list(man$metadata_paths)) {
    for (nm in names(man$metadata_paths)) {
      if (!is.null(man$metadata_paths[[nm]])) {
        metadata_paths[[nm]] <- man$metadata_paths[[nm]]
      }
    }
  }

  init_assay <- modalities[[modality]]$active_assay
  n_cells <- nrow(cell_data)
  n_features <- {
    fd <- modalities[[modality]]$feature_data
    if (!is.null(fd)) nrow(fd) else NA_integer_
  }

  obj <- methods::new(
    "iCellR2",
    project_info = project_info,
    samples = list(sample_data = sample_data),
    cell_data = cell_data,
    modalities = modalities,
    multimodal = .ic2_multimodal_from_disk(
      root, .ic2_empty_multimodal()
    ),
    reductions = list(
      integrated_pca = NULL, integrated_umap = NULL,
      integrated_tsne = NULL, integrated_knetl = NULL, misc = list()
    ),
    graphs = list(
      integrated_knn = NULL, integrated_snn = NULL, wnn = NULL, misc = list()
    ),
    storage = list(
      root_dir = root,
      backend = "soda",
      assay_backend = "hdf5_sparse",
      modality_paths = {
        mp <- list()
        for (m in names(modalities)) {
          mp[[m]] <- file.path(root, "modalities", m)
        }
        mp
      },
      metadata_paths = metadata_paths,
      reduction_paths = list(),
      graph_paths = list(),
      image_paths = list(),
      molecule_paths = list(),
      segment_paths = list(),
      cache = list(dir = file.path(root, "cache")),
      compression = NA_character_,
      assay_paths = list()
    ),
    commands = commands,
    params = params,
    version = version,
    misc = list(
      n_features = n_features,
      n_cells = n_cells,
      n_samples = nrow(sample_data),
      initialized_modality = modality,
      initialized_assay = init_assay,
      handle_only = TRUE,
      opened_from = root
    ),
    validity = list(
      valid = TRUE,
      checked = as.character(Sys.time()),
      messages = "Opened from SODA (handle-only).",
      schema_notes = paste0("open.soda schema ", version$schema_version %||% "?")
    )
  )

  ## Mirror opt.pcs into misc when present
  pca <- modalities[[modality]]$reductions$pca
  if (!is.null(pca$opt.pcs)) obj@misc$opt.pcs <- pca$opt.pcs

  .ic2_finish(rep, extra_lines = paste0(
    "Opened: ", basename(root),
    "  ·  modality: ", modality,
    "  ·  cells: ", .ic2_fmt_num(n_cells),
    "  ·  assays: ", paste(names(modalities[[modality]]$assays), collapse = ",")
  ))
  obj
}
