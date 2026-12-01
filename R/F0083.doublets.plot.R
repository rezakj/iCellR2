#' Doublet diagnostic multi-panel plot
#'
#' Static (and optional HTML) publication-style figure for
#' \code{\link{run.doublets}} results. When \code{doublet.score} /
#' \code{doublet} are missing from \code{cell_data} but
#' \code{metadata/qc/doublets.tsv} exists, columns are auto-merged (same
#' behaviour as \code{\link{cell.filter}}).
#'
#' Layout (2 x 2), styled like classic \code{\link{stats.plot}}:
#' \enumerate{
#'   \item Detected genes x log10(UMI), colour = doublet.score (gray to red;
#'         auto-binned mean score for large n; called doublets outlined)
#'   \item Doublet score violin/box by \code{group.by}
#'   \item UMIs x nGenes, colour = doublet.score (gray to red)
#'   \item Doublet score vs UMIs
#' }
#'
#' @param x An \code{iCellR2} object.
#' @param out.name Output path prefix (no extension). Default
#'   \code{"doublets_plot"}.
#' @param format Character vector: \code{"png"}, \code{"pdf"}, \code{"svg"},
#'   and/or \code{"html"}. Default \code{c("png", "html")}.
#' @param group.by Metadata column for the score box panel. Default
#'   \code{"condition_id"}.
#' @param max.cells Max cells drawn / embedded. Default \code{500000}.
#' @param bins Hex / 2d bin count when auto-binning the genes x log10(UMI)
#'   panel. Default \code{60}.
#' @param width,height Device size in inches for static exports.
#' @param dpi PNG resolution. Default \code{300}.
#' @param seed RNG seed when downsampling.
#' @param verbose Progress reporter style.
#'
#' @return Invisibly, a named character vector of files written. When
#'   columns are merged from \code{doublets.tsv}, they are persisted into
#'   the SODA \code{cell_data} table when possible.
#'
#' @examples
#' \dontrun{
#' obj <- run.doublets(obj)
#' doublets.plot(obj, out.name = "plot_doublets")
#' doublets.plot(obj, out.name = "plot_doublets", format = "png")
#' }
#'
#' @seealso \code{\link{run.doublets}}, \code{\link{stats.plot}},
#'   \code{\link{cell.filter}}
#'
#' @export
doublets.plot <- function(
    x,
    out.name = "doublets_plot",
    format = c("png", "html"),
    group.by = "condition_id",
    max.cells = 500000L,
    bins = 60L,
    width = 12,
    height = 10,
    dpi = 300,
    seed = 1L,
    verbose = TRUE
) {
  .ic2_require_object(x)
  rep <- .ic2_new_reporter("doublets.plot", verbose, soda_root = x@storage$root_dir)

  format <- unique(tolower(as.character(format)))
  ok_fmt <- c("html", "pdf", "png", "svg")
  bad <- setdiff(format, ok_fmt)
  if (length(bad)) {
    stop(
      "Unknown format(s): ", paste(bad, collapse = ", "),
      ". Use: ", paste(ok_fmt, collapse = ", ")
    )
  }
  if (!length(format)) format <- c("png", "html")

  ## Ensure doublet columns (sidecar TSV or cell_data).
  merged <- .ic2_ensure_doublet_cols(x, persist = TRUE)
  x <- merged$x
  if (isTRUE(merged$loaded)) {
    .ic2_step(rep, paste0(
      "Loaded doublet calls from metadata/qc/", basename(merged$path)
    ))
  }
  cd <- x@cell_data
  if (is.null(cd) || !is.data.frame(cd) || nrow(cd) < 1L) {
    stop("'x@cell_data' is empty.")
  }
  if (!all(c("doublet.score", "nGenes", "UMIs") %in% colnames(cd))) {
    miss <- setdiff(c("doublet.score", "nGenes", "UMIs"), colnames(cd))
    stop(
      "Missing columns in cell_data: ", paste(miss, collapse = ", "),
      ". Run qc.stats() and run.doublets() (or keep metadata/qc/doublets.tsv)."
    )
  }
  if (!"doublet" %in% colnames(cd)) {
    cd$doublet <- NA_character_
  }
  if (!group.by %in% colnames(cd)) {
    cd[[group.by]] <- "all"
  }
  cond <- as.character(cd[[group.by]])
  cond[is.na(cond) | !nzchar(cond)] <- "all"

  qc_num <- function(z) {
    if (is.factor(z)) z <- as.character(z)
    as.numeric(z)
  }
  df <- data.frame(
    cell_id = as.character(rownames(cd)),
    condition_id = cond,
    nGenes = qc_num(cd[["nGenes"]]),
    UMIs = qc_num(cd[["UMIs"]]),
    doublet.score = pmin(pmax(qc_num(cd[["doublet.score"]]), 0), 1),
    doublet = as.character(cd[["doublet"]]),
    stringsAsFactors = FALSE
  )
  df$doublet[!df$doublet %in% c("singlet", "doublet")] <- NA_character_
  df$log10_UMI <- log10(pmax(df$UMIs, 1))

  n_all <- nrow(df)
  max.cells <- as.integer(max.cells)
  if (is.finite(max.cells) && n_all > max.cells) {
    set.seed(as.integer(seed))
    df <- df[sample.int(n_all, max.cells), , drop = FALSE]
    .ic2_step(rep, paste0(
      "Downsampled ", .ic2_fmt_num(n_all), "  ->  ",
      .ic2_fmt_num(nrow(df)), " cells"
    ))
  }

  out_stem <- .ic2_doublets_plot_stem(out.name)
  written <- character()

  static_formats <- intersect(format, c("pdf", "png", "svg"))
  if (length(static_formats)) {
    .ic2_step(rep, paste0(
      "Writing static export(s): ", paste(static_formats, collapse = ", ")
    ))
    for (fmt in static_formats) {
      fpath <- paste0(out_stem, ".", fmt)
      .ic2_doublets_plot_write_static(
        df,
        file = fpath,
        format = fmt,
        bins = bins,
        width = width,
        height = height,
        dpi = dpi
      )
      written <- c(written, stats::setNames(fpath, fmt))
    }
  }

  if ("html" %in% format) {
    .ic2_step(rep, "Writing interactive HTML")
    fhtml <- paste0(out_stem, ".html")
    .ic2_doublets_plot_write_html(df, fhtml, bins = bins)
    written <- c(written, html = fhtml)
  }

  .ic2_finish(rep, extra_lines = paste0(
    "Wrote: ", paste(basename(written), collapse = ", ")
  ))
  invisible(written)
}

#' Output stem for doublets.plot (directory-safe).
#' @keywords internal
.ic2_doublets_plot_stem <- function(out.name) {
  out.name <- path.expand(as.character(out.name)[1L])
  if (dir.exists(out.name) || grepl("[/\\\\]$", out.name)) {
    dir.create(out.name, recursive = TRUE, showWarnings = FALSE)
    return(file.path(sub("[/\\\\]$", "", out.name), "doublets_plot"))
  }
  parent <- dirname(out.name)
  if (!identical(parent, ".") && !dir.exists(parent)) {
    dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  }
  sub("\\.(html|pdf|png|svg)$", "", out.name, ignore.case = TRUE)
}

#' Gray -> red continuous score palette (same family as mito% QC scatter).
#' @keywords internal
.ic2_dbl_plot_score_cols <- function() {
  c("#E8E8E8", "#F4A582", "#B2182B")
}

#' @keywords internal
.ic2_dbl_plot_bin_threshold <- function(n) {
  n <- as.integer(n)[1L]
  if (!is.finite(n) || n < 1L) return(50000L)
  if (n >= 2e5) return(25000L)
  if (n >= 1e5) return(40000L)
  50000L
}

#' @keywords internal
.ic2_dbl_plot_log10_labels <- function(x) {
  x <- as.numeric(x)
  out <- rep(NA_character_, length(x))
  ok <- is.finite(x)
  if (any(ok)) {
    xr <- round(x[ok], 2)
    out[ok] <- ifelse(
      abs(xr - round(xr)) < 1e-8,
      format(as.integer(round(xr)), trim = TRUE),
      format(xr, trim = TRUE, scientific = FALSE)
    )
  }
  out
}

#' Build the four ggplot panels for doublets.plot
#' @keywords internal
.ic2_doublets_plot_panels <- function(df, bins = 60L) {
  cond_levels <- .ic2_qc_dash_cond_levels(df$condition_id)
  df$condition_id <- factor(as.character(df$condition_id), levels = cond_levels)
  n_cond <- length(cond_levels)
  ink <- "#1F1F1F"
  mute <- "#6E6E6E"
  theme_qc <- .ic2_qc_dash_theme(ink, mute, n_cond = n_cond)
  score_cols <- .ic2_dbl_plot_score_cols()
  n <- nrow(df)
  thr <- .ic2_dbl_plot_bin_threshold(n)
  use_bin <- n >= thr

  lim_log <- range(df$log10_UMI[is.finite(df$log10_UMI)], na.rm = TRUE)
  if (!all(is.finite(lim_log))) lim_log <- c(2, 5)
  pad <- diff(lim_log)
  if (!is.finite(pad) || pad <= 0) pad <- 1
  lim_log <- c(lim_log[1] - 0.04 * pad, lim_log[2] + 0.04 * pad)
  log_breaks <- pretty(lim_log, n = 5)
  log_breaks <- log_breaks[is.finite(log_breaks)]

  ## Panel 1: genes x log10(UMI) coloured by score
  if (isTRUE(use_bin) && requireNamespace("hexbin", quietly = TRUE)) {
    p1 <- ggplot2::ggplot(
      df,
      ggplot2::aes(.data$nGenes, .data$log10_UMI, z = .data$doublet.score)
    ) +
      ggplot2::stat_summary_hex(fun = mean, bins = as.integer(bins)) +
      ggplot2::scale_fill_gradientn(
        colours = score_cols, name = "mean\nscore",
        limits = c(0, 1), na.value = "#EEEEEE"
      )
    sub1 <- sprintf(
      "Hex mean doublet.score  |  n=%s",
      format(n, big.mark = ",")
    )
  } else if (isTRUE(use_bin)) {
    p1 <- ggplot2::ggplot(
      df,
      ggplot2::aes(.data$nGenes, .data$log10_UMI, z = .data$doublet.score)
    ) +
      ggplot2::stat_summary_2d(fun = mean, bins = as.integer(bins)) +
      ggplot2::scale_fill_gradientn(
        colours = score_cols, name = "mean\nscore",
        limits = c(0, 1), na.value = "#EEEEEE"
      )
    sub1 <- sprintf(
      "Binned mean doublet.score  |  n=%s",
      format(n, big.mark = ",")
    )
  } else {
    p1 <- ggplot2::ggplot(
      df,
      ggplot2::aes(.data$nGenes, .data$log10_UMI, colour = .data$doublet.score)
    ) +
      ggplot2::geom_point(size = 0.55, alpha = 0.75, stroke = 0) +
      ggplot2::scale_colour_gradientn(
        colours = score_cols, name = "score",
        limits = c(0, 1), na.value = "#EEEEEE"
      )
    dbl <- df[!is.na(df$doublet) & df$doublet == "doublet", , drop = FALSE]
    if (nrow(dbl) > 0L && nrow(dbl) <= 25000L) {
      p1 <- p1 +
        ggplot2::geom_point(
          data = dbl,
          ggplot2::aes(.data$nGenes, .data$log10_UMI),
          inherit.aes = FALSE,
          shape = 21, fill = NA, colour = ink,
          size = 1.15, stroke = 0.35, alpha = 0.9
        )
    }
    sub1 <- sprintf(
      "Colour = doublet.score; outlined = called doublets  |  n=%s",
      format(n, big.mark = ",")
    )
  }
  p1 <- p1 +
    ggplot2::scale_y_continuous(
      breaks = log_breaks,
      labels = .ic2_dbl_plot_log10_labels
    ) +
    ggplot2::coord_cartesian(ylim = lim_log) +
    ggplot2::labs(
      title = "Detected genes  x  log10(UMI)",
      subtitle = sub1,
      x = "nGenes", y = expression(log[10](UMIs))
    ) +
    theme_qc +
    ggplot2::theme(legend.position = "right")

  ## Panel 2: score by condition
  p2 <- .ic2_qc_dash_box(
    df, yvar = "doublet.score", ylab = "doublet.score",
    title = "Doublet score / cell",
    cut = NULL, theme_qc = theme_qc, ink = ink, n_cond = n_cond
  ) +
    ggplot2::coord_cartesian(ylim = c(0, 1))

  ## Panel 3: UMIs x nGenes coloured by score
  lim_g <- range(df$nGenes, na.rm = TRUE)
  lim_u <- range(df$UMIs, na.rm = TRUE)
  pad_r <- function(r, p = 0.04) {
    d <- diff(r)
    if (!is.finite(d) || d <= 0) d <- 1
    c(r[1] - p * d, r[2] + p * d)
  }
  lim_g <- pad_r(lim_g)
  lim_u <- pad_r(lim_u)
  umi_breaks <- pretty(lim_u, n = 5)
  umi_breaks <- umi_breaks[is.finite(umi_breaks)]

  if (isTRUE(use_bin) && requireNamespace("hexbin", quietly = TRUE)) {
    p3 <- ggplot2::ggplot(
      df,
      ggplot2::aes(.data$nGenes, .data$UMIs, z = .data$doublet.score)
    ) +
      ggplot2::stat_summary_hex(fun = mean, bins = as.integer(bins)) +
      ggplot2::scale_fill_gradientn(
        colours = score_cols, name = "mean\nscore",
        limits = c(0, 1), na.value = "#EEEEEE"
      )
    sub3 <- "Hex mean doublet.score"
  } else if (isTRUE(use_bin)) {
    p3 <- ggplot2::ggplot(
      df,
      ggplot2::aes(.data$nGenes, .data$UMIs, z = .data$doublet.score)
    ) +
      ggplot2::stat_summary_2d(fun = mean, bins = as.integer(bins)) +
      ggplot2::scale_fill_gradientn(
        colours = score_cols, name = "mean\nscore",
        limits = c(0, 1), na.value = "#EEEEEE"
      )
    sub3 <- "Binned mean doublet.score"
  } else {
    p3 <- ggplot2::ggplot(
      df,
      ggplot2::aes(.data$nGenes, .data$UMIs, colour = .data$doublet.score)
    ) +
      ggplot2::geom_point(size = 0.5, alpha = 0.75, stroke = 0) +
      ggplot2::scale_colour_gradientn(
        colours = score_cols, name = "score",
        limits = c(0, 1), na.value = "#EEEEEE"
      )
    sub3 <- "Colour = doublet.score"
  }
  p3 <- p3 +
    ggplot2::scale_y_continuous(
      breaks = umi_breaks,
      labels = .ic2_qc_umi_labels
    ) +
    ggplot2::coord_cartesian(xlim = lim_g, ylim = lim_u, expand = FALSE) +
    ggplot2::labs(
      title = "UMI  x  genes",
      subtitle = sub3,
      x = "nGenes", y = "UMIs"
    ) +
    theme_qc +
    ggplot2::theme(legend.position = "right")

  ## Panel 4: score vs UMIs
  p4 <- ggplot2::ggplot(
    df,
    ggplot2::aes(.data$UMIs, .data$doublet.score, colour = .data$doublet.score)
  ) +
    ggplot2::geom_point(size = 0.5, alpha = 0.7, stroke = 0) +
    ggplot2::scale_colour_gradientn(
      colours = score_cols, name = "score",
      limits = c(0, 1), na.value = "#EEEEEE", guide = "none"
    ) +
    ggplot2::scale_x_continuous(
      breaks = umi_breaks,
      labels = .ic2_qc_umi_labels
    ) +
    ggplot2::coord_cartesian(ylim = c(0, 1), xlim = lim_u) +
    ggplot2::labs(
      title = "Doublet score  vs  UMIs",
      subtitle = sprintf("n=%s", format(n, big.mark = ",")),
      x = "UMIs", y = "doublet.score"
    ) +
    theme_qc +
    ggplot2::theme(legend.position = "none")

  list(
    genes_logumi = p1,
    score_box = p2,
    umi_genes = p3,
    score_umi = p4,
    n_cond = n_cond,
    ink = ink,
    n = n
  )
}

#' @keywords internal
.ic2_doublets_plot_write_static <- function(
    df, file, format, bins = 60L, width = 12, height = 10, dpi = 300
) {
  panels <- .ic2_doublets_plot_panels(df, bins = bins)
  n_cond <- panels$n_cond
  ink <- panels$ink
  header <- sprintf(
    "Doublet diagnostics    |    %s cells    |    %s sample%s",
    format(panels$n, big.mark = ","),
    n_cond,
    if (n_cond == 1L) "" else "s"
  )
  width <- max(as.numeric(width), 11 + 0.25 * max(0, n_cond - 4))
  height <- max(as.numeric(height), 9.5)

  if (requireNamespace("ggpubr", quietly = TRUE)) {
    grob <- ggpubr::ggarrange(
      panels$genes_logumi, panels$score_box,
      panels$umi_genes, panels$score_umi,
      ncol = 2, nrow = 2,
      align = "none"
    )
    grob <- ggpubr::annotate_figure(
      grob,
      top = ggpubr::text_grob(
        header, face = "bold", size = 11, color = ink, hjust = 0, x = 0.01
      )
    )
  } else {
    main <- grid::textGrob(
      header,
      gp = grid::gpar(fontsize = 11, col = ink, fontface = "bold"),
      x = 0.01, hjust = 0
    )
    grob <- gridExtra::arrangeGrob(
      panels$genes_logumi, panels$score_box,
      panels$umi_genes, panels$score_umi,
      ncol = 2, top = main
    )
  }

  format <- tolower(format)
  if (identical(format, "pdf")) {
    ggplot2::ggsave(file, grob, width = width, height = height, device = grDevices::pdf)
  } else if (identical(format, "svg")) {
    ggplot2::ggsave(file, grob, width = width, height = height, device = grDevices::svg)
  } else if (identical(format, "png")) {
    ggplot2::ggsave(file, grob, width = width, height = height, dpi = dpi, device = "png")
  } else {
    stop("Unsupported static format: ", format)
  }
  invisible(file)
}

#' Lightweight Plotly HTML for doublets.plot
#' @keywords internal
.ic2_doublets_plot_write_html <- function(df, file, bins = 60L) {
  payload <- list(
    qc = df[, c(
      "cell_id", "condition_id", "nGenes", "UMIs",
      "doublet.score", "doublet"
    ), drop = FALSE],
    condition_order = as.list(.ic2_qc_dash_cond_levels(df$condition_id)),
    bins = as.integer(bins),
    score_cols = list(
      list(0, "#E8E8E8"), list(0.5, "#F4A582"), list(1, "#B2182B")
    )
  )
  json <- jsonlite::toJSON(
    payload, dataframe = "rows", auto_unbox = TRUE, digits = 6, null = "null"
  )
  html <- paste0(
'<!DOCTYPE html>
<html lang="en"><head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>Doublet diagnostics</title>
<script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>
<style>
  body{font-family:Avenir Next,Segoe UI,Helvetica Neue,Arial,sans-serif;margin:0;background:#fafafa;color:#1f1f1f}
  header{padding:18px 22px 8px;border-bottom:1px solid #e5e5e5;background:#fff}
  h1{font-size:18px;margin:0 0 4px}
  .lede{color:#6e6e6e;font-size:13px;margin:0}
  .grid{display:grid;grid-template-columns:1fr 1fr;gap:14px;padding:16px 22px 28px}
  .card{background:#fff;border:1px solid #e8e8e8;border-radius:8px;padding:8px 8px 4px;min-height:360px}
  .plot{width:100%;height:340px}
  @media (max-width:960px){.grid{grid-template-columns:1fr}}
</style></head><body>
<header>
  <h1>Doublet diagnostics</h1>
  <p class="lede" id="lede">genes x log10(UMI) - score by sample - UMI x genes - score vs UMIs</p>
</header>
<div class="grid">
  <div class="card"><div class="plot" id="p1"></div></div>
  <div class="card"><div class="plot" id="p2"></div></div>
  <div class="card"><div class="plot" id="p3"></div></div>
  <div class="card"><div class="plot" id="p4"></div></div>
</div>
<script>
const D=', json, ';
(function(){
  const qc=D.qc||[];
  const order=(D.condition_order||[]).map(String);
  const cols=["#4C78A8","#F58518","#54A24B","#E45756","#72B7B2","#B279A2","#FF9DA6","#9D755D"];
  const scoreCols=D.score_cols||[[0,"#E8E8E8"],[0.5,"#F4A582"],[1,"#B2182B"]];
  const n=qc.length;
  document.getElementById("lede").textContent=
    "n="+n.toLocaleString()+" cells  |  gray->red = doublet.score";
  const ngenes=qc.map(r=>+r.nGenes);
  const umis=qc.map(r=>+r.UMIs);
  const logu=qc.map(r=>Math.log10(Math.max(+r.UMIs,1)));
  const score=qc.map(r=>+r["doublet.score"]);
  const call=qc.map(r=>String(r.doublet||""));
  const thr=n>=2e5?25000:n>=1e5?40000:50000;
  const useBin=n>=thr;
  const layoutBase={
    paper_bgcolor:"#fff", plot_bgcolor:"#fff",
    font:{family:"Avenir Next, Segoe UI, Helvetica Neue, Arial, sans-serif", size:12, color:"#1f1f1f"},
    margin:{l:58,r:70,t:42,b:48}
  };
  const cfg={responsive:true, displaylogo:false};

  if(useBin){
    Plotly.newPlot("p1",[{
      type:"histogram2d", x:ngenes, y:logu, z:score, histfunc:"avg",
      nbinsx:D.bins||60, nbinsy:D.bins||60,
      colorscale:scoreCols, zmin:0, zmax:1,
      colorbar:{title:"mean score", thickness:12, len:0.55}
    }], Object.assign({}, layoutBase, {
      title:{text:"Detected genes x log10(UMI)  |  mean score", font:{size:14}, x:0, xanchor:"left"},
      xaxis:{title:"nGenes"}, yaxis:{title:"log10(UMIs)"}
    }), cfg);
    Plotly.newPlot("p3",[{
      type:"histogram2d", x:ngenes, y:umis, z:score, histfunc:"avg",
      nbinsx:D.bins||60, nbinsy:D.bins||60,
      colorscale:scoreCols, zmin:0, zmax:1,
      colorbar:{title:"mean score", thickness:12, len:0.55}
    }], Object.assign({}, layoutBase, {
      title:{text:"UMI x genes  |  mean score", font:{size:14}, x:0, xanchor:"left"},
      xaxis:{title:"nGenes"}, yaxis:{title:"UMIs", separatethousands:true}
    }), cfg);
  } else {
    const isDbl=call.map(c=>c==="doublet");
    const t1=[{
      type:"scattergl", mode:"markers", name:"cells",
      x:ngenes, y:logu, customdata:score,
      marker:{size:4, opacity:0.75, color:score, colorscale:scoreCols, cmin:0, cmax:1,
        colorbar:{title:"score", thickness:12, len:0.55}, line:{width:0}},
      hovertemplate:"nGenes=%{x}<br>log10(UMI)=%{y:.2f}<br>score=%{customdata:.3f}<extra></extra>"
    }];
    const xd=ngenes.filter((_,i)=>isDbl[i]), yd=logu.filter((_,i)=>isDbl[i]);
    if(xd.length && xd.length<=25000){
      t1.push({type:"scattergl", mode:"markers", name:"called doublet",
        x:xd, y:yd, marker:{size:7, color:"rgba(0,0,0,0)", line:{width:1, color:"#1f1f1f"}},
        hoverinfo:"skip"});
    }
    Plotly.newPlot("p1", t1, Object.assign({}, layoutBase, {
      title:{text:"Detected genes x log10(UMI)  |  doublet.score", font:{size:14}, x:0, xanchor:"left"},
      xaxis:{title:"nGenes"}, yaxis:{title:"log10(UMIs)"},
      legend:{orientation:"h", y:1.12}
    }), cfg);
    Plotly.newPlot("p3",[{
      type:"scattergl", mode:"markers",
      x:ngenes, y:umis, customdata:score,
      marker:{size:4, opacity:0.75, color:score, colorscale:scoreCols, cmin:0, cmax:1,
        colorbar:{title:"score", thickness:12, len:0.55}, line:{width:0}},
      hovertemplate:"nGenes=%{x}<br>UMIs=%{y}<br>score=%{customdata:.3f}<extra></extra>"
    }], Object.assign({}, layoutBase, {
      title:{text:"UMI x genes  |  doublet.score", font:{size:14}, x:0, xanchor:"left"},
      xaxis:{title:"nGenes"}, yaxis:{title:"UMIs", separatethousands:true}
    }), cfg);
  }

  const violins=order.map((cond,i)=>{
    const vals=qc.filter(r=>String(r.condition_id)===String(cond)).map(r=>+r["doublet.score"]);
    const col=cols[i%cols.length];
    return {
      type:"violin", name:cond, x:vals.map(()=>cond), y:vals,
      points:"all", jitter:0.08, pointpos:0, scalemode:"width", spanmode:"hard",
      fillcolor:col, opacity:0.35, line:{color:"#1f1f1f", width:0.9},
      marker:{size:3, opacity:0.45, color:col},
      box:{visible:true, width:0.25, fillcolor:"#fff", line:{color:"#1f1f1f", width:1}},
      meanline:{visible:false}, side:"both"
    };
  });
  Plotly.newPlot("p2", violins, Object.assign({}, layoutBase, {
    title:{text:"Doublet score / cell  |  by sample", font:{size:14}, x:0, xanchor:"left"},
    showlegend:false, violinmode:"group",
    yaxis:{title:"doublet.score", range:[0,1]},
    xaxis:{type:"category", categoryorder:"array", categoryarray:order}
  }), cfg);

  Plotly.newPlot("p4",[{
    type:"scattergl", mode:"markers",
    x:umis, y:score,
    marker:{size:4, opacity:0.7, color:score, colorscale:scoreCols, cmin:0, cmax:1, line:{width:0}},
    hovertemplate:"UMIs=%{x}<br>score=%{y:.3f}<extra></extra>"
  }], Object.assign({}, layoutBase, {
    title:{text:"Doublet score  vs  UMIs", font:{size:14}, x:0, xanchor:"left"},
    xaxis:{title:"UMIs", separatethousands:true},
    yaxis:{title:"doublet.score", range:[0,1]}
  }), cfg);
})();
</script></body></html>'
  )
  writeLines(html, file, useBytes = TRUE)
  invisible(file)
}
