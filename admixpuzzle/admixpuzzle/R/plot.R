#' Colors for ADMIXTURE components
#'
#' The first six are the colors used in Figure 2 (assigned to V1..V6 in Q
#' file column order); more color-blind-friendly colors follow for K > 6.
#'
#' @param k Number of components.
#' @return A named character vector (`V1..Vk`).
#' @export
admix_colors <- function(k) {
  pal <- c("#CC79A7", "#882255", "#F0E442", "#009E73", "#E69F00", "#56B4E9",
           "#0072B2", "#D55E00", "#999999", "#44AA99", "#332288", "#AA4499",
           "#117733", "#DDCC77", "#661100", "#88CCEE")
  if (k > length(pal)) {
    pal <- c(pal, grDevices::hcl.colors(k - length(pal), "Dark 3"))
  }
  stats::setNames(pal[seq_len(k)], paste0("V", seq_len(k)))
}

#' Compute the plot layout shared by the static and HTML figures
#'
#' @param x An `admix_data` object from [read_admixture()].
#' @param pop_order Order of the population lines under the bars, top to
#'   bottom. `NULL` orders populations by the median position of their samples.
#'   Populations present in the data but missing here are added at the end.
#' @return A list with `ord` (row order of samples), `comp_order`,
#'   `background`, `samples` (in plot order, with `pos`), `Q` (in plot
#'   order) and `pops` (one row per population: `population`, `x_start`,
#'   `x_end`, `level`).
#' @export
admixture_layout <- function(x, pop_order = NULL) {
  stopifnot(inherits(x, "admix_data"))
  co <- order_components(x$Q)
  ord <- order_samples(x$Q, co$order, co$background)

  samples <- x$samples[ord, , drop = FALSE]
  samples$pos <- seq_len(nrow(samples))
  rownames(samples) <- NULL
  Q <- x$Q[ord, , drop = FALSE]

  present <- unique(samples$population)
  if (is.null(pop_order)) {
    med <- tapply(samples$pos, samples$population, stats::median)
    pop_order <- names(sort(med))
  } else {
    pop_order <- c(intersect(pop_order, present),
                 setdiff(present, pop_order))
  }

  pops <- data.frame(
    population = pop_order,
    x_start = vapply(pop_order, function(r) min(samples$pos[samples$population == r]), numeric(1)),
    x_end = vapply(pop_order, function(r) max(samples$pos[samples$population == r]), numeric(1)),
    level = seq_along(pop_order),
    stringsAsFactors = FALSE
  )
  rownames(pops) <- NULL

  list(ord = ord, comp_order = co$order, background = co$background,
       samples = samples, Q = Q, pops = pops, k = x$k)
}

#' Draw the ordered ADMIXTURE bar plot (Figure 2c style)
#'
#' @param x An `admix_data` object, or a layout from [admixture_layout()].
#' @param colors Component colors, named `V1..Vk` or in Q column order.
#'   Defaults to [admix_colors()].
#' @param pop_order See [admixture_layout()].
#' @param spacing Vertical distance between population lines (bar height = 1).
#' @param label_size Text size of population labels.
#' @return A ggplot object.
#' @export
plot_admixture <- function(x, colors = NULL, pop_order = NULL,
                           spacing = 0.2, label_size = 5) {
  lay <- if (inherits(x, "admix_data")) admixture_layout(x, pop_order) else x
  k <- ncol(lay$Q)
  n <- nrow(lay$Q)
  comps <- colnames(lay$Q)
  colors <- resolve_colors(colors, comps)

  bars <- data.frame(
    pos = rep(seq_len(n), times = k),
    Cluster = factor(rep(comps, each = n), levels = comps),
    Proportion = as.vector(lay$Q)
  )

  reg <- lay$pops
  reg$y <- -reg$level * spacing
  ticks <- data.frame(pos = lay$samples$pos,
                      y = reg$y[match(lay$samples$population, reg$population)])
  label_offset <- max(1, n * 0.005)

  p <- ggplot2::ggplot(bars, ggplot2::aes(x = .data$pos, y = .data$Proportion,
                                          fill = .data$Cluster)) +
    ggplot2::geom_col(width = 1) +
    ggplot2::geom_segment(
      data = reg, inherit.aes = FALSE,
      ggplot2::aes(x = .data$x_start, xend = .data$x_end, y = .data$y, yend = .data$y),
      color = "gray", linewidth = 0.8) +
    ggplot2::geom_segment(
      data = ticks, inherit.aes = FALSE,
      ggplot2::aes(x = .data$pos, xend = .data$pos, y = .data$y - 0.05, yend = .data$y + 0.05),
      color = "black", linewidth = 0.6) +
    ggplot2::geom_text(
      data = reg, inherit.aes = FALSE,
      ggplot2::aes(x = .data$x_start - label_offset, y = .data$y, label = .data$population),
      color = "black", size = label_size, hjust = 1, vjust = 0.5) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.1, 0.1)),
      limits = c(min(reg$y) - 0.5, 1.5)) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::scale_fill_manual(values = colors, guide = "none") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(1, 5, 1, 50),
      text = ggplot2::element_text(size = 18),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA)
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::annotate("text", x = 0, y = 0.5, label = paste0("k=", k),
                      size = 5, color = "black", hjust = 1.5)
  p
}

#' Write an interactive HTML version of the ADMIXTURE plot
#'
#' Hovering over a bar, or over a sample's tick below the bars, shows the
#' sample's IID, FID, population and ancestry proportions. Zoom buttons
#' (or the -, + and 0 keys) zoom out, zoom in and fit all samples in the
#' window; left/right arrow keys step one sample at a time.
#'
#' @inheritParams plot_admixture
#' @param file Output `.html` path.
#' @param title Page (browser tab) title.
#' @param min_bar_px Starting width in pixels of each sample's bar. Use 0
#'   to open zoomed out so all samples fit the window.
#' @return `file`, invisibly.
#' @export
admixture_html <- function(x, file, colors = NULL, pop_order = NULL,
                           title = NULL, min_bar_px = 2) {
  lay <- if (inherits(x, "admix_data")) admixture_layout(x, pop_order) else x
  comps <- colnames(lay$Q)
  colors <- resolve_colors(colors, comps)
  if (is.null(title)) title <- sprintf("ADMIXTURE, K = %d", ncol(lay$Q))

  payload <- list(
    k = ncol(lay$Q),
    comps = comps,
    colors = unname(colors[comps]),
    background = lay$background,
    id = lay$samples$id,
    fid = lay$samples$fid,
    iid = lay$samples$iid,
    population = lay$samples$population,
    q = unname(round(lay$Q, 6)),
    pops = lay$pops,
    min_bar_px = min_bar_px
  )
  json <- jsonlite::toJSON(payload, auto_unbox = TRUE, digits = NA,
                           dataframe = "rows", matrix = "rowmajor")
  json <- gsub("</", "<\\/", json, fixed = TRUE)

  tpl_path <- system.file("templates", "admixture.html", package = "admixpuzzle")
  if (!nzchar(tpl_path)) stop("HTML template not found; is admixpuzzle installed?")
  tpl <- paste(readLines(tpl_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  html <- fill(tpl, "{{TITLE}}", html_escape(title))
  html <- fill(html, "{{DATA}}", json)

  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  writeLines(html, file, useBytes = TRUE)
  invisible(file)
}

#' Make the ADMIXTURE figure: PNG/PDF plus interactive HTML
#'
#' @param q_file,k,populations,fam Passed to [read_admixture()].
#' @param out_dir Output directory.
#' @param name File name stem; defaults to `admixture_K<k>`.
#' @param device Image format(s) for the static figure, e.g. `"png"`,
#'   `c("png", "pdf")`.
#' @param width,height,dpi Static figure size (inches) and resolution.
#' @inheritParams plot_admixture
#' @param ... Further arguments to [plot_admixture()].
#' @return A list with the `plot`, the `layout` and the written `files`,
#'   invisibly.
#' @export
admixture_figure <- function(q_file, k, populations, fam = default_fam(q_file),
                             out_dir = ".", pop_order = NULL, colors = NULL,
                             name = paste0("admixture_K", k), device = "png",
                             width = 9, height = 6, dpi = 300, ...) {
  x <- read_admixture(q_file, k, populations = populations, fam = fam)
  lay <- admixture_layout(x, pop_order)
  p <- plot_admixture(lay, colors = colors, ...)

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  files <- character(0)
  for (dev in device) {
    f <- file.path(out_dir, paste0(name, ".", dev))
    ggplot2::ggsave(f, p, width = width, height = height, dpi = dpi)
    files <- c(files, f)
  }
  h <- file.path(out_dir, paste0(name, ".html"))
  admixture_html(lay, h, colors = colors)
  files <- c(files, h)

  message("Wrote: ", paste(files, collapse = ", "))
  invisible(list(plot = p, layout = lay, files = files))
}

# ---- internal helpers -------------------------------------------------------

resolve_colors <- function(colors, comps) {
  if (is.null(colors)) return(admix_colors(length(comps)))
  if (length(colors) < length(comps)) {
    stop(sprintf("Need %d colors, got %d", length(comps), length(colors)))
  }
  if (is.null(names(colors))) names(colors)[seq_along(comps)] <- comps
  if (!all(comps %in% names(colors))) stop("`colors` must be named ", paste(comps, collapse = ", "))
  colors[comps]
}

fill <- function(text, placeholder, value) {
  parts <- strsplit(text, placeholder, fixed = TRUE)[[1]]
  if (length(parts) < 2 && !endsWith(text, placeholder)) {
    stop("Placeholder ", placeholder, " not in template")
  }
  if (endsWith(text, placeholder)) parts <- c(parts, "")
  paste(parts, collapse = value)
}

html_escape <- function(s) {
  s <- gsub("&", "&amp;", s, fixed = TRUE)
  s <- gsub("<", "&lt;", s, fixed = TRUE)
  s <- gsub(">", "&gt;", s, fixed = TRUE)
  gsub("\"", "&quot;", s, fixed = TRUE)
}
