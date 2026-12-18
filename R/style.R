# R/style.R
# One styling system for every easyLSEA plot.

#' Plot style for easyLSEA figures
#'
#' Builds a style that every plot function accepts through its \code{style}
#' argument, so colours, fonts and labels are set in one place. Plots remain
#' ordinary \code{ggplot} objects and can still be modified with \code{+}.
#'
#' @param palette Starting palette: \code{"default"} (blue-red diverging
#'   scale, Okabe-Ito categories), \code{"brand"} (easyLSEA blue
#'   \code{#3499CD} and orange \code{#F7931E}), \code{"purple_green"} or
#'   \code{"grey"} (greyscale-safe). All are colour-blind safe.
#' @param low,mid,high Colours of the diverging scale: lower in the case
#'   group, no change, higher in the case group.
#' @param sig_point,ns_point Colours of significant and non-significant
#'   lipids in chain trend plots.
#' @param curve Colour of the trend curve.
#' @param concordance Named colours for \code{"Both"}, \code{"fgsea only"},
#'   \code{"KS only"} and \code{"Neither"}.
#' @param font_family Font family (e.g. \code{"Arial"}, \code{"Helvetica"},
#'   \code{"serif"}). The font must be available to the graphics device.
#' @param base_size Base font size in points.
#' @param title,subtitle,caption,x_lab,y_lab Text that replaces the plot's
#'   own. \code{NULL} keeps the default; \code{""} removes it. These apply to
#'   every plot the call returns, so use them when building one plot.
#' @param legend_position \code{"right"}, \code{"bottom"}, \code{"top"},
#'   \code{"left"} or \code{"none"}. \code{NULL} keeps each plot's default.
#' @param legend_title Replaces the title of the colour/fill legend.
#' @param grid Show major grid lines.
#' @param wrap_width Subtitles and captions longer than this many characters
#'   are wrapped onto several lines so they are not cut off. \code{Inf} turns
#'   wrapping off.
#' @param theme A complete ggplot2 theme to start from (default
#'   \code{theme_bw}), e.g. \code{ggplot2::theme_classic()}.
#' @return An \code{easyLSEA_style} list.
#' @examples
#' st <- lsea_style(palette = "brand", font_family = "sans", base_size = 12,
#'                  legend_position = "bottom")
#' f <- system.file("extdata", "lipidr_example1.csv", package = "easyLSEA")
#' prep <- prepare_lipids(read.csv(f), lipid_col = "Molecule", verbose = FALSE)
#' res <- run_lsea(prep, engine = "ks", n_perm = 100L, verbose = FALSE)
#' plot_lsea(res, which = "bubble", style = st)[[1]]
#' @export
lsea_style <- function(
    palette = c("default", "brand", "purple_green", "grey"),
    low = NULL, mid = NULL, high = NULL,
    sig_point = NULL, ns_point = NULL, curve = NULL, concordance = NULL,
    font_family = "", base_size = 11,
    title = NULL, subtitle = NULL, caption = NULL, x_lab = NULL, y_lab = NULL,
    legend_position = NULL, legend_title = NULL, grid = TRUE, theme = NULL,
    wrap_width = 95
) {
  palette <- match.arg(palette)
  pal <- switch(palette,
    default      = list(low = "#2166AC", mid = "grey95", high = "#B2182B"),
    brand        = list(low = "#3499CD", mid = "grey96", high = "#F7931E"),
    purple_green = list(low = "#762A83", mid = "grey96", high = "#1B7837"),
    grey         = list(low = "grey75",  mid = "white",  high = "grey15"))
  conc <- c("Both" = "#D55E00", "fgsea only" = "#CC79A7",
            "KS only" = "#0072B2", "Neither" = "grey60")
  if (palette == "grey")
    conc <- c("Both" = "black", "fgsea only" = "grey35", "KS only" = "grey60",
              "Neither" = "grey85")
  if (!is.null(concordance)) {
    bad <- setdiff(names(concordance), names(conc))
    if (length(bad) || is.null(names(concordance)))
      stop("'concordance' must be named with: ", paste(names(conc), collapse = ", "),
           call. = FALSE)
    conc[names(concordance)] <- concordance
  }
  if (!is.numeric(base_size) || base_size < 4)
    stop("'base_size' must be a font size in points.", call. = FALSE)
  if (!is.null(theme) && !inherits(theme, "theme"))
    stop("'theme' must be a ggplot2 theme.", call. = FALSE)
  structure(list(
    palette = palette,
    low = low %||% pal$low, mid = mid %||% pal$mid, high = high %||% pal$high,
    sig_point = sig_point %||% (high %||% pal$high),
    ns_point = ns_point %||% "grey55",
    curve = curve %||% "#2C3E50",
    concordance = conc,
    font_family = font_family, base_size = base_size,
    title = title, subtitle = subtitle, caption = caption,
    x_lab = x_lab, y_lab = y_lab,
    legend_position = legend_position, legend_title = legend_title,
    grid = grid, theme = theme, wrap_width = wrap_width), class = "easyLSEA_style")
}

#' @export
print.easyLSEA_style <- function(x, ...) {
  cat("easyLSEA plot style (palette: ", x$palette, ")\n", sep = "")
  cat("  diverging: ", x$low, " / ", x$mid, " / ", x$high, "\n", sep = "")
  cat("  font: ", if (nzchar(x$font_family)) x$font_family else "device default",
      ", ", x$base_size, " pt\n", sep = "")
  invisible(x)
}

#' Resolve the style argument (NULL, a style, or a base_size shortcut)
#' @noRd
.resolve_style <- function(style = NULL, base_size = NULL) {
  if (is.null(style)) style <- lsea_style()
  if (!inherits(style, "easyLSEA_style"))
    stop("'style' must come from lsea_style().", call. = FALSE)
  if (!is.null(base_size)) style$base_size <- base_size
  style
}

#' Theme shared by every easyLSEA plot
#' @noRd
.theme_pub <- function(st = lsea_style()) {
  if (is.numeric(st)) st <- lsea_style(base_size = st)
  bs <- st$base_size
  base <- if (is.null(st$theme)) ggplot2::theme_bw(base_size = bs, base_family = st$font_family)
  else st$theme + ggplot2::theme(text = ggplot2::element_text(size = bs, family = st$font_family))
  th <- base + ggplot2::theme(
    plot.title       = ggplot2::element_text(face = "bold", size = bs + 1, hjust = 0.5),
    plot.subtitle    = ggplot2::element_text(size = bs - 2, hjust = 0.5, colour = "grey35"),
    plot.caption     = ggplot2::element_text(size = bs - 3, colour = "grey35", hjust = 0),
    axis.text        = ggplot2::element_text(size = max(8, bs - 2), colour = "grey15"),
    panel.grid.minor = ggplot2::element_blank(),
    legend.title     = ggplot2::element_text(size = bs - 2, face = "bold"),
    legend.text      = ggplot2::element_text(size = bs - 3))
  if (!isTRUE(st$grid)) th <- th + ggplot2::theme(panel.grid.major = ggplot2::element_blank())
  th
}

#' Apply label and legend overrides after a plot is built
#' @noRd
.finish_plot <- function(p, st, keep_legend_position = FALSE) {
  if (is.null(p)) return(p)
  at <- attributes(p)[c("n_sets", "sig_only")]
  lab <- list(title = st$title, subtitle = st$subtitle, caption = st$caption,
              x = st$x_lab, y = st$y_lab)
  lab <- lab[!vapply(lab, is.null, logical(1L))]
  lab <- lapply(lab, function(z) if (identical(z, "")) NULL else z)
  if (length(lab)) p <- p + do.call(ggplot2::labs, lab)
  ww <- st$wrap_width %||% 95
  if (is.finite(ww)) for (k in c("subtitle", "caption")) {
    txt <- p$labels[[k]]
    if (is.character(txt) && length(txt) == 1L && nzchar(txt))
      p$labels[[k]] <- paste(unlist(lapply(strsplit(txt, "\n", fixed = TRUE)[[1L]],
        function(l) if (nzchar(l)) strwrap(l, width = ww) else "")), collapse = "\n")
  }
  if (!is.null(st$legend_title))
    p <- p + ggplot2::labs(fill = st$legend_title)
  if (!is.null(st$legend_position))
    p <- p + ggplot2::theme(
      legend.position = st$legend_position,
      legend.box = if (st$legend_position %in% c("bottom", "top")) "vertical" else NULL)
  for (k in names(at)) if (!is.null(at[[k]])) attr(p, k) <- at[[k]]
  p
}
