# R/chain_compare.R
# Side-by-side chain plots for lipid classes chosen by the user.

utils::globalVariables(c("panel", "n_lab", "mean_fc", "x", "y", "xf", "yf", "ann", "is_sig"))

#' Compare chain composition between lipid classes, side by side
#'
#' Draws the chain plots of two or more lipid classes as panels of one
#' figure, on the same axes and the same colour scale, so the classes can be
#' compared directly.
#'
#' @param chains_result Output of \code{\link{parse_lipid_chains}}, or an
#'   \code{easyLSEA_result}.
#' @param classes Lipid classes to show, in the order wanted (e.g.
#'   \code{c("Cer", "SM")} or five classes). \code{NULL} shows every class
#'   with enough lipids.
#' @param type \code{"tile"}: chain length (y) by double bonds (x), coloured
#'   by mean log2 fold change. \code{"trend_length"} or \code{"trend_unsat"}:
#'   log2 fold change of each lipid against chain length or double bonds,
#'   with a straight line and the trend test of \code{\link{chain_trends}}.
#' @param level \code{"molecular"}: the structure-aware chain of each class
#'   (sn-2, N-acyl, single chain, or every acyl chain). \code{"species"}: sum
#'   composition, which also covers lipids named only by their sum.
#' @param shared_scales Use the same axes in every panel (default). The
#'   colour scale of tile plots is always shared.
#' @param ncol Number of panel columns (default: all classes in one row up to
#'   five, then wrapped).
#' @param tile_label Text in tile cells: \code{"both"} (lipids and
#'   significant lipids), \code{"n"} or \code{"none"}.
#' @param min_lipids Classes with fewer lipids are dropped with a message.
#' @param fdr_thresh,adj_pval_col,fc_col Threshold and columns used to mark
#'   significant lipids.
#' @param case_lbl,ref_lbl Group labels.
#' @param style A style from \code{\link{lsea_style}}.
#' @return A \code{ggplot}.
#' @details Classes analysed on different chains can be shown together (for
#'   example PC at sn-2 beside Cer at N-acyl); each panel title names the
#'   chain it shows. A class analysed on all its chains (TG, DG) has one
#'   point or tile entry per chain.
#' @examples
#' f <- system.file("extdata", "lipidr_example1.csv", package = "easyLSEA")
#' d <- subset(read.csv(f), Class %in% c("Cer", "SM"))
#' prep <- prepare_lipids(d, lipid_col = "Molecule", verbose = FALSE)
#' ch <- parse_lipid_chains(prep$data, lipid_col = "Molecule")
#' compare_chains(ch, classes = c("Cer", "SM"))
#' \donttest{
#' prep <- prepare_lipids(read.csv(f), lipid_col = "Molecule", verbose = FALSE)
#' ch <- parse_lipid_chains(prep$data, lipid_col = "Molecule")
#' compare_chains(ch, classes = c("PC", "PC O", "PE", "PE O", "PI"),
#'                type = "trend_length", level = "species")
#' }
#' @export
compare_chains <- function(
    chains_result, classes = NULL,
    type = c("tile", "trend_length", "trend_unsat"),
    level = c("molecular", "species"),
    shared_scales = TRUE, ncol = NULL,
    tile_label = c("both", "n", "none"), min_lipids = 3L,
    fdr_thresh = 0.05, adj_pval_col = "adj.P.Val", fc_col = "logFC",
    case_lbl = "Case", ref_lbl = "Reference", style = NULL
) {
  type <- match.arg(type); level <- match.arg(level); tile_label <- match.arg(tile_label)
  if (inherits(chains_result, "easyLSEA_result")) {
    if (missing(case_lbl)) case_lbl <- chains_result$meta$case_lbl
    if (missing(ref_lbl)) ref_lbl <- chains_result$meta$ref_lbl
    if (missing(fdr_thresh)) fdr_thresh <- chains_result$meta$fdr_thresh
    chains_result <- chains_result$chains
  }
  st <- .resolve_style(style %||% lsea_style(base_size = 12))
  df <- if (level == "species") chains_result$species else chains_result$parsed
  if (is.null(df) || !nrow(df))
    stop("No chain data at the ", level, " level.", call. = FALSE)
  # The chain tables hold the fold change chosen in parse_lipid_chains() as
  # "logFC". Its original name is accepted too. Any other column is plotted
  # with trend tests computed on that same column, never with stored ones.
  stored_fc <- attr(chains_result, "columns")$fc %||% "logFC"
  if (!fc_col %in% names(df) && identical(fc_col, stored_fc) && "logFC" %in% names(df))
    fc_col <- "logFC"
  if (!fc_col %in% names(df)) stop("Column ", sQuote(fc_col), " not found.", call. = FALSE)
  if (!is.numeric(df[[fc_col]])) stop("Column ", sQuote(fc_col), " must be numeric.", call. = FALSE)
  stored_ok <- identical(fc_col, "logFC") ||
    ("logFC" %in% names(df) && isTRUE(all.equal(df[[fc_col]], df$logFC)))
  df$.lipid <- if (".lipid_id" %in% names(df)) df$.lipid_id else df[[1L]]
  n_cls <- tapply(df$.lipid, df$LipidClass, function(z) length(unique(z)))
  avail <- names(n_cls)
  if (is.null(classes)) classes <- names(n_cls)[n_cls >= max(min_lipids, 5L)]
  classes <- unique(as.character(classes))
  miss <- setdiff(classes, avail)
  if (length(miss))
    stop("No ", level, "-level chain data for: ", paste(miss, collapse = ", "),
         ". Available classes: ", paste(sort(avail), collapse = ", "),
         if (level == "molecular") ". Lipids named only by sum composition are at level = \"species\"." else ".",
         call. = FALSE)
  few <- classes[n_cls[classes] < min_lipids]
  if (length(few)) {
    message("Dropped (fewer than ", min_lipids, " lipids): ", paste(few, collapse = ", "))
    classes <- setdiff(classes, few)
  }
  if (!length(classes)) stop("No class left to plot.", call. = FALSE)
  df <- df[df$LipidClass %in% classes, , drop = FALSE]
  basis <- c(sn2 = "sn-2", nacyl = "N-acyl", single = "acyl chain",
             long_format = "all acyl chains", total = "sum composition")
  ct <- tapply(df$chain_type, df$LipidClass, `[`, 1L)
  lab <- stats::setNames(paste0(classes, "\n", basis[ct[classes]], ", n = ", n_cls[classes]), classes)
  df$panel <- factor(lab[df$LipidClass], levels = lab[classes])
  df$x_cs <- df$analysis_chain_cs; df$y_cl <- df$analysis_chain_cl
  # The adjusted p-value is found by its name in the chain tables or by the
  # name it had in the original data; a chosen column that is absent is an error
  adj_lbl <- adj_pval_col
  adj_pval_col <- .chain_col(chains_result, df, adj_pval_col, "adj_pval", "adj.P.Val",
                             "adj_pval_col")
  has_sig <- !is.null(adj_pval_col)
  df$is_sig <- if (has_sig) !is.na(df[[adj_pval_col]]) & df[[adj_pval_col]] < fdr_thresh else FALSE
  cmp <- paste0(case_lbl, " vs ", ref_lbl)
  ncol <- ncol %||% min(length(classes), 5L)
  scales <- if (shared_scales) "fixed" else "free"
  what <- if (level == "species") "Total" else "Chain"

  if (type == "tile") {
    key <- paste(df$panel, df$y_cl, df$x_cs, sep = "\r")
    agg <- do.call(rbind, lapply(split(df, key), function(s) data.frame(
      panel = s$panel[1L], y = s$y_cl[1L], x = s$x_cs[1L],
      mean_fc = mean(s[[fc_col]], na.rm = TRUE),
      n = length(unique(s$.lipid)), n_sig = length(unique(s$.lipid[s$is_sig])),
      stringsAsFactors = FALSE)))
    agg$n_lab <- switch(tile_label, none = "", n = as.character(agg$n),
                        both = if (has_sig) ifelse(agg$n_sig > 0, paste0(agg$n, " (", agg$n_sig, "*)"), as.character(agg$n))
                               else as.character(agg$n))
    lim <- max(abs(agg$mean_fc), na.rm = TRUE)
    agg$xf <- factor(agg$x, levels = sort(unique(agg$x)))
    agg$yf <- factor(agg$y, levels = sort(unique(agg$y)))
    p <- ggplot2::ggplot(agg, ggplot2::aes(xf, yf, fill = mean_fc)) +
      ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
      ggplot2::geom_text(ggplot2::aes(label = n_lab), size = st$base_size / 4.5,
                         family = st$font_family, colour = "grey15") +
      ggplot2::scale_fill_gradient2(low = st$low, mid = "white", high = st$high, midpoint = 0,
                                    limits = c(-lim, lim), name = "mean\nlog2FC") +
      ggplot2::facet_wrap(~panel, ncol = ncol, scales = scales) +
      ggplot2::labs(
        title = paste0("Chain composition by lipid class"),
        subtitle = paste0(cmp, "  |  colour: mean log2FC over chain appearances, one scale for all panels",
                          "  |  cell text: lipids",
                          if (has_sig && tile_label == "both") paste0(" (* ", adj_lbl, " < ", fdr_thresh, ")") else ""),
        x = paste0(what, " unsaturation (double bonds)"),
        y = paste0(what, " length (carbons)"))
  } else {
    axis <- if (type == "trend_length") "length" else "unsaturation"
    df$x <- if (axis == "length") df$y_cl else df$x_cs
    df$y <- df[[fc_col]]
    tr <- if (stored_ok) chains_result$trends else NULL
    if (is.null(tr) || !nrow(tr))
      tr <- tryCatch(chain_trends(chains_result, fc_col = fc_col,
                                  n_perm = .trend_settings(chains_result)$n_perm,
                                  seed = .trend_settings(chains_result)$seed, verbose = FALSE),
                     error = function(e) {
                       warning("Chain trend tests failed: ", conditionMessage(e), call. = FALSE)
                       data.frame()
                     })
    ann <- data.frame(panel = factor(lab[classes], levels = lab[classes]), ann = "trend not tested",
                      stringsAsFactors = FALSE)
    if (nrow(tr)) {
      tr <- tr[tr$level == level & tr$axis == axis, , drop = FALSE]
      m <- match(classes, tr$LipidClass)
      ann$ann <- ifelse(is.na(m), "trend not tested (too few lipids or positions)",
                        sprintf("rho = %+.2f, FDR = %s", tr$spearman_rho[m],
                                formatC(tr$FDR[m], digits = 2, format = "g")))
    }
    p <- ggplot2::ggplot(df, ggplot2::aes(x, y)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
      ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = st$curve,
                           fill = "grey80", linewidth = 0.8) +
      ggplot2::geom_point(ggplot2::aes(colour = is_sig), size = 1.8, alpha = 0.8,
                          position = ggplot2::position_jitter(width = 0.12, height = 0, seed = 1L)) +
      ggplot2::scale_colour_manual(values = c(`TRUE` = st$sig_point, `FALSE` = st$ns_point),
                                   labels = c(`TRUE` = paste0(adj_lbl, " < ", fdr_thresh),
                                              `FALSE` = "not significant"),
                                   name = "Lipid", drop = FALSE) +
      ggplot2::geom_text(data = ann, ggplot2::aes(x = -Inf, y = Inf, label = ann), hjust = -0.05,
                         vjust = 1.5, size = st$base_size / 3.8, family = st$font_family,
                         inherit.aes = FALSE) +
      ggplot2::scale_x_continuous(breaks = function(l) {
        b <- seq(floor(l[1]), ceiling(l[2]))
        if (length(b) > 9L) b[b %% 2 == 0] else b
      }) +
      ggplot2::facet_wrap(~panel, ncol = ncol, scales = scales) +
      ggplot2::labs(
        title = paste0("log2 fold change by chain ", axis, ", by lipid class"),
        subtitle = paste0(cmp, "  |  line: linear fit  |  rho and FDR: lipid-level permutation test"),
        x = if (axis == "length") paste0(what, " length (carbons)") else paste0(what, " unsaturation (double bonds)"),
        y = "log2 fold change")
    if (!has_sig) p <- p + ggplot2::guides(colour = "none")
  }
  p <- p + .theme_chain(st) +
    ggplot2::theme(strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
                   strip.text = ggplot2::element_text(colour = "grey10", face = "bold"),
                   legend.position = if (type == "tile") "right" else "bottom")
  attr(p, "n_sets") <- length(classes)
  .finish_plot(p, st)
}
