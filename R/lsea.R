# R/lsea.R
# Plots for lipid set enrichment results (0.3.0).

utils::globalVariables(c(".data", "label", "sig_label", "n_lip_pos", "w",
                         "y_lbl", "Group", "N_group", "DirectionalScore", "NES",
                         "fill_val", "effect", "sig_lab", "conc"))

.level_key <- function(lvl) {
  k <- c(LipidClass = "01_Class", LipidCategory_LMAPS = "02_LMAPS",
         LipidCategory_functional = "03_Functional")
  if (lvl %in% names(k)) k[[lvl]] else lvl
}
.level_name <- function(lvl) {
  k <- c(LipidClass = "lipid class", LipidCategory_LMAPS = "LIPID MAPS category",
         LipidCategory_functional = "functional category")
  if (lvl %in% names(k)) k[[lvl]] else lvl
}
.fmt_p <- function(p) ifelse(is.na(p), "NA", formatC(p, format = "e", digits = 1))

#' Effect column and label for an engine
#' @noRd
.engine_effect <- function(df, engine) {
  switch(engine,
    ks     = list(x = df$DirectionalScore, lab = "Hedges' g of log2FC (set vs other lipids)",
                  fdr = df$FDR_KS, name = "KS"),
    fgsea  = list(x = df$NES, lab = "Normalized enrichment score (NES)",
                  fdr = df$FDR_fgsea, name = "fgsea"),
    camera = list(x = ifelse(df$Direction_camera == "Up", 1, -1) * -log10(df$camera_pval),
                  lab = "Signed -log10(p), camera", fdr = df$FDR_camera, name = "camera"))
}

#' Generate LSEA enrichment plots
#'
#' Bubble plots (primary engine, each engine, or both engines combined),
#' an effect barplot and running-sum (enrichment) plots. Significance is
#' always the primary engine's FDR unless the plot is engine-specific, and is
#' shown by filled (significant) versus open (not significant) symbols.
#'
#' @param lsea_result Output of \code{\link{run_lsea}} (or the \code{$lsea}
#'   element of an \code{easyLSEA} result).
#' @param which Plots to build: \code{"bubble"} (primary engine),
#'   \code{"bubble_ks"}, \code{"bubble_fgsea"}, \code{"bubble_combined"}
#'   (primary effect, concordance as shape), \code{"barplot"},
#'   \code{"running_sum"}.
#' @param fdr_thresh FDR threshold; default: the one used by \code{run_lsea}.
#' @param case_lbl,ref_lbl Group labels.
#' @param bubble_label Statistics printed beside bubbles: any of
#'   \code{"FDR"}, \code{"DS"}, \code{"NES"}, \code{"n"}.
#' @param running_sum_sets Sets (\code{"Level::Group"} or group names of the
#'   first level) for running-sum plots. Default: significant sets of the
#'   first level, at most 12.
#' @param publication Logical. Drop subtitles and captions (their content is
#'   available from \code{\link{figure_legend}}).
#' @param base_size Base font size (shortcut for \code{lsea_style(base_size = )}).
#' @param style A style from \code{\link{lsea_style}}: colours, font, labels, legend.
#' @return Named list of \code{ggplot} objects.
#' @importFrom ggplot2 ggplot aes geom_point geom_col geom_hline labs theme_bw theme element_text element_blank
#' @export
plot_lsea <- function(
    lsea_result,
    which        = c("bubble", "bubble_ks", "bubble_fgsea", "bubble_combined",
                     "barplot", "running_sum"),
    fdr_thresh   = NULL,
    case_lbl     = NULL,
    ref_lbl      = NULL,
    bubble_label = c("FDR", "DS", "NES", "n"),
    running_sum_sets = NULL,
    publication  = FALSE,
    base_size    = NULL,
    style        = NULL
) {
  st <- .resolve_style(style, base_size)
  which <- match.arg(which, several.ok = TRUE)
  bubble_label <- match.arg(bubble_label, several.ok = TRUE)
  pr <- lsea_result$params
  fdr_thresh <- fdr_thresh %||% pr$fdr_thresh %||% 0.05
  case_lbl <- case_lbl %||% pr$case_lbl %||% "Case"
  ref_lbl  <- ref_lbl  %||% pr$ref_lbl  %||% "Reference"
  cmb <- lsea_result$combined
  if (is.null(cmb) || !nrow(cmb)) return(list())
  prim <- pr$primary_engine %||% cmb$Primary_engine[[1L]]
  indep <- prim != "camera"
  cmp <- paste0(case_lbl, " vs ", ref_lbl)
  plots <- list()
  # Sets whose effect cannot be drawn (for example Hedges' g without any
  # spread of the fold changes) are left out and named in a warning
  not_shown <- character()
  on.exit(if (length(not_shown))
    warning("Not shown, no estimable effect: ", paste(not_shown, collapse = ", "),
            ". See the result table.", call. = FALSE), add = TRUE)

  bubble <- function(df, engine, lvl, sig, title) {
    ef <- .engine_effect(df, engine)
    df$effect <- ef$x; df$sig <- sig; df$fdr <- ef$fdr
    not_shown <<- union(not_shown, as.character(df$Group[is.na(df$effect)]))
    df <- df[!is.na(df$effect), , drop = FALSE]
    if (!nrow(df)) return(NULL)
    df <- df[order(df$effect), ]
    df$Group <- factor(df$Group, levels = df$Group)
    df$fill_val <- as.numeric(ifelse(df$sig, df$effect, NA_real_))
    bits <- function(i) {
      b <- character()
      if ("FDR" %in% bubble_label) b <- c(b, paste0("FDR=", .fmt_p(df$fdr[i])))
      if ("DS" %in% bubble_label && engine == "ks") b <- c(b, sprintf("g=%+.2f", df$effect[i]))
      if ("NES" %in% bubble_label && engine == "fgsea") b <- c(b, sprintf("NES=%+.2f", df$effect[i]))
      if ("n" %in% bubble_label) b <- c(b, paste0("n=", df$Size[i]))
      paste(b, collapse = "  ")
    }
    df$label <- vapply(seq_len(nrow(df)), bits, character(1L))
    lim <- max(abs(df$effect), na.rm = TRUE)
    rng <- diff(range(c(0, df$effect)))
    p <- ggplot2::ggplot(df, ggplot2::aes(x = effect, y = Group)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
      ggplot2::geom_point(ggplot2::aes(size = Size, fill = fill_val,
                                       colour = ifelse(sig, "sig", "ns")),
                          shape = 21, stroke = 0.7) +
      ggplot2::geom_text(ggplot2::aes(label = label), hjust = 0, nudge_x = 0.06 * max(rng, 0.5),
                         size = st$base_size / 3.6, family = st$font_family, colour = "grey20") +
      ggplot2::scale_fill_gradient2(low = st$low, mid = st$mid, high = st$high,
                                    midpoint = 0, limits = c(-lim, lim), na.value = "white",
                                    name = "Effect") +
      ggplot2::scale_colour_manual(values = c(sig = "black", ns = "grey55"),
                                   labels = c(sig = paste0("FDR < ", fdr_thresh),
                                              ns = "not significant"),
                                   name = paste0(ef$name, " FDR")) +
      ggplot2::scale_size_continuous(range = c(2.5, 10), name = "Lipids",
                                     breaks = function(l) unique(round(pretty(l, n = 3)))) +
      ggplot2::guides(
        fill = ggplot2::guide_colourbar(order = 1, barheight = ggplot2::unit(16, "mm"),
                                        barwidth = ggplot2::unit(4, "mm")),
        colour = ggplot2::guide_legend(order = 2, override.aes = list(size = 3)),
        size = ggplot2::guide_legend(order = 3)) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.08, 0.9))) +
      ggplot2::coord_cartesian(clip = "off") +
      ggplot2::labs(title = title, x = ef$lab, y = NULL,
                    subtitle = if (!publication) paste0(cmp, " \u00b7 ", .level_name(lvl),
                      " \u00b7 filled = FDR < ", fdr_thresh, " (", ef$name, ", BH)",
                      if (engine != "camera") " \u00b7 exploratory: assumes independent lipids" else "")) +
      .theme_pub(st) +
      ggplot2::theme(legend.spacing.y = ggplot2::unit(1, "mm"),
                     legend.key.height = ggplot2::unit(4.5, "mm"),
                     legend.margin = ggplot2::margin(1, 1, 1, 1))
    attr(p, "n_sets") <- nrow(df)
    p
  }

  for (lvl in unique(cmb$Level)) {
    d <- cmb[cmb$Level == lvl, , drop = FALSE]; k <- .level_key(lvl)
    if ("bubble" %in% which)
      plots[[paste0("bubble_", k)]] <- bubble(d, prim, lvl, d$Significant,
        paste0("Lipid set enrichment (", prim, ", primary) \u00b7 ", k))
    if ("bubble_ks" %in% which && "FDR_KS" %in% names(d))
      plots[[paste0("bubble_ks_", k)]] <- bubble(d, "ks", lvl,
        !is.na(d$FDR_KS) & d$FDR_KS < fdr_thresh, paste0("KS test \u00b7 ", k,
        if (prim != "ks") " (sensitivity analysis)" else ""))
    if ("bubble_fgsea" %in% which && "FDR_fgsea" %in% names(d))
      plots[[paste0("bubble_fgsea_", k)]] <- bubble(d, "fgsea", lvl,
        !is.na(d$FDR_fgsea) & d$FDR_fgsea < fdr_thresh, paste0("fgsea \u00b7 ", k,
        if (prim != "fgsea") " (sensitivity analysis)" else ""))
    if ("bubble_combined" %in% which && "Concordance" %in% names(d)) {
      ef <- .engine_effect(d, prim); d$effect <- ef$x
      d <- d[order(d$effect), ]; d$Group <- factor(d$Group, levels = d$Group)
      d$conc <- factor(d$Concordance, levels = names(st$concordance))
      plots[[paste0("bubble_combined_", k)]] <-
        ggplot2::ggplot(d, ggplot2::aes(effect, Group)) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
        ggplot2::geom_point(ggplot2::aes(size = Size, shape = conc, fill = conc),
                            colour = "black", stroke = 0.6) +
        ggplot2::scale_shape_manual(values = c(Both = 21, `fgsea only` = 24,
                                               `KS only` = 22, Neither = 21),
                                    drop = FALSE, name = paste0("Significant\n(FDR < ", fdr_thresh, ")")) +
        ggplot2::scale_fill_manual(values = c(st$concordance[1:3], Neither = "white"),
                                   drop = FALSE, name = paste0("Significant\n(FDR < ", fdr_thresh, ")")) +
        ggplot2::scale_size_continuous(range = c(2.5, 9), name = "Lipids") +
        ggplot2::labs(title = paste0("KS and fgsea concordance \u00b7 ", k), x = ef$lab, y = NULL,
                      subtitle = if (!publication) paste0(cmp, " \u00b7 significance in the primary engine (",
                                                          prim, ") decides the result")) +
        .theme_pub(st)
    }
    if ("barplot" %in% which) {
      ef <- .engine_effect(d, prim); d$effect <- ef$x
      not_shown <- union(not_shown, as.character(d$Group[is.na(d$effect)]))
      d <- d[!is.na(d$effect), ]; d <- d[order(d$effect), ]
      d$Group <- factor(d$Group, levels = d$Group)
      # The fill follows the direction in the result table, so the figure
      # and the table cannot disagree. A set can be significant without a
      # direction (KS: the distributions differ, the means do not): it gets
      # a colour of its own and is not shown as "up" in either group.
      up_case <- paste0("up in ", case_lbl); up_ref <- paste0("up in ", ref_lbl)
      no_dir <- "significant, no difference in mean log2FC"
      dir_tab <- as.character(d$Direction)
      d$sig_lab <- ifelse(!d$Significant, "not significant",
                   ifelse(dir_tab %in% c(up_case, up_ref), dir_tab, no_dir))
      pal <- stats::setNames(c(st$high, st$low, "grey45", "grey80"),
                             c(up_case, up_ref, no_dir, "not significant"))
      pal <- pal[names(pal) %in% c(up_case, up_ref, "not significant", unique(d$sig_lab))]
      d$sig_lab <- factor(d$sig_lab, levels = names(pal))
      plots[[paste0("barplot_", k)]] <- ggplot2::ggplot(d, ggplot2::aes(effect, Group, fill = sig_lab)) +
        ggplot2::geom_col(colour = "grey30", linewidth = 0.2, width = 0.7) +
        ggplot2::geom_vline(xintercept = 0, colour = "grey30") +
        ggplot2::scale_fill_manual(values = pal, name = paste0(prim, " FDR < ", fdr_thresh),
                                   drop = FALSE) +
        ggplot2::labs(title = paste0("Lipid set enrichment \u00b7 ", k), x = ef$lab, y = NULL,
                      subtitle = if (!publication) cmp) +
        .theme_pub(st)
    }
  }

  if ("running_sum" %in% which && !is.null(lsea_result$ranks) &&
      requireNamespace("fgsea", quietly = TRUE)) {
    lv1 <- names(lsea_result$sets)[[1L]]
    sel <- running_sum_sets
    if (is.null(sel)) {
      s1 <- cmb[cmb$Level == lv1 & cmb$Significant, ]
      sel <- paste0(lv1, "::", utils::head(s1$Group[order(s1$P_primary)], 12L))
    }
    sel <- ifelse(grepl("::", sel, fixed = TRUE), sel, paste0(lv1, "::", sel))
    for (s in sel) {
      lv <- sub("::.*$", "", s); g <- sub("^.*?::", "", s)
      members <- lsea_result$sets[[lv]][[g]]
      if (is.null(members)) next
      row <- cmb[cmb$Level == lv & cmb$Group == g, ]
      ann <- paste0("n = ", row$Size,
                    if (!is.null(row$NES) && !is.na(row$NES[1])) sprintf(" \u00b7 NES = %+.2f", row$NES) else "",
                    " \u00b7 ", prim, " FDR = ", .fmt_p(row$FDR_primary))
      p <- fgsea::plotEnrichment(members, lsea_result$ranks) +
        ggplot2::labs(title = paste0(g, " (", .level_name(lv), ")"),
                      subtitle = if (!publication) paste0(cmp, " \u00b7 ", ann) else ann,
                      x = paste0("Rank (", pr$rank_metric %||% "rank metric", ", high = up in ", case_lbl, ")"),
                      y = "Running enrichment score") +
        .theme_pub(st)
      plots[[paste0("running_sum_", .level_key(lv), "_", make.names(g))]] <- p
    }
  }
  lapply(plots, .finish_plot, st = st)
}

#' Distribution of log2 fold changes per lipid set
#'
#' One box per set, ordered by median log2FC, with every lipid as a point.
#' A thick black border marks sets significant in the primary engine; point
#' colour shows KS/fgsea concordance when both engines ran.
#'
#' @param data The analysed lipid table (\code{prepare_lipids(...)$data} or
#'   \code{result$input$data}).
#' @param lsea_result Output of \code{\link{run_lsea}}.
#' @param group_col Level to plot (e.g. \code{"LipidClass"}).
#' @param fc_col Log2 fold-change column. Default: the column the
#'   enrichment in \code{lsea_result} was run on, otherwise \code{"logFC"}.
#' @param case_lbl,ref_lbl Group labels (default: from \code{lsea_result}).
#' @param fdr_thresh FDR threshold (default: from \code{lsea_result}).
#' @param min_n Minimum set size shown (default: \code{min_n} of the run).
#' @param sig_only Show significant sets only.
#' @param label_angle Angle of the FDR labels (0 or 90).
#' @param publication Drop subtitle and caption.
#' @param base_size Base font size (shortcut for \code{lsea_style(base_size = )}).
#' @param style A style from \code{\link{lsea_style}}: colours, font, labels, legend.
#' @return A \code{ggplot} object, or \code{NULL}.
#' @importFrom ggplot2 ggplot aes geom_hline geom_boxplot geom_jitter geom_label scale_color_manual coord_cartesian labs theme_bw theme element_text element_blank unit
#' @importFrom stats median IQR quantile
#' @importFrom grDevices adjustcolor
#' @export
plot_distribution <- function(
    data, lsea_result, group_col, fc_col = "logFC",
    case_lbl = NULL, ref_lbl = NULL, fdr_thresh = NULL, min_n = NULL,
    sig_only = FALSE, label_angle = 0, publication = FALSE, base_size = NULL,
    style = NULL
) {
  st <- .resolve_style(style, base_size)
  pr <- lsea_result$params
  # The fold change is the one the enrichment was run on unless given here
  if (missing(fc_col) && !is.null(pr$fc_col)) fc_col <- pr$fc_col
  if (inherits(data, "easyLSEA_prepared")) data <- data$data
  if (!fc_col %in% names(data))
    stop("Column ", sQuote(fc_col), " (fc_col) not found in 'data'.", call. = FALSE)
  fdr_thresh <- fdr_thresh %||% pr$fdr_thresh %||% 0.05
  case_lbl <- case_lbl %||% pr$case_lbl %||% "Case"
  ref_lbl  <- ref_lbl %||% pr$ref_lbl %||% "Reference"
  min_n    <- min_n %||% pr$min_n %||% 5L
  cmb <- lsea_result$combined
  if (is.null(cmb)) return(NULL)
  meta <- cmb[cmb$Level == group_col & cmb$Size >= min_n, , drop = FALSE]
  if (!nrow(meta)) return(NULL)
  prim <- meta$Primary_engine[[1L]]
  has_conc <- "Concordance" %in% names(meta)

  pdf_ <- data[!is.na(data[[fc_col]]) & !is.na(data[[group_col]]), , drop = FALSE]
  pdf_$Group <- as.character(pdf_[[group_col]])
  pdf_ <- pdf_[pdf_$Group %in% meta$Group, , drop = FALSE]
  pdf_$Significant <- meta$Significant[match(pdf_$Group, meta$Group)]
  pdf_$conc <- if (has_conc) meta$Concordance[match(pdf_$Group, meta$Group)] else
    ifelse(pdf_$Significant, "Significant", "Not significant")
  if (sig_only) pdf_ <- pdf_[pdf_$Significant, , drop = FALSE]
  if (!nrow(pdf_)) return(NULL)

  med <- tapply(pdf_[[fc_col]], pdf_$Group, stats::median)
  set_order <- names(sort(med))
  pdf_$Group <- factor(pdf_$Group, levels = set_order)
  yr <- range(pdf_[[fc_col]]); span <- diff(yr)
  lab <- meta[meta$Significant & meta$Group %in% set_order, , drop = FALSE]
  if (nrow(lab)) {
    ef <- .engine_effect(lab, prim)
    lab$label <- paste0("FDR=", .fmt_p(lab$FDR_primary),
                        if (prim == "fgsea") sprintf("\nNES=%+.2f", ef$x) else
                        if (prim == "ks") sprintf("\ng=%+.2f", ef$x) else "")
    lab$Group <- factor(lab$Group, levels = set_order)
    lab$y_lbl <- yr[2] + span * 0.08
  }
  pal <- if (has_conc) st$concordance else
    c(Significant = unname(st$concordance[["Both"]]), `Not significant` = unname(st$concordance[["Neither"]]))
  p <- ggplot2::ggplot(pdf_, ggplot2::aes(Group, .data[[fc_col]])) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.4) +
    ggplot2::geom_boxplot(ggplot2::aes(linewidth = Significant, colour = Significant),
                          fill = "white", outlier.shape = NA, width = 0.65) +
    ggplot2::scale_linewidth_manual(values = c(`TRUE` = 1.1, `FALSE` = 0.35), guide = "none") +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey55"), guide = "none") +
    ggnew_points(pdf_, pal) +
    ggplot2::scale_x_discrete(limits = set_order) +
    ggplot2::coord_cartesian(ylim = c(yr[1] - span * 0.05, yr[2] + span * 0.4), clip = "off") +
    ggplot2::labs(title = paste0(case_lbl, " vs ", ref_lbl, " \u00b7 ", .level_name(group_col)),
                  x = NULL, y = paste0("log2 fold change (", case_lbl, " vs ", ref_lbl, ")"),
                  subtitle = if (!publication) paste0("Sets ordered by median; thick black border = ",
                                                      prim, " FDR < ", fdr_thresh),
                  caption = if (!publication && has_conc)
                    "Point colour: significance in KS and fgsea (Both, fgsea only, KS only, Neither)" else NULL) +
    .theme_pub(st) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1),
                   legend.position = "bottom")
  if (nrow(lab))
    # The border width of a label is 'linewidth' from ggplot2 4.0.0 and
    # 'label.size' before; the other name gives a warning in each version
    p <- p + do.call(ggplot2::geom_label, c(list(
      data = lab, mapping = ggplot2::aes(x = Group, y = y_lbl, label = label),
      inherit.aes = FALSE, angle = label_angle, vjust = 0,
      hjust = if (label_angle == 90) 0 else 0.5,
      size = st$base_size / 4.2, family = st$font_family, fill = "white"),
      if (utils::packageVersion("ggplot2") >= "4.0.0") list(linewidth = 0.15)
      else list(label.size = 0.15)))
  attr(p, "n_sets") <- length(set_order)
  attr(p, "sig_only") <- sig_only
  .finish_plot(p, st)
}

#' Jittered points layer with a colour scale (separate scale from the boxes)
#' @noRd
ggnew_points <- function(df, pal) {
  list(
    ggplot2::geom_jitter(data = df, ggplot2::aes(fill = conc), shape = 21, colour = "grey20",
                         stroke = 0.15, size = 1.3, alpha = 0.8,
                         position = ggplot2::position_jitter(width = 0.18, height = 0, seed = 1L)),
    ggplot2::scale_fill_manual(values = pal, name = NULL, drop = TRUE))
}
