# R/easyLSEA.R
# Main wrapper: QC -> annotation -> enrichment -> chain analysis -> plots.

#' Lipid Set Enrichment Analysis: full pipeline
#'
#' One call runs quality control (\code{\link{prepare_lipids}}), lipid set
#' enrichment (\code{\link{run_lsea}}) across lipid class, LIPID MAPS
#' category and functional category, and structure-aware fatty acyl chain
#' analysis (\code{\link{parse_lipid_chains}}).
#'
#' Two input modes:
#' \describe{
#'   \item{DE-table mode}{\code{data} is a differential-analysis table (one
#'     row per lipid with log2FC and, ideally, moderated t and p-values).
#'     fgsea is the default primary engine. Results assume independent lipids
#'     and are exploratory; a \code{limma::cameraPR} sensitivity analysis over
#'     fixed inter-lipid correlations is reported when t is available.}
#'   \item{Sample mode}{\code{expr} is a normalized log2 abundance matrix
#'     (lipids x samples) and \code{samples} a sample sheet. limma computes the
#'     differential table and \code{limma::camera}, which estimates the
#'     correlation between lipids of each set, is the default primary engine.}
#' }
#'
#' @inheritParams prepare_lipids
#' @inheritParams run_lsea
#' @param data DE table (DE-table mode), or optional lipid annotations to
#'   merge by \code{lipid_col} in sample mode (e.g. class or ISTD flags).
#' @param run_chains Run the chain analysis.
#' @param structure_sets Also test structure-defined sets
#'   (\code{\link{run_structure_sets}}); needs \code{run_chains = TRUE}.
#' @param min_rank Minimum identification confidence rank for chain analysis.
#' @param group_cols Levels to test (default: class, LIPID MAPS category,
#'   functional category).
#' @param expr Sample mode: numeric matrix or data.frame of log2 abundances,
#'   rows = lipids (row names = lipid names), columns = samples.
#' @param samples Sample mode: data.frame with one row per column of
#'   \code{expr}, in the same order or with a \code{sample_id_col}.
#' @param sample_group_col Column of \code{samples} holding the group; must
#'   contain \code{case_lbl} and \code{ref_lbl}.
#' @param sample_id_col Optional column of \code{samples} matching
#'   \code{colnames(expr)}.
#' @param covariates Optional columns of \code{samples} added to the limma
#'   design (e.g. batch, sex).
#' @param plots Build ggplot2 objects.
#' @param bubble_label Statistics printed beside bubbles.
#' @param style A plot style from \code{\link{lsea_style}}, applied to every
#'   plot (colours, font, legend). Per-plot titles and axis labels are better
#'   set when re-drawing a single plot.
#' @param output \code{"combined"} (an \code{easyLSEA_result}) or
#'   \code{"separate"} (list of \code{lsea} and \code{chains}).
#' @param n_perm,fgsea_nperm See \code{\link{run_lsea}}.
#' @param trend_n_perm,trend_seed Permutations and random seed of the
#'   chain-length and unsaturation trend tests
#'   (\code{\link{chain_trends}}). They are separate from \code{n_perm} and
#'   \code{seed}, which control the permutation p-value of the effect size
#'   and fgsea.
#' @param min_n Minimum set size (default 5). Sets with 3-4 lipids give
#'   unstable p-values.
#'
#' @return An \code{easyLSEA_result}: \code{meta} (resolved parameters,
#'   package versions, input SHA-256, timestamp), \code{qc} (the
#'   \code{prepare_lipids()} log), \code{lsea} (\code{run_lsea()} output),
#'   \code{lipid_table} (one row per lipid, see \code{\link{lipid_table}}),
#'   \code{chains}, \code{plots} and \code{input} (the analysed table).
#'
#' @examples
#' f <- system.file("extdata", "lipidr_example1.csv", package = "easyLSEA")
#' d <- subset(read.csv(f), Class %in% c("LPC", "LPE", "PG"))
#' res <- easyLSEA(d, lipid_col = "Molecule", case_lbl = "HighFat_water",
#'                 ref_lbl = "NormalDiet_water", engine = "ks", n_perm = 50L,
#'                 run_chains = FALSE, structure_sets = FALSE, plots = FALSE,
#'                 verbose = FALSE)
#' res
#'
#' @export
easyLSEA <- function(
    data           = NULL,
    lipid_col      = "LipidName",
    fc_col         = "logFC",
    pval_col       = "P.Value",
    t_col          = "t",
    aveexpr_col    = "AveExpr",
    adj_pval_col   = "adj.P.Val",
    class_col      = NULL,
    istd_col       = NULL,
    case_lbl       = "Case",
    ref_lbl        = "Reference",
    engine         = c("both", "fgsea", "ks"),
    primary_engine = NULL,
    rank_metric    = c("auto", "t", "signed_logp", "pi", "logFC", "pi_value"),
    ks_stat        = c("rank_metric", "logFC"),
    fdr_thresh     = 0.05,
    p_adjust_scope = c("level", "global"),
    annotator      = c("internal", "lipidAnnotator"),
    ether          = c("separate", "merge"),
    dedup          = c("max_abundance", "first", "mean", "none"),
    collapse_identical = TRUE,
    keep_unannotated_in_background = FALSE,
    run_chains     = TRUE,
    structure_sets = TRUE,
    min_rank       = "E",
    group_cols     = NULL,
    min_n          = 5L,
    n_perm         = 2000L,
    fgsea_nperm    = 10000L,
    expr           = NULL,
    samples        = NULL,
    sample_group_col = "Group",
    sample_id_col  = NULL,
    covariates     = NULL,
    camera_sensitivity = c(0, 0.01, 0.05, 0.1),
    plots          = TRUE,
    bubble_label   = c("FDR", "DS", "NES", "n"),
    style          = NULL,
    output         = c("combined", "separate"),
    seed           = 42L,
    verbose        = TRUE,
    trend_n_perm   = 2000L,
    trend_seed     = 42L
) {
  n_perm <- .check_whole(n_perm, "n_perm", min = 1)
  trend_n_perm <- .check_whole(trend_n_perm, "trend_n_perm", min = 1)
  trend_seed <- .check_whole(trend_seed, "trend_seed")
  engine <- match.arg(engine); rank_metric <- match.arg(rank_metric)
  ks_stat <- match.arg(ks_stat); p_adjust_scope <- match.arg(p_adjust_scope)
  annotator <- match.arg(annotator); ether <- match.arg(ether)
  dedup <- match.arg(dedup); output <- match.arg(output)
  bubble_label <- match.arg(bubble_label, several.ok = TRUE)
  params <- mget(names(formals(sys.function())), envir = environment())
  call_time <- Sys.time()

  # -- 0. Sample mode: limma DE table -----------------------------------------------
  camera <- NULL
  sample_mode <- !is.null(expr)
  if (sample_mode) {
    if (dedup == "mean") stop("dedup = 'mean' is not available in sample mode.", call. = FALSE)
    if (verbose) message("[0/4] Sample mode: limma differential analysis...")
    sm <- .limma_de(expr, samples, sample_group_col, sample_id_col, covariates,
                    case_lbl, ref_lbl)
    de <- sm$table; names(de)[1L] <- lipid_col
    if (!is.null(data)) {
      if (!lipid_col %in% names(data))
        stop("Annotation 'data' has no column ", sQuote(lipid_col), ".", call. = FALSE)
      ann <- data[, setdiff(names(data), c(fc_col, pval_col, t_col, aveexpr_col,
                                           adj_pval_col, "B")), drop = FALSE]
      ann <- ann[!duplicated(ann[[lipid_col]]), , drop = FALSE]
      de <- cbind(de, ann[match(de[[lipid_col]], ann[[lipid_col]]),
                          setdiff(names(ann), lipid_col), drop = FALSE])
    }
    data <- de; fc_col <- "logFC"; pval_col <- "P.Value"; t_col <- "t"
    aveexpr_col <- "AveExpr"; adj_pval_col <- "adj.P.Val"
  }
  if (is.null(data)) stop("Provide 'data' (DE table) or 'expr' and 'samples'.", call. = FALSE)

  # -- 1. QC and annotation ----------------------------------------------------------
  if (verbose) message("[1/4] Quality control and annotation...")
  prep <- prepare_lipids(
    data, lipid_col = lipid_col, fc_col = fc_col, pval_col = pval_col,
    t_col = t_col, aveexpr_col = aveexpr_col, adj_pval_col = adj_pval_col,
    class_col = class_col, istd_col = istd_col, annotator = annotator,
    ether = ether, dedup = dedup, collapse_identical = collapse_identical,
    keep_unannotated_in_background = keep_unannotated_in_background,
    verbose = FALSE)
  annotated <- prep$data
  if (sample_mode) {
    y <- sm$y[annotated$.row, , drop = FALSE]
    rownames(y) <- annotated$.lipid_id
    camera <- list(y = y, design = sm$design, contrast = sm$contrast)
  }
  if (is.null(group_cols))
    group_cols <- intersect(c("LipidClass", "LipidCategory_LMAPS",
                              "LipidCategory_functional"), names(annotated))

  # -- 2. Enrichment ------------------------------------------------------------------
  if (verbose) message("[2/4] Lipid set enrichment...")
  lsea_out <- run_lsea(
    annotated, group_cols = group_cols, fc_col = fc_col, pval_col = prep$qc$columns$pval,
    t_col = prep$qc$columns$t, lipid_id_col = ".lipid_id", case_lbl = case_lbl,
    ref_lbl = ref_lbl, engine = engine, primary_engine = primary_engine,
    rank_metric = rank_metric, ks_stat = ks_stat, fdr_thresh = fdr_thresh,
    p_adjust_scope = p_adjust_scope, min_n = min_n, n_perm = n_perm,
    fgsea_nperm = fgsea_nperm, camera = camera,
    camera_sensitivity = camera_sensitivity, seed = seed, verbose = FALSE)

  # -- 3. Chain analysis ---------------------------------------------------------------
  chains_out <- NULL
  if (run_chains) {
    if (verbose) message("[3/4] Chain analysis...")
    chains_out <- tryCatch(
      suppressMessages(parse_lipid_chains(annotated, lipid_col = lipid_col,
                                          class_col = "LipidClass", min_rank = min_rank,
                                          fc_col = prep$qc$columns$fc,
                                          adj_pval_col = prep$qc$columns$adj_pval,
                                          aveexpr_col = prep$qc$columns$aveexpr,
                                          trend_n_perm = trend_n_perm,
                                          trend_seed = trend_seed)),
      error = function(e) {
        warning("Chain analysis failed: ", conditionMessage(e), call. = FALSE); NULL
      })
  }

  # -- 3b. Structure-defined sets -------------------------------------------------------
  structure_out <- NULL
  if (run_chains && structure_sets && !is.null(chains_out)) {
    structure_out <- tryCatch(run_structure_sets(
      annotated, chains = chains_out, lipid_col = lipid_col, min_n = min_n,
      camera = camera, fc_col = fc_col, pval_col = prep$qc$columns$pval,
      t_col = prep$qc$columns$t, case_lbl = case_lbl, ref_lbl = ref_lbl,
      engine = engine, primary_engine = lsea_out$params$primary_engine,
      rank_metric = lsea_out$params$rank_metric, ks_stat = ks_stat,
      fdr_thresh = fdr_thresh, n_perm = n_perm, fgsea_nperm = fgsea_nperm,
      seed = seed),
      error = function(e) {
        warning("Structure-defined sets failed: ", conditionMessage(e), call. = FALSE); NULL
      })
  }

  # -- 4. Plots ------------------------------------------------------------------------
  plot_list <- NULL
  if (plots) {
    if (verbose) message("[4/4] Plots...")
    plot_list <- list(lsea = plot_lsea(lsea_out, bubble_label = bubble_label, style = style))
    for (gcol in names(lsea_out$sets)) {
      k <- .level_key(gcol)
      plot_list$lsea[[paste0("dist_", k)]] <- plot_distribution(
        annotated, lsea_out, gcol, fc_col = fc_col, style = style)
      plot_list$lsea[[paste0("dist_sig_", k)]] <- plot_distribution(
        annotated, lsea_out, gcol, fc_col = fc_col, sig_only = TRUE, style = style)
    }
    plot_list$lsea <- Filter(Negate(is.null), plot_list$lsea)
    if (!is.null(chains_out)) {
      # Smoothing chatter is silenced; notices about the data (abundance
      # weights that could not be used) are passed on to the user
      cp <- function(lv) tryCatch(
        withCallingHandlers(suppressMessages(plot_chains(
          chains_out, case_lbl = case_lbl, ref_lbl = ref_lbl,
          fdr_thresh = fdr_thresh, level = lv, style = style)),
          warning = function(w)
            if (!inherits(w, "easyLSEA_notice")) invokeRestart("muffleWarning")),
        error = function(e) {
          warning("Chain plots (", lv, ") failed: ", conditionMessage(e), call. = FALSE); NULL
        })
      plot_list$chains <- c(if (nrow(chains_out$parsed)) cp("molecular"),
                            if (nrow(chains_out$species)) cp("species"))
    }
    if (!is.null(structure_out) && nrow(structure_out$combined))
      plot_list$structure <- Filter(Negate(is.null), list(
        structure_sets = plot_structure_sets(structure_out, style = style)))
  }

  # -- 5. Result ------------------------------------------------------------------------
  params$data <- NULL; params$expr <- NULL; params$samples <- NULL; params$style <- NULL
  params[c("engine", "rank_metric", "ks_stat", "p_adjust_scope", "annotator",
           "ether", "dedup", "output")] <-
    list(engine, rank_metric, ks_stat, p_adjust_scope, annotator, ether, dedup, output)
  params$primary_engine <- lsea_out$params$primary_engine
  params$rank_metric_used <- lsea_out$params$rank_metric
  params$group_cols <- group_cols
  params$sample_mode <- sample_mode
  result <- structure(list(
    meta = list(
      params = params,
      versions = .versions(),
      input_sha256 = .sha256_df(data),
      date = call_time,
      case_lbl = case_lbl, ref_lbl = ref_lbl,
      engine = engine, primary_engine = lsea_out$params$primary_engine,
      fdr_thresh = fdr_thresh, n_lipids = nrow(data),
      n_analysed = nrow(annotated), group_cols = group_cols,
      levels_tested = names(lsea_out$sets),
      sample_mode = sample_mode,
      design = if (sample_mode) list(n_samples = ncol(sm$y), n_case = sm$n_case,
                                     n_ref = sm$n_ref, covariates = covariates) else NULL),
    qc = prep$qc,
    lsea = lsea_out,
    chains = chains_out,
    lipid_table = NULL,
    structure = structure_out,
    plots = plot_list,
    input = list(data = annotated, group_cols = group_cols)
  ), class = "easyLSEA_result")
  result$lipid_table <- tryCatch(
    lipid_table(annotated, chains = chains_out, lipid_col = lipid_col,
                stat_cols = unlist(prep$qc$columns[c("fc", "aveexpr", "t", "pval", "adj_pval")],
                                   use.names = FALSE)),
    error = function(e) {
      warning("Lipid table failed: ", conditionMessage(e), call. = FALSE); NULL
    })
  if (verbose) message("Done. ", sum(lsea_out$combined$Significant), " significant set(s). ",
                       "See print(), summary(), methods_text() and export_lsea().")
  if (output == "separate") return(list(lsea = result$lsea, chains = result$chains))
  result
}

#' limma differential analysis for sample mode
#' @noRd
.limma_de <- function(expr, samples, group_col, sample_id_col, covariates,
                      case_lbl, ref_lbl) {
  if (!requireNamespace("limma", quietly = TRUE))
    stop("Sample mode needs limma: BiocManager::install('limma').", call. = FALSE)
  y <- as.matrix(expr)
  if (!is.numeric(y)) stop("'expr' must be numeric.", call. = FALSE)
  if (is.null(rownames(y))) stop("'expr' needs row names (lipid names).", call. = FALSE)
  if (is.null(samples) || !is.data.frame(samples))
    stop("Sample mode needs a 'samples' data.frame.", call. = FALSE)
  if (!is.null(sample_id_col)) {
    m <- match(colnames(y), as.character(samples[[sample_id_col]]))
    if (anyNA(m)) stop("Some columns of 'expr' are not in samples$", sample_id_col, ".", call. = FALSE)
    samples <- samples[m, , drop = FALSE]
  } else if (nrow(samples) != ncol(y)) {
    stop("'samples' must have one row per column of 'expr'.", call. = FALSE)
  }
  grp <- as.character(samples[[group_col]])
  keep <- grp %in% c(case_lbl, ref_lbl)
  if (sum(grp == case_lbl) < 2L || sum(grp == ref_lbl) < 2L)
    stop("Need at least 2 samples in each of '", case_lbl, "' and '", ref_lbl,
         "' (column ", group_col, ").", call. = FALSE)
  y <- y[, keep, drop = FALSE]; samples <- samples[keep, , drop = FALSE]
  group <- factor(grp[keep], levels = c(ref_lbl, case_lbl))
  covs <- samples[, covariates, drop = FALSE]
  design <- stats::model.matrix(stats::as.formula(
    paste("~ group", if (length(covariates)) paste("+", paste(covariates, collapse = " + ")) else "")),
    data = cbind(data.frame(group = group), covs))
  fit <- limma::eBayes(limma::lmFit(y, design))
  tt <- limma::topTable(fit, coef = 2L, number = Inf, sort.by = "none")
  list(table = data.frame(lipid = rownames(y), logFC = tt$logFC, AveExpr = tt$AveExpr,
                          t = tt$t, P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val,
                          B = tt$B, stringsAsFactors = FALSE),
       y = y, design = design, contrast = 2L,
       n_case = sum(group == case_lbl), n_ref = sum(group == ref_lbl))
}

#' @noRd
.versions <- function() {
  v <- function(p) if (requireNamespace(p, quietly = TRUE))
    as.character(utils::packageVersion(p)) else NA_character_
  list(easyLSEA = v("easyLSEA"), fgsea = v("fgsea"), limma = v("limma"),
       ggplot2 = v("ggplot2"), R = R.version.string,
       platform = R.version$platform, os = utils::sessionInfo()$running %||% NA)
}

#' SHA-256 of a data.frame's CSV representation (stable across R versions)
#' @noRd
.sha256_df <- function(df) {
  if (!requireNamespace("digest", quietly = TRUE)) return(NA_character_)
  txt <- paste(utils::capture.output(utils::write.csv(df, row.names = FALSE)), collapse = "\n")
  digest::digest(txt, algo = "sha256", serialize = FALSE)
}

# -- S3 methods ---------------------------------------------------------------

#' Print method for easyLSEA_result
#'
#' @param x An \code{easyLSEA_result} object.
#' @param ... Ignored.
#' @return \code{x}, invisibly.
#' @export
print.easyLSEA_result <- function(x, ...) {
  m <- x$meta; cmb <- x$lsea$combined
  cat("-- easyLSEA result ", strrep("-", 42), "\n", sep = "")
  cat(sprintf("  Comparison     : %s vs %s\n", m$case_lbl, m$ref_lbl))
  cat(sprintf("  Mode           : %s\n", if (isTRUE(m$sample_mode)) "sample-level (limma + camera)" else "DE table"))
  cat(sprintf("  Lipids         : %d input, %d analysed\n", m$n_lipids, m$n_analysed))
  cat(sprintf("  Primary engine : %s (FDR < %g decides significance)\n", m$primary_engine, m$fdr_thresh))
  cat(sprintf("  Rank metric    : %s\n", x$lsea$params$rank_metric))
  cat(sprintf("  Levels tested  : %s\n", paste(m$levels_tested, collapse = ", ")))
  if (nrow(x$lsea$skipped_levels))
    cat(sprintf("  Not re-tested  : %s\n", paste0(x$lsea$skipped_levels$Level, " (identical to ",
                                                   x$lsea$skipped_levels$identical_to, ")", collapse = "; ")))
  sig <- cmb[cmb$Significant, , drop = FALSE]
  cat(sprintf("  Significant    : %d of %d sets\n", nrow(sig), nrow(cmb)))
  if (nrow(sig)) {
    top <- utils::head(sig[order(sig$P_primary), ], 8L)
    cat(paste0("    ", top$Group, " (", top$Direction, ", FDR = ",
               formatC(top$FDR_primary, format = "e", digits = 1), ")", collapse = "\n"), "\n")
  }
  if (isTRUE(cmb$Assumes_independent_lipids[1L]))
    cat("  Note: exploratory; the test assumes independent lipids (see ?run_lsea).\n")
  if (!is.null(x$chains)) {
    cat(sprintf("  Chain analysis : %d lipids position-specific, %d by sum composition\n",
                sum(x$chains$summary$status == "parsed"), nrow(x$chains$species)))
    tr <- x$chains$trends
    if (!is.null(tr) && nrow(tr))
      cat(sprintf("  Chain trends   : %d of %d with FDR < %g\n",
                  sum(tr$FDR < m$fdr_thresh), nrow(tr), m$fdr_thresh))
    pa <- x$chains$parsed
    n_as <- if (!is.null(pa) && "sn_position" %in% names(pa))
      length(unique(pa[[1L]][pa$sn_position %in% "assumed"])) else 0L
    if (n_as > 0L)
      cat(sprintf("  sn-2 assumed   : %d lipid(s) written with '_' (second chain taken as sn-2)\n", n_as))
  }
  if (!is.null(x$structure) && nrow(x$structure$combined)) {
    st <- x$structure$combined
    cat(sprintf("  Structure sets : %d of %d significant\n", sum(st$Significant), nrow(st)))
    top <- utils::head(st[st$Significant, ], 6L)
    if (nrow(top)) cat(paste0("    ", top$Set, " [", top$Feature, "] (", top$Direction, ", FDR = ",
                              formatC(top$FDR_primary, format = "e", digits = 1), ")", collapse = "\n"), "\n")
  }
  cat("  Tables: x$lsea$combined, x$lipid_table, x$qc$removed, x$chains$trends\n")
  invisible(x)
}

#' Summary method for easyLSEA_result
#'
#' @param object An \code{easyLSEA_result} object.
#' @param ... Ignored.
#' @return The significant sets (data.frame), invisibly.
#' @export
summary.easyLSEA_result <- function(object, ...) {
  cmb <- object$lsea$combined
  sig <- cmb[cmb$Significant, intersect(c("Level", "Group", "Size", "Direction",
              "FDR_primary", "NES", "DirectionalScore", "Concordance"), names(cmb)), drop = FALSE]
  cat(sprintf("Significant sets (%s FDR < %g): %d of %d tested\n",
              object$meta$primary_engine, object$meta$fdr_thresh, nrow(sig), nrow(cmb)))
  if (nrow(sig)) print(sig, row.names = FALSE)
  invisible(sig)
}
