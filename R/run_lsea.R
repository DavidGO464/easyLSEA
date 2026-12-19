# R/run_lsea.R
# Lipid set enrichment engines (0.3.0): KS, preranked fgsea and limma camera,
# one pre-specified primary engine, documented FDR families.

utils::globalVariables(c("Size", "FDR_primary", "Significant", "Concordance", "lab",
                         "Effect", "FDR_KS", "Primary_engine"))

# -- Sets and ranks --------------------------------------------------------------

#' Build lipid sets from a grouping column (never from unannotated labels)
#' @noRd
.build_sets <- function(data, group_col, lipid_id_col) {
  g <- as.character(data[[group_col]])
  ok <- !is.na(g) & !g %in% .UNANNOTATED
  sets <- split(as.character(data[[lipid_id_col]][ok]), g[ok])
  sets[order(names(sets))]
}

#' @noRd
.detect_lipid_id_col <- function(data) {
  candidates <- c(".lipid_id", "LipidName", "Lipid", "lipid", "Molecule",
                  "molecule", "feature", "Feature", "Name", "name")
  col <- intersect(candidates, names(data))
  if (length(col) == 0L) NULL else col[[1L]]
}

#' Resolve the rank metric
#' @noRd
.resolve_rank_metric <- function(rank_metric, fgsea_rank, has_t, has_p) {
  if (!is.null(fgsea_rank)) {
    rank_metric <- switch(fgsea_rank, pi_value = "signed_logp", t_stat = "t",
                          logFC = "logFC", fgsea_rank)
    message("'fgsea_rank' is deprecated; use rank_metric = '", rank_metric, "'.")
  }
  if (rank_metric == "pi_value") {
    message("rank_metric = 'pi_value' is deprecated: it is sign(log2FC) * -log10(p), ",
            "now called 'signed_logp' (Xiao's pi-value is rank_metric = 'pi').")
    rank_metric <- "signed_logp"
  }
  if (rank_metric == "auto")
    rank_metric <- if (has_t) "t" else if (has_p) "signed_logp" else "logFC"
  if (rank_metric == "t" && !has_t)
    stop("rank_metric = 't' needs a moderated t column (t_col).", call. = FALSE)
  if (rank_metric %in% c("signed_logp", "pi") && !has_p)
    stop("rank_metric = '", rank_metric, "' needs a raw p-value column (pval_col).",
         call. = FALSE)
  rank_metric
}

#' Compute the ranking statistic
#' @noRd
.rank_values <- function(data, rank_metric, fc_col, pval_col, t_col) {
  fc <- data[[fc_col]]
  switch(rank_metric,
         t           = data[[t_col]],
         signed_logp = sign(fc) * -log10(pmax(data[[pval_col]], 1e-300)),
         pi          = fc * -log10(pmax(data[[pval_col]], 1e-300)),
         logFC       = fc)
}

#' Break exact ties with a seeded, negligible jitter (only tied entries)
#' @noRd
.break_ties <- function(rv, seed) {
  tied <- duplicated(rv) | duplicated(rv, fromLast = TRUE)
  if (!any(tied)) return(list(rv = rv, n_tied = 0L))
  jit <- withr::with_seed(seed %||% 1L, stats::rnorm(sum(tied), sd = 1e-6))
  rv[tied] <- rv[tied] + jit
  list(rv = rv, n_tied = sum(tied))
}

#' Partition signature, to detect levels that define the same sets
#' @noRd
.partition_key <- function(sets) {
  paste(sort(vapply(sets, function(s) paste(sort(s), collapse = "\r"),
                    character(1L))), collapse = "\n")
}

# -- KS engine ---------------------------------------------------------------------

#' Hedges' g (pooled within-group SD, small-sample corrected)
#' @noRd
.hedges_g <- function(x, y) {
  n1 <- length(x); n2 <- length(y)
  if (n1 < 2L || n2 < 2L) return(NA_real_)
  sp <- sqrt(((n1 - 1) * stats::var(x) + (n2 - 1) * stats::var(y)) / (n1 + n2 - 2))
  # With no spread in either group the standardized effect is undefined
  # (it is not zero): NA, and the direction is taken from the means
  if (!is.finite(sp) || sp == 0) return(NA_real_)
  J <- 1 - 3 / (4 * (n1 + n2) - 9)
  J * (mean(x) - mean(y)) / sp
}

#' |g| of one permuted split. A split with no spread within the groups and
#' different means is an unbounded effect (Inf), so it counts as at least as
#' extreme as the observed one; it is never dropped or turned into zero.
#' @noRd
.abs_g_perm <- function(x, y) {
  g <- .hedges_g(x, y)
  if (!is.na(g)) return(abs(g))
  if (length(x) < 2L || length(y) < 2L) return(NA_real_)
  if (isTRUE(mean(x) != mean(y))) Inf else 0
}

#' Two-sample KS test of one set against all other ranked lipids
#' @noRd
.run_ks <- function(sets, ks_vals, fc, ids, level, case_lbl, ref_lbl,
                    n_perm, seed) {
  if (!length(sets)) return(NULL)
  run_one <- function(nm) {
    in_set <- ids %in% sets[[nm]]
    x  <- ks_vals[in_set];  y  <- ks_vals[!in_set]
    fx <- fc[in_set];       fy <- fc[!in_set]
    ties <- anyDuplicated(c(x, y)) > 0L
    kt <- suppressWarnings(stats::ks.test(x, y, alternative = "two.sided",
                                          exact = if (ties) FALSE else NULL))
    g <- .hedges_g(fx, fy)
    # Permutation p-value for |g|: shuffle set membership (Phipson & Smyth 2010)
    pool <- c(fx, fy); n1 <- length(fx)
    perm <- vapply(seq_len(n_perm), function(i) {
      s <- sample.int(length(pool), n1)
      .abs_g_perm(pool[s], pool[-s])
    }, numeric(1L))
    # No permutation p-value for an effect size that could not be estimated
    b <- if (is.na(g)) NA_real_ else sum(perm >= abs(g) - 1e-12)
    # Descriptive direction of the set: sign of the difference in mean
    # log2FC (the sign of g whenever g exists). The two-sided KS test and
    # its p-value do not depend on it.
    dm <- mean(fx) - mean(fy)
    dir_ks <- if (is.na(dm)) NA_character_
              else if (dm > 0) paste0("up in ", case_lbl)
              else if (dm < 0) paste0("up in ", ref_lbl)
              else "no difference in mean log2FC"
    # Contributing lipids: members on the enriched side of the max ECDF gap
    vals <- sort(unique(c(x, y)))
    gap  <- stats::ecdf(x)(vals) - stats::ecdf(y)(vals)
    thr  <- vals[which.max(abs(gap))]
    up   <- stats::median(x) >= stats::median(y)
    contrib <- ids[in_set][if (up) x > thr else x <= thr]
    data.frame(
      Group = nm, Level = level, Size = length(x),
      KS_D = unname(kt$statistic), KS_pval = kt$p.value,
      DirectionalScore = g, DS_perm_pval = (b + 1) / (n_perm + 1),
      Median_log2FC_set = stats::median(fx),
      Median_log2FC_background = stats::median(fy),
      Delta_median_log2FC = stats::median(fx) - stats::median(fy),
      Direction_KS = dir_ks,
      N_contributing_KS = length(contrib),
      ContributingLipids_KS = if (length(contrib)) paste(contrib, collapse = "; ") else "",
      KS_ties = ties,
      stringsAsFactors = FALSE)
  }
  rows <- withr::with_seed(seed %||% 1L, lapply(names(sets), run_one))
  out <- do.call(rbind, rows)
  out$FDR_KS <- stats::p.adjust(out$KS_pval, method = "BH")
  out
}

# -- fgsea engine ------------------------------------------------------------------

#' @noRd
.run_fgsea <- function(sets, rv, level, min_n, max_n, eps, nperm_simple, seed) {
  if (!length(sets)) return(NULL)
  fg <- withr::with_seed(seed %||% 1L, suppressWarnings(fgsea::fgsea(
    pathways = sets, stats = rv, minSize = min_n, maxSize = max_n,
    eps = eps, nPermSimple = nperm_simple, gseaParam = 1, scoreType = "std",
    BPPARAM = BiocParallel::SerialParam(progressbar = FALSE))))
  if (is.null(fg) || nrow(fg) == 0L) return(NULL)
  data.frame(
    Group = as.character(fg$pathway), Level = level, Size = fg$size,
    ES = fg$ES, NES = fg$NES, fgsea_pval = fg$pval, FDR_fgsea = fg$padj,
    log2err = fg$log2err,
    N_leadingEdge = lengths(fg$leadingEdge),
    LeadingEdge = vapply(fg$leadingEdge, paste, character(1L), collapse = "; "),
    stringsAsFactors = FALSE)
}

# -- camera engines (limma) ----------------------------------------------------------

#' camera on sample-level data: estimates the inter-lipid correlation per set
#' @noRd
.run_camera <- function(sets, camera, level) {
  y <- camera$y
  idx <- lapply(sets, function(s) match(s, rownames(y)))
  idx <- lapply(idx, function(i) i[!is.na(i)])
  res <- limma::camera(y, index = idx, design = camera$design,
                       contrast = camera$contrast, inter.gene.cor = NA,
                       sort = FALSE)
  data.frame(Group = rownames(res), Level = level, Size = res$NGenes,
             Correlation = res$Correlation, Direction_camera = res$Direction,
             # limma::camera() returns no FDR column when only one set is tested
             camera_pval = res$PValue,
             FDR_camera = stats::p.adjust(res$PValue, method = "BH"),
             stringsAsFactors = FALSE)
}

#' cameraPR on the DE table for fixed inter-lipid correlations (sensitivity)
#' @noRd
.run_camera_pr <- function(sets, tstat, level, rhos) {
  idx <- lapply(sets, function(s) match(s, names(tstat)))
  out <- lapply(rhos, function(rho) {
    r <- limma::cameraPR(tstat, index = idx, inter.gene.cor = rho, sort = FALSE)
    data.frame(Group = rownames(r), Level = level, rho = rho,
               Direction = r$Direction, cameraPR_pval = r$PValue,
               FDR_cameraPR = stats::p.adjust(r$PValue, "BH"),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

# -- Main function -----------------------------------------------------------------

#' Lipid Set Enrichment Analysis
#'
#' Tests whether the lipids of each set (class, LIPID MAPS category,
#' functional category) rank differently from all other measured lipids.
#' One pre-specified \strong{primary engine} decides significance; the other
#' engines are reported as sensitivity analyses.
#'
#' \strong{Null hypothesis and assumptions.} KS and preranked fgsea are
#' \emph{competitive} tests: they ask whether a set's lipids are more extreme
#' than the other lipids. They treat lipids as independent. Lipids of one
#' class are usually positively correlated, and then these tests give too many
#' false positives (Gatti et al. 2010; Wu & Smyth 2012). With sample-level data
#' (\code{camera} argument, or \code{easyLSEA(expr = ...)}), \code{limma::camera}
#' estimates that correlation per set and is the default primary engine.
#' Results from a differential-analysis table alone are exploratory.
#'
#' @param data The output of \code{\link{prepare_lipids}}, or a
#'   \code{data.frame}. With a prepared object the columns chosen in
#'   \code{prepare_lipids()} (\code{fc_col}, \code{pval_col},
#'   \code{t_col}) are used unless they are given here; an argument given
#'   here, also \code{NULL}, takes precedence. With a plain
#'   \code{data.frame} the defaults below apply.
#' @param group_cols Grouping columns, one per level.
#' @param fc_col,pval_col,t_col Log2 fold change, raw p-value and moderated t
#'   columns. A default name of \code{pval_col} or \code{t_col} that is
#'   absent is not used; another name that is absent or not numeric is an
#'   error.
#' @param lipid_id_col Unique feature ID column (auto-detected).
#' @param case_lbl,ref_lbl Group labels used in directions.
#' @param engine Which rank-based engines to run: \code{"both"} (KS and
#'   fgsea), \code{"fgsea"} or \code{"ks"}.
#' @param primary_engine Engine whose FDR decides significance:
#'   \code{"fgsea"}, \code{"ks"} or \code{"camera"}. \code{NULL} (default):
#'   camera when sample-level data are given, otherwise fgsea if it runs,
#'   otherwise KS. It must be an engine that runs.
#' @param rank_metric Ranking statistic: \code{"auto"} (moderated t when
#'   available, else signed -log10 p, else log2FC), \code{"t"},
#'   \code{"signed_logp"} (sign(log2FC) x -log10 p), \code{"pi"} (Xiao's
#'   pi-value, log2FC x -log10 p) or \code{"logFC"}. \code{"pi_value"} is a
#'   deprecated alias of \code{"signed_logp"} (the 0.2.1 metric).
#' @param ks_stat Values compared by the KS test: \code{"rank_metric"}
#'   (default, the same list fgsea ranks) or \code{"logFC"} (0.2.1).
#' @param fdr_thresh FDR threshold for every significance call.
#' @param p_adjust_scope \code{"level"} (default): Benjamini-Hochberg within
#'   each level and engine; \code{"global"}: across all levels of an engine.
#' @param min_n,max_n Set-size limits. Sets with fewer than 10 lipids are
#'   flagged in \code{Small_set}.
#' @param n_perm Permutations for \code{DS_perm_pval}, the permutation
#'   p-value of the effect size (not of the KS test). The effect size
#'   (\code{DirectionalScore}, Hedges' g) and its p-value are \code{NA}
#'   when the fold changes have no spread in either group.
#'   \code{Direction_KS} is descriptive: the sign of the difference in mean
#'   log2FC between the set and the other lipids; the two-sided KS p-value
#'   does not depend on it.
#' @param fgsea_nperm Passed to \code{fgsea::fgsea(nPermSimple = )}, the
#'   preliminary sampling step of multilevel fgsea.
#' @param fgsea_eps fgsea \code{eps} (0 = exact small p-values).
#' @param skip_identical_levels Do not re-test a level whose sets are identical
#'   to those of a level already tested.
#' @param camera Optional list with \code{y} (log2 abundance matrix, rows named
#'   by the lipid IDs), \code{design} and \code{contrast}, for
#'   \code{limma::camera}. Built by \code{easyLSEA(expr = ...)}.
#' @param camera_sensitivity Correlations for a \code{limma::cameraPR}
#'   sensitivity analysis on the moderated t (DE-table mode; needs
#'   \code{t_col}). \code{NULL} skips it.
#' @param seed RNG seed (used through \code{withr::with_seed}).
#' @param verbose Print progress.
#' @param fgsea_rank Deprecated; use \code{rank_metric}.
#'
#' @return A list: \code{combined} (one row per tested set with
#'   \code{FDR_primary}, \code{Significant}, \code{Direction} and, when KS and
#'   fgsea both run, \code{Concordance}), the per-engine tables \code{ks},
#'   \code{fgsea}, \code{camera}, \code{camera_sensitivity}, the exact
#'   \code{ranks} and \code{sets} used, \code{skipped_levels} and
#'   \code{params}.
#'
#' @references
#' Subramanian A, et al. (2005) PNAS 102:15545-15550. \doi{10.1073/pnas.0506580102}
#'
#' Korotkevich G, et al. (2021) bioRxiv. \doi{10.1101/060012}
#'
#' Wu D, Smyth GK (2012) Nucleic Acids Res 40:e133. \doi{10.1093/nar/gks461}
#'
#' Phipson B, Smyth GK (2010) Stat Appl Genet Mol Biol 9:39. \doi{10.2202/1544-6115.1585}
#'
#' Xiao Y, et al. (2014) Bioinformatics 30:801-807. \doi{10.1093/bioinformatics/btr671}
#'
#' @examples
#' f <- system.file("extdata", "lipidr_example1.csv", package = "easyLSEA")
#' prep <- prepare_lipids(read.csv(f), lipid_col = "Molecule", verbose = FALSE)
#' res <- run_lsea(prep, engine = "ks", n_perm = 200L, verbose = FALSE)
#' head(res$combined[, c("Level", "Group", "Size", "FDR_primary", "Significant")])
#'
#' @importFrom stats ks.test p.adjust ecdf sd median setNames var
#' @importFrom withr with_seed
#' @export
run_lsea <- function(
    data,
    group_cols     = c("LipidClass", "LipidCategory_LMAPS", "LipidCategory_functional"),
    fc_col         = "logFC",
    pval_col       = "P.Value",
    t_col          = "t",
    lipid_id_col   = NULL,
    case_lbl       = "Case",
    ref_lbl        = "Reference",
    engine         = c("both", "fgsea", "ks"),
    primary_engine = NULL,
    rank_metric    = c("auto", "t", "signed_logp", "pi", "logFC", "pi_value"),
    ks_stat        = c("rank_metric", "logFC"),
    fdr_thresh     = 0.05,
    p_adjust_scope = c("level", "global"),
    min_n          = 5L,
    max_n          = 10000L,
    n_perm         = 2000L,
    fgsea_nperm    = 10000L,
    fgsea_eps      = 0,
    skip_identical_levels = TRUE,
    camera         = NULL,
    camera_sensitivity = c(0, 0.01, 0.05, 0.1),
    seed           = 42L,
    verbose        = TRUE,
    fgsea_rank     = NULL
) {
  # A prepared object carries the columns chosen in prepare_lipids(). They
  # are used unless the argument is given here; an explicit value, also
  # NULL, always takes precedence. A plain data.frame keeps the defaults.
  if (inherits(data, "easyLSEA_prepared")) {
    rec <- data$qc$columns
    if (missing(fc_col)) fc_col <- rec$fc
    if (missing(pval_col)) pval_col <- rec$pval
    if (missing(t_col)) t_col <- rec$t
    if (missing(lipid_id_col) && ".lipid_id" %in% names(data$data)) lipid_id_col <- ".lipid_id"
    data <- data$data
  }
  engine         <- match.arg(engine)
  rank_metric    <- match.arg(rank_metric)
  ks_stat        <- match.arg(ks_stat)
  p_adjust_scope <- match.arg(p_adjust_scope)
  if (!is.data.frame(data)) stop("'data' must be a data.frame.", call. = FALSE)
  if (!fc_col %in% names(data))
    stop("fc_col ", sQuote(fc_col), " not found in 'data'.", call. = FALSE)
  group_cols <- group_cols[group_cols %in% names(data)]
  if (!length(group_cols)) stop("None of 'group_cols' is in 'data'.", call. = FALSE)
  if (!is.numeric(fdr_thresh) || fdr_thresh <= 0 || fdr_thresh >= 1)
    stop("'fdr_thresh' must be between 0 and 1.", call. = FALSE)

  if (!is.numeric(data[[fc_col]]))
    stop("fc_col ", sQuote(fc_col), " must be numeric.", call. = FALSE)
  pval_col <- .opt_col(data, pval_col, "P.Value", "pval_col")
  t_col <- .opt_col(data, t_col, "t", "t_col")
  has_p <- !is.null(pval_col); has_t <- !is.null(t_col)
  rank_metric <- .resolve_rank_metric(rank_metric, fgsea_rank, has_t, has_p)

  run_ks    <- engine %in% c("both", "ks")
  run_fgsea <- engine %in% c("both", "fgsea")
  if (run_fgsea && !requireNamespace("fgsea", quietly = TRUE)) {
    if (engine == "fgsea" || identical(primary_engine, "fgsea"))
      stop("fgsea is not installed: BiocManager::install('fgsea').", call. = FALSE)
    message("fgsea is not installed; running KS only.")
    run_fgsea <- FALSE
  }
  run_camera <- !is.null(camera)
  if (run_camera && !requireNamespace("limma", quietly = TRUE))
    stop("limma is required for camera: BiocManager::install('limma').", call. = FALSE)
  if (is.null(primary_engine))
    primary_engine <- if (run_camera) "camera" else if (run_fgsea) "fgsea" else "ks"
  primary_engine <- match.arg(primary_engine, c("fgsea", "ks", "camera"))
  ran <- c(ks = run_ks, fgsea = run_fgsea, camera = run_camera)
  if (!ran[[primary_engine]])
    stop("primary_engine = '", primary_engine, "' but that engine does not run (engine = '",
         engine, "'", if (primary_engine == "camera") ", no sample-level data" else "",
         ").", call. = FALSE)

  # -- IDs, ranked list -----------------------------------------------------------
  if (is.null(lipid_id_col)) lipid_id_col <- .detect_lipid_id_col(data)
  if (is.null(lipid_id_col)) {
    data$.lipid_id <- paste0("lipid_", seq_len(nrow(data))); lipid_id_col <- ".lipid_id"
  }
  if (anyDuplicated(data[[lipid_id_col]]))
    stop("Lipid IDs in '", lipid_id_col, "' are not unique. Run prepare_lipids() first ",
         "to collapse repeated measurements.", call. = FALSE)
  rv <- .rank_values(data, rank_metric, fc_col, pval_col, t_col)
  keep <- !is.na(rv) & !is.na(data[[fc_col]])
  if (any(!keep)) {
    warning(sum(!keep), " lipid(s) with a missing statistic removed.", call. = FALSE)
    data <- data[keep, , drop = FALSE]; rv <- rv[keep]
  }
  ids <- as.character(data[[lipid_id_col]])
  names(rv) <- ids
  bt <- .break_ties(rv, seed); rv_fg <- bt$rv
  ks_vals <- if (ks_stat == "rank_metric") rv else data[[fc_col]]
  fc <- data[[fc_col]]
  if (run_camera) {
    miss <- setdiff(ids, rownames(camera$y))
    if (length(miss)) stop(length(miss), " lipid(s) have no row in camera$y.", call. = FALSE)
  }

  # -- Levels -------------------------------------------------------------------------
  sets_all <- list(); skipped <- data.frame(); seen <- character()
  for (gcol in group_cols) {
    s <- .build_sets(data, gcol, lipid_id_col)
    s <- s[lengths(s) >= min_n & lengths(s) <= max_n]
    # A competitive test needs lipids outside the set: a set that holds every
    # ranked lipid (one category in a targeted panel) cannot be tested
    s <- s[lengths(s) < length(ids)]
    if (!length(s)) next
    key <- .partition_key(s)
    if (skip_identical_levels && key %in% seen) {
      skipped <- rbind(skipped, data.frame(Level = gcol,
        identical_to = names(seen)[match(key, seen)], stringsAsFactors = FALSE))
      next
    }
    seen[gcol] <- key
    sets_all[[gcol]] <- s
  }
  if (!length(sets_all))
    stop("No set has at least min_n = ", min_n, " lipids and lipids outside it.", call. = FALSE)

  ks_l <- fg_l <- cam_l <- campr_l <- list()
  for (gcol in names(sets_all)) {
    if (verbose) message("Level: ", gcol, " (", length(sets_all[[gcol]]), " sets)")
    s <- sets_all[[gcol]]
    if (run_ks)    ks_l[[gcol]] <- .run_ks(s, ks_vals, fc, ids, gcol, case_lbl, ref_lbl, n_perm, seed)
    if (run_fgsea) fg_l[[gcol]] <- .run_fgsea(s, rv_fg, gcol, min_n, max_n, fgsea_eps, fgsea_nperm, seed)
    if (run_camera) cam_l[[gcol]] <- .run_camera(s, camera, gcol)
    if (!run_camera && has_t && length(camera_sensitivity) &&
        requireNamespace("limma", quietly = TRUE))
      campr_l[[gcol]] <- .run_camera_pr(s, stats::setNames(data[[t_col]], ids), gcol,
                                        camera_sensitivity)
  }
  bind <- function(l) if (length(l)) do.call(rbind, Filter(Negate(is.null), l)) else NULL
  ks_df <- bind(ks_l); fg_df <- bind(fg_l); cam_df <- bind(cam_l); campr_df <- bind(campr_l)
  if (p_adjust_scope == "global") {
    if (!is.null(ks_df))  ks_df$FDR_KS     <- stats::p.adjust(ks_df$KS_pval, "BH")
    if (!is.null(fg_df))  fg_df$FDR_fgsea  <- stats::p.adjust(fg_df$fgsea_pval, "BH")
    if (!is.null(cam_df)) cam_df$FDR_camera <- stats::p.adjust(cam_df$camera_pval, "BH")
  }

  # -- Combined table ------------------------------------------------------------------
  base <- do.call(rbind, lapply(names(sets_all), function(g)
    data.frame(Level = g, Group = names(sets_all[[g]]), Size = lengths(sets_all[[g]]),
               stringsAsFactors = FALSE)))
  cmb <- base
  if (!is.null(ks_df))
    cmb <- merge(cmb, ks_df[, setdiff(names(ks_df), "Size")], by = c("Level", "Group"), all.x = TRUE)
  if (!is.null(fg_df))
    cmb <- merge(cmb, fg_df[, setdiff(names(fg_df), "Size")], by = c("Level", "Group"), all.x = TRUE)
  if (!is.null(cam_df))
    cmb <- merge(cmb, cam_df[, setdiff(names(cam_df), "Size")], by = c("Level", "Group"), all.x = TRUE)

  pcol <- c(ks = "KS_pval", fgsea = "fgsea_pval", camera = "camera_pval")[[primary_engine]]
  fcol <- c(ks = "FDR_KS", fgsea = "FDR_fgsea", camera = "FDR_camera")[[primary_engine]]
  cmb$Primary_engine <- primary_engine
  cmb$P_primary      <- cmb[[pcol]]
  cmb$FDR_primary    <- cmb[[fcol]]
  cmb$Significant    <- !is.na(cmb$FDR_primary) & cmb$FDR_primary < fdr_thresh
  # The direction is the one of the primary engine; engines are not mixed
  cmb$Direction <- switch(primary_engine,
    ks     = cmb$Direction_KS,
    fgsea  = ifelse(cmb$NES >= 0, paste0("up in ", case_lbl), paste0("up in ", ref_lbl)),
    camera = ifelse(cmb$Direction_camera == "Up", paste0("up in ", case_lbl),
                    paste0("up in ", ref_lbl)))
  if (run_ks && run_fgsea) {
    sk <- !is.na(cmb$FDR_KS) & cmb$FDR_KS < fdr_thresh
    sf <- !is.na(cmb$FDR_fgsea) & cmb$FDR_fgsea < fdr_thresh
    cmb$Concordance <- ifelse(sk & sf, "Both", ifelse(sf, "fgsea only",
                              ifelse(sk, "KS only", "Neither")))
  }
  cmb$Small_set <- cmb$Size < 10L
  cmb$Assumes_independent_lipids <- primary_engine != "camera"
  lvl_order <- match(cmb$Level, group_cols)
  cmb <- cmb[order(lvl_order, cmb$P_primary), , drop = FALSE]
  rownames(cmb) <- NULL
  front <- c("Level", "Group", "Size", "Primary_engine", "Direction", "P_primary",
             "FDR_primary", "Significant")
  cmb <- cmb[, c(front, setdiff(names(cmb), front))]

  if (verbose)
    message("Done. ", sum(cmb$Significant), " of ", nrow(cmb), " sets significant (",
            primary_engine, " FDR < ", fdr_thresh, ").")

  list(
    combined = cmb,
    ks = ks_df, fgsea = fg_df, camera = cam_df, camera_sensitivity = campr_df,
    ranks = rv, sets = sets_all, skipped_levels = skipped,
    params = list(fc_col = fc_col, pval_col = pval_col, t_col = t_col,
                  engine = engine, primary_engine = primary_engine,
                  rank_metric = rank_metric, ks_stat = ks_stat,
                  fdr_thresh = fdr_thresh, p_adjust_scope = p_adjust_scope,
                  min_n = min_n, max_n = max_n, n_perm = n_perm,
                  fgsea_nperm = fgsea_nperm, fgsea_eps = fgsea_eps,
                  fgsea_gseaParam = 1, fgsea_scoreType = "std",
                  n_tied_ranks = bt$n_tied, seed = seed,
                  camera_sensitivity = if (!run_camera && has_t) camera_sensitivity else NULL,
                  case_lbl = case_lbl, ref_lbl = ref_lbl, group_cols = group_cols)
  )
}
