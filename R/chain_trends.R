# R/chain_trends.R
# Lipid-level trend tests for chain length and unsaturation, and
# structure-defined lipid sets.

#' Trend tests for chain length and unsaturation
#'
#' For each lipid class, tests whether log2 fold change is associated with
#' the length, and separately the unsaturation, of the analysed chain. The
#' lipid is the unit of inference:
#' \itemize{
#'   \item the statistic is Spearman's rho between chain value and log2FC
#'     over all chain observations of the class;
#'   \item its p-value comes from permuting log2FC \emph{between lipids},
#'     keeping each lipid's chains together, so a triacylglycerol with three
#'     chains counts once (p = (b + 1)/(B + 1));
#'   \item a linear slope (change in log2FC per carbon or per double bond) is
#'     reported as the effect size, with a 95\% confidence interval when
#'     each lipid contributes one chain.
#' }
#' P-values are adjusted (Benjamini-Hochberg) across all classes, both axes
#' and both levels. Like the set tests, these treat lipids as independent
#' and are exploratory: the permutation keeps the chains of one lipid
#' together, it does not model correlation between different lipids.
#'
#' A species-level test is reported next to the molecular-level one unless
#' it is the same hypothesis. That is decided from the observations (the
#' same lipids, once each, the same fold changes and the same ranks of the
#' predictor), never from the result. If the predictors also differ only by
#' a constant, the species row is dropped; if they share ranks on another
#' scale, the row is kept with its own range and slope, takes the p-value
#' of the molecular test and is counted once in the FDR family (column
#' \code{note}).
#'
#' The permutation p-value is a Monte Carlo estimate. With the same table,
#' \code{n_perm} and \code{seed} it is reproduced exactly, but it depends
#' on the order of the lipids in the table, because the random permutations
#' are applied to the lipids in that order; \code{spearman_rho}, the slope
#' and which tests are reported do not depend on it. With the default 2000
#' permutations a p-value near 0.05 has a Monte Carlo standard error of
#' about 0.005. When a decision is close to the threshold, increase
#' \code{n_perm} (or \code{trend_n_perm} in \code{\link{easyLSEA}}).
#'
#' The fold changes are those of the intact lipid molecules that carry a
#' chain. A trend describes those molecules; it is not a concentration of
#' the fatty acid and does not show a causal effect of the chain.
#'
#' Two levels are analysed. \code{"molecular"} is the structure-aware
#' analysis: the sn-2 chain of PC/PE and ether glycerophospholipids, the
#' N-acyl chain of sphingolipids, every acyl chain of TG/DG/PS/PG/PA/PI/CL
#' and the single chain of lyso lipids, acylcarnitines, fatty acids and
#' cholesteryl esters. \code{"species"} uses the sum composition (total
#' carbons : total double bonds) and covers lipids whose names do not resolve
#' individual chains.
#'
#' @param chains_result Output of \code{\link{parse_lipid_chains}}.
#' @param fc_col Log2 fold-change column of the chain tables. The tables
#'   hold the effect chosen in \code{parse_lipid_chains(fc_col = )} as
#'   \code{logFC}; the name it had in the original data is accepted as
#'   well. Any other column of the tables can be named.
#' @param min_lipids Minimum number of lipids per class.
#' @param n_perm Number of permutations (a positive whole number).
#' @param seed Random seed (a whole number). The state of the session's
#'   random number generator is restored afterwards.
#' @param verbose Print a summary.
#' @return A data.frame, one row per class x level x axis, with attributes
#'   \code{n_perm}, \code{seed} and \code{fc_col}.
#' @export
chain_trends <- function(chains_result, fc_col = "logFC", min_lipids = 5L,
                         n_perm = 2000L, seed = 42L, verbose = TRUE) {
  n_perm <- .check_whole(n_perm, "n_perm", min = 1)
  if (!is.null(seed)) seed <- .check_whole(seed, "seed")
  if (!is.character(fc_col) || length(fc_col) != 1L || is.na(fc_col))
    stop("'fc_col' must be a single column name.", call. = FALSE)
  tabs <- list(molecular = chains_result$parsed, species = chains_result$species)
  # Inside the chain tables the effect chosen in parse_lipid_chains() is
  # called "logFC"; the name it had in the original data is accepted too
  orig_fc <- attr(chains_result, "columns")$fc
  if (!is.null(orig_fc) && identical(fc_col, orig_fc) && !identical(fc_col, "logFC") &&
      !any(vapply(tabs, function(d) fc_col %in% names(d), logical(1L))))
    fc_col <- "logFC"
  has_fc <- vapply(tabs, function(d) !is.null(d) && fc_col %in% names(d), logical(1L))
  if (!any(has_fc)) {
    # A table of names alone has no effect to test; any other missing column
    # is a mistake and is reported
    if (!identical(fc_col, "logFC"))
      stop("Column '", fc_col, "' not found in the chain tables.", call. = FALSE)
    return(data.frame())
  }
  for (lv in names(tabs)[has_fc])
    if (!is.numeric(tabs[[lv]][[fc_col]]))
      stop("Column '", fc_col, "' must be numeric.", call. = FALSE)

  obs <- list()   # eligible observations of each test, aligned by lipid id
  one_level <- function(df, level) {
    if (is.null(df) || !nrow(df) || !fc_col %in% names(df)) return(NULL)
    id <- if (".lipid_id" %in% names(df)) df$.lipid_id else df[[1L]]
    out <- list()
    for (cls in sort(unique(df$LipidClass))) {
      i <- df$LipidClass == cls
      for (axis in c("length", "unsaturation")) {
        x <- df[[if (axis == "length") "analysis_chain_cl" else "analysis_chain_cs"]][i]
        y <- df[[fc_col]][i]; lip <- id[i]
        ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]; lip <- lip[ok]
        n_lip <- length(unique(lip))
        if (n_lip < min_lipids || length(unique(x)) < 3L) next
        rho <- suppressWarnings(stats::cor(x, y, method = "spearman"))
        if (is.na(rho)) next
        ulip <- unique(lip); idx <- match(lip, ulip)
        y_lip <- y[match(ulip, lip)]
        perm <- vapply(seq_len(n_perm), function(b)
          suppressWarnings(stats::cor(x, sample(y_lip)[idx], method = "spearman")),
          numeric(1L))
        p <- (sum(abs(perm) >= abs(rho) - 1e-12, na.rm = TRUE) + 1) / (n_perm + 1)
        fit <- stats::lm(y ~ x)
        one_chain <- length(lip) == n_lip
        ci <- if (one_chain && fit$df.residual > 0)
          suppressWarnings(stats::confint(fit)["x", ]) else c(NA_real_, NA_real_)
        o <- order(as.character(lip), x, y)
        obs[[paste(level, cls, axis, sep = "\r")]] <<-
          list(id = as.character(lip)[o], x = x[o], y = y[o])
        out[[length(out) + 1L]] <- data.frame(
          LipidClass = cls, level = level,
          chain_type = df$chain_type[i][1L], axis = axis,
          n_lipids = n_lip, n_chain_obs = length(x),
          x_min = min(x), x_max = max(x),
          spearman_rho = rho, perm_pval = p,
          slope = unname(stats::coef(fit)["x"]),
          slope_ci_low = ci[[1L]], slope_ci_high = ci[[2L]],
          stringsAsFactors = FALSE)
      }
    }
    if (length(out)) do.call(rbind, out) else NULL
  }
  res <- withr::with_seed(seed %||% 1L, rbind(
    one_level(chains_result$parsed, "molecular"),
    one_level(chains_result$species, "species")))
  if (is.null(res)) return(data.frame())

  # Is a species-level test the same hypothesis as the molecular-level one?
  # This is decided from the observations, never from the result: the same
  # lipids, once each, with the same fold changes and the same ranks of the
  # predictor. Equal rho alone does not make two tests the same.
  #  * same ranks and predictors that differ by a constant (single-chain
  #    classes; sn-1 fixed): the row would repeat the molecular one and is
  #    dropped;
  #  * same ranks but another scale: the row is kept for its own range and
  #    slope, takes the p-value of the molecular test (it is the same
  #    Spearman test) and is not counted again in the FDR family.
  res$note <- ""
  drop <- rep(FALSE, nrow(res)); twin <- rep(NA_integer_, nrow(res))
  for (r in which(res$level == "species")) {
    m <- which(res$level == "molecular" & res$LipidClass == res$LipidClass[r] &
                 res$axis == res$axis[r])
    if (length(m) != 1L) next
    a <- obs[[paste("molecular", res$LipidClass[r], res$axis[r], sep = "\r")]]
    b <- obs[[paste("species", res$LipidClass[r], res$axis[r], sep = "\r")]]
    if (!identical(a$id, b$id) || anyDuplicated(a$id) ||
        !isTRUE(all.equal(a$y, b$y)) ||
        !isTRUE(all.equal(rank(a$x), rank(b$x)))) next
    d <- b$x - a$x
    if (max(d) - min(d) < 1e-9) drop[r] <- TRUE else twin[r] <- m
  }
  for (r in which(!is.na(twin))) {
    res$perm_pval[r] <- res$perm_pval[twin[r]]
    res$note[r] <- "same Spearman test as the molecular level (same ranks); counted once for FDR"
  }
  family <- !drop & is.na(twin)
  res$FDR <- NA_real_
  res$FDR[family] <- stats::p.adjust(res$perm_pval[family], method = "BH")
  res$FDR[!is.na(twin)] <- res$FDR[twin[!is.na(twin)]]
  res <- res[!drop, c(setdiff(names(res), "note"), "note"), drop = FALSE]
  attr(res, "n_perm") <- n_perm
  attr(res, "seed") <- seed %||% 1L
  attr(res, "fc_col") <- fc_col
  rownames(res) <- NULL
  if (verbose) message(nrow(res), " chain trend test(s); ",
                       sum(res$FDR < 0.05), " with FDR < 0.05.")
  res
}

# -- Structure-defined sets ------------------------------------------------------

#' Sphingoid base of a sphingolipid name ("d18:1", "t18:0"), or NA
#' @noRd
.sphingoid_base <- function(name) {
  x <- sub("\\s*\\|.*$", "", name)
  m <- regmatches(x, regexpr("(?<![A-Za-z0-9])[dtm] ?(1[4-9]|2[0-2]):[0-3](?=[/_ ;)]|$)", x, perl = TRUE))
  if (length(m)) return(gsub(" ", "", m))
  m <- regmatches(x, regexpr("(1[4-9]|2[0-2]):[0-3];O?([23])", x, perl = TRUE))
  if (length(m)) {
    oh <- sub("^.*;O?", "", m)
    return(paste0(if (oh == "3") "t" else "d", sub(";.*$", "", m)))
  }
  NA_character_
}

#' @noRd
.unsat_bin <- function(db) ifelse(db == 0, "saturated",
                                  ifelse(db == 1, "monounsaturated", "polyunsaturated"))
#' @noRd
.length_bin <- function(cl) ifelse(cl < 14, "<C14", ifelse(cl <= 20, "C14-C20", ">=C21"))

#' Structural features of each lipid
#'
#' Builds the per-lipid structural annotations used by
#' \code{\link{run_structure_sets}}: linkage, sphingoid base, and the
#' unsaturation and length class of the structurally relevant chain.
#'
#' @param data Analysed lipid table (\code{prepare_lipids(...)$data}).
#' @param chains Output of \code{\link{parse_lipid_chains}} on the same table.
#' @param lipid_col Lipid name column.
#' @return \code{data} with added columns \code{str_linkage},
#'   \code{str_sphingoid_base}, \code{str_chain_unsat},
#'   \code{str_chain_length}, \code{str_chain_basis}.
#' @export
structure_features <- function(data, chains, lipid_col = "LipidName") {
  if (inherits(data, "easyLSEA_prepared")) {
    if (missing(lipid_col)) lipid_col <- data$qc$columns$lipid
    data <- data$data
  }
  if (!lipid_col %in% names(data))
    stop("Column ", sQuote(lipid_col), " (lipid_col) not found in 'data'.", call. = FALSE)
  nm <- as.character(data[[lipid_col]])
  cls <- data$LipidClass
  gpl <- !is.na(data$LipidCategory_LMAPS) & data$LipidCategory_LMAPS == "Glycerophospholipids"
  eth <- if ("is_ether" %in% names(data)) data$is_ether else grepl(" O$", cls)
  merged <- grepl(" | ", nm, fixed = TRUE)
  pl <- if ("is_plasmalogen" %in% names(data)) data$is_plasmalogen else grepl("[ (]P-", nm)
  # Lysophospholipids carry one acyl chain: they are not diacyl lipids and
  # must not sit in the reference group of the ether-versus-diacyl contrast
  lyso <- gpl & !eth & grepl("^(L[A-Z]|Lyso)", cls)
  data$str_linkage <- ifelse(!gpl, NA, ifelse(lyso, "lyso (monoacyl)", ifelse(!eth, "diacyl",
                      ifelse(merged, "ether (O-/P- not resolved)",
                      ifelse(pl, "plasmalogen (P-)", "alkyl ether (O-)")))))
  sph <- !is.na(data$LipidCategory_LMAPS) & data$LipidCategory_LMAPS == "Sphingolipids"
  data$str_sphingoid_base <- NA_character_
  data$str_sphingoid_base[sph] <- vapply(nm[sph], .sphingoid_base, character(1L))
  # Structurally relevant chain: one analysed chain per lipid (sn-2, N-acyl,
  # single); for all-chain classes the most unsaturated / longest chain.
  data$str_chain_unsat <- NA_character_; data$str_chain_length <- NA_character_
  data$str_chain_basis <- NA_character_
  pr <- chains$parsed
  if (!is.null(pr) && nrow(pr)) {
    key <- if (".lipid_id" %in% names(pr)) pr$.lipid_id else pr[[1L]]
    dkey <- if (".lipid_id" %in% names(data)) data$.lipid_id else nm
    mx_cs <- tapply(pr$analysis_chain_cs, key, max)
    mx_cl <- tapply(pr$analysis_chain_cl, key, max)
    ct <- tapply(pr$chain_type, key, `[`, 1L)
    m <- match(dkey, names(mx_cs))
    data$str_chain_unsat  <- .unsat_bin(as.vector(mx_cs)[m])
    data$str_chain_length <- .length_bin(as.vector(mx_cl)[m])
    basis <- c(sn2 = "sn-2 chain", nacyl = "N-acyl chain", single = "acyl chain",
               long_format = "all chains")
    data$str_chain_basis <- unname(basis[as.vector(ct)[m]])
  }
  data
}

#' Structure-defined lipid set enrichment
#'
#' Tests lipid sets defined by structure \emph{within} their parent group,
#' with the same engines as \code{\link{run_lsea}}:
#' \describe{
#'   \item{Linkage}{within glycerophospholipids: diacyl, lyso (monoacyl),
#'     alkyl ether (O-), plasmalogen (P-). Ether species whose O-/P- notation
#'     cannot be distinguished (one peak annotated as both) form their own
#'     group.}
#'   \item{Sphingoid base}{within sphingolipids: d18:0, d18:1, d18:2, ...}
#'   \item{Chain unsaturation and chain length, within each lipid class}{on
#'     the structurally relevant chain: sn-2 for PC, PE and ether
#'     glycerophospholipids; N-acyl for sphingolipids; the single chain of
#'     lyso lipids, acylcarnitines and cholesteryl esters; for classes analysed
#'     on all chains (TG, DG, PI, ...) the most unsaturated and the longest
#'     chain. Example: "PC with a polyunsaturated sn-2 chain" versus the other
#'     PC with a resolved sn-2 chain.}
#' }
#' Each set is compared with all the other eligible lipids of its parent
#' group, so a result means "within PC, species with a polyunsaturated sn-2
#' chain changed more than other PC", independent of the change of PC as a
#' whole. For linkage this is one group against the rest: plasmalogens are
#' compared with the diacyl, lyso and alkyl-ether glycerophospholipids
#' together, not with the diacyl lipids alone (\code{Size} and
#' \code{Background_size} give the two counts).
#' P-values are adjusted (Benjamini-Hochberg) across all structure-defined
#' sets together.
#'
#' @param data The output of \code{\link{prepare_lipids}}, or its
#'   \code{$data}. With a prepared object the columns chosen in
#'   \code{prepare_lipids()} (lipid, fold change, p-value, t) are used
#'   unless they are given here; with a plain \code{data.frame} the
#'   defaults apply.
#' @param chains Output of \code{\link{parse_lipid_chains}}; computed if
#'   \code{NULL}.
#' @param lipid_col Lipid name column.
#' @param min_n Minimum set size, and minimum number of other lipids in the
#'   parent group.
#' @param camera Optional camera inputs, as in \code{\link{run_lsea}}.
#' @param ... Passed to \code{\link{run_lsea}} (\code{engine},
#'   \code{primary_engine}, \code{rank_metric}, \code{fdr_thresh},
#'   \code{n_perm}, \code{seed}, labels, \code{fc_col}, \code{pval_col},
#'   \code{t_col}). \code{group_cols}, \code{lipid_id_col} and
#'   \code{camera_sensitivity} are set by this function.
#' @return A list: \code{combined} (one row per set, with \code{Parent},
#'   \code{Feature}, \code{Group}, \code{Background_size} and the
#'   \code{run_lsea} columns), \code{features} (per-lipid structural
#'   annotation) and \code{params}.
#' @examples
#' f <- system.file("extdata", "lipidr_example1.csv", package = "easyLSEA")
#' d <- subset(read.csv(f), Class %in% c("Cer", "SM"))
#' prep <- prepare_lipids(d, lipid_col = "Molecule", verbose = FALSE)
#' st <- run_structure_sets(prep, lipid_col = "Molecule", engine = "ks",
#'                          n_perm = 100L)
#' head(st$combined[, c("Parent", "Feature", "Group", "Size", "FDR_primary")])
#' @export
run_structure_sets <- function(data, chains = NULL, lipid_col = "LipidName",
                               min_n = 5L, camera = NULL, ...) {
  dots <- list(...)
  # run_lsea() is always called quietly here, with the set column, the IDs
  # and the sizes fixed by this function
  dots$verbose <- NULL
  fixed <- intersect(names(dots), c("data", "group_cols", "lipid_id_col", "camera_sensitivity"))
  if (length(fixed))
    stop("Argument(s) set by run_structure_sets() itself: ", paste(fixed, collapse = ", "),
         ".", call. = FALSE)
  # A prepared object carries the columns chosen in prepare_lipids(). They
  # are passed on unless given here; an explicit value takes precedence.
  rec <- NULL
  if (inherits(data, "easyLSEA_prepared")) {
    rec <- data$qc$columns
    if (missing(lipid_col)) lipid_col <- rec$lipid
    inherit <- c(fc_col = "fc", pval_col = "pval", t_col = "t")
    for (a in names(inherit))
      if (!a %in% names(dots)) dots[a] <- list(rec[[inherit[[a]]]])
    data <- data$data
  }
  if (is.null(chains))
    chains <- suppressMessages(parse_lipid_chains(
      data, lipid_col = lipid_col, fc_col = dots$fc_col %||% "logFC",
      adj_pval_col = if (is.null(rec)) "adj.P.Val" else rec$adj_pval,
      aveexpr_col = if (is.null(rec)) "AveExpr" else rec$aveexpr))
  feat <- structure_features(data, chains, lipid_col = lipid_col)
  if (!".lipid_id" %in% names(feat)) feat$.lipid_id <- make.unique(as.character(feat[[lipid_col]]))
  universes <- list(
    list(parent = "Glycerophospholipids", rows = !is.na(feat$str_linkage),
         col = "str_linkage", feature = "Linkage"),
    list(parent = "Sphingolipids", rows = !is.na(feat$str_sphingoid_base),
         col = "str_sphingoid_base", feature = "Sphingoid base"))
  for (cls in sort(unique(feat$LipidClass[!is.na(feat$str_chain_unsat)]))) {
    rows <- !is.na(feat$LipidClass) & feat$LipidClass == cls & !is.na(feat$str_chain_unsat)
    basis <- feat$str_chain_basis[rows][1L]
    universes <- c(universes, list(
      list(parent = cls, rows = rows, col = "str_chain_unsat",
           feature = paste0("Unsaturation, ", if (basis == "all chains")
             "most unsaturated acyl chain" else basis)),
      list(parent = cls, rows = rows, col = "str_chain_length",
           feature = paste0("Length, ", if (basis == "all chains")
             "longest acyl chain" else basis))))
  }
  res <- list(); failed <- list()
  for (u in universes) {
    sub <- feat[u$rows, , drop = FALSE]
    tab <- table(sub[[u$col]])
    ok <- names(tab)[tab >= min_n & (nrow(sub) - tab) >= min_n]
    if (length(tab) < 2L || !length(ok)) next
    # Two complementary groups give the same test twice: keep the smaller one
    if (length(tab) == 2L && length(ok) == 2L)
      ok <- names(sort(tab[ok]))[1L]
    sub$.str_group <- ifelse(sub[[u$col]] %in% ok, sub[[u$col]], NA)
    cam <- camera
    if (!is.null(cam)) cam$y <- cam$y[sub$.lipid_id, , drop = FALSE]
    r <- tryCatch(suppressWarnings(do.call(run_lsea, c(list(
      data = sub, group_cols = ".str_group", lipid_id_col = ".lipid_id",
      min_n = min_n, camera = cam, camera_sensitivity = NULL, verbose = FALSE), dots))),
      error = function(e) e)
    if (inherits(r, "error")) {
      # A failed test is reported, never dropped silently
      failed[[length(failed) + 1L]] <- data.frame(Parent = u$parent, Feature = u$feature,
        reason = conditionMessage(r), stringsAsFactors = FALSE)
      next
    }
    cmb <- r$combined
    cmb$Parent <- u$parent; cmb$Feature <- u$feature
    cmb$Background_size <- nrow(sub) - cmb$Size
    cmb$Level <- "Structure"
    res[[length(res) + 1L]] <- cmb
    params <- r$params
  }
  failed <- if (length(failed)) do.call(rbind, failed) else
    data.frame(Parent = character(), Feature = character(), reason = character())
  if (nrow(failed))
    warning(nrow(failed), " structure-defined test(s) could not be run; see $failed.",
            call. = FALSE)
  if (!length(res)) return(list(combined = data.frame(), features = feat, params = NULL,
                                failed = failed))
  cols <- Reduce(intersect, lapply(res, names))
  cmb <- do.call(rbind, lapply(res, `[`, cols))
  fdr <- params$fdr_thresh
  cmb$FDR_primary <- stats::p.adjust(cmb$P_primary, method = "BH")
  cmb$Significant <- !is.na(cmb$FDR_primary) & cmb$FDR_primary < fdr
  cmb$Concordance <- NULL
  cmb$Set <- paste0(cmb$Parent, ": ", cmb$Group)
  front <- c("Parent", "Feature", "Group", "Set", "Size", "Background_size",
             "Primary_engine", "Direction", "P_primary", "FDR_primary", "Significant")
  cmb <- cmb[order(cmb$P_primary), c(front, setdiff(names(cmb), c(front, "Level")))]
  rownames(cmb) <- NULL
  list(combined = cmb, features = feat, failed = failed,
       params = c(params, list(p_adjust = "BH across all structure-defined sets")))
}

#' Plot structure-defined set results
#'
#' @param structure_result Output of \code{\link{run_structure_sets}}. Sets
#'   whose effect cannot be estimated are left out with a warning;
#'   \code{NULL} is returned when no set can be drawn.
#' @param publication Drop the subtitle.
#' @param base_size Base font size.
#' @param style A style from \code{\link{lsea_style}}.
#' @return A \code{ggplot}, or \code{NULL} when there are no sets.
#' @export
plot_structure_sets <- function(structure_result, publication = FALSE, base_size = NULL,
                                style = NULL) {
  st <- .resolve_style(style, base_size)
  d <- structure_result$combined
  if (is.null(d) || !nrow(d)) return(NULL)
  pr <- structure_result$params
  ef <- .engine_effect(d, pr$primary_engine)
  d$effect <- ef$x
  d$lab <- paste0(d$Set, "  (n=", d$Size, " vs ", d$Background_size, ")")
  # A set without an estimable effect (Hedges' g with no spread of the fold
  # changes) has no position on the x axis. It stays in the table, is left
  # out of the figure and is named in a warning; with nothing left to draw
  # the function returns NULL.
  no_effect <- !is.finite(d$effect)
  if (any(no_effect))
    warning("Not shown, no estimable effect: ", paste(d$Set[no_effect], collapse = ", "),
            ". See $combined.", call. = FALSE)
  d <- d[!no_effect, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d <- d[order(d$Feature, d$effect), ]
  d$lab <- factor(d$lab, levels = unique(d$lab))
  d$fill_val <- as.numeric(ifelse(d$Significant, d$effect, NA_real_))
  lim <- max(abs(d$effect), 1e-8)
  d$panel <- sub(",.*$", "", d$Feature)
  p <- ggplot2::ggplot(d, ggplot2::aes(effect, lab)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    ggplot2::geom_point(ggplot2::aes(size = Size, fill = fill_val,
                                     colour = ifelse(Significant, "sig", "ns")),
                        shape = 21, stroke = 0.7) +
    ggplot2::facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_fill_gradient2(low = st$low, mid = st$mid, high = st$high,
                                  midpoint = 0, limits = c(-lim, lim), na.value = "white",
                                  name = "Effect\n(significant)") +
    ggplot2::scale_colour_manual(values = c(sig = "black", ns = "grey55"),
                                 labels = c(sig = paste0("FDR < ", pr$fdr_thresh), ns = "not significant"),
                                 name = NULL) +
    ggplot2::scale_size_continuous(range = c(2.5, 8), name = "Lipids") +
    ggplot2::labs(title = "Structure-defined lipid sets", x = ef$lab, y = NULL,
                  subtitle = if (!publication) paste0(
                    "Each set versus the other lipids of its parent group \u00b7 ",
                    pr$primary_engine, ", BH across all structure sets")) +
    .theme_pub(st) +
    ggplot2::theme(strip.text.y = ggplot2::element_text(angle = 0))
  attr(p, "n_sets") <- nrow(d)
  .finish_plot(p, st)
}
