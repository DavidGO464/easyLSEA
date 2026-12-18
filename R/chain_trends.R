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
#' and are exploratory.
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
#' @param fc_col Log2 fold-change column.
#' @param min_lipids Minimum number of lipids per class.
#' @param n_perm Permutations.
#' @param seed RNG seed.
#' @param verbose Print a summary.
#' @return A data.frame, one row per class x level x axis.
#' @export
chain_trends <- function(chains_result, fc_col = "logFC", min_lipids = 5L,
                         n_perm = 2000L, seed = 42L, verbose = TRUE) {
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
  # A species-level test identical to the molecular one (single-chain classes)
  # is the same test; keep it once.
  k <- paste(res$LipidClass, res$axis, res$n_lipids, signif(res$spearman_rho, 10))
  res <- res[!(res$level == "species" & k %in% k[res$level == "molecular"]), , drop = FALSE]
  res$FDR <- stats::p.adjust(res$perm_pval, method = "BH")
  attr(res, "n_perm") <- n_perm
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
  if (inherits(data, "easyLSEA_prepared")) data <- data$data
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
#'   \item{Linkage}{within glycerophospholipids: diacyl, alkyl ether (O-),
#'     plasmalogen (P-). Ether species whose O-/P- notation cannot be
#'     distinguished (one peak annotated as both) form their own group.}
#'   \item{Sphingoid base}{within sphingolipids: d18:0, d18:1, d18:2, ...}
#'   \item{Chain unsaturation and chain length, within each lipid class}{on
#'     the structurally relevant chain: sn-2 for PC, PE and ether
#'     glycerophospholipids; N-acyl for sphingolipids; the single chain of
#'     lyso lipids, acylcarnitines and cholesteryl esters; for classes analysed
#'     on all chains (TG, DG, PI, ...) the most unsaturated and the longest
#'     chain. Example: "PC with a polyunsaturated sn-2 chain" versus the other
#'     PC with a resolved sn-2 chain.}
#' }
#' Each set is compared with the other lipids of its parent group, so a
#' result means "within PC, species with a polyunsaturated sn-2 chain changed
#' more than other PC", independent of the change of PC as a whole.
#' P-values are adjusted (Benjamini-Hochberg) across all structure-defined
#' sets together.
#'
#' @param data Analysed lipid table (\code{prepare_lipids(...)$data}) or an
#'   \code{easyLSEA_prepared} object.
#' @param chains Output of \code{\link{parse_lipid_chains}}; computed if
#'   \code{NULL}.
#' @param lipid_col Lipid name column.
#' @param min_n Minimum set size, and minimum number of other lipids in the
#'   parent group.
#' @param camera Optional camera inputs, as in \code{\link{run_lsea}}.
#' @param ... Passed to \code{\link{run_lsea}} (\code{engine},
#'   \code{primary_engine}, \code{rank_metric}, \code{fdr_thresh},
#'   \code{n_perm}, \code{seed}, labels, column names).
#' @return A list: \code{combined} (one row per set, with \code{Parent},
#'   \code{Feature}, \code{Group}, \code{Background_size} and the
#'   \code{run_lsea} columns), \code{features} (per-lipid structural
#'   annotation) and \code{params}.
#' @examples
#' f <- system.file("extdata", "lipidr_example1.csv", package = "easyLSEA")
#' prep <- prepare_lipids(read.csv(f), lipid_col = "Molecule", verbose = FALSE)
#' st <- run_structure_sets(prep, lipid_col = "Molecule", engine = "ks",
#'                          n_perm = 100L)
#' head(st$combined[, c("Parent", "Feature", "Group", "Size", "FDR_primary")])
#' @export
run_structure_sets <- function(data, chains = NULL, lipid_col = "LipidName",
                               min_n = 5L, camera = NULL, ...) {
  if (inherits(data, "easyLSEA_prepared")) data <- data$data
  if (is.null(chains))
    chains <- suppressMessages(parse_lipid_chains(data, lipid_col = lipid_col))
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
  dots <- list(...)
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
#' @param structure_result Output of \code{\link{run_structure_sets}}.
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
  d <- d[order(d$Feature, d$effect), ]
  d$lab <- factor(d$lab, levels = unique(d$lab))
  d$fill_val <- ifelse(d$Significant, d$effect, NA)
  lim <- max(abs(d$effect), na.rm = TRUE)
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
