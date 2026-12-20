# R/prepare.R
# Pre-test quality control: everything that decides WHICH lipids enter the
# ranked list and the sets, in one documented, logged step.

#' Prepare a differential-analysis table for lipid set enrichment
#'
#' Runs the quality-control steps that decide which lipids are tested, before
#' any statistics are computed, and records every decision in a QC log:
#' \enumerate{
#'   \item rows with a missing statistic are removed;
#'   \item internal standards are removed (from a mapped flag column and/or
#'     their names: deuterium or 13C labels, "ISTD");
#'   \item lipids are annotated (class, LIPID MAPS category, functional
#'     category), or a user-supplied class column is used;
#'   \item ether lipids get their own classes ("PC O", "PE O", ...) unless
#'     \code{ether = "merge"};
#'   \item repeated measurements of the same lipid (same name after removing
#'     acquisition suffixes such as " NEG" or " ID264") are collapsed;
#'   \item features with identical statistics (one peak annotated twice, e.g.
#'     the isobaric PC(O-38:2) and PC(P-38:1)) are collapsed into one feature;
#'   \item unannotated features (Unknown, Unclassified, Ambiguous) are never
#'     tested as a set and, by default, are removed from the ranked list.
#' }
#'
#' @param data A \code{data.frame}, one row per lipid feature, typically a
#'   limma \code{topTable} or \code{lipidr::de_analysis()} result.
#' @param lipid_col,fc_col Names of the lipid-name and log2 fold-change
#'   columns.
#' @param pval_col,t_col,aveexpr_col,adj_pval_col Names of the raw p-value,
#'   moderated t, average log2 abundance and adjusted p-value columns. Each is
#'   used only if present; set to \code{NULL} to ignore.
#' @param class_col Optional column with a lipid class assigned upstream
#'   (e.g. lipidr's \code{Class}). When given, it is used instead of the
#'   built-in annotator, after the internal-standard and ether checks. Rows
#'   where it is empty keep the built-in annotation.
#' @param istd_col Optional logical column flagging internal standards (e.g.
#'   lipidr's \code{istd}). If \code{NULL}, a column named \code{istd},
#'   \code{is_istd} or \code{ISTD} is used when present. Names are always
#'   checked as well.
#' @param annotator \code{"internal"} (built-in classifier) or
#'   \code{"lipidAnnotator"} (full LIPID MAPS parser, \code{annotate_lipid()}).
#' @param ether \code{"separate"} (default): ether lipids form their own
#'   classes, because they are made by a distinct, peroxisome-dependent
#'   pathway. \code{"merge"}: ether lipids are pooled with their diacyl class.
#' @param dedup Policy for repeated measurements of the same lipid:
#'   \code{"max_abundance"} (default) keeps the row with the highest average
#'   abundance; \code{"first"} keeps the first row; \code{"mean"} averages the
#'   numeric columns (averaged p-values are not valid p-values, so use this
#'   only with \code{rank_metric = "logFC"} or \code{"t"});
#'   \code{"none"} keeps every row. Rows are never chosen by p-value.
#' @param collapse_identical Logical. Collapse features whose statistics are
#'   identical (log2FC and at least one of p-value, t or average abundance).
#' @param acquisition_suffixes Regular expressions removed from names before
#'   duplicates are detected. Default: polarity tags and \code{" ID"} followed by a number.
#' @param keep_unannotated_in_background Logical. Keep unannotated features in
#'   the ranked list (never as a set). Default \code{FALSE}.
#' @param verbose Logical. Print a short QC summary.
#'
#' @return An object of class \code{easyLSEA_prepared}: a list with
#'   \describe{
#'     \item{\code{data}}{The analysis table: input columns plus annotation
#'       columns, \code{is_ether}, \code{.lipid_id} (unique feature ID used in
#'       sets) and \code{.row} (row of the input it came from).}
#'     \item{\code{qc}}{The QC log: \code{removed} (one row per removed input
#'       row with the reason), \code{duplicates}, \code{identical},
#'       \code{counts}, \code{columns} and \code{settings}.}
#'   }
#'
#' @examples
#' f <- system.file("extdata", "lipidr_example1.csv", package = "easyLSEA")
#' d <- read.csv(f)
#' prep <- prepare_lipids(d, lipid_col = "Molecule")
#' prep
#' head(prep$qc$removed)
#'
#' @export
prepare_lipids <- function(
    data,
    lipid_col      = "LipidName",
    fc_col         = "logFC",
    pval_col       = "P.Value",
    t_col          = "t",
    aveexpr_col    = "AveExpr",
    adj_pval_col   = "adj.P.Val",
    class_col      = NULL,
    istd_col       = NULL,
    annotator      = c("internal", "lipidAnnotator"),
    ether          = c("separate", "merge"),
    dedup          = c("max_abundance", "first", "mean", "none"),
    collapse_identical = TRUE,
    acquisition_suffixes = c("\\s+(NEG|POS)$", "\\s+ID[0-9]+$"),
    keep_unannotated_in_background = FALSE,
    verbose        = TRUE
) {
  annotator <- match.arg(annotator)
  ether     <- match.arg(ether)
  dedup     <- match.arg(dedup)

  # -- Columns ------------------------------------------------------------------
  if (!is.data.frame(data))
    stop("'data' must be a data.frame, not ", class(data)[[1L]], ".", call. = FALSE)
  for (cl in c(lipid_col, fc_col))
    if (!cl %in% names(data))
      stop("Column ", sQuote(cl), " not found in 'data'. Available columns: ",
           paste(sQuote(names(data)), collapse = ", "), call. = FALSE)
  if (!is.numeric(data[[fc_col]]))
    stop("Column ", sQuote(fc_col), " must be numeric.", call. = FALSE)
  for (cl in c(lipid_col, fc_col))
    if (sum(names(data) == cl) > 1L)
      stop("Column ", sQuote(cl), " occurs more than once in 'data'.", call. = FALSE)
  opt <- function(x, default, arg) .opt_col(data, x, default, arg)
  pval_col <- opt(pval_col, "P.Value", "pval_col"); t_col <- opt(t_col, "t", "t_col")
  aveexpr_col <- opt(aveexpr_col, "AveExpr", "aveexpr_col")
  adj_pval_col <- opt(adj_pval_col, "adj.P.Val", "adj_pval_col")
  if (!is.null(class_col) && !class_col %in% names(data))
    stop("class_col ", sQuote(class_col), " not found in 'data'.", call. = FALSE)
  if (is.null(istd_col))
    istd_col <- intersect(c("istd", "is_istd", "ISTD"), names(data))[1L]
  if (!is.na(istd_col %||% NA) && !istd_col %in% names(data))
    stop("istd_col ", sQuote(istd_col), " not found in 'data'.", call. = FALSE)
  if (is.na(istd_col %||% NA)) istd_col <- NULL

  df <- data
  df[[lipid_col]] <- trimws(as.character(df[[lipid_col]]))
  df$.row <- seq_len(nrow(df))
  removed <- list()
  drop_rows <- function(idx, reason, detail = "") {
    if (!any(idx)) return(invisible())
    removed[[length(removed) + 1L]] <<- data.frame(
      .row = df$.row[idx], name = df[[lipid_col]][idx], reason = reason,
      detail = rep_len(detail, sum(idx)), stringsAsFactors = FALSE)
    df <<- df[!idx, , drop = FALSE]
  }

  # -- 1. Missing statistics ----------------------------------------------------
  stat_cols <- c(fc_col, pval_col, t_col)
  na_stat <- Reduce(`|`, lapply(stat_cols, function(cl) is.na(df[[cl]])))
  na_stat <- na_stat | is.na(df[[lipid_col]]) | df[[lipid_col]] == ""
  drop_rows(na_stat, "missing_statistic_or_name")

  # -- 2. Internal standards ----------------------------------------------------
  by_name <- .is_istd_name(df[[lipid_col]])
  by_col  <- if (!is.null(istd_col)) .as_flag(df[[istd_col]]) else rep(FALSE, nrow(df))
  istd_detail <- ifelse(by_col & by_name, paste0("flag column '", istd_col, "' and name"),
                        ifelse(by_col, paste0("flag column '", istd_col, "'"), "name pattern"))
  idx <- by_name | by_col
  if (any(idx)) {
    removed[[length(removed) + 1L]] <- data.frame(
      .row = df$.row[idx], name = df[[lipid_col]][idx], reason = "internal_standard",
      detail = istd_detail[idx], stringsAsFactors = FALSE)
    df <- df[!idx, , drop = FALSE]
  }

  # -- 3. Annotation ------------------------------------------------------------
  ann <- annotate_lipids(df, lipid_col = lipid_col, method = annotator,
                         verbose = FALSE)
  eth <- lapply(df[[lipid_col]], .ether_info)
  ann$is_ether       <- vapply(eth, `[[`, logical(1L), "is_ether")
  ann$is_plasmalogen <- vapply(eth, `[[`, logical(1L), "plasmalogen")
  if (annotator == "lipidAnnotator") {
    # annotate_lipid() flags ether species but keeps the diacyl class
    fix <- ann$is_ether & !grepl(" O$", ann$LipidClass) &
      !ann$LipidClass %in% .UNANNOTATED
    ann$LipidClass[fix] <- paste(ann$LipidClass[fix], "O")
  }
  ann$Class_source <- annotator
  # One name for sphingoid bases and their phosphates, whichever annotator
  ann$LipidClass[ann$LipidClass %in% c("So1P", "Sa1P", "S1P", "Sph1P")] <- "SPBP"
  ann$LipidClass[ann$LipidClass %in% c("So", "Sa", "Sph", "SPH")] <- "SPB"
  if (!is.null(class_col)) {
    user_cls <- trimws(as.character(df[[class_col]]))
    user_cls[user_cls == ""] <- NA
    fix <- !is.na(user_cls) & ann$is_ether & !grepl("\\s?O$", user_cls)
    user_cls[fix] <- paste(user_cls[fix], "O")
    # Categories come from the name; fall back to the class when the name
    # cannot be annotated.
    no_cat <- ann$LipidCategory_LMAPS %in% .UNANNOTATED & !is.na(user_cls)
    if (any(no_cat)) {
      cat_from_cls <- .annotate_internal(paste0(sub(" O$", "", user_cls[no_cat]), " 0:0"))
      for (k in c("LipidCategory_LMAPS", "LipidCategory_functional", "LipidCategory"))
        ann[[k]][no_cat] <- cat_from_cls[[k]]
    }
    # Where the user's column is empty, the built-in annotation is kept
    ann$Class_source <- ifelse(is.na(user_cls), annotator, paste0("column '", class_col, "'"))
    ann$LipidClass   <- ifelse(is.na(user_cls), ann$LipidClass, user_cls)
  }
  if (ether == "merge") ann$LipidClass <- sub(" O$", "", ann$LipidClass)
  df <- ann

  # -- 4. Repeated measurements of the same lipid -------------------------------
  key <- gsub("\\s+", " ", df[[lipid_col]])
  for (rx in acquisition_suffixes) key <- sub(rx, "", key, perl = TRUE, ignore.case = TRUE)
  key <- tolower(trimws(key))
  dup_log <- data.frame()
  if (dedup != "none" && anyDuplicated(key)) {
    rule <- dedup
    if (dedup == "max_abundance" && is.null(aveexpr_col)) {
      rule <- "first"
      if (verbose) message("No average-abundance column: duplicates resolved with dedup = 'first'.")
    }
    keep <- rep(TRUE, nrow(df))
    kept_as <- rep(NA_character_, nrow(df))
    for (k in unique(key[duplicated(key)])) {
      ii <- which(key == k)
      pick <- switch(rule,
        max_abundance = ii[which.max(df[[aveexpr_col]][ii])],
        first = ii[[1L]],
        mean  = ii[[1L]])
      if (rule == "mean") {
        num <- vapply(df, is.numeric, logical(1L))
        num[c(".row")] <- FALSE
        for (cl in names(df)[num]) df[[cl]][pick] <- mean(df[[cl]][ii], na.rm = TRUE)
      }
      keep[setdiff(ii, pick)] <- FALSE
      kept_as[setdiff(ii, pick)] <- df[[lipid_col]][pick]
      dup_log <- rbind(dup_log, data.frame(
        kept = df[[lipid_col]][pick],
        collapsed = paste(df[[lipid_col]][setdiff(ii, pick)], collapse = "; "),
        n = length(ii), rule = rule, stringsAsFactors = FALSE))
    }
    idx <- !keep
    removed[[length(removed) + 1L]] <- data.frame(
      .row = df$.row[idx], name = df[[lipid_col]][idx], reason = "duplicate_measurement",
      detail = paste0("same lipid as '", kept_as[idx], "'; rule = ", rule),
      stringsAsFactors = FALSE)
    df <- df[keep, , drop = FALSE]
    key <- key[keep]
  }

  # -- 5. Identical statistics: one peak annotated twice ------------------------
  ident_log <- data.frame()
  id_cols <- c(fc_col, pval_col, t_col, aveexpr_col)
  if (collapse_identical && length(id_cols) >= 2L) {
    sig <- do.call(paste, c(lapply(id_cols, function(cl) sprintf("%.12g", df[[cl]])), sep = "|"))
    if (anyDuplicated(sig)) {
      keep <- rep(TRUE, nrow(df))
      for (s in unique(sig[duplicated(sig)])) {
        ii <- which(sig == s)
        cls <- unique(df$LipidClass[ii])
        new_name <- paste(df[[lipid_col]][ii], collapse = " | ")
        if (length(cls) > 1L) {
          df$LipidClass[ii[[1L]]] <- "Ambiguous"
          for (k in c("LipidCategory_LMAPS", "LipidCategory_functional", "LipidCategory"))
            if (length(unique(df[[k]][ii])) > 1L) df[[k]][ii[[1L]]] <- "Ambiguous"
        }
        ident_log <- rbind(ident_log, data.frame(
          feature = new_name, n = length(ii),
          class = if (length(cls) > 1L) paste0("Ambiguous (", paste(cls, collapse = "/"), ")") else cls,
          stringsAsFactors = FALSE))
        removed[[length(removed) + 1L]] <- data.frame(
          .row = df$.row[ii[-1L]], name = df[[lipid_col]][ii[-1L]],
          reason = "identical_statistics", detail = paste0("merged into '", new_name, "'"),
          stringsAsFactors = FALSE)
        df[[lipid_col]][ii[[1L]]] <- new_name
        keep[ii[-1L]] <- FALSE
      }
      df <- df[keep, , drop = FALSE]
    }
  }

  # -- 6. Unannotated features --------------------------------------------------
  unann <- is.na(df$LipidClass) | df$LipidClass %in% .UNANNOTATED
  if (keep_unannotated_in_background) {
    df$LipidClass[unann] <- NA
  } else {
    idx <- unann
    if (any(idx)) {
      removed[[length(removed) + 1L]] <- data.frame(
        .row = df$.row[idx], name = df[[lipid_col]][idx], reason = "unannotated",
        detail = ifelse(df$LipidClass[idx] %in% "Ambiguous",
                        "members of different classes", "class could not be assigned"),
        stringsAsFactors = FALSE)
      df <- df[!idx, , drop = FALSE]
    }
  }
  for (k in c("LipidCategory_LMAPS", "LipidCategory_functional", "LipidCategory"))
    df[[k]][df[[k]] %in% .UNANNOTATED] <- NA

  # -- 7. Unique feature IDs ----------------------------------------------------
  df$.lipid_id <- make.unique(df[[lipid_col]], sep = " #")
  rownames(df) <- NULL

  removed_df <- if (length(removed)) do.call(rbind, removed) else
    data.frame(.row = integer(), name = character(), reason = character(),
               detail = character(), stringsAsFactors = FALSE)
  removed_df <- removed_df[order(removed_df$.row), , drop = FALSE]
  rownames(removed_df) <- NULL

  counts <- c(
    input                = nrow(data),
    missing_statistic    = sum(removed_df$reason == "missing_statistic_or_name"),
    internal_standard    = sum(removed_df$reason == "internal_standard"),
    duplicate_measurement = sum(removed_df$reason == "duplicate_measurement"),
    identical_statistics = sum(removed_df$reason == "identical_statistics"),
    unannotated          = sum(removed_df$reason == "unannotated"),
    analysed             = nrow(df),
    unannotated_in_background = sum(is.na(df$LipidClass)),
    ether                = sum(df$is_ether)
  )

  out <- structure(list(
    data = df,
    qc = list(
      removed    = removed_df,
      duplicates = dup_log,
      identical  = ident_log,
      counts     = counts,
      class_counts = sort(table(df$LipidClass, useNA = "no"), decreasing = TRUE),
      columns    = list(lipid = lipid_col, fc = fc_col, pval = pval_col, t = t_col,
                        aveexpr = aveexpr_col, adj_pval = adj_pval_col,
                        class = class_col, istd = istd_col),
      settings   = list(annotator = annotator, ether = ether, dedup = dedup,
                        collapse_identical = collapse_identical,
                        acquisition_suffixes = acquisition_suffixes,
                        keep_unannotated_in_background = keep_unannotated_in_background)
    )), class = "easyLSEA_prepared")
  if (verbose) print(out)
  out
}

#' @export
print.easyLSEA_prepared <- function(x, ...) {
  k <- x$qc$counts
  cat("-- easyLSEA prepared data ", strrep("-", 34), "\n", sep = "")
  cat(sprintf("  Input rows              : %d\n", k[["input"]]))
  cat(sprintf("  Missing statistic/name  : %d removed\n", k[["missing_statistic"]]))
  cat(sprintf("  Internal standards      : %d removed\n", k[["internal_standard"]]))
  cat(sprintf("  Repeated measurements   : %d collapsed\n", k[["duplicate_measurement"]]))
  cat(sprintf("  Identical statistics    : %d merged\n", k[["identical_statistics"]]))
  cat(sprintf("  Unannotated             : %d removed\n", k[["unannotated"]]))
  cat(sprintf("  Analysed features       : %d (%d ether)\n", k[["analysed"]], k[["ether"]]))
  cc <- x$qc$class_counts
  if (length(cc)) cat("  Classes: ", paste(names(cc), cc, sep = "=", collapse = ", "), "\n", sep = "")
  invisible(x)
}

#' Coerce a flag column (logical, 0/1, "TRUE"/"yes") to logical
#' @noRd
.as_flag <- function(x) {
  if (is.logical(x)) return(!is.na(x) & x)
  if (is.numeric(x)) return(!is.na(x) & x != 0)
  tolower(trimws(as.character(x))) %in% c("true", "t", "yes", "y", "1", "istd")
}

#' @noRd
`%||%` <- function(a, b) if (is.null(a)) b else a
