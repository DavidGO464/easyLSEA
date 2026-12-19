# R/lipid_table.R
# One row per lipid: the structural summary table.

#' Chain tokens of a lipid name
#'
#' @return data.frame(chain, carbons, double_bonds, db_positions, prefix) with
#'   attributes \code{sep} ("/", "_" or NA) and \code{resolved}.
#' @noRd
.chain_tokens <- function(name) {
  x <- .clean_chain_name(name)
  # "DG 30:0 (14:0/16:0/0:0)": the resolved chains are inside the parentheses
  m <- regmatches(x, regexec("[0-9]+:[0-9]+\\s*\\(([^()]*[0-9]+:[0-9]+[^()]*[/_][^()]*)\\)\\s*$", x))[[1L]]
  if (length(m) == 2L) x <- m[[2L]]
  rx <- "([dtm]?) ?([0-9]{1,2}):([0-9]{1,2})(;O?[0-9]?)?(\\(([0-9]+[EZez]?(?:[,.][0-9]+[EZez]?)*)\\))?"
  g <- gregexpr(rx, x, perl = TRUE)[[1L]]
  empty <- data.frame(chain = character(), carbons = integer(), double_bonds = integer(),
                      db_positions = character(), prefix = character(),
                      stringsAsFactors = FALSE)
  if (g[[1L]] == -1L) return(structure(empty, sep = NA_character_))
  st <- as.integer(g); en <- st + attr(g, "match.length") - 1L
  tok <- substring(x, st, en)
  parts <- regmatches(tok, regexec(rx, tok, perl = TRUE))
  df <- data.frame(
    prefix = vapply(parts, `[[`, character(1L), 2L),
    carbons = as.integer(vapply(parts, `[[`, character(1L), 3L)),
    double_bonds = as.integer(vapply(parts, `[[`, character(1L), 4L)),
    db_positions = toupper(gsub(".", ",", vapply(parts, `[[`, character(1L), 7L), fixed = TRUE)),
    stringsAsFactors = FALSE)
  df$chain <- paste0(df$prefix, df$carbons, ":", df$double_bonds)
  sep <- NA_character_
  if (nrow(df) > 1L) {
    between <- substring(x, en[-length(en)] + 1L, st[-1L] - 1L)
    sep <- if (any(grepl("/", between, fixed = TRUE))) "/" else
      if (any(grepl("_", between, fixed = TRUE))) "_" else NA_character_
    if (is.na(sep)) df <- df[1L, , drop = FALSE]     # unrelated second token
  }
  df <- df[!(df$carbons == 0L & df$double_bonds == 0L), , drop = FALSE]
  structure(df[, c("chain", "carbons", "double_bonds", "db_positions", "prefix")], sep = sep)
}

.SPHINGO_CLASSES <- c("SM", "Cer", "HexCer", "GlcCer", "GalCer", "Hex2Cer", "Hex3Cer",
                      "LacCer", "CerP", "CerPE", "SHexCer", "GM3", "PE-Cer")
.SINGLE_CLASSES  <- c("LPC", "LPE", "LPI", "LPG", "LPA", "LPS", "LPC O", "LPE O",
                      "CAR", "FFA", "FA", "CE", "MG", "MG O", "SPB", "SPBP")

#' Structural summary table, one row per lipid
#'
#' The table to read, filter and report: each lipid appears once, with its
#' class, linkage, sum composition and every fatty acyl chain in its own
#' column. A triacylglycerol is one row with three chains and their sum; a
#' lipid reported only as a sum composition is one row with the sum and no
#' chains. (The one-row-per-chain table used for the chain statistics is
#' \code{chains$parsed}.)
#'
#' @param x An \code{easyLSEA_result}, an \code{easyLSEA_prepared} object or
#'   an annotated data.frame.
#' @param chains Output of \code{\link{parse_lipid_chains}}; taken from
#'   \code{x} or computed when \code{NULL}.
#' @param lipid_col Lipid name column (detected for results and prepared
#'   objects).
#' @param detail \code{"standard"} (default): each chain as text
#'   (\code{"18:1"}) followed by its carbons and its double bonds as numeric
#'   columns. \code{"compact"}: chains as text only. \code{"full"}: also the
#'   double-bond positions of each chain in its own column.
#' @param stat_cols Names of the statistics columns to append when
#'   \code{stats = TRUE}; columns that are absent are skipped. For an
#'   \code{easyLSEA} result or a prepared object the default is the columns
#'   chosen there (\code{fc_col}, ...), so \code{lipid_table(result)} equals
#'   \code{result$lipid_table}.
#' @param stats Include the statistics columns (log2FC, t, p-values,
#'   abundance) when present.
#' @return A data.frame with one row per lipid:
#'   \describe{
#'     \item{\code{Lipid}, \code{LipidClass}, \code{LipidCategory}}{Name,
#'       class and LIPID MAPS category.}
#'     \item{\code{Linkage}}{For glycerophospholipids and glycerolipids:
#'       acyl (ester) only, alkyl ether (O-), plasmalogen (P-), or ether with
#'       O-/P- not resolved.}
#'     \item{\code{Sphingoid_base}}{For sphingolipids, e.g. \code{d18:1}.}
#'     \item{\code{Total_carbons}, \code{Total_double_bonds}, \code{Sum_composition}}{
#'       Sum over all chains (including the sphingoid base). For plasmalogen
#'       (P-) notation the vinyl-ether bond is counted.}
#'     \item{\code{N_chains}}{Number of chains the name resolves (0 for a
#'       sum-only name).}
#'     \item{\code{Chain_1}, \code{Chain_1_carbons}, \code{Chain_1_double_bonds}, ... \code{Chain_4...}}{
#'       Each chain, with its own number of carbons and of double bonds, as
#'       the name states them. \code{Chain_roles}
#'       says what they are: sn-1 | sn-2 when positions are stated ("/"),
#'       "positions not specified" for "_", sphingoid base | N-acyl for
#'       sphingolipids.}
#'     \item{\code{Double_bond_positions}}{Positions and geometry when the
#'       name gives them, e.g. \code{18:1(9Z); 18:2(9Z,12Z)}.}
#'     \item{\code{Structure_level}}{How much structure the name reports:
#'       sum composition, chains (positions not specified), chains with
#'       sn-positions, or double-bond positions.}
#'     \item{\code{Analysed_chain}, \code{Chain_analysis}}{Which chain entered
#'       the position-specific analysis, or why none did.}
#'   }
#' @examples
#' d <- data.frame(
#'   LipidName = c("TG 16:0_18:1_18:2", "TG 52:2", "DG 16:0/18:1",
#'                 "PC 16:0/20:4(5Z,8Z,11Z,14Z)", "PC O-34:1", "Cer d18:1/24:1"),
#'   logFC = c(0.4, 0.1, -0.2, 0.8, -0.5, 1.1))
#' prep <- prepare_lipids(d, pval_col = NULL, verbose = FALSE)
#' lipid_table(prep)
#' @export
lipid_table <- function(x, chains = NULL, lipid_col = NULL,
                        detail = c("standard", "compact", "full"), stats = TRUE,
                        stat_cols = c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")) {
  detail <- match.arg(detail)
  # A result or a prepared object records the statistics columns that were
  # chosen; they are shown unless 'stat_cols' is given
  rec <- .recorded_cols(x)
  if (missing(stat_cols) && !is.null(rec))
    stat_cols <- unlist(rec[c("fc", "aveexpr", "t", "pval", "adj_pval")], use.names = FALSE)
  if (inherits(x, "easyLSEA_result")) {
    chains <- chains %||% x$chains
    lipid_col <- lipid_col %||% x$meta$params$lipid_col
    data <- x$input$data
  } else if (inherits(x, "easyLSEA_prepared")) {
    lipid_col <- lipid_col %||% x$qc$columns$lipid
    data <- x$data
  } else data <- x
  lipid_col <- lipid_col %||% "LipidName"
  if (!is.data.frame(data) || !lipid_col %in% names(data))
    stop("Lipid name column ", sQuote(lipid_col), " not found.", call. = FALSE)
  if (!"LipidClass" %in% names(data))
    data <- prepare_lipids(data, lipid_col = lipid_col, verbose = FALSE,
                           pval_col = if ("P.Value" %in% names(data)) "P.Value" else NULL)$data
  if (is.null(chains))
    chains <- suppressMessages(parse_lipid_chains(data, lipid_col = lipid_col))
  nm <- as.character(data[[lipid_col]]); cls <- as.character(data$LipidClass)
  n <- nrow(data)
  feat <- structure_features(data, chains, lipid_col = lipid_col)
  is_eth <- if ("is_ether" %in% names(data)) data$is_ether else grepl(" O$", cls)
  gl <- !is.na(data$LipidCategory_LMAPS) & data$LipidCategory_LMAPS == "Glycerolipids"
  linkage <- feat$str_linkage
  linkage[!is.na(linkage) & linkage == "diacyl"] <- "acyl (ester)"
  linkage[gl] <- ifelse(is_eth[gl], "alkyl ether (O-)", "acyl (ester)")

  toks <- lapply(nm, .chain_tokens)
  sums <- t(vapply(nm, .sum_composition, numeric(2L)))
  out <- data.frame(Lipid = nm, LipidClass = cls,
                    LipidCategory = data$LipidCategory_LMAPS,
                    Linkage = linkage, Sphingoid_base = feat$str_sphingoid_base,
                    Total_carbons = as.integer(sums[, 1L]),
                    Total_double_bonds = as.integer(sums[, 2L]),
                    stringsAsFactors = FALSE)
  out$Sum_composition <- ifelse(is.na(out$Total_carbons), NA,
                                paste0(out$Total_carbons, ":", out$Total_double_bonds))
  chain_txt <- matrix(NA_character_, n, 4L); c_c <- c_d <- matrix(NA_integer_, n, 4L)
  c_p <- matrix(NA_character_, n, 4L)
  n_ch <- integer(n); roles <- rep(NA_character_, n); lvl <- rep(NA_character_, n)
  dbp <- rep(NA_character_, n)
  for (i in seq_len(n)) {
    tk <- toks[[i]]; sep <- attr(tk, "sep")
    sph <- cls[i] %in% .SPHINGO_CLASSES || identical(data$LipidCategory_LMAPS[i], "Sphingolipids")
    single <- cls[i] %in% .SINGLE_CLASSES
    resolved <- nrow(tk) >= 2L || (single && nrow(tk) == 1L) || (nrow(tk) == 1L && identical(sep, "/"))
    if (!resolved) {
      lvl[i] <- if (is.na(out$Total_carbons[i])) "no chain information" else "sum composition"
      next
    }
    tk <- utils::head(tk, 4L); k <- nrow(tk); n_ch[i] <- k
    chain_txt[i, seq_len(k)] <- tk$chain
    c_c[i, seq_len(k)] <- tk$carbons; c_d[i, seq_len(k)] <- tk$double_bonds
    c_p[i, seq_len(k)] <- ifelse(nzchar(tk$db_positions), tk$db_positions, NA)
    has_pos <- any(nzchar(tk$db_positions))
    if (has_pos) dbp[i] <- paste0(tk$chain[nzchar(tk$db_positions)], "(",
                                  tk$db_positions[nzchar(tk$db_positions)], ")", collapse = "; ")
    roles[i] <- if (cls[i] %in% c("SPB", "SPBP")) "sphingoid base"
      else if (sph) paste(c("sphingoid base", rep("N-acyl", k - 1L)), collapse = " | ")
      else if (single) if (isTRUE(is_eth[i])) "ether chain" else "acyl chain"
      else if (identical(sep, "/")) paste0("sn-", seq_len(k), ifelse(seq_len(k) == 1L & isTRUE(is_eth[i]), " (ether)", ""), collapse = " | ")
      else "acyl chains, positions not specified"
    lvl[i] <- if (has_pos) "double-bond positions"
      else if (sph || single || identical(sep, "/")) "chains with positions"
      else "chains, sn-positions not specified"
  }
  out$N_chains <- n_ch
  for (j in 1:4) {
    out[[paste0("Chain_", j)]] <- chain_txt[, j]
    if (detail != "compact") {
      out[[paste0("Chain_", j, "_carbons")]] <- c_c[, j]
      out[[paste0("Chain_", j, "_double_bonds")]] <- c_d[, j]
    }
    if (detail == "full")
      out[[paste0("Chain_", j, "_db_positions")]] <- c_p[, j]
  }
  out$Chain_roles <- roles
  out$Double_bond_positions <- dbp
  out$Structure_level <- lvl

  # What the chain analysis did with each lipid
  sm <- chains$summary
  key <- if (".lipid_id" %in% names(data)) data$.lipid_id else nm
  status <- rep(NA_character_, n); an <- rep(NA_character_, n)
  if (!is.null(sm) && nrow(sm) == n) status <- sm$status
  pr <- chains$parsed
  if (!is.null(pr) && nrow(pr)) {
    pk <- if (".lipid_id" %in% names(pr)) pr$.lipid_id else pr[[1L]]
    ch <- paste0(pr$analysis_chain_cl, ":", pr$analysis_chain_cs)
    lab <- c(sn2 = "sn-2", nacyl = "N-acyl", single = "acyl chain", long_format = "all acyl chains")
    txt <- tapply(seq_along(pk), pk, function(ii) {
      ty <- pr$chain_type[ii[1L]]
      if (ty == "long_format") paste0("all acyl chains: ", paste(ch[ii], collapse = ", "))
      else paste0(lab[[ty]], ": ", ch[ii[1L]],
                  if (ty == "sn2" && identical(pr$sn_position[ii[1L]], "assumed")) " (sn-position assumed)" else "")
    })
    an <- unname(txt[key])
  }
  out$Analysed_chain <- an
  out$Chain_analysis <- ifelse(
    is.na(status), NA,
    ifelse(status == "parsed", "position-specific and species level",
    ifelse(grepl("unresolved", status) & !is.na(out$Total_carbons), "species level only (name gives sum composition)",
    ifelse(status == "excluded_class" & !is.na(out$Total_carbons), "species level only (class has no position-specific analysis)",
    ifelse(grepl("^excluded_rank", status), "not analysed (below confidence rank)",
           "not analysed (no chain information)")))))
  if (stats) {
    sc <- intersect(unique(as.character(stat_cols)), names(data))
    out <- cbind(out, data[, sc, drop = FALSE])
  }
  rownames(out) <- NULL
  out
}
