# tests/testthat/test-chains.R

# -- Low-level parser tests ---------------------------------------------------

test_that(".parse_one() extracts chain length and saturation", {
  result <- easyLSEA:::.parse_one("18:2")
  expect_equal(result[["cl"]], 18L)
  expect_equal(result[["cs"]], 2L)
})

test_that(".parse_one() strips modification suffixes before parsing", {
  # ;O2 = hydroxylation modifier in Liebisch notation
  result <- easyLSEA:::.parse_one("18:1;O2")
  expect_equal(result[["cl"]], 18L)
  expect_equal(result[["cs"]], 1L)
})

test_that(".parse_one() returns NA for non-parseable input", {
  result <- easyLSEA:::.parse_one("unknown")
  expect_true(is.na(result[["cl"]]))
  expect_true(is.na(result[["cs"]]))
})

test_that(".parse_sn2() extracts sn-2 chain from PC notation", {
  result <- easyLSEA:::.parse_sn2("PC 18:0/20:4")
  expect_false(is.null(result))
  expect_equal(result$sn2_cl, 20L)
  expect_equal(result$sn2_cs, 4L)
  expect_equal(result$chain_type, "sn2")
})

test_that(".parse_sn2() accepts underscore separator (Liebisch notation)", {
  result <- easyLSEA:::.parse_sn2("PE 18:0_18:2")
  expect_false(is.null(result))
  expect_equal(result$sn2_cl, 18L)
})

test_that(".parse_sn2() returns NULL for total notation (no separator)", {
  result <- easyLSEA:::.parse_sn2("PC 36:2")
  expect_null(result)
})

test_that(".parse_nacyl() extracts N-acyl chain from SM notation", {
  result <- easyLSEA:::.parse_nacyl("SM d18:1/16:0")
  expect_false(is.null(result))
  expect_equal(result$nacyl_cl, 16L)
  expect_equal(result$nacyl_cs, 0L)
  expect_equal(result$chain_type, "nacyl")
})

test_that(".parse_nacyl() accepts underscore separator for SM", {
  result <- easyLSEA:::.parse_nacyl("SM d18:1_16:0")
  expect_false(is.null(result))
  expect_equal(result$nacyl_cl, 16L)
})

test_that(".parse_pi() returns excluded status for total notation", {
  result <- easyLSEA:::.parse_pi("PI 38:4")
  expect_equal(result$status, "excluded_total_notation_unresolved_PI")
  expect_null(result$data)
})

test_that(".parse_pi() parses resolved PI with two rows", {
  result <- easyLSEA:::.parse_pi("PI 18:0/20:4")
  expect_equal(result$status, "parsed_PI_resolved")
  expect_equal(nrow(result$data), 2L)
  expect_equal(result$data$chain_type, c("long_format", "long_format"))
})

test_that(".parse_long() returns NULL for TG total notation", {
  expect_null(easyLSEA:::.parse_long("TAG 54:3"))
})

test_that(".parse_long() returns NULL for ether TG", {
  expect_null(easyLSEA:::.parse_long("TG O-54:3"))
})

test_that(".parse_long() returns 3 rows for resolved TG", {
  result <- easyLSEA:::.parse_long("TG(16:0/18:1/18:2)")
  expect_equal(nrow(result), 3L)
  expect_true(all(result$chain_type == "long_format"))
})

# -- N-acyl: new sphingolipid classes -----------------------------------------

test_that(".parse_nacyl() extracts N-acyl chain from HexCer notation", {
  result <- easyLSEA:::.parse_nacyl("HexCer d18:1/24:1")
  expect_false(is.null(result))
  expect_equal(result$nacyl_cl, 24L)
  expect_equal(result$nacyl_cs, 1L)
})

test_that(".parse_nacyl() extracts N-acyl chain from GlcCer notation", {
  result <- easyLSEA:::.parse_nacyl("GlcCer d18:1/16:0")
  expect_false(is.null(result))
  expect_equal(result$nacyl_cl, 16L)
  expect_equal(result$nacyl_cs, 0L)
})

test_that(".parse_nacyl() extracts N-acyl chain from Hex2Cer notation", {
  result <- easyLSEA:::.parse_nacyl("Hex2Cer d18:1/22:0")
  expect_false(is.null(result))
  expect_equal(result$nacyl_cl, 22L)
})

test_that(".parse_nacyl() extracts N-acyl chain from Hex3Cer notation", {
  result <- easyLSEA:::.parse_nacyl("Hex3Cer d18:1/24:0")
  expect_false(is.null(result))
  expect_equal(result$nacyl_cl, 24L)
})

# -- Long format: new two-chain classes ----------------------------------------

test_that(".parse_long() returns 2 rows for resolved DG", {
  result <- easyLSEA:::.parse_long("DG 16:0/18:1")
  expect_equal(nrow(result), 2L)
  expect_true(all(result$chain_type == "long_format"))
})

test_that(".parse_long() returns 2 rows for resolved PS", {
  result <- easyLSEA:::.parse_long("PS 18:0/20:4")
  expect_equal(nrow(result), 2L)
})

test_that(".parse_long() returns 2 rows for resolved PG", {
  result <- easyLSEA:::.parse_long("PG 18:1/18:1")
  expect_equal(nrow(result), 2L)
})

test_that(".parse_long() returns 2 rows for resolved PA", {
  result <- easyLSEA:::.parse_long("PA 16:0/18:2")
  expect_equal(nrow(result), 2L)
})

test_that(".parse_long() returns NULL for total notation DG", {
  expect_null(easyLSEA:::.parse_long("DG 34:1"))
})

# -- .parse_cl() cardiolipin ---------------------------------------------------

test_that(".parse_cl() returns excluded status for total notation", {
  result <- easyLSEA:::.parse_cl("CL 72:8")
  expect_equal(result$status, "excluded_total_notation_unresolved_CL")
  expect_null(result$data)
})

test_that(".parse_cl() returns 4 rows for fully resolved CL", {
  result <- easyLSEA:::.parse_cl("CL 16:1/16:1/18:1/14:0")
  expect_equal(result$status, "parsed_CL_resolved")
  expect_equal(nrow(result$data), 4L)
  expect_true(all(result$data$chain_type == "long_format"))
})

test_that(".parse_cl() returns 2 rows for partially resolved CL", {
  result <- easyLSEA:::.parse_cl("CL 18:2/18:2")
  expect_equal(result$status, "parsed_CL_resolved")
  expect_equal(nrow(result$data), 2L)
})

# -- Single chain: new classes -------------------------------------------------

test_that(".parse_single() extracts chain from LPI notation", {
  result <- easyLSEA:::.parse_single("LPI 18:0")
  expect_false(is.null(result))
  expect_equal(result$analysis_chain_cl, 18L)
  expect_equal(result$chain_type, "single")
})

test_that(".parse_single() extracts chain from FFA notation", {
  result <- easyLSEA:::.parse_single("FFA 20:4")
  expect_false(is.null(result))
  expect_equal(result$analysis_chain_cl, 20L)
  expect_equal(result$analysis_chain_cs, 4L)
})

test_that(".parse_single() extracts chain from CE notation", {
  result <- easyLSEA:::.parse_single("CE 18:2")
  expect_false(is.null(result))
  expect_equal(result$analysis_chain_cl, 18L)
})

# -- parse_lipid_chains() integration tests -----------------------------------

test_that("parse_lipid_chains() returns a list with parsed and summary", {
  result <- parse_lipid_chains(ANNOTATED)
  expect_type(result, "list")
  expect_true(all(c("parsed", "summary", "wide", "species", "trends") %in% names(result)))
})

test_that("parse_lipid_chains() parsed data.frame has chain columns", {
  # Requires resolved-chain notation (with "/" separator) to produce parsed rows
  df_resolved <- data.frame(
    LipidName  = c("PC 18:0/20:4", "PE 16:0/18:2", "SM d18:1/16:0",
                   "PC 18:1/18:2", "PE 18:0/20:4"),
    LipidClass = c("PC", "PE", "SM", "PC", "PE"),
    logFC      = c(1.2, -0.5, 0.3, 0.8, -0.9),
    stringsAsFactors = FALSE
  )
  annotated_r <- annotate_lipids(df_resolved, verbose = FALSE)
  result <- parse_lipid_chains(annotated_r)
  expect_true(nrow(result$parsed) > 0L,
              label = "parsed must have rows for resolved-chain lipids")
  expect_true("analysis_chain_cl" %in% names(result$parsed))
  expect_true("analysis_chain_cs" %in% names(result$parsed))
  expect_true("chain_type"        %in% names(result$parsed))
})

test_that("parse_lipid_chains() summary has a status column", {
  result <- parse_lipid_chains(ANNOTATED)
  expect_true("status" %in% names(result$summary))
  valid_statuses <- c("parsed", "excluded_class", "excluded_sm_unresolved",
                      "excluded_unresolved", "excluded_rank_P_or_NA",
                      "excluded_total_notation_unresolved_PI",
                      "excluded_unresolved_PI", "parsed_PI_resolved",
                      "excluded_total_notation_unresolved_CL",
                      "excluded_unresolved_CL", "parsed_CL_resolved")
  expect_true(all(result$summary$status %in% valid_statuses))
})

test_that("parse_lipid_chains() parsed output has no negative chain lengths", {
  result <- parse_lipid_chains(ANNOTATED)
  cl <- result$parsed$analysis_chain_cl
  expect_true(all(cl >= 0L, na.rm = TRUE))
})

test_that("parse_lipid_chains() errors on missing class column", {
  df <- ANNOTATED
  df$LipidClass <- NULL
  expect_error(
    parse_lipid_chains(df, class_col = "LipidClass"),
    "not found"
  )
})


# -- 0.3.0 ---------------------------------------------------------------------

mk_chain <- function(nm, cls, fc = NULL) {
  data.frame(LipidName = nm, LipidClass = cls,
             logFC = if (is.null(fc)) seq(-1, 1, length.out = length(nm)) else fc,
             adj.P.Val = 0.01, stringsAsFactors = FALSE)
}

test_that("20:0, 30:0 and 40:0 are not mistaken for lyso 0:0", {
  d <- mk_chain(c("PC 16:0/20:0", "Cer d18:1/20:0", "Cer d18:1/C20:0", "PC 20:0/0:0"),
                c("PC", "Cer", "Cer", "PC"))
  s <- suppressMessages(parse_lipid_chains(d))$summary
  expect_equal(s$status, c("parsed", "parsed", "parsed", "excluded_lyso_unresolved"))
})

test_that("the C prefix on acyl chains is accepted", {
  d <- mk_chain(c("Cer d18:1/C16:0", "Cer d18:0/C24:1"), c("Cer", "Cer"))
  p <- suppressMessages(parse_lipid_chains(d))$parsed
  expect_equal(p$nacyl_cl, c(16L, 24L)); expect_equal(p$nacyl_cs, c(0L, 1L))
})

test_that("ether glycerophospholipids are analysed at sn-2; sum names are not", {
  d <- mk_chain(c("PC O-16:0/20:4", "PC(P-18:0/22:6)", "PE O-18:1/18:2", "PC(O-34:1)", "TG O-16:0_18:1_18:2"),
                c("PC O", "PC O", "PE O", "PC O", "TG O"))
  r <- suppressMessages(parse_lipid_chains(d))
  expect_equal(r$summary$status, c("parsed", "parsed", "parsed", "excluded_unresolved", "excluded_class"))
  expect_equal(r$parsed$sn2_cl, c(20L, 22L, 18L)); expect_equal(r$parsed$sn2_cs, c(4L, 6L, 2L))
})

test_that("sn-position evidence distinguishes '/' from '_'", {
  d <- mk_chain(c("PC 16:0/20:4", "PC 16:0_20:4", "PC 34:1"), rep("PC", 3))
  s <- suppressMessages(parse_lipid_chains(d))$summary
  expect_equal(s$sn_position, c("stated", "assumed", NA))
})

test_that("sum composition is derived for sum and resolved names", {
  f <- function(x) unname(easyLSEA:::.sum_composition(x))
  expect_equal(f("PC 34:1"), c(34L, 1L))
  expect_equal(f("PC 16:0/18:1"), c(34L, 1L))
  expect_equal(f("SM d18:1/16:0"), c(34L, 1L))
  expect_equal(f("Cer d18:1/C24:0"), c(42L, 1L))
  expect_equal(f("TG 16:0_18:1_18:2"), c(52L, 3L))
  expect_equal(f("PC(O-34:1)"), c(34L, 1L))
  expect_equal(f("PC(P-34:1)"), c(34L, 2L))     # vinyl-ether bond counted
  expect_equal(f("PC(O-34:2) | PC(P-34:1)"), c(34L, 2L))
  expect_equal(f("DG 30:0 (14:0/16:0/0:0)"), c(30L, 0L))
  expect_true(all(is.na(f("Cholesterol"))))
})

test_that("trend test recovers a known slope and is lipid-level", {
  set.seed(3)
  cl <- rep(seq(14, 26, 2), each = 4)
  d <- mk_chain(paste0("Cer d18:1/", cl, ":0 v", seq_along(cl)), "Cer",
                fc = 0.2 * (cl - 20) + rnorm(length(cl), sd = 0.3))
  d$LipidName <- sub(" v[0-9]+$", "", d$LipidName); d$.lipid_id <- paste0("id", seq_along(cl))
  r <- suppressMessages(parse_lipid_chains(d))
  tr <- r$trends[r$trends$level == "molecular" & r$trends$axis == "length", ]
  expect_equal(tr$n_lipids, length(cl))
  expect_gt(tr$spearman_rho, 0.8); expect_lt(tr$perm_pval, 0.01)
  expect_true(tr$slope_ci_low < 0.2 && tr$slope_ci_high > 0.2)
  # TG: three chains per lipid, permutation keeps lipids intact -> n_lipids counts lipids
  tg <- mk_chain(paste0("TG 16:0_18:1_", seq(14, 24, 2), ":0"), "TG")
  rt <- suppressMessages(parse_lipid_chains(tg))$trends
  mol <- rt[rt$level == "molecular" & rt$axis == "length", ]
  expect_equal(mol$n_lipids, 6L); expect_equal(mol$n_chain_obs, 18L)
  expect_true(is.na(mol$slope_ci_low))
})

test_that("trend test is calibrated under the null", {
  skip_on_cran()
  set.seed(11)
  cl <- rep(seq(14, 26, 2), each = 3)
  p <- vapply(1:200, function(i) {
    d <- mk_chain(paste0("SM d18:1/", cl, ":0"), "SM", fc = rnorm(length(cl)))
    d$.lipid_id <- paste0("id", seq_along(cl))
    df <- data.frame(d, chain_type = "nacyl", analysis_chain_cl = cl,
                     analysis_chain_cs = rep(0:2, 7))
    tr <- chain_trends(list(parsed = df, species = NULL), n_perm = 199L, seed = i, verbose = FALSE)
    tr$perm_pval[tr$axis == "length"]
  }, numeric(1))
  expect_lt(mean(p < 0.05), 0.10); expect_gt(mean(p < 0.05), 0.01)
})

test_that("lipid significance in chain plots comes from adj.P.Val and fdr_thresh", {
  cl <- rep(seq(14, 24, 2), 2)
  d <- mk_chain(paste0("Cer d18:", rep(0:1, each = 6), "/", cl, ":0"), "Cer")
  d$adj.P.Val <- rep(c(1e-6, 0.5), 6)
  r <- suppressMessages(parse_lipid_chains(d))
  pl <- suppressMessages(plot_chains(r, fdr_thresh = 0.05))
  expect_true(all(c("tile_Cer", "trend_length_Cer") %in% names(pl)))
  lab <- pl$trend_length_Cer$data$sig_label
  expect_equal(sum(lab == "FDR < 0.05"), 6L)
  sp <- suppressMessages(plot_chains(r, level = "species"))
  expect_true("tile_species_Cer" %in% names(sp))
})

test_that("structure-defined sets test features within their parent group", {
  set.seed(5)
  sn2 <- rep(c("16:0", "18:1", "20:4", "22:6"), each = 6)
  nm <- c(paste0("PC ", rep(c("16:0", "18:0", "18:1"), 8), "/", sn2, " #", 1:24),
          paste0("PE 36:", 1:8), paste0("SM d18:1/", seq(14, 28, 2), ":0"))
  d <- data.frame(LipidName = sub(" #[0-9]+$", "", nm), logFC = rnorm(length(nm), sd = 0.3),
                  P.Value = runif(length(nm)), stringsAsFactors = FALSE)
  d$LipidName <- make.unique(d$LipidName, sep = " ID")
  pufa <- grepl("/(20:4|22:6)", d$LipidName)
  d$logFC[pufa] <- d$logFC[pufa] + 2
  prep <- prepare_lipids(d, dedup = "none", collapse_identical = FALSE, verbose = FALSE)
  st <- run_structure_sets(prep, engine = "ks", rank_metric = "logFC", n_perm = 50L)
  expect_true(all(c("Parent", "Feature", "Group", "Size", "Background_size",
                    "FDR_primary", "Significant") %in% names(st$combined)))
  hit <- st$combined[st$combined$Parent == "PC" & st$combined$Group == "polyunsaturated", ]
  expect_equal(hit$Size, 12L); expect_equal(hit$Background_size, 12L)
  expect_true(hit$Significant); expect_match(hit$Feature, "sn-2")
  expect_equal(st$combined$FDR_primary, p.adjust(st$combined$P_primary, "BH"))
  expect_s3_class(plot_structure_sets(st), "ggplot")
  expect_equal(easyLSEA:::.sphingoid_base("SM d18:1/16:0"), "d18:1")
  expect_equal(easyLSEA:::.sphingoid_base("Cer 18:0;O2/24:0"), "d18:0")
  expect_true(is.na(easyLSEA:::.sphingoid_base("SM 34:1")))
})
