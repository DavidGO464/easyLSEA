# Tests for prepare_lipids() and the 0.3.0 annotation fixes (P1-P5)

test_that("internal standards are detected from names without touching sphingoid bases", {
  pos <- c("15:0-18:1(d7) PC", "18:1-d9 SM", "18:1(d7) Lyso PE",
           "PC 15:0-18:1(d7)", "Cer d18:1/16:0[d7]", "d7-Cholesterol",
           "LPC 18:1 ISTD", "PE 34:1 internal standard", "SM(d18:1-d9/16:0)")
  neg <- c("SM d18:1/16:0", "Cer(d18:0/C16:0)", "SM 18:1/16:0 ID264",
           "Cer d18:1/C24:0", "PC O-34:1", "PE(P-38:4)", "HexCer d18:1/24:1",
           "So1P d 18:1", "PC 34:1", "TG 52:2")
  expect_true(all(easyLSEA:::.is_istd_name(pos)))
  expect_false(any(easyLSEA:::.is_istd_name(neg)))
})

test_that("ether lipids get ether classes in every common notation", {
  cls <- c("PC", "PE", "PS", "PG", "PI", "PA")
  fmts <- c("%s O-34:1", "%s(O-34:1)", "%s P-34:1", "%s(P-34:1)",
            "%s(O-16:0/18:1)", "%s(P-16:0/20:4)", "%s 16:0e/18:1", "%s 34:1p")
  nm <- as.vector(outer(fmts, cls, function(f, c) sprintf(f, c)))
  nm <- c(nm, "LPC O-16:0", "LPC(O-16:0)", "LPC(P-18:0)", "LPE P-18:0",
          "TG(O-52:2)", "TG O-16:0_18:1_18:2", "DG O-34:1", "MG O-16:0")
  expect_gte(length(nm), 40L)
  ann <- easyLSEA:::.annotate_internal(nm)
  base <- sub("[ (].*$", "", nm)
  expect_equal(ann$LipidClass, paste(base, "O"))
  # diacyl species stay diacyl
  dia <- easyLSEA:::.annotate_internal(c("PC 34:1", "PC(16:0/18:1)", "PS(36:1)",
                                         "TG(52:2)", "PE 38:4", "PC 34:1 POS"))
  expect_equal(dia$LipidClass, c("PC", "PC", "PS", "TG", "PE", "PC"))
})

test_that("sphingoid bases and lyso long names are annotated", {
  ann <- easyLSEA:::.annotate_internal(c("So1P d 18:1", "Sa1P d 18:0", "S1P",
                                         "Sphingosine", "So d18:1", "Lyso PC 18:1",
                                         "LysoPE 18:0"))
  expect_equal(ann$LipidClass, c("SPBP", "SPBP", "SPBP", "SPB", "SPB", "LPC", "LPE"))
  expect_true(all(ann$LipidCategory_LMAPS[1:5] == "Sphingolipids"))
})

mk <- function() {
  data.frame(
    LipidName = c("PC 34:1", "PC 34:1 NEG", "PC 36:2", "PC(O-38:2)", "PC(P-38:1)",
                  "15:0-18:1(d7) PC", "PE 36:2", "XYZ 99", "PE 38:4", "PE 40:6",
                  "SM 34:1", "SM 34:1 ID12"),
    logFC   = c(1.0, 1.1, 0.5, -0.3, -0.3, 2.0, 0.2, 0.1, -0.4, 0.6, 0.9, 0.8),
    P.Value = c(0.01, 0.02, 0.2, 0.04, 0.04, 1e-6, 0.5, 0.9, 0.3, 0.1, 0.03, 0.05),
    AveExpr = c(15, 17, 14, 12, 12, 16, 13, 10, 11, 12, 18, 14),
    stringsAsFactors = FALSE)
}

test_that("prepare_lipids removes standards, unannotated features and logs why", {
  p <- prepare_lipids(mk(), verbose = FALSE)
  expect_s3_class(p, "easyLSEA_prepared")
  rm <- p$qc$removed
  expect_true("15:0-18:1(d7) PC" %in% rm$name[rm$reason == "internal_standard"])
  expect_true("XYZ 99" %in% rm$name[rm$reason == "unannotated"])
  expect_false(any(p$data$LipidClass %in% c("Unknown", "Unclassified", "Ambiguous")))
  expect_equal(sum(p$qc$counts[c("missing_statistic", "internal_standard",
                                 "duplicate_measurement", "identical_statistics",
                                 "unannotated")]) + p$qc$counts[["analysed"]],
               nrow(mk()))
  expect_false(anyDuplicated(p$data$.lipid_id) > 0)
})

test_that("dedup policies behave as documented and never use p-values", {
  d <- mk()
  p <- prepare_lipids(d, verbose = FALSE)            # max_abundance
  expect_true("PC 34:1 NEG" %in% p$data$LipidName)  # AveExpr 17 > 15
  expect_true("SM 34:1" %in% p$data$LipidName)      # AveExpr 18 > 14
  p1 <- prepare_lipids(d, dedup = "first", verbose = FALSE)
  expect_true("PC 34:1" %in% p1$data$LipidName)
  pm <- prepare_lipids(d, dedup = "mean", verbose = FALSE)
  expect_equal(pm$data$logFC[pm$data$LipidName == "PC 34:1"], 1.05)
  pn <- prepare_lipids(d, dedup = "none", verbose = FALSE)
  expect_true(all(c("PC 34:1", "PC 34:1 NEG") %in% pn$data$LipidName))
  # no abundance column: falls back to "first" with a message
  expect_message(prepare_lipids(d[, -4], verbose = TRUE), "dedup = 'first'")
})

test_that("identical statistics are merged; mixed classes become Ambiguous", {
  p <- prepare_lipids(mk(), verbose = FALSE)
  expect_true("PC(O-38:2) | PC(P-38:1)" %in% p$data$LipidName)
  expect_equal(p$data$LipidClass[p$data$LipidName == "PC(O-38:2) | PC(P-38:1)"], "PC O")
  d <- mk(); d$logFC[9] <- d$logFC[3]; d$P.Value[9] <- d$P.Value[3]; d$AveExpr[9] <- d$AveExpr[3]
  p2 <- prepare_lipids(d, verbose = FALSE)
  expect_true(any(grepl("Ambiguous", p2$qc$identical$class)))
  expect_false("PC 36:2 | PE 38:4" %in% p2$data$LipidName)
  p3 <- prepare_lipids(d, collapse_identical = FALSE, verbose = FALSE)
  expect_true(all(c("PC 36:2", "PE 38:4") %in% p3$data$LipidName))
})

test_that("ether = 'merge' pools ether and diacyl classes", {
  p <- prepare_lipids(mk(), ether = "merge", verbose = FALSE)
  expect_false(any(grepl(" O$", p$data$LipidClass)))
  expect_true(any(p$data$is_ether))
})

test_that("unannotated features can be kept in the background, never as a set", {
  p <- prepare_lipids(mk(), keep_unannotated_in_background = TRUE, verbose = FALSE)
  expect_true("XYZ 99" %in% p$data$LipidName)
  expect_true(is.na(p$data$LipidClass[p$data$LipidName == "XYZ 99"]))
})

test_that("a user class column is used, with ether and NA handling", {
  d <- mk(); d$Class <- c("PC", "PC", "PC", "PC", "PC", "PC", "PE", NA, "PE", "PE", "SM", "SM")
  d$istd <- c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, rep(FALSE, 6))
  p <- prepare_lipids(d, class_col = "Class", verbose = FALSE)
  expect_equal(p$data$LipidClass[p$data$LipidName == "PC(O-38:2) | PC(P-38:1)"], "PC O")
  expect_true("XYZ 99" %in% p$qc$removed$name[p$qc$removed$reason == "unannotated"])
  expect_match(p$qc$removed$detail[p$qc$removed$name == "15:0-18:1(d7) PC"], "flag column")
})

test_that("lipidr example 1 reproduces the reviewed QC counts", {
  f <- system.file("extdata", "lipidr_example1.csv", package = "easyLSEA")
  skip_if(f == "")
  p <- prepare_lipids(read.csv(f), lipid_col = "Molecule", verbose = FALSE)
  k <- p$qc$counts
  expect_equal(k[["internal_standard"]], 10)
  expect_equal(k[["identical_statistics"]], 16)
  expect_equal(nrow(p$qc$identical), 16)
  expect_equal(k[["duplicate_measurement"]], 3)
  expect_equal(as.vector(p$qc$class_counts[c("PC", "PC O", "PE", "PE O")]), c(36, 35, 23, 29))
})


test_that("an empty user class keeps the built-in annotation; sphingoid bases share one class", {
  ex <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))
  a <- prepare_lipids(ex, lipid_col = "Molecule", verbose = FALSE)
  b <- prepare_lipids(ex, lipid_col = "Molecule", class_col = "Class", verbose = FALSE)
  cc <- prepare_lipids(ex, lipid_col = "Molecule", annotator = "lipidAnnotator", verbose = FALSE)
  expect_equal(nrow(b$data), nrow(a$data))
  expect_equal(nrow(cc$data), nrow(a$data))
  expect_true("SPBP" %in% a$data$LipidClass)
  expect_true("SPBP" %in% cc$data$LipidClass)
  expect_false(any(c("So1P", "Sa1P") %in% cc$data$LipidClass))
})
