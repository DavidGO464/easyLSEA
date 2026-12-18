# tests/testthat/test-lsea.R  (0.3.0)

PREP <- prepare_lipids(MINIMAL_DATA, verbose = FALSE)

test_that("run_lsea() returns the documented elements", {
  r <- run_lsea(PREP, engine = "ks", n_perm = 100L, verbose = FALSE)
  expect_true(all(c("combined", "ks", "fgsea", "ranks", "sets", "params",
                    "skipped_levels") %in% names(r)))
  expect_true(all(c("Level", "Group", "Size", "Primary_engine", "Direction",
                    "P_primary", "FDR_primary", "Significant", "KS_pval", "FDR_KS",
                    "DirectionalScore", "DS_perm_pval") %in% names(r$combined)))
  expect_true(all(r$combined$FDR_primary >= 0 & r$combined$FDR_primary <= 1))
  expect_equal(r$combined$FDR_primary, r$combined$FDR_KS)
})

test_that("unannotated labels are never tested as a set", {
  d <- PREP$data; d$LipidClass[1:6] <- "Unknown"
  r <- run_lsea(d, engine = "ks", group_cols = "LipidClass", n_perm = 50L, verbose = FALSE)
  expect_false(any(c("Unknown", "Unclassified", "Ambiguous") %in% r$combined$Group))
})

test_that("identical levels are tested once", {
  r <- run_lsea(PREP, engine = "ks", n_perm = 50L, verbose = FALSE)
  expect_true("LipidCategory_functional" %in% r$skipped_levels$Level)
  expect_false("LipidCategory_functional" %in% r$combined$Level)
  r2 <- run_lsea(PREP, engine = "ks", n_perm = 50L, verbose = FALSE,
                 skip_identical_levels = FALSE)
  expect_true("LipidCategory_functional" %in% r2$combined$Level)
})

test_that("rank metrics are what they say", {
  d <- PREP$data; d$t <- d$logFC * 3
  expect_equal(unname(run_lsea(d, engine = "ks", n_perm = 10L, verbose = FALSE)$ranks), d$t)
  r <- run_lsea(d, engine = "ks", rank_metric = "signed_logp", n_perm = 10L, verbose = FALSE)
  expect_equal(unname(r$ranks), sign(d$logFC) * -log10(d$P.Value))
  r <- run_lsea(d, engine = "ks", rank_metric = "pi", n_perm = 10L, verbose = FALSE)
  expect_equal(unname(r$ranks), d$logFC * -log10(d$P.Value))
  expect_message(r <- run_lsea(d, engine = "ks", rank_metric = "pi_value", n_perm = 10L,
                               verbose = FALSE), "deprecated")
  expect_equal(r$params$rank_metric, "signed_logp")
  d$t <- NULL
  expect_error(run_lsea(d, engine = "ks", rank_metric = "t", verbose = FALSE), "t column")
  expect_equal(run_lsea(d, engine = "ks", n_perm = 10L, verbose = FALSE)$params$rank_metric,
               "signed_logp")
})

test_that("DirectionalScore is Hedges' g and its permutation p is never zero", {
  x <- c(1, 2, 3, 4, 5); y <- c(2, 4, 6, 8, 10, 12)
  sp <- sqrt((4 * var(x) + 5 * var(y)) / 9)
  expect_equal(easyLSEA:::.hedges_g(x, y), (1 - 3 / (4 * 11 - 9)) * (mean(x) - mean(y)) / sp)
  d <- PREP$data; d$logFC[d$LipidClass == "PC"] <- d$logFC[d$LipidClass == "PC"] + 10
  r <- run_lsea(d, engine = "ks", ks_stat = "logFC", group_cols = "LipidClass",
                n_perm = 99L, verbose = FALSE)
  expect_true(all(r$ks$DS_perm_pval > 0))
  expect_equal(min(r$ks$DS_perm_pval), 1 / 100)
})

test_that("KS D equals the unweighted GSEA enrichment score", {
  skip_if_not_installed("fgsea")
  r <- run_lsea(PREP, engine = "ks", group_cols = "LipidClass", n_perm = 10L, verbose = FALSE)
  rv <- sort(r$ranks, decreasing = TRUE)
  for (g in names(r$sets$LipidClass)) {
    es <- fgsea::calcGseaStat(rv, which(names(rv) %in% r$sets$LipidClass[[g]]), gseaParam = 0)
    expect_equal(abs(es), r$ks$KS_D[r$ks$Group == g], tolerance = 1e-8)
  }
})

test_that("one primary engine decides significance; concordance is neutral", {
  skip_if_not_installed("fgsea")
  r <- run_lsea(PREP, engine = "both", n_perm = 100L, fgsea_nperm = 1000L, verbose = FALSE)
  expect_equal(r$params$primary_engine, "fgsea")
  expect_equal(r$combined$Significant, r$combined$FDR_fgsea < 0.05)
  expect_true(all(r$combined$Concordance %in% c("Both", "fgsea only", "KS only", "Neither")))
  expect_true(all(c("Size", "N_leadingEdge") %in% names(r$fgsea)))
  expect_true(all(r$fgsea$N_leadingEdge <= r$fgsea$Size))
  rk <- run_lsea(PREP, engine = "both", primary_engine = "ks", fdr_thresh = 0.2,
                 n_perm = 100L, fgsea_nperm = 1000L, verbose = FALSE)
  expect_equal(rk$combined$Significant, rk$combined$FDR_KS < 0.2)
  expect_error(run_lsea(PREP, engine = "ks", primary_engine = "fgsea", verbose = FALSE),
               "does not run|not installed")
  expect_error(run_lsea(PREP, engine = "ks", primary_engine = "camera", verbose = FALSE),
               "does not run")
})

test_that("results are reproducible and input problems are reported", {
  r1 <- run_lsea(PREP, engine = "ks", seed = 1L, n_perm = 100L, verbose = FALSE)
  r2 <- run_lsea(PREP, engine = "ks", seed = 1L, n_perm = 100L, verbose = FALSE)
  expect_equal(r1$combined, r2$combined)
  expect_error(run_lsea(PREP, fc_col = "nonexistent", verbose = FALSE), "not found")
  d <- PREP$data; d$logFC[1:3] <- NA
  expect_warning(run_lsea(d, engine = "ks", n_perm = 10L, verbose = FALSE), "missing statistic")
  d <- rbind(PREP$data, PREP$data[1, ])
  expect_error(run_lsea(d, engine = "ks", verbose = FALSE), "not unique")
  expect_error(run_lsea(PREP, engine = "ks", min_n = 500L, verbose = FALSE), "No set")
})

test_that("global FDR scope adjusts across levels", {
  r <- run_lsea(PREP, engine = "ks", p_adjust_scope = "global", n_perm = 10L, verbose = FALSE)
  expect_equal(r$ks$FDR_KS, p.adjust(r$ks$KS_pval, "BH"))
})

test_that("cameraPR sensitivity runs when t is available", {
  skip_if_not_installed("limma")
  d <- PREP$data; d$t <- d$logFC * 3
  r <- run_lsea(d, engine = "ks", n_perm = 10L, verbose = FALSE)
  expect_setequal(unique(r$camera_sensitivity$rho), c(0, 0.01, 0.05, 0.1))
})

test_that("plots are built for every type and render", {
  skip_if_not_installed("fgsea")
  r <- run_lsea(PREP, engine = "both", fdr_thresh = 0.5, n_perm = 50L,
                fgsea_nperm = 1000L, verbose = FALSE)
  pl <- plot_lsea(r)
  for (k in c("bubble_01_Class", "bubble_ks_01_Class", "bubble_fgsea_01_Class",
              "bubble_combined_01_Class", "barplot_01_Class"))
    expect_s3_class(pl[[k]], "ggplot")
  expect_true(any(grepl("^running_sum_", names(pl))))
  p <- plot_distribution(PREP$data, r, "LipidClass")
  expect_s3_class(p, "ggplot")
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f); for (g in c(pl, list(p))) print(g); grDevices::dev.off()
  expect_gt(file.size(f), 1000)
})
