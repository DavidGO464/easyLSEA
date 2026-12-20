# Regression tests for easyLSEA 0.3.1. Each block states the behaviour that
# was wrong in 0.3.0. Internals are reached with ::: so the file can also be
# run against an installed 0.3.0 to see the failures.

ns <- asNamespace("easyLSEA")
trend_row <- function(tr, cls, level, axis)
  tr[tr$LipidClass == cls & tr$level == level & tr$axis == axis, , drop = FALSE]

d12 <- data.frame(
  LipidName = c(paste0("PC 16:0/", c("14:0", "16:1", "18:2", "20:3", "22:4", "24:5")),
                paste0("PE 18:0/", c("14:0", "16:1", "18:2", "20:3", "22:4", "24:5"))),
  logFC = c(-2, -1, 0.2, 0.1, 1, 2, 0.6, -0.7, 0.9, 0.8, -0.5, -0.3),
  P.Value = seq_len(12) / 100)
run12 <- function(dat, fc, ...) easyLSEA(
  data = dat, fc_col = fc, engine = "ks", rank_metric = "logFC",
  group_cols = "LipidClass", n_perm = 50L, seed = 123L,
  structure_sets = FALSE, plots = FALSE, verbose = FALSE, ...)

# -- A. The chosen columns are used everywhere ---------------------------------

test_that("A: chain trends, tables and plots follow fc_col", {
  ref <- stats::cor(0:5, d12$logFC[1:6], method = "spearman")
  expect_equal(ref, 0.94285714, tolerance = 1e-7)
  a <- run12(d12, "logFC")
  d2 <- d12; names(d2)[2] <- "efecto"
  b <- run12(d2, "efecto")
  d3 <- d12; d3$log2FC <- -d3$logFC
  c1 <- run12(d3, "logFC"); c2 <- run12(d3, "log2FC")
  key <- function(r) { t <- r$chains$trends; t[order(t$LipidClass, t$level, t$axis), ] }
  expect_gt(nrow(a$chains$trends), 0L)
  expect_equal(key(b)$spearman_rho, key(a)$spearman_rho)
  expect_equal(key(b)$perm_pval, key(a)$perm_pval)
  expect_equal(trend_row(c1$chains$trends, "PC", "molecular", "unsaturation")$spearman_rho, ref)
  expect_equal(trend_row(c2$chains$trends, "PC", "molecular", "unsaturation")$spearman_rho, -ref)
  # two-sided p-value: the same permutations give the same p for opposite signs
  expect_equal(key(c2)$perm_pval, key(c1)$perm_pval)
  # only the other column, and columns in another order
  d4 <- d3[, c("P.Value", "log2FC", "LipidName")]
  c4 <- run12(d4, "log2FC")
  expect_equal(key(c4)$spearman_rho, key(c2)$spearman_rho)
  # the input is not altered and the lipid table shows the chosen column
  expect_equal(c2$input$data$logFC, d3$logFC[match(c2$input$data$LipidName, d3$LipidName)])
  expect_true("efecto" %in% names(b$lipid_table))
  expect_equal(attr(c2$chains, "columns")$fc, "log2FC")
  expect_equal(attr(c2$chains$trends, "fc_col"), "logFC")   # standard name inside the tables
  # plots: points and annotation come from the same column
  p <- suppressWarnings(plot_chains(c2$chains, min_n_tile = 3L, min_n_trend = 5L))
  pts <- p$trend_unsat_PC$data
  expect_equal(sort(pts$logFC), sort(d3$log2FC[1:6]))
  expect_match(p$trend_unsat_PC$labels$subtitle, "rho = -0.94", fixed = TRUE)
  g <- suppressWarnings(compare_chains(c2, classes = c("PC", "PE"), type = "trend_unsat",
                                       fc_col = "log2FC"))
  expect_equal(sort(g$data$y[g$data$LipidClass == "PC"]), sort(d3$log2FC[1:6]))
})

test_that("A: adjusted p-value and abundance columns with other names are used", {
  d <- d12; d$padj <- rep(c(0.01, 0.5), 6); d$abund <- seq(8, 13.5, by = 0.5)
  r <- easyLSEA(d, engine = "ks", n_perm = 20L, adj_pval_col = "padj", aveexpr_col = "abund",
                structure_sets = FALSE, plots = FALSE, verbose = FALSE)
  pa <- r$chains$parsed
  expect_equal(pa$adj.P.Val, d$padj[match(pa$LipidName, d$LipidName)])
  expect_equal(pa$AveExpr, d$abund[match(pa$LipidName, d$LipidName)])
  p <- suppressWarnings(plot_chains(r$chains, min_n_tile = 3L))
  expect_equal(sum(p$trend_length_PC$data$sig_label == "FDR < 0.05"), 3L)
})

test_that("A: column names that are absent, repeated or not numeric are errors", {
  expect_error(run12(d12, "nope"), "not found")
  expect_error(easyLSEA(d12, adj_pval_col = "padj", verbose = FALSE, plots = FALSE), "not found")
  bad <- d12; bad$logFC <- as.character(bad$logFC)
  expect_error(run12(bad, "logFC"), "numeric")
  dup <- cbind(d12, logFC = d12$logFC)
  expect_error(run12(dup, "logFC"), "more than once")
  pc <- data.frame(LipidName = d12$LipidName[1:6], LipidClass = "PC", logFC = d12$logFC[1:6])
  expect_error(suppressMessages(parse_lipid_chains(pc, fc_col = "efecto")), "not found")
  # names alone still parse: no effect column, no trends, no error
  only <- suppressMessages(parse_lipid_chains(pc[, 1:2]))
  expect_equal(nrow(only$parsed), 6L)
  expect_equal(NROW(only$trends), 0L)
  expect_error(chain_trends(only, fc_col = "efecto"), "not found")
})

# -- B. Tests are told apart by their data, not by rho -------------------------

pc6 <- data.frame(
  LipidName = paste0("PC ", c("18:0/14:0", "14:0/16:1", "18:0/18:2",
                               "14:0/20:3", "16:0/22:4", "16:0/24:5")),
  LipidClass = "PC", logFC = c(-2, -1, 0.2, 0.1, 1, 2))

test_that("B: two length trends with the same rho but different ranks are both kept", {
  ch <- suppressMessages(parse_lipid_chains(pc6, rank_col = NULL, shorthand_col = NULL))
  tr <- ch$trends
  len <- tr[tr$axis == "length", ]
  expect_setequal(len$level, c("molecular", "species"))
  sn2 <- c(14, 16, 18, 20, 22, 24); tot <- c(32, 30, 36, 34, 38, 40)
  expect_equal(len$spearman_rho[len$level == "molecular"], stats::cor(sn2, pc6$logFC, method = "spearman"))
  expect_equal(len$spearman_rho[len$level == "species"], stats::cor(tot, pc6$logFC, method = "spearman"))
  expect_equal(len$spearman_rho, rep(0.94285714, 2), tolerance = 1e-7)
  expect_equal(len$slope[len$level == "molecular"], unname(stats::coef(stats::lm(pc6$logFC ~ sn2))[2]))
  expect_equal(len$slope[len$level == "species"], unname(stats::coef(stats::lm(pc6$logFC ~ tot))[2]))
  expect_equal(len$slope, c(0.37, 0.3442857), tolerance = 1e-6)
  # double bonds are the same numbers at both levels: one real duplicate, kept once
  expect_equal(tr$level[tr$axis == "unsaturation"], "molecular")
  # BH over the tests that are reported
  expect_equal(tr$FDR, stats::p.adjust(tr$perm_pval, method = "BH"))
  expect_true(all(tr$note == ""))
})

test_that("B: the decision does not depend on row order", {
  ch1 <- suppressMessages(parse_lipid_chains(pc6))
  ch2 <- suppressMessages(parse_lipid_chains(pc6[c(4, 1, 6, 2, 5, 3), ]))
  k <- function(t) t[order(t$level, t$axis), c("level", "axis", "n_lipids", "spearman_rho", "slope")]
  expect_equal(k(ch1$trends), k(ch2$trends), ignore_attr = TRUE)
})

test_that("B: same ranks on another scale is one test, reported for both scales", {
  # sn-1 grows with sn-2, so totals keep the ranks of sn-2 but not its spacing
  x <- data.frame(
    LipidName = paste0("PC ", c("14:0/14:0", "14:0/16:1", "16:0/18:2",
                                 "16:0/20:3", "18:0/22:4", "20:0/24:5")),
    LipidClass = "PC", logFC = c(-2, -1, 0.2, 0.1, 1, 2))
  tr <- suppressMessages(parse_lipid_chains(x))$trends
  len <- tr[tr$axis == "length", ]
  expect_equal(nrow(len), 2L)
  expect_equal(len$perm_pval[1], len$perm_pval[2])
  expect_equal(len$FDR[1], len$FDR[2])
  expect_false(isTRUE(all.equal(len$slope[1], len$slope[2])))
  expect_match(len$note[len$level == "species"], "counted once")
  fam <- tr$note == ""
  expect_equal(tr$FDR[fam], stats::p.adjust(tr$perm_pval[fam], method = "BH"))
  # sn-1 fixed: totals are sn-2 plus a constant, a pure repeat, dropped
  y <- x; y$LipidName <- paste0("PC 16:0/", c("14:0", "16:1", "18:2", "20:3", "22:4", "24:5"))
  expect_equal(unique(suppressMessages(parse_lipid_chains(y))$trends$level), "molecular")
})

# -- C. Reproducible trend tests ------------------------------------------------

test_that("C: trend_n_perm and trend_seed reach the trend tests and nothing else", {
  r1 <- run12(d12, "logFC", trend_n_perm = 199L, trend_seed = 17L)
  direct <- chain_trends(r1$chains, n_perm = 199L, seed = 17L, verbose = FALSE)
  expect_equal(r1$chains$trends, direct)
  expect_equal(attr(r1$chains$trends, "n_perm"), 199L)
  expect_equal(attr(r1$chains$trends, "seed"), 17L)
  expect_true(all(round(r1$chains$trends$perm_pval * 200) == r1$chains$trends$perm_pval * 200))
  expect_equal(r1$meta$params$trend_n_perm, 199L)
  expect_equal(r1$meta$params$trend_seed, 17L)
  r2 <- run12(d12, "logFC", trend_n_perm = 199L, trend_seed = 17L)
  expect_identical(r2$chains$trends$perm_pval, r1$chains$trends$perm_pval)
  # other engines are untouched by the trend settings, and the reverse
  r3 <- run12(d12, "logFC", trend_n_perm = 99L, trend_seed = 5L)
  expect_equal(r3$lsea$combined, r1$lsea$combined)
  r4 <- easyLSEA(d12, engine = "ks", rank_metric = "logFC", group_cols = "LipidClass",
                 n_perm = 80L, seed = 9L, structure_sets = FALSE, plots = FALSE,
                 verbose = FALSE, trend_n_perm = 199L, trend_seed = 17L)
  expect_identical(r4$chains$trends$perm_pval, r1$chains$trends$perm_pval)
  # defaults are those of 0.3.0
  expect_equal(formals(easyLSEA)$trend_n_perm, 2000L)
  expect_equal(formals(easyLSEA)$trend_seed, 42L)
  expect_equal(names(formals(chain_trends))[1:6],
               c("chains_result", "fc_col", "min_lipids", "n_perm", "seed", "verbose"))
  # new arguments sit at the end: positional calls are unchanged
  f <- names(formals(easyLSEA))
  expect_equal(utils::tail(f, 2), c("trend_n_perm", "trend_seed"))
})

test_that("C: the session RNG is restored and bad values are refused", {
  ch <- suppressMessages(parse_lipid_chains(pc6))
  set.seed(1); a <- stats::runif(1)
  set.seed(1); invisible(chain_trends(ch, n_perm = 50L, verbose = FALSE)); b <- stats::runif(1)
  expect_identical(a, b)
  for (bad in list(0, -5, 2.5, NA, Inf, c(10, 20), "100"))
    expect_error(chain_trends(ch, n_perm = bad, verbose = FALSE), "n_perm")
  expect_error(chain_trends(ch, seed = 1.5, verbose = FALSE), "seed")
  expect_error(run12(d12, "logFC", trend_n_perm = 0L), "trend_n_perm")
  expect_error(run12(d12, "logFC", trend_seed = NA), "trend_seed")
})

test_that("C: the permutation p-value matches exact enumeration, with lipids kept whole", {
  perms <- function(v) if (length(v) <= 1L) list(v) else
    do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
  # one chain per lipid
  x <- c(14, 16, 18, 20, 22); y <- c(-1.5, 0.3, -0.2, 0.8, 1.1)
  ex <- vapply(perms(y), function(p) stats::cor(x, p, method = "spearman"), 1)
  rho <- stats::cor(x, y, method = "spearman")
  exact <- mean(abs(ex) >= abs(rho) - 1e-12)
  sm <- data.frame(LipidName = paste0("SM d18:1/", x, ":0"), LipidClass = "SM", logFC = y)
  tr <- chain_trends(suppressMessages(parse_lipid_chains(sm)), n_perm = 20000L, seed = 3L, verbose = FALSE)
  got <- trend_row(tr, "SM", "molecular", "length")
  expect_equal(got$spearman_rho, rho)
  expect_equal(got$perm_pval, exact, tolerance = 0.05)
  # three chains per lipid: fold changes are permuted between lipids, not chains
  tg <- data.frame(
    LipidName = c("TG 14:0_16:0_18:1", "TG 16:0_16:0_18:1", "TG 16:0_18:1_18:2",
                  "TG 18:0_18:1_20:4", "TG 18:1_20:4_22:6"),
    LipidClass = "TG", logFC = c(-1.2, -0.4, 0.1, 0.9, 1.6))
  ch <- suppressMessages(parse_lipid_chains(tg))
  pa <- ch$parsed
  xs <- pa$analysis_chain_cl; id <- match(pa$LipidName, tg$LipidName)
  rho <- stats::cor(xs, pa$logFC, method = "spearman")
  ex <- vapply(perms(tg$logFC), function(p) stats::cor(xs, p[id], method = "spearman"), 1)
  exact <- mean(abs(ex) >= abs(rho) - 1e-12)
  got <- trend_row(chain_trends(ch, n_perm = 20000L, seed = 3L, verbose = FALSE), "TG", "molecular", "length")
  expect_equal(got$n_lipids, 5L); expect_equal(got$n_chain_obs, 15L)
  expect_equal(got$spearman_rho, rho)
  expect_equal(got$perm_pval, exact, tolerance = 0.05)
})

test_that("C: plot options do not change rho, p or FDR", {
  r <- run12(d12, "logFC")
  before <- r$chains$trends
  for (tt in c("spearman", "lm", "none")) for (sw in c(TRUE, FALSE))
    invisible(suppressWarnings(plot_chains(r$chains, trend_test = tt, smooth_weighted = sw,
                                           min_n_tile = 3L)))
  expect_identical(r$chains$trends, before)
})

# -- D. Direction, effect size and KS are separate ------------------------------

test_that("D: Hedges' g is NA without spread, and the direction comes from the means", {
  g <- ns$.hedges_g
  expect_true(is.na(g(rep(-1, 6), rep(1, 6))))     # constant, different
  expect_true(is.na(g(rep(1, 6), rep(1, 6))))      # constant, equal
  expect_equal(g(c(-1, 1, -2, 2), c(-3, 3, 0, 0)), 0)   # equal means, positive spread
  expect_true(is.finite(g(rep(1, 6), c(0, 1, 2, 3, 4, 5))))   # spread in one group only
  expect_gt(g(c(2, 3, 4), c(0, 1, 2)), 0)
  expect_equal(ns$.abs_g_perm(rep(-1, 3), rep(1, 3)), Inf)
  expect_equal(ns$.abs_g_perm(c(1, 1), c(1, 1)), 0)

  dz <- d12; dz$logFC <- rep(c(-1, 1), each = 6)
  z <- run12(dz, "logFC")$lsea$combined
  pcr <- z[z$Group == "PC", ]; per <- z[z$Group == "PE", ]
  expect_true(is.na(pcr$DirectionalScore)); expect_true(is.na(pcr$DS_perm_pval))
  expect_equal(pcr$Direction_KS, "up in Reference"); expect_equal(per$Direction_KS, "up in Case")
  expect_equal(pcr$Direction, pcr$Direction_KS); expect_equal(per$Direction, per$Direction_KS)
  expect_equal(pcr$Delta_median_log2FC, -2); expect_equal(per$Delta_median_log2FC, 2)
  # the two-sided KS test is the same for both and does not depend on the direction
  kt <- suppressWarnings(stats::ks.test(rep(-1, 6), rep(1, 6), exact = FALSE))$p.value
  expect_equal(pcr$KS_pval, kt); expect_equal(per$KS_pval, kt)
})

test_that("D: ordinary groups keep g, its p-value and a direction that agrees with g", {
  a <- run12(d12, "logFC")$lsea$combined
  expect_true(all(is.finite(a$DirectionalScore)))
  expect_true(all(a$DS_perm_pval > 0 & a$DS_perm_pval <= 1))
  expect_equal(a$Direction_KS, ifelse(a$DirectionalScore > 0, "up in Case", "up in Reference"))
  expect_equal(a$Direction, a$Direction_KS)
  # equal means: no direction is claimed
  de <- d12; de$logFC <- c(-1, 1, -2, 2, -3, 3, -1, 1, -2, 2, -3, 3)
  e <- run12(de, "logFC")$lsea$combined
  expect_equal(unique(e$DirectionalScore), 0)
  expect_equal(unique(e$Direction_KS), "no difference in mean log2FC")
})

test_that("D: fgsea and camera directions are not replaced, and plots accept a missing g", {
  skip_if_not_installed("fgsea")
  dz <- d12; dz$logFC <- rep(c(-1, 1), each = 6) + seq(-0.05, 0.05, length.out = 12)
  r <- easyLSEA(dz, engine = "both", primary_engine = "fgsea", rank_metric = "logFC",
                group_cols = "LipidClass", n_perm = 30L, structure_sets = FALSE,
                plots = FALSE, verbose = FALSE)
  cmb <- r$lsea$combined
  expect_equal(cmb$Direction, ifelse(cmb$NES >= 0, "up in Case", "up in Reference"))
  dz2 <- d12; dz2$logFC <- rep(c(-1, 1), each = 6)
  z <- run12(dz2, "logFC")
  # nothing can be drawn for an effect that does not exist: no error, no
  # invented zero, and the sets left out are named
  for (w in c("bubble", "bubble_ks", "barplot"))
    expect_warning(p <- plot_lsea(z$lsea, which = w), "no estimable effect: PC, PE")
  # an ordinary result still draws
  ok <- plot_lsea(run12(d12, "logFC")$lsea, which = c("bubble", "barplot"))
  expect_gt(length(ok), 0L)
  for (q in ok) expect_no_error(suppressWarnings(ggplot2::ggplot_build(q)))
})

# -- E. Heatmap and curves show what they say -----------------------------------

tg3 <- data.frame(
  LipidName = c("TG 16:0_16:0_18:1", "TG 16:0_18:1_22:6", "TG 16:0_18:0_20:4"),
  LipidClass = "TG", logFC = c(2, -1, -1), P.Value = c(0.01, 0.02, 0.03),
  adj.P.Val = c(0.02, 0.03, 0.04), AveExpr = c(10, 12, 14))

test_that("E: tile colour is the mean over chain appearances, the label counts lipids", {
  ch <- suppressMessages(parse_lipid_chains(tg3))
  p <- suppressWarnings(plot_chains(ch, min_n_tile = 3L, min_n_trend = 3L))
  cell <- p$tile_TG$data[p$tile_TG$data$cl_f == "16" & p$tile_TG$data$cs_f == "0", ]
  expect_equal(cell$n_chain_obs, 4L)
  expect_equal(cell$n_lip_cell, 3L)
  expect_equal(cell$mean_logFC, 0.5)
  expect_match(p$tile_TG$labels$subtitle, "mean log2FC over chain appearances")
  g <- suppressWarnings(compare_chains(ch, classes = "TG", type = "tile", min_lipids = 3L))
  gc <- g$data[g$data$y == 16 & g$data$x == 0, ]
  expect_equal(gc$mean_fc, 0.5); expect_equal(gc$n, 3L)
})

test_that("E: tile_label changes the displayed counts, not the heatmap values", {
  d <- tg3
  d$adj.P.Val <- c(0.01, 0.50, 0.60)
  ch <- suppressMessages(parse_lipid_chains(d, trend_n_perm = 20L))
  tile <- function(...) suppressMessages(plot_chains(
    ch, min_n_tile = 3L, min_n_trend = 10L, ...))$tile_TG
  labels <- function(p) as.character(ggplot2::ggplot_build(p)$data[[2]]$label)
  both <- tile()
  n <- tile(tile_label = "n")
  sig <- tile(tile_label = "sig")
  none <- tile(tile_label = "none")

  # One of three lipids is significant. Its two 16:0 chains count only once.
  i <- with(both$data, cl_f == "16" & cs_f == "0")
  expect_identical(labels(both)[i], "3 (1*)")
  expect_identical(labels(n)[i], "3")
  expect_identical(labels(sig)[i], "1")
  expect_true("0" %in% labels(sig))
  expect_length(ggplot2::ggplot_build(none)$data, 1L)
  expect_match(both$labels$subtitle, "n_sig", fixed = TRUE)
  expect_false(grepl("n_sig|adj.P.Val", n$labels$subtitle))
  expect_match(sig$labels$subtitle, "significant lipids", fixed = TRUE)
  expect_match(sig$labels$subtitle, "adj.P.Val", fixed = TRUE)
  expect_false(grepl("per cell|adj.P.Val", none$labels$subtitle))
  for (p in list(n, sig, none)) {
    expect_identical(p$data, both$data)
    expect_identical(ggplot2::ggplot_build(p)$data[[1]]$fill,
                     ggplot2::ggplot_build(both)$data[[1]]$fill)
  }
})

test_that("E: missing significance data are not displayed as zero", {
  d <- tg3
  d$adj.P.Val <- c(0.01, NA, 0.60)
  ch <- suppressMessages(parse_lipid_chains(d, trend_n_perm = 20L))
  tile <- function(...) suppressMessages(plot_chains(
    ch, tile_label = "sig", min_n_tile = 3L, min_n_trend = 10L, ...))$tile_TG
  p <- tile()
  # Only the second lipid contains 22:6, and it has no adjusted p-value.
  expect_length(ggplot2::ggplot_build(p)$data[[2]]$label, nrow(p$data) - 1L)
  p <- tile(adj_pval_col = NULL)
  expect_length(ggplot2::ggplot_build(p)$data, 1L)
  expect_match(p$labels$subtitle, "unavailable", fixed = TRUE)
})

test_that("E: abundance weights are 2^AveExpr or a linear weight, and invalid ones are refused", {
  cell <- function(p) p$tile_TG$data[p$tile_TG$data$cl_f == "16" & p$tile_TG$data$cs_f == "0", ]
  ch <- suppressMessages(parse_lipid_chains(tg3))
  pw <- expect_no_warning(plot_chains(ch, tile_weight = "abundance", min_n_tile = 3L, min_n_trend = 3L))
  w <- 2^c(10, 10, 12, 14)
  expect_equal(cell(pw)$mean_logFC, sum(w * c(2, 2, -1, -1)) / sum(w))
  expect_match(pw$tile_TG$labels$subtitle, "weighted by 2^AveExpr", fixed = TRUE)
  # equal AveExpr: the weighted mean is the plain mean
  eq <- tg3; eq$AveExpr <- 11
  expect_equal(cell(plot_chains(suppressMessages(parse_lipid_chains(eq)), tile_weight = "abundance",
                                min_n_tile = 3L, min_n_trend = 3L))$mean_logFC, 0.5)
  # a negative log2 abundance is valid
  ng <- tg3; ng$AveExpr <- c(-2, -1, 0)
  expect_no_warning(plot_chains(suppressMessages(parse_lipid_chains(ng)), tile_weight = "abundance",
                                min_n_tile = 3L, min_n_trend = 3L))
  # a linear 'weight' column is used as it is
  lw <- tg3; lw$AveExpr <- NULL; lw$weight <- c(1, 2, 5)
  pl <- plot_chains(suppressMessages(parse_lipid_chains(lw, aveexpr_col = NULL)),
                    tile_weight = "abundance", min_n_tile = 3L, min_n_trend = 3L)
  expect_equal(cell(pl)$mean_logFC, sum(c(1, 1, 2, 5) * c(2, 2, -1, -1)) / 9)
  expect_match(pl$tile_TG$labels$subtitle, "weighted by column 'weight'", fixed = TRUE)
  # absent, NA, infinite, negative linear, zero sum: plain mean, said so, with a warning
  bad <- list(none = function(x) { x$AveExpr <- NULL; x },
              na = function(x) { x$AveExpr[2] <- NA; x },
              inf = function(x) { x$AveExpr[2] <- Inf; x },
              neg = function(x) { x$AveExpr <- NULL; x$weight <- c(1, -1, 2); x },
              zero = function(x) { x$AveExpr <- NULL; x$weight <- 0; x })
  for (nm in names(bad)) {
    chb <- suppressMessages(parse_lipid_chains(bad[[nm]](tg3)))
    w <- testthat::capture_warnings(
      pb <- plot_chains(chb, tile_weight = "abundance", min_n_tile = 3L, min_n_trend = 3L))
    expect_true(any(grepl("plain means are shown", w)), info = nm)
    expect_equal(cell(pb)$mean_logFC, 0.5, info = nm)
    expect_false(grepl("weighted by", pb$tile_TG$labels$subtitle), info = nm)
    expect_false(grepl("weighted", pb$tile_TG$scales$get_scales("fill")$name), info = nm)
  }
  # plots that do not use the weights are not affected by a missing weight column
  expect_no_warning(plot_chains(suppressMessages(parse_lipid_chains(bad$none(tg3))),
                                min_n_tile = 3L, min_n_trend = 3L))
})

test_that("E: smooth_weighted = FALSE really removes the weights of the curve", {
  x <- data.frame(
    LipidName = paste0("PC 16:0/", c("14:0", "14:0", "14:0", "16:0", "18:1", "20:4", "22:6"),
                       c("", ";2", ";3", "", "", "", "")),
    LipidClass = "PC", logFC = c(-2, -1.8, -2.2, 0, 0.5, 1, 3), AveExpr = 10)
  x$LipidName <- c("PC 16:0/14:0", "PC 17:0/14:0", "PC 18:0/14:0", "PC 16:0/16:0",
                   "PC 16:0/18:1", "PC 16:0/20:4", "PC 16:0/22:6")
  ch <- suppressMessages(parse_lipid_chains(x))
  layer_of <- function(p) Filter(function(l) inherits(l$geom, "GeomSmooth"), p$layers)[[1]]
  for (pl in c("trend_length_PC", "trend_unsat_PC")) {
    w  <- layer_of(plot_chains(ch, min_n_tile = 3L)[[pl]])
    nw <- layer_of(plot_chains(ch, smooth_weighted = FALSE, min_n_tile = 3L)[[pl]])
    expect_true("weight" %in% names(w$mapping), info = pl)
    expect_false("weight" %in% names(nw$mapping), info = pl)
    expect_true(length(unique(w$data$n_lip_pos)) > 1L, info = pl)   # counts differ by position
  }
  pw <- plot_chains(ch, min_n_tile = 3L); pn <- plot_chains(ch, smooth_weighted = FALSE, min_n_tile = 3L)
  expect_match(pw$trend_length_PC$labels$subtitle, "curve fit: weighted by lipids per position")
  expect_match(pn$trend_length_PC$labels$subtitle, "curve fit: unweighted")
  fit <- function(p) ggplot2::ggplot_build(p$trend_length_PC)$data
  yw <- Filter(function(d) "se" %in% names(d) || "ymin" %in% names(d) || nrow(d) == 80L, fit(pw))
  yn <- Filter(function(d) "se" %in% names(d) || "ymin" %in% names(d) || nrow(d) == 80L, fit(pn))
  expect_false(isTRUE(all.equal(yw[[1]]$y, yn[[1]]$y)))
})

test_that("E: with trend_test = 'lm' the p-value is still named as Spearman's", {
  ch <- suppressMessages(parse_lipid_chains(pc6))
  lm_sub <- plot_chains(ch, trend_test = "lm", min_n_tile = 3L)$trend_length_PC$labels$subtitle
  expect_match(lm_sub, "slope = +0.370 log2FC per carbon (descriptive", fixed = TRUE)
  expect_match(lm_sub, "Spearman rho = +0.94, permutation p", fixed = TRUE)
  sp_sub <- plot_chains(ch, trend_test = "spearman", min_n_tile = 3L)$trend_length_PC$labels$subtitle
  expect_match(sp_sub, "Spearman rho = +0.94, permutation p", fixed = TRUE)
  expect_false(grepl("slope", sp_sub))
  expect_false(grepl("rho|slope", plot_chains(ch, trend_test = "none", min_n_tile = 3L)$trend_length_PC$labels$subtitle))
})

# -- F. The structural contrast and the resolution of names ---------------------

test_that("F: each linkage group is compared with the rest of its parent group", {
  nm <- c(paste0("PC 16:0/", c("16:0", "18:1", "18:2", "20:4", "22:6", "18:0")),
          paste0("PC P-16:0/", c("18:1", "20:4", "22:6", "18:2")),
          "LPC 16:0", "LPC 18:1", "LPE 18:0")
  set.seed(4)
  d <- data.frame(LipidName = nm, logFC = stats::rnorm(13), P.Value = stats::runif(13))
  p <- prepare_lipids(d, verbose = FALSE)
  ch <- suppressMessages(parse_lipid_chains(p$data))
  f <- structure_features(p, ch)
  expect_equal(as.vector(table(f$str_linkage)[c("diacyl", "lyso (monoacyl)", "plasmalogen (P-)")]),
               c(6L, 3L, 4L))
  res <- expect_no_warning(run_structure_sets(p, chains = ch, min_n = 3L, engine = "ks",
                                              n_perm = 20L, verbose = FALSE))
  expect_equal(nrow(res$failed), 0L)
  st <- res$combined
  lk <- st[st$Feature == "Linkage", ]
  pl <- lk[grepl("plasmalogen", lk$Set), ]
  expect_equal(pl$Size, 4L); expect_equal(pl$Background_size, 9L)    # 6 diacyl + 3 lyso
  dia <- lk[grepl("diacyl", lk$Set), ]
  expect_equal(dia$Size, 6L); expect_equal(dia$Background_size, 7L)
})

test_that("F: stated position, assumed position and sum composition are kept apart", {
  x <- data.frame(LipidName = c("PC 16:0/20:4", "PC 16:0_20:4", "PC 20:4_16:0", "PC 36:4"),
                  LipidClass = "PC", logFC = c(1, 2, 3, 4))
  expect_message(ch <- parse_lipid_chains(x), "assumed for 2 lipid")
  pa <- ch$parsed
  get <- function(n, col) pa[[col]][pa$LipidName == n]
  expect_equal(get("PC 16:0/20:4", "sn_position"), "stated")
  expect_equal(c(get("PC 16:0/20:4", "analysis_chain_cl"), get("PC 16:0/20:4", "analysis_chain_cs")), c(20, 4))
  expect_equal(get("PC 16:0_20:4", "sn_position"), "assumed")
  expect_equal(get("PC 16:0_20:4", "analysis_chain_cl"), 20)
  # with '_' the order decides which chain is read as sn-2
  expect_equal(get("PC 20:4_16:0", "sn_position"), "assumed")
  expect_equal(c(get("PC 20:4_16:0", "analysis_chain_cl"), get("PC 20:4_16:0", "analysis_chain_cs")), c(16, 0))
  expect_false("PC 36:4" %in% pa$LipidName)      # no position is invented from a sum
  sp <- ch$species
  expect_equal(nrow(sp), 4L)
  expect_true(all(sp$analysis_chain_cl == 36 & sp$analysis_chain_cs == 4))   # totals are order-free
  lt <- lipid_table(prepare_lipids(x[, c("LipidName", "logFC")], verbose = FALSE))
  expect_true(all(lt$Sum_composition == "36:4"))
  # sphingolipids: N-acyl chain analysed, sphingoid base kept separately
  sm <- suppressMessages(parse_lipid_chains(data.frame(LipidName = "SM d18:1/24:0", LipidClass = "SM")))
  expect_equal(c(sm$parsed$analysis_chain_cl, sm$parsed$analysis_chain_cs), c(24, 0))
  expect_equal(lipid_table(prepare_lipids(data.frame(LipidName = "SM d18:1/24:0", logFC = 1),
                                          verbose = FALSE))$Sphingoid_base, "d18:1")
})

# -- Earlier fixes stay fixed ---------------------------------------------------

test_that("camera with one set equals limma::camera, and FDR equals p for one hypothesis", {
  skip_if_not_installed("limma")
  set.seed(1)
  nm <- c(paste0("PC 16:0/", c("20:4", "22:6", "20:5", "18:2", "18:3", "22:5")),
          paste0("PC 16:0/", c("16:0", "18:0", "14:0", "20:0", "22:0", "24:0")),
          "LPC 18:1", "LPE 16:0", "PC P-16:0/20:4")
  expr <- matrix(stats::rnorm(15 * 8, 10), ncol = 8, dimnames = list(nm, paste0("s", 1:8)))
  expr[1:6, 5:8] <- expr[1:6, 5:8] + 1
  smp <- data.frame(id = paste0("s", 1:8), Group = rep(c("A", "B"), each = 4))
  r <- easyLSEA(expr = expr, samples = smp, sample_group_col = "Group", sample_id_col = "id",
                case_lbl = "B", ref_lbl = "A", n_perm = 20L, plots = FALSE, verbose = FALSE)
  st <- r$structure$combined
  row <- st[st$Size == 6 & st$Background_size == 6, ][1, ]
  grp <- factor(smp$Group, levels = c("A", "B")); design <- stats::model.matrix(~grp)
  # the 6 polyunsaturated PC against the other 6 PC: the same call in limma
  ref <- limma::camera(expr[1:12, ], index = list(set = 1:6), design = design, contrast = 2,
                       inter.gene.cor = NA)
  expect_equal(row$P_primary, ref$PValue)
  expect_equal(row$Direction, "up in B"); expect_equal(as.character(ref$Direction), "Up")
  expect_equal(row$FDR_primary, row$P_primary)       # one hypothesis in the family
  expect_equal(nrow(r$structure$failed), 0L)
  expect_true(all(c("Parent", "Feature", "reason") %in% names(r$structure$failed)))
})


# ==== Second review: the same choice holds from one function to the next =======

# Builds the complete figure on a null device, so no Rplots.pdf is left behind
grob_ok <- function(p) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  ggplot2::ggplotGrob(p)
}

dd <- d12; dd$log2FC <- -dd$logFC; dd$padj <- dd$P.Value   # two opposite effect columns
only2 <- dd[, c("LipidName", "log2FC", "P.Value", "padj")]  # only the alternative name
run_dd <- function(dat, fc = "log2FC", ...) easyLSEA(
  dat, engine = "ks", fc_col = fc, adj_pval_col = "padj", group_cols = "LipidClass",
  rank_metric = "logFC", n_perm = 50L, seed = 123L, structure_sets = FALSE, plots = FALSE,
  verbose = FALSE, trend_n_perm = 199L, trend_seed = 17L, ...)
g_of <- function(x, grp) x$combined$DirectionalScore[match(grp, x$combined$Group)]

test_that("B1: lipid_table() of a result or a prepared object shows the chosen columns", {
  for (dat in list(dd, only2)) {
    r <- run_dd(dat)
    expect_identical(lipid_table(r), r$lipid_table)
    expect_true("log2FC" %in% names(lipid_table(r)))
    v <- lipid_table(r); expect_equal(v$log2FC[v$Lipid == "PC 16:0/14:0"], 2)
    p <- prepare_lipids(dat, fc_col = "log2FC", adj_pval_col = "padj", verbose = FALSE)
    expect_true(all(c("log2FC", "padj") %in% names(lipid_table(p))))
  }
  # an explicit choice wins; a plain data.frame keeps the historical default
  r <- run_dd(dd)
  ex <- lipid_table(r, stat_cols = "logFC")
  expect_true("logFC" %in% names(ex)); expect_false("log2FC" %in% names(ex))
  expect_true("logFC" %in% names(lipid_table(r$input$data)))
  expect_false("log2FC" %in% names(lipid_table(r$input$data)))
})

test_that("B2: run_lsea() on a prepared object uses the prepared columns", {
  f <- function(p, ...) run_lsea(p, engine = "ks", rank_metric = "logFC",
                                 group_cols = "LipidClass", n_perm = 50L, verbose = FALSE, ...)
  for (dat in list(dd, only2)) {
    p <- prepare_lipids(dat, fc_col = "log2FC", adj_pval_col = "padj", verbose = FALSE)
    x <- f(p); y <- f(p, fc_col = "log2FC")
    expect_equal(g_of(x, "PC"), g_of(y, "PC"))
    expect_equal(g_of(x, "PC"), g_of(run_dd(dat)$lsea, "PC"))
    expect_gt(g_of(x, "PC"), 0)                 # log2FC = -logFC: PC is up in this column
    expect_equal(x$params$fc_col, "log2FC")
  }
  p <- prepare_lipids(dd, fc_col = "log2FC", verbose = FALSE)
  # explicit beats recorded, also for the other column and for NULL
  expect_equal(g_of(f(p, fc_col = "logFC"), "PC"), -g_of(f(p), "PC"))
  expect_null(f(p, pval_col = NULL)$params$pval_col)
  expect_equal(f(p)$params$pval_col, "P.Value")
  # a plain data.frame has no record: historical defaults
  expect_equal(f(p$data)$params$fc_col, "logFC")
  expect_error(f(p, pval_col = "nope"), "not found")
})

test_that("B3: run_structure_sets() on a prepared object uses the prepared columns", {
  for (dat in list(dd, only2)) {
    r <- run_dd(dat)
    p <- prepare_lipids(dat, fc_col = "log2FC", adj_pval_col = "padj", verbose = FALSE)
    f <- function(...) run_structure_sets(p, chains = r$chains, engine = "ks",
                                          rank_metric = "logFC", n_perm = 50L, min_n = 2L,
                                          verbose = FALSE, ...)
    pick <- function(s) s$combined$DirectionalScore[s$combined$Parent == "PC" &
                                                      s$combined$Group == "polyunsaturated"]
    x <- pick(f()); y <- pick(f(fc_col = "log2FC"))
    expect_length(x, 1L); expect_equal(x, y)
    expect_lt(x, 0)       # polyunsaturated PC are the low end of log2FC here
    expect_equal(nrow(f()$failed), 0L)
    # without 'chains' the parser gets the same columns
    z <- pick(run_structure_sets(p, engine = "ks", rank_metric = "logFC", n_perm = 50L,
                                 min_n = 2L))
    expect_equal(z, x)
  }
  p <- prepare_lipids(dd, fc_col = "log2FC", verbose = FALSE)
  expect_error(run_structure_sets(p, group_cols = "LipidClass"), "set by run_structure_sets")
  # the lipid column is inherited too
  m <- dd; names(m)[1] <- "Molecule"
  pm <- prepare_lipids(m, lipid_col = "Molecule", fc_col = "log2FC", verbose = FALSE)
  expect_gt(nrow(run_structure_sets(pm, engine = "ks", n_perm = 20L, min_n = 2L)$combined), 0L)
  expect_equal(nrow(suppressMessages(parse_lipid_chains(pm))$parsed), 12L)
})

test_that("B4: chain_trends() accepts the original name of the chosen effect", {
  r <- run_dd(dd)
  a <- chain_trends(r$chains, fc_col = "log2FC", n_perm = 199L, seed = 17L, verbose = FALSE)
  expect_equal(a, r$chains$trends)
  b <- chain_trends(r$chains, n_perm = 199L, seed = 17L, verbose = FALSE)
  expect_equal(b, r$chains$trends)
  expect_error(chain_trends(r$chains, fc_col = "nope", verbose = FALSE), "not found")
})

test_that("B5: significance marks do not depend on how the adjusted p column is named", {
  r <- run_dd(dd)
  cp <- function(...) compare_chains(r, classes = c("PC", "PE"), type = "tile", ...)
  expect_equal(sum(cp()$data$n_sig), 4L)
  expect_equal(sum(cp(adj_pval_col = "padj")$data$n_sig), 4L)
  expect_equal(sum(cp(adj_pval_col = "adj.P.Val")$data$n_sig), 4L)
  expect_equal(sum(cp(adj_pval_col = NULL)$data$n_sig), 0L)
  expect_error(cp(adj_pval_col = "qvalue"), "not found")
  n_sig <- function(p) sum(p$trend_length_PC$data$sig_label == "FDR < 0.05")
  pc <- function(...) suppressWarnings(plot_chains(r$chains, min_n_tile = 3L, ...))
  expect_equal(n_sig(pc()), 4L)
  expect_equal(n_sig(pc(adj_pval_col = "padj")), 4L)
  expect_error(pc(adj_pval_col = "qvalue"), "not found")
  expect_error(pc(sig_col = "nope"), "not found")
  expect_match(pc(adj_pval_col = "padj")$trend_length_PC$labels$subtitle, "curve fit")
})

test_that("B: plot_distribution() uses the column the enrichment was run on", {
  r <- run_dd(dd)
  p <- plot_distribution(r$input$data, r$lsea, "LipidClass")
  q <- plot_distribution(r$input$data, r$lsea, "LipidClass", fc_col = "log2FC")
  yv <- function(pl) sort(ggplot2::ggplot_build(pl)$data[[which(vapply(pl$layers, function(l)
    inherits(l$geom, "GeomPoint"), logical(1)))[1]]]$y)
  expect_equal(yv(p), yv(q))
  expect_equal(yv(p), sort(dd$log2FC))
  expect_error(plot_distribution(r$input$data, r$lsea, "LipidClass", fc_col = "nope"), "not found")
})

test_that("C1: a recalculated trend uses the permutations and seed of the analysis", {
  r <- run_dd(dd)
  ch <- r$chains
  expect_equal(attr(ch, "trend"), list(n_perm = 199L, seed = 17L))
  ch$parsed$other <- -ch$parsed$logFC; ch$species$other <- -ch$species$logFC
  ref <- chain_trends(ch, fc_col = "other", n_perm = 199L, seed = 17L, verbose = FALSE)
  pc <- trend_row(ref, "PC", "molecular", "length")
  g <- compare_chains(ch, classes = c("PC", "PE"), type = "trend_length", fc_col = "other")
  ann <- unlist(lapply(g$layers, function(l) if (is.data.frame(l$data)) l$data$ann))
  shown <- as.numeric(sub(".*FDR = *", "", ann[grepl("rho = +0.94", ann, fixed = TRUE)][1]))
  expect_equal(shown, signif(pc$FDR, 2))
  # the settings survive when no trend could be tested, and plot_chains() uses them
  few <- suppressMessages(parse_lipid_chains(pc6[1:4, ], trend_n_perm = 77L, trend_seed = 5L))
  expect_equal(NROW(few$trends), 0L)
  expect_equal(attr(few, "trend"), list(n_perm = 77L, seed = 5L))
  ch2 <- r$chains; ch2$trends <- NULL
  sub <- suppressWarnings(plot_chains(ch2, min_n_tile = 3L))$trend_length_PC$labels$subtitle
  orig <- trend_row(r$chains$trends, "PC", "molecular", "length")
  expect_match(sub, paste0("permutation p = ", formatC(orig$perm_pval, digits = 2, format = "g")),
               fixed = TRUE)
  expect_error(suppressMessages(parse_lipid_chains(pc6, trend_n_perm = 0)), "trend_n_perm")
})

test_that("C2: the bar plot never shows a direction the table does not give", {
  q <- data.frame(LipidName = c(paste0("PC ", 30:39, ":1"), paste0("PE ", 30:39, ":1")),
                  logFC = c(rep(0, 10), rep(1, 9), -9), P.Value = 1:20 / 30)
  x <- easyLSEA(q, engine = "ks", rank_metric = "logFC", n_perm = 10L, run_chains = FALSE,
                group_cols = "LipidClass", plots = FALSE, verbose = FALSE)
  a <- x$lsea$combined
  expect_true(all(a$Significant)); expect_equal(unique(a$DirectionalScore), 0)
  expect_equal(unique(a$Direction), "no difference in mean log2FC")
  b <- plot_lsea(x$lsea, which = "barplot")[[1]]
  expect_false(any(grepl("^up in", b$data$sig_lab)))
  expect_equal(unique(as.character(b$data$sig_lab)), "significant, no difference in mean log2FC")
  expect_no_error(ggplot2::ggplot_build(b))
  # ordinary result: the bar labels are the table's directions
  r <- run12(d12, "logFC")
  r$lsea$combined$Significant <- TRUE
  bb <- plot_lsea(r$lsea, which = "barplot")[[1]]$data
  expect_equal(as.character(bb$sig_lab), bb$Direction)
  r$lsea$combined$Significant <- FALSE
  expect_equal(unique(as.character(plot_lsea(r$lsea, which = "barplot")[[1]]$data$sig_lab)),
               "not significant")
})

test_that("C3: the fill of non-significant sets is a numeric NA", {
  q <- data.frame(LipidName = c(paste0("PC ", 30:35, ":1"), paste0("PE ", 30:35, ":1")),
                  logFC = c(1:6, 2:7), P.Value = 1:12 / 20)
  x <- easyLSEA(q, engine = "ks", rank_metric = "logFC", n_perm = 10L, run_chains = FALSE,
                plots = FALSE, verbose = FALSE)
  p <- plot_lsea(x$lsea, which = "bubble")[[1]]
  expect_false(any(p$data$sig)); expect_type(p$data$fill_val, "double")
  expect_no_error(grob_ok(p))
  s <- suppressWarnings(run_structure_sets(prepare_lipids(d12, verbose = FALSE), engine = "ks",
                                           n_perm = 10L, min_n = 2L))
  s$combined$Significant <- FALSE
  ps <- plot_structure_sets(s)
  expect_type(ps$data$fill_val, "double")
  expect_no_error(grob_ok(ps))
})

test_that("C4: structure sets without an estimable effect are left out, with notice", {
  q <- data.frame(LipidName = c(paste0("PC 16:0/", c("20:4", "22:6", "20:5", "18:2", "18:3", "22:5",
                                                     "16:0", "18:0", "14:0", "20:0", "22:0", "24:0")),
                                paste0("PE 18:0/", c("16:0", "18:1", "20:4", "22:5", "22:6"))),
                  logFC = c(rep(-1, 6), rep(1, 6), 1:5), P.Value = 1:17 / 30)
  x <- suppressWarnings(easyLSEA(q, engine = "ks", rank_metric = "logFC", n_perm = 10L,
                                 plots = FALSE, verbose = FALSE, trend_n_perm = 19L))
  st <- x$structure$combined
  expect_equal(nrow(st), 1L); expect_true(is.na(st$DirectionalScore))
  expect_true(is.finite(st$KS_pval))                 # the set and its KS test stay in the table
  expect_warning(p <- plot_structure_sets(x$structure), "no estimable effect")
  expect_null(p)
  # mixed panel: the drawable sets are drawn with finite limits, the other is named
  s <- suppressWarnings(run_structure_sets(prepare_lipids(d12, verbose = FALSE), engine = "ks",
                                           n_perm = 10L, min_n = 2L))
  n <- nrow(s$combined); expect_gt(n, 1L)
  s$combined$DirectionalScore[1] <- NA
  expect_warning(pm <- plot_structure_sets(s), s$combined$Set[1], fixed = TRUE)
  expect_equal(nrow(pm$data), n - 1L)
  expect_true(all(is.finite(pm$scales$get_scales("fill")$limits)))
  expect_no_error(grob_ok(pm))
  # easyLSEA(plots = TRUE) reports it and returns no structure plot
  expect_warning(xp <- easyLSEA(q, engine = "ks", rank_metric = "logFC", n_perm = 10L,
                                verbose = FALSE, trend_n_perm = 19L), "no estimable effect")
  expect_null(xp$plots$structure$structure_sets)
})

test_that("C5: a missing weight in one class does not change the plots of another", {
  df <- data.frame(LipidName = c("PC 14:0/18:1", "PC 16:0/18:1", "PC 18:0/20:3",
                                 "PC 16:0/16:0", "PC 18:0/22:6", "PE 18:0/20:4",
                                 "PE 16:0/18:1", "PE 18:0/18:2", "PE 16:0/22:6", "PE 16:0/16:0"),
                   LipidClass = c(rep("PC", 5), rep("PE", 5)),
                   logFC = c(1, -1, .3, .1, -.2, .4, .2, -.3, .6, -.1),
                   AveExpr = c(3, 0, 2, 3, 3, 2, 1, 2, 3, 2))
  flat <- function(x) gsub("\\s+", " ", x)
  pc181 <- function(p) with(p$tile_PC$data, mean_logFC[cl_f == "18" & cs_f == "1"])
  ch <- suppressMessages(parse_lipid_chains(df, trend_n_perm = 15L))
  a <- expect_no_warning(plot_chains(ch, tile_weight = "abundance", min_n_tile = 4L, min_n_trend = 4L))
  expect_equal(pc181(a), 7 / 9)                      # weights 8 and 1, effects +1 and -1
  df$AveExpr[6] <- NA_real_
  chb <- suppressMessages(parse_lipid_chains(df, trend_n_perm = 15L))
  w <- testthat::capture_warnings(
    b <- plot_chains(chb, tile_weight = "abundance", min_n_tile = 4L, min_n_trend = 4L))
  expect_equal(pc181(b), 7 / 9)                      # PC is untouched
  expect_length(w, 1L)
  expect_match(w, "PE \\(tile\\)"); expect_false(grepl("PC \\(", w))
  expect_match(flat(b$tile_PC$labels$subtitle), "chain appearances, weighted by 2^AveExpr", fixed = TRUE)
  expect_match(flat(b$tile_PE$labels$subtitle),
               "chain appearances, equal weights (abundance weights invalid)", fixed = TRUE)
  expect_match(flat(b$trend_length_PC$labels$subtitle), "position means: weighted by 2^AveExpr", fixed = TRUE)
  expect_match(flat(b$trend_length_PE$labels$subtitle),
               "position means: equal weights (abundance weights invalid)", fixed = TRUE)
  # easyLSEA() passes this notice on instead of silencing it
  full <- data.frame(LipidName = df$LipidName, logFC = df$logFC, P.Value = (1:10) / 20,
                     AveExpr = df$AveExpr)
  w2 <- testthat::capture_warnings(easyLSEA(full, engine = "ks", n_perm = 10L,
    structure_sets = FALSE, min_n = 4L, verbose = FALSE, trend_n_perm = 15L))
  expect_gt(length(w2), 0L)
  expect_true(all(grepl("Abundance weights not used", w2) & grepl("PE \\(", w2)))
})

test_that("MC: reordering rows keeps the hypotheses, rho and slopes; only Monte Carlo p moves", {
  r1 <- run_dd(dd); r2 <- run_dd(dd[c(4, 1, 6, 2, 5, 3, 7:12), ])
  k <- function(r) { t <- r$chains$trends; t[order(t$LipidClass, t$level, t$axis), ] }
  a <- k(r1); b <- k(r2)
  expect_equal(a[, c("LipidClass", "level", "axis", "n_lipids", "spearman_rho", "slope")],
               b[, c("LipidClass", "level", "axis", "n_lipids", "spearman_rho", "slope")],
               ignore_attr = TRUE)
  # with 199 permutations two orders differ by Monte Carlo error only
  expect_lt(max(abs(a$perm_pval - b$perm_pval)), 4 * sqrt(0.05 * 0.95 / 199))
})
