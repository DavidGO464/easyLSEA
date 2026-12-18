# tests/testthat/test-lipid-table.R

NM <- c("TG 16:0_18:1(9Z)_18:2(9Z,12Z)", "TG 52:2", "TG(16:0/18:1/18:2)", "DG 16:0/18:1",
        "DG 34:1", "DG 30:0 (14:0/16:0/0:0)", "PC 16:0/20:4(5Z,8Z,11Z,14Z)", "PC 16:0_20:4",
        "PC 34:1", "PC O-16:0/20:4", "PC(P-34:1)", "Cer d18:1/C24:1", "SM 34:1", "LPC 18:1",
        "CE 18:2", "So1P d 18:1", "CL 16:0_18:1_18:2_18:2")
LT <- lipid_table(prepare_lipids(
  data.frame(LipidName = NM, logFC = seq_along(NM) / 10, stringsAsFactors = FALSE),
  pval_col = NULL, verbose = FALSE))
row <- function(n) LT[LT$Lipid == n, ]

test_that("one row per lipid, including sum-only names", {
  expect_equal(nrow(LT), length(NM)); expect_setequal(LT$Lipid, NM)
  expect_true(all(c("LipidClass", "Linkage", "Sphingoid_base", "Total_carbons",
                    "Total_double_bonds", "Sum_composition", "N_chains", "Chain_1",
                    "Chain_2", "Chain_3", "Chain_4", "Chain_roles",
                    "Double_bond_positions", "Structure_level", "Analysed_chain",
                    "Chain_analysis", "logFC") %in% names(LT)))
})

test_that("TG and DG: each fatty acid in its own column plus the sum", {
  r <- row(NM[1])
  expect_equal(unlist(r[paste0("Chain_", 1:3, "_carbons")], use.names = FALSE), c(16L, 18L, 18L))
  expect_equal(unlist(r[paste0("Chain_", 1:3, "_double_bonds")], use.names = FALSE), c(0L, 1L, 2L))
  expect_equal(r$Total_double_bonds, sum(unlist(r[paste0("Chain_", 1:3, "_double_bonds")])))
  expect_true(is.na(r$Chain_4_carbons))
  expect_equal(unlist(r[c("Chain_1", "Chain_2", "Chain_3")], use.names = FALSE), c("16:0", "18:1", "18:2"))
  expect_true(is.na(r$Chain_4)); expect_equal(r$Sum_composition, "52:3"); expect_equal(r$N_chains, 3L)
  expect_equal(r$Double_bond_positions, "18:1(9Z); 18:2(9Z,12Z)")
  expect_equal(r$Structure_level, "double-bond positions")
  expect_match(r$Chain_roles, "not specified")
  expect_match(r$Analysed_chain, "all acyl chains: 16:0, 18:1, 18:2")
  expect_equal(row("TG(16:0/18:1/18:2)")$Chain_roles, "sn-1 | sn-2 | sn-3")
  s <- row("TG 52:2")
  expect_equal(s$N_chains, 0L); expect_true(is.na(s$Chain_1)); expect_equal(s$Sum_composition, "52:2")
  expect_equal(s$Structure_level, "sum composition"); expect_match(s$Chain_analysis, "species level only")
  d <- row("DG 16:0/18:1")
  expect_equal(c(d$Chain_1, d$Chain_2, d$Sum_composition), c("16:0", "18:1", "34:1"))
  d0 <- row("DG 30:0 (14:0/16:0/0:0)")
  expect_equal(c(d0$Chain_1, d0$Chain_2, d0$Sum_composition, d0$N_chains), c("14:0", "16:0", "30:0", "2"))
  expect_equal(row("CL 16:0_18:1_18:2_18:2")$N_chains, 4L)
})

test_that("phospholipids: positions, linkage and analysed chain", {
  r <- row("PC 16:0/20:4(5Z,8Z,11Z,14Z)")
  expect_equal(r$Chain_roles, "sn-1 | sn-2"); expect_equal(r$Analysed_chain, "sn-2: 20:4")
  expect_equal(r$Double_bond_positions, "20:4(5Z,8Z,11Z,14Z)"); expect_equal(r$Linkage, "acyl (ester)")
  u <- row("PC 16:0_20:4")
  expect_match(u$Analysed_chain, "assumed"); expect_equal(u$Structure_level, "chains, sn-positions not specified")
  e <- row("PC O-16:0/20:4")
  expect_equal(e$LipidClass, "PC O"); expect_equal(e$Linkage, "alkyl ether (O-)")
  expect_equal(e$Chain_roles, "sn-1 (ether) | sn-2")
  p <- row("PC(P-34:1)")
  expect_equal(p$Linkage, "plasmalogen (P-)"); expect_equal(p$Sum_composition, "34:2")
  expect_equal(row("PC 34:1")$N_chains, 0L)
})

test_that("sphingolipids and single-chain classes are labelled correctly", {
  r <- row("Cer d18:1/C24:1")
  expect_equal(r$Chain_roles, "sphingoid base | N-acyl"); expect_equal(r$Sphingoid_base, "d18:1")
  expect_equal(c(r$Chain_1, r$Chain_2, r$Sum_composition), c("d18:1", "24:1", "42:2"))
  expect_equal(r$Analysed_chain, "N-acyl: 24:1")
  expect_equal(row("SM 34:1")$N_chains, 0L)
  expect_equal(row("LPC 18:1")$Chain_roles, "acyl chain"); expect_equal(row("CE 18:2")$Chain_1, "18:2")
  expect_equal(row("So1P d 18:1")$Chain_roles, "sphingoid base")
})

test_that("full detail adds numeric chain columns; result objects carry the table", {
  d <- data.frame(LipidName = NM, logFC = seq_along(NM) / 10, P.Value = 0.5, stringsAsFactors = FALSE)
  f <- lipid_table(prepare_lipids(d, verbose = FALSE), detail = "full", stats = FALSE)
  r <- f[f$Lipid == NM[1], ]
  expect_equal(c(r$Chain_3_carbons, r$Chain_3_double_bonds), c(18L, 2L))
  expect_equal(r$Chain_3_db_positions, "9Z,12Z"); expect_false("logFC" %in% names(f))
  cp <- lipid_table(prepare_lipids(d, verbose = FALSE), detail = "compact")
  expect_false(any(grepl("_carbons$|_double_bonds$", names(cp))))
  expect_equal(nrow(lipid_table(d)), length(NM))        # plain data.frame input
  ex <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))
  res <- easyLSEA(ex, lipid_col = "Molecule", engine = "ks", n_perm = 20L, plots = FALSE, verbose = FALSE)
  expect_equal(nrow(res$lipid_table), res$meta$n_analysed)
  expect_false(anyNA(res$lipid_table$Total_carbons))
  expect_false(anyDuplicated(res$lipid_table$Lipid) > 0)
})

test_that("annotate_lipid() splits chains written with underscores", {
  a <- annotate_lipid(c("TG 16:0_18:1_18:2", "DG 16:0_18:1"), detail = "full")
  expect_equal(a$total_cl, c(52, 34)); expect_equal(a$total_cs, c(3, 1))
})
