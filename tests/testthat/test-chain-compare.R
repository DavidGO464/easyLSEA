# tests/testthat/test-chain-compare.R

CH <- local({
  d <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))
  suppressMessages(parse_lipid_chains(prepare_lipids(d, lipid_col = "Molecule", verbose = FALSE)$data,
                                      lipid_col = "Molecule"))
})

test_that("two classes and five classes are drawn side by side in the order given", {
  p <- compare_chains(CH, classes = c("SM", "Cer"))
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  expect_equal(length(unique(b$data[[1]]$PANEL)), 2L)
  expect_match(levels(p$data$panel)[1], "^SM\nN-acyl"); expect_match(levels(p$data$panel)[2], "^Cer")
  five <- c("PC", "PC O", "PE", "PE O", "PI")
  p5 <- compare_chains(CH, classes = five, level = "species")
  expect_equal(length(unique(ggplot2::ggplot_build(p5)$data[[1]]$PANEL)), 5L)
  expect_equal(sub("\n.*", "", levels(p5$data$panel)), five)
})

test_that("tile panels share one colour scale and count lipids", {
  p <- compare_chains(CH, classes = c("Cer", "SM"))
  sc <- p$scales$get_scales("fill")
  expect_equal(sc$limits[1], -sc$limits[2])
  cer <- p$data[grepl("^Cer", p$data$panel), ]
  expect_equal(sum(cer$n), 29L)
})

test_that("trend panels carry the lipid-level test and work at both levels", {
  p <- compare_chains(CH, classes = c("Cer", "SM"), type = "trend_length")
  ann <- p$layers[[4]]$data
  tr <- CH$trends[CH$trends$LipidClass == "Cer" & CH$trends$level == "molecular" & CH$trends$axis == "length", ]
  expect_match(ann$ann[1], sprintf("%+.2f", tr$spearman_rho), fixed = TRUE)
  expect_s3_class(compare_chains(CH, classes = c("PC", "PE"), type = "trend_unsat", level = "species"), "ggplot")
  f <- tempfile(fileext = ".png"); grDevices::png(f, width = 900, height = 400); print(p); grDevices::dev.off()
  expect_gt(file.size(f), 1000)
})

test_that("unknown or sum-only classes give a helpful error; small classes are dropped", {
  expect_error(compare_chains(CH, classes = c("Cer", "TG")), "Available classes")
  expect_error(compare_chains(CH, classes = c("PC", "Cer")), "species")   # PC is sum-only here
  expect_message(compare_chains(CH, classes = c("Cer", "SM", "PI O"), level = "species"), "Dropped")
  expect_s3_class(compare_chains(CH), "ggplot")                            # all classes
  st <- lsea_style("brand", title = "Mine")
  expect_equal(compare_chains(CH, c("Cer", "SM"), style = st)$labels$title, "Mine")
})

test_that("an easyLSEA result can be passed directly", {
  d <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))
  r <- easyLSEA(d, lipid_col = "Molecule", case_lbl = "HF", ref_lbl = "ND", engine = "ks",
                n_perm = 20L, plots = FALSE, verbose = FALSE)
  p <- compare_chains(r, classes = c("Cer", "SM"))
  expect_match(p$labels$subtitle, "HF vs ND")
})
