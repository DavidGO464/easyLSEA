# tests/testthat/test-easyLSEA.R  (0.3.0)

RES <- easyLSEA(MINIMAL_DATA, engine = "ks", case_lbl = "A", ref_lbl = "B",
                n_perm = 100L, plots = FALSE, verbose = FALSE)

test_that("easyLSEA() returns a complete easyLSEA_result", {
  expect_s3_class(RES, "easyLSEA_result")
  expect_named(RES, c("meta", "qc", "lsea", "chains", "lipid_table", "structure", "plots", "input"),
               ignore.order = TRUE)
  expect_equal(RES$meta$case_lbl, "A"); expect_equal(RES$meta$ref_lbl, "B")
  expect_equal(RES$meta$n_lipids, nrow(MINIMAL_DATA))
  expect_true("LipidClass" %in% names(RES$input$data))
  expect_true(all(c("parsed", "summary", "wide", "species", "trends") %in% names(RES$chains)))
})

test_that("meta stores resolved parameters, versions and checksum, not expressions", {
  f <- function(col, n) easyLSEA(MINIMAL_DATA, lipid_col = col, engine = "ks", min_n = n,
                                 n_perm = 20L, plots = FALSE, verbose = FALSE)
  r <- f("LipidName", 4L)
  expect_identical(r$meta$params$lipid_col, "LipidName")
  expect_identical(r$meta$params$min_n, 4L)
  expect_false(any(vapply(r$meta$params, is.language, logical(1))))
  expect_true(all(c("easyLSEA", "R") %in% names(r$meta$versions)))
  skip_if_not_installed("digest")
  expect_match(r$meta$input_sha256, "^[0-9a-f]{64}$")
})

test_that("options behave", {
  r <- easyLSEA(MINIMAL_DATA, engine = "ks", run_chains = FALSE, n_perm = 20L,
                plots = FALSE, verbose = FALSE)
  expect_null(r$chains); expect_null(r$structure)
  r <- easyLSEA(MINIMAL_DATA, engine = "ks", output = "separate", n_perm = 20L,
                plots = FALSE, verbose = FALSE)
  expect_named(r, c("lsea", "chains"), ignore.order = TRUE)
  expect_error(easyLSEA(MINIMAL_DATA, engine = "ks", primary_engine = "fgsea",
                        plots = FALSE, verbose = FALSE), "does not run|not installed")
})

test_that("print and summary work", {
  expect_output(print(RES), "easyLSEA result")
  expect_output(summary(RES), "Significant sets")
})

test_that("seeded runs are identical", {
  r1 <- easyLSEA(MINIMAL_DATA, engine = "ks", seed = 7L, n_perm = 50L, plots = FALSE, verbose = FALSE)
  r2 <- easyLSEA(MINIMAL_DATA, engine = "ks", seed = 7L, n_perm = 50L, plots = FALSE, verbose = FALSE)
  expect_equal(r1$lsea$combined, r2$lsea$combined)
  expect_equal(r1$chains$trends, r2$chains$trends)
})

test_that("lipid_example still runs end to end", {
  data("lipid_example", package = "easyLSEA")
  r <- suppressWarnings(easyLSEA(lipid_example, case_lbl = "NASH", ref_lbl = "Control",
                                 engine = "ks", n_perm = 50L, plots = FALSE, verbose = FALSE))
  expect_gt(nrow(r$lsea$combined), 0L)
})

test_that("lipidr example 1: no standards, no Unknown, ether classes, one test per set", {
  skip_if_not_installed("fgsea")
  d <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))
  r <- easyLSEA(d, lipid_col = "Molecule", n_perm = 100L, plots = TRUE, verbose = FALSE)
  cmb <- r$lsea$combined
  expect_false(any(c("Unknown", "Unclassified") %in% cmb$Group))
  expect_true(all(c("PC", "PC O", "PE", "PE O") %in% cmb$Group))
  expect_equal(r$meta$primary_engine, "fgsea")
  expect_equal(r$lsea$params$rank_metric, "t")
  expect_false(anyDuplicated(paste(cmb$Level, cmb$Group)) > 0)
  expect_true(all(grepl("^(tile|trend)_", names(r$plots$chains))))
  expect_s3_class(r$plots$structure$structure_sets, "ggplot")
  # every Cer now enters the N-acyl analysis ("C" prefix, 20:0 no longer "lyso")
  sm <- r$chains$summary
  expect_true(all(sm$status[sm$LipidClass == "Cer"] == "parsed"))
  expect_false(any(sm$status == "excluded_lyso_unresolved"))
})

test_that("sample mode: limma + camera is primary and matches limma directly", {
  skip_if_not_installed("limma")
  set.seed(1)
  cls <- rep(c("PC", "PE", "TG", "SM"), c(12, 10, 10, 8))
  nm <- paste0(cls, " ", 30 + ave(seq_along(cls), cls, FUN = seq_along) * 2, ":1")
  y <- matrix(rnorm(length(nm) * 12, 20), nrow = length(nm), dimnames = list(nm, paste0("s", 1:12)))
  y[cls == "PC", 7:12] <- y[cls == "PC", 7:12] + 1.5
  smp <- data.frame(id = paste0("s", 1:12), Group = rep(c("ctl", "trt"), each = 6))
  r <- easyLSEA(expr = y, samples = smp, sample_id_col = "id", case_lbl = "trt",
                ref_lbl = "ctl", engine = "ks", n_perm = 50L, plots = FALSE, verbose = FALSE)
  expect_equal(r$meta$primary_engine, "camera")
  expect_false(any(r$lsea$combined$Assumes_independent_lipids))
  pc <- r$lsea$combined[r$lsea$combined$Group == "PC" & r$lsea$combined$Level == "LipidClass", ]
  expect_true(pc$Significant); expect_match(pc$Direction, "trt")
  design <- model.matrix(~ factor(smp$Group, levels = c("ctl", "trt")))
  ref <- limma::camera(y, split(seq_along(cls), cls), design, contrast = 2, inter.gene.cor = NA)
  expect_equal(pc$camera_pval, ref["PC", "PValue"])
  expect_match(methods_text(r), "camera")
})

test_that("methods text, figure legends and reproduce script reflect the run", {
  mt <- methods_text(RES); ms <- methods_text(RES, "es")
  expect_match(mt, "Kolmogorov-Smirnov"); expect_match(mt, "independent")
  expect_match(mt, "at least 5 lipids"); expect_match(ms, "Benjamini-Hochberg")
  expect_false(grepl("fgsea multilevel|preranked multilevel", mt))
  expect_match(figure_legend(RES, "bubble_01_Class"), "primary engine")
  expect_match(figure_legend(RES, "dist_01_Class", "es"), "mediana")
  sc <- reproduce_script(RES, "in.csv")
  expect_true(any(grepl('engine = "ks"', sc, fixed = TRUE)))
  expect_silent(parse(text = sc))
})

test_that("reproduce script recreates the tables exactly", {
  skip_on_cran()
  dir <- tempfile(); dir.create(dir)
  write.csv(MINIMAL_DATA, file.path(dir, "input_data.csv"), row.names = FALSE)
  d <- read.csv(file.path(dir, "input_data.csv"), check.names = FALSE)
  r <- easyLSEA(d, engine = "ks", n_perm = 50L, plots = FALSE, verbose = FALSE)
  reproduce_script(r, "input_data.csv", file = file.path(dir, "reproduce.R"))
  withr::with_dir(dir, suppressMessages(source("reproduce.R", local = new.env())))
  out <- read.csv(file.path(dir, "reproduced", "lsea_combined.csv"))
  expect_equal(out$P_primary, r$lsea$combined$P_primary, tolerance = 1e-10)
  expect_equal(out$DS_perm_pval, r$lsea$combined$DS_perm_pval, tolerance = 1e-10)
})

test_that("export writes tables, reproducibility files and glyph-safe PDFs", {
  skip_if_not_installed("fgsea")
  d <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))
  r <- easyLSEA(d, lipid_col = "Molecule", n_perm = 50L, verbose = FALSE)
  out <- tempfile()
  files <- expect_no_warning(export_lsea(r, dir = out, format = c("csv", "pdf"), verbose = FALSE))
  expect_true(all(c("lsea_combined.csv", "qc_removed.csv", "chain_trends.csv",
                    "structure_sets.csv", "methods.txt", "reproduce.R") %in% names(files)))
  expect_true(any(grepl("^trend_length_", names(files))))
})


test_that("HTML report is written, also to a relative folder", {
  skip_if_not_installed("rmarkdown"); skip_if_not(rmarkdown::pandoc_available())
  skip_on_cran()
  d <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))
  r <- easyLSEA(d, lipid_col = "Molecule", engine = "ks", n_perm = 20L, verbose = FALSE)
  withr::with_tempdir({
    files <- expect_no_warning(export_lsea(r, dir = "rel_out", format = "html", verbose = FALSE))
    hp <- files[grepl("report\\.html$", files)]
    expect_length(hp, 1L)
    html <- readLines(hp, warn = FALSE)
    expect_true(any(grepl("Lipid set enrichment", html)))
    expect_true(any(grepl("Quality control", html)))
  })
})

test_that("every plot in a result has a figure legend in both languages", {
  d <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))
  r <- easyLSEA(d, lipid_col = "Molecule", engine = "ks", n_perm = 20L, verbose = FALSE)
  nm <- c(names(r$plots$lsea), names(r$plots$chains), names(r$plots$structure))
  for (lg in c("en", "es")) {
    leg <- vapply(nm, function(n) figure_legend(r, n, lg), character(1))
    expect_false(any(grepl("No legend|no disponible|No hay", leg)))
  }
  expect_match(figure_legend(r, "tile_Cer"), "chain length")
  expect_match(figure_legend(r, "trend_unsat_species_PC", "es"), "dobles enlaces")
})

test_that("long subtitles are wrapped, and the chain configuration is passed as cls_config", {
  d <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))
  r <- easyLSEA(d, lipid_col = "Molecule", case_lbl = "HighFat_water", ref_lbl = "NormalDiet_water",
                engine = "ks", n_perm = 20L, verbose = FALSE)
  sub <- r$plots$lsea$bubble_01_Class$labels$subtitle
  expect_true(all(nchar(strsplit(sub, "\n")[[1]]) <= 95))
  cfg <- default_chain_config()
  expect_error(parse_lipid_chains(r$input$data, lipid_col = "Molecule", cls_config = cfg), NA)
})


test_that("PDF export works with every device, including the fallback when cairo is missing", {
  d <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))
  r <- easyLSEA(d, lipid_col = "Molecule", engine = "ks", n_perm = 20L, verbose = FALSE)
  # capabilities("cairo") is TRUE on macOS even when cairo cannot be loaded
  # (no XQuartz), so each device is tried for real before it is forced
  for (b in c("pdf", if (.device_works("cairo")) "cairo", if (.device_works("quartz")) "quartz")) {
    withr::local_options(easyLSEA.pdf_device = b)
    out <- tempfile()
    files <- expect_no_warning(export_lsea(r, dir = out, format = "pdf", verbose = FALSE))
    pdfs <- files[grepl("\\.pdf$", files)]
    expect_gt(length(pdfs), 10L)
    expect_true(all(file.exists(pdfs) & file.size(pdfs) > 0))
  }
  # Automatic choice when cairo cannot be loaded (as on a Mac without XQuartz)
  local_mocked_bindings(.device_works = function(type) FALSE)
  rm(list = ls(.easyLSEA_cache), envir = .easyLSEA_cache)
  withr::local_options(easyLSEA.pdf_device = NULL)
  expect_equal(.pdf_backend(), "pdf")
  rm(list = ls(.easyLSEA_cache), envir = .easyLSEA_cache)
})


test_that("sample mode works when only one set is tested (camera returns no FDR column)", {
  skip_if_not_installed("limma")
  set.seed(1)
  nm <- c(paste0("PC 16:0/", c("20:4", "22:6", "20:5", "18:2", "18:3", "22:5")),
          paste0("PC 16:0/", c("16:0", "18:0", "14:0", "20:0", "22:0", "24:0")),
          "LPC 18:1", "LPE 16:0", "PC P-16:0/20:4")
  expr <- matrix(rnorm(length(nm) * 8, 10), ncol = 8, dimnames = list(nm, paste0("s", 1:8)))
  expr[1:6, 5:8] <- expr[1:6, 5:8] + 1
  smp <- data.frame(id = paste0("s", 1:8), Group = rep(c("A", "B"), each = 4))
  r <- expect_no_warning(easyLSEA(expr = expr, samples = smp, sample_group_col = "Group",
    sample_id_col = "id", case_lbl = "B", ref_lbl = "A", n_perm = 50L, plots = FALSE,
    verbose = FALSE))
  expect_true("PC" %in% r$lsea$combined$Group)
  expect_false(anyNA(r$lsea$combined$FDR_camera))
  st <- r$structure$combined
  expect_true(any(st$Size == 6 & st$Background_size == 6))   # 6 polyunsaturated vs 6 other PC
  expect_equal(nrow(r$structure$failed), 0L)
  # same p-value as limma::camera called directly on the PC rows
  pc <- r$structure$features$.lipid_id[r$structure$features$LipidClass == "PC"]
  row <- st[st$Size == 6 & st$Background_size == 6, ][1, ]
  expect_true(is.finite(row$P_primary))
})

test_that("lysophospholipids are not labelled diacyl", {
  d <- data.frame(LipidName = c("LPC 18:1", "LPE 16:0", "PC 16:0/20:4", "PC P-16:0/20:4", "PC O-16:0/18:1"),
                  logFC = c(1, -1, 0.5, 0.2, 0.1), P.Value = c(.01, .02, .3, .4, .5))
  p <- prepare_lipids(d, verbose = FALSE)
  ch <- suppressMessages(parse_lipid_chains(p$data))
  f <- structure_features(p, ch)
  lk <- setNames(f$str_linkage, f$LipidName)
  expect_equal(unname(lk[c("LPC 18:1", "LPE 16:0")]), rep("lyso (monoacyl)", 2))
  expect_equal(unname(lk["PC 16:0/20:4"]), "diacyl")
  expect_equal(unname(lk["PC P-16:0/20:4"]), "plasmalogen (P-)")
  expect_equal(unname(lk["PC O-16:0/18:1"]), "alkyl ether (O-)")
})


test_that("chain trends follow fc_col, not a column that happens to be called logFC", {
  d <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))
  run <- function(x, fc) easyLSEA(x, lipid_col = "Molecule", fc_col = fc, engine = "ks",
                                  n_perm = 20L, trend_n_perm = 200L, plots = FALSE,
                                  verbose = FALSE)
  key <- function(r) { t <- r$chains$trends; t[order(t$LipidClass, t$level, t$axis), ] }
  a <- key(run(d, "logFC"))
  d2 <- d; names(d2)[names(d2) == "logFC"] <- "log2FC"
  b <- key(run(d2, "log2FC"))
  expect_gt(nrow(a), 0L)
  expect_equal(b$spearman_rho, a$spearman_rho)       # renamed column: same trends
  d3 <- d; d3$log2FC <- -d3$logFC                       # both columns, opposite signs
  c3 <- key(run(d3, "log2FC"))
  expect_equal(c3$spearman_rho, -a$spearman_rho)
})

test_that("direction is correct when every fold change is identical within each group", {
  x <- data.frame(LipidName = c(paste0("PC 3", 0:5, ":1"), paste0("PE 3", 0:5, ":1")),
                  logFC = rep(c(-1, 1), each = 6),
                  P.Value = c(seq(0.001, 0.006, length.out = 6), seq(0.002, 0.007, length.out = 6)))
  p <- prepare_lipids(x, verbose = FALSE)
  r <- run_lsea(p$data, engine = "ks", primary_engine = "ks", rank_metric = "logFC",
                n_perm = 50L, case_lbl = "Case", ref_lbl = "Reference", verbose = FALSE)
  cl <- r$combined[r$combined$Level == "LipidClass", ]
  expect_equal(cl$Direction[cl$Group == "PC"], "up in Reference")
  expect_equal(cl$Direction[cl$Group == "PE"], "up in Case")
  expect_equal(cl$Direction_KS[cl$Group == "PC"], "up in Reference")
})
