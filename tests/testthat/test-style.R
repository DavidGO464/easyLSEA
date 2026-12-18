# tests/testthat/test-style.R

test_that("lsea_style() validates and resolves palettes", {
  st <- lsea_style()
  expect_s3_class(st, "easyLSEA_style")
  b <- lsea_style("brand")
  expect_equal(c(b$low, b$high), c("#3499CD", "#F7931E"))
  expect_equal(lsea_style(low = "navy")$low, "navy")
  expect_equal(lsea_style(concordance = c(Both = "red"))$concordance[["Both"]], "red")
  expect_error(lsea_style(concordance = c(Other = "red")), "named")
  expect_error(lsea_style(base_size = "big"), "font size")
  expect_error(lsea_style(theme = "classic"), "ggplot2 theme")
  expect_output(print(b), "brand")
  expect_error(plot_lsea(list(combined = data.frame(a = 1), params = list()), style = list()),
               "lsea_style")
})

test_that("a style changes colours, font, labels and legend of every plot type", {
  skip_if_not_installed("fgsea")
  d <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))
  st <- lsea_style("brand", font_family = "serif", base_size = 14, title = "My title",
                   x_lab = "Effect", legend_position = "bottom", grid = FALSE,
                   sig_point = "purple", curve = "darkgreen")
  r <- easyLSEA(d, lipid_col = "Molecule", n_perm = 50L, style = st, verbose = FALSE)
  all_p <- c(r$plots$lsea, r$plots$chains, r$plots$structure)
  expect_true(all(vapply(all_p, inherits, logical(1), "ggplot")))
  p <- r$plots$lsea$bubble_01_Class
  b <- ggplot2::ggplot_build(p)
  expect_equal(p$labels$title, "My title"); expect_equal(p$labels$x, "Effect")
  expect_equal(p$theme$legend.position, "bottom")
  expect_equal(p$theme$text$family, "serif"); expect_equal(p$theme$text$size, 14)
  fills <- unique(b$data[[2]]$fill)
  hi <- grDevices::col2rgb("#F7931E"); lo <- grDevices::col2rgb("#3499CD")
  near <- function(col, ref) sum(abs(grDevices::col2rgb(col) - ref))
  expect_lt(min(vapply(fills, near, numeric(1), ref = hi)), 60)
  expect_lt(min(vapply(fills, near, numeric(1), ref = lo)), 60)
  tr <- ggplot2::ggplot_build(r$plots$chains$trend_length_Cer)
  expect_true("purple" %in% tr$data[[2]]$colour)
  expect_true("darkgreen" %in% tr$data[[3]]$colour)
  # default style leaves plot titles alone; "" removes a label
  p0 <- plot_lsea(r$lsea, which = "barplot")[[1]]
  expect_match(p0$labels$title, "Lipid set enrichment")
  p1 <- plot_lsea(r$lsea, which = "barplot", style = lsea_style(title = ""))[[1]]
  expect_null(p1$labels$title)
  p2 <- plot_distribution(r$input$data, r$lsea, "LipidClass",
                          style = lsea_style(theme = ggplot2::theme_classic(), y_lab = "log2FC"))
  expect_equal(p2$labels$y, "log2FC")
  expect_false("style" %in% names(r$meta$params))
  f <- tempfile(fileext = ".png")
  grDevices::png(f); print(p); print(r$plots$structure$structure_sets); grDevices::dev.off()
  expect_gt(file.size(f), 1000)
})
