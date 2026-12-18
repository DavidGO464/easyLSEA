# R/export_lsea.R
# Export easyLSEA_result objects to CSV, Excel, PDF/PNG, and HTML.

#' Export easyLSEA results to disk
#'
#' Saves the contents of an \code{\link{easyLSEA}} result object to a
#' timestamped output folder. Supported formats: CSV tables, a multi-sheet
#' Excel workbook, PDF or PNG plots, and a standalone HTML report.
#' Any combination of formats can be requested in a single call.
#'
#' @param result An \code{easyLSEA_result} object returned by
#'   \code{\link{easyLSEA}}, or a named list with elements \code{lsea}
#'   and/or \code{chains} (output of \code{output = "separate"}).
#' @param dir Character(1). Base directory where the output folder will be
#'   created. Required: there is no default, so the function never writes
#'   to the working directory, the package directory, or the user's home
#'   filespace unless the caller explicitly provides a location. For
#'   examples, tests, or throwaway output, pass \code{tempdir()}.
#' @param prefix Character(1). Prefix for the output folder name. The folder
#'   is named \code{<prefix>_<case>_vs_<ref>_<YYYY-MM-DD_HHMM>/} when
#'   comparison labels are available, otherwise
#'   \code{<prefix>_<YYYY-MM-DD_HHMM>/}. Default: \code{"easyLSEA"}.
#' @param format Character vector. One or more of \code{"csv"},
#'   \code{"excel"}, \code{"pdf"}, \code{"png"}, \code{"html"}.
#'   Default: \code{c("csv", "excel", "pdf")}. PDFs are written with
#'   \code{cairo_pdf()} where it works, otherwise with the Quartz PDF device
#'   on macOS (\code{cairo_pdf()} needs XQuartz there) and with \code{pdf()}
#'   elsewhere. Force one with
#'   \code{options(easyLSEA.pdf_device = "cairo")} (or \code{"quartz"},
#'   \code{"pdf"}).
#' @param overwrite Logical(1). If \code{TRUE}, an existing output folder with
#'   the same name is overwritten. Default: \code{FALSE}.
#' @param plot_width Numeric(1) or \code{NULL}. Plot width in inches. If
#'   \code{NULL} (default), width is auto-sized based on the number of lipid
#'   sets in each plot. Pass a number to override for all plots.
#' @param plot_height Numeric(1) or \code{NULL}. Plot height in inches. If
#'   \code{NULL} (default), height is auto-sized per plot type. Pass a number
#'   to override for all plots.
#' @param plot_dpi Integer(1). Resolution for PNG output. Default: \code{300L}.
#' @param verbose Logical(1). Print progress messages. Default: \code{TRUE}.
#'
#' @return Invisibly returns a named character vector of all file paths
#'   created. Useful for programmatic use or verification.
#'
#' @details
#' ## Output folder structure
#' \preformatted{
#' <prefix>_<YYYY-MM-DD>/
#'   tables/
#'     lsea_results_ks.csv
#'     lsea_results_fgsea.csv
#'     lsea_combined.csv
#'     chain_results.csv
#'     chain_parsed.csv
#'     chain_wide.csv
#'   plots/
#'     lsea/
#'       bubble_ks.pdf
#'       bubble_fgsea.pdf
#'     chains/
#'       tile/
#'         tile_PC.pdf
#'         tile_TG.pdf  ...
#'       trend/
#'         trend_length_PC.pdf
#'         trend_unsat_PC.pdf  ...
#'   results.xlsx
#'   report.html
#' }
#'
#' ## Dependencies for optional formats
#' Excel export requires \pkg{openxlsx} (\code{install.packages("openxlsx")}).
#' HTML export requires \pkg{rmarkdown} and \pkg{knitr}.
#'
#' @seealso \code{\link{easyLSEA}}, \code{\link{run_lsea}},
#'   \code{\link{parse_lipid_chains}}
#'
#' @examples
#' data("lipid_example", package = "easyLSEA")
#'
#' result <- suppressWarnings(suppressMessages(easyLSEA(
#'   data      = lipid_example,
#'   engine    = "ks",
#'   n_perm    = 100L,
#'   plots     = FALSE,
#'   verbose   = FALSE
#' )))
#'
#' \donttest{
#' # Export CSV and PDF to a temporary folder
#' paths <- export_lsea(result, dir = tempdir(), format = c("csv", "pdf"))
#' paths
#' }
#'
#' @importFrom utils write.csv
#' @importFrom grDevices pdf png dev.off
#'
#' @export
export_lsea <- function(
    result,
    dir,
    prefix      = "easyLSEA",
    format      = c("csv", "excel", "pdf"),
    overwrite   = FALSE,
    plot_width  = NULL,
    plot_height = NULL,
    plot_dpi    = 300L,
    verbose     = TRUE
) {

  if (missing(dir) || is.null(dir))
    stop("'dir' is required: please supply an output directory ",
         "(for temporary output use tempdir()).", call. = FALSE)

  format <- match.arg(format,
                      choices   = c("csv", "excel", "pdf", "png", "html"),
                      several.ok = TRUE)

  # -- Validate input ---------------------------------------------------------
  if (!inherits(result, "easyLSEA_result") && !is.list(result))
    stop("'result' must be an easyLSEA_result object or a named list.",
         call. = FALSE)

  # -- Create output folder ---------------------------------------------------
  # Folder name: <prefix>_<case>_vs_<ref>_<YYYY-MM-DD_HHMM>
  # Comparison labels are pulled from result$meta when available.
  cmp_tag <- ""
  if (inherits(result, "easyLSEA_result") &&
      !is.null(result$meta$case_lbl) && !is.null(result$meta$ref_lbl)) {
    # Sanitize labels for use in a path (no spaces/slashes)
    safe_case <- gsub("[^A-Za-z0-9]+", "-", result$meta$case_lbl)
    safe_ref  <- gsub("[^A-Za-z0-9]+", "-", result$meta$ref_lbl)
    cmp_tag   <- paste0("_", safe_case, "_vs_", safe_ref)
  }
  stamp       <- format(Sys.time(), "%Y-%m-%d_%H%M")
  folder_name <- paste0(prefix, cmp_tag, "_", stamp)
  out_dir     <- file.path(dir, folder_name)

  if (dir.exists(out_dir) && !overwrite)
    stop("Output folder already exists: ", out_dir, "\n",
         "Set overwrite = TRUE to replace it.", call. = FALSE)

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (verbose) message("Output folder: ", out_dir)

  created_files <- character(0)

  # -- Extract data slots -----------------------------------------------------
  lsea_slot   <- if (inherits(result, "easyLSEA_result")) result$lsea
  else result$lsea
  chains_slot <- if (inherits(result, "easyLSEA_result")) result$chains
  else result$chains
  plots_slot  <- if (inherits(result, "easyLSEA_result")) result$plots
  else NULL

  # -- CSV export -------------------------------------------------------------
  if ("csv" %in% format) {
    tbl_dir <- file.path(out_dir, "tables")
    dir.create(tbl_dir, showWarnings = FALSE)

    tables <- list(
      lsea_combined            = lsea_slot$combined,
      lipid_table              = result$lipid_table,
      lsea_results_ks          = lsea_slot$ks,
      lsea_results_fgsea       = lsea_slot$fgsea,
      lsea_results_camera      = lsea_slot$camera,
      lsea_camera_sensitivity  = lsea_slot$camera_sensitivity,
      lsea_set_membership      = .set_membership(lsea_slot),
      qc_removed               = result$qc$removed,
      qc_identical_statistics  = result$qc$identical,
      analysed_lipids          = result$input$data,
      chain_results            = chains_slot$summary,
      chain_parsed             = chains_slot$parsed,
      chain_wide               = chains_slot$wide,
      chain_trends             = chains_slot$trends,
      structure_sets           = result$structure$combined
    )
    tables <- Filter(Negate(is.null), tables)

    for (tbl_name in names(tables)) {
      path <- file.path(tbl_dir, paste0(tbl_name, ".csv"))
      write.csv(tables[[tbl_name]], path, row.names = FALSE)
      created_files <- c(created_files, path)
    }

    if (verbose)
      message("  CSV: ", length(tables), " table(s) -> tables/")

    # Reproducibility files
    if (inherits(result, "easyLSEA_result") && !is.null(result$meta$params)) {
      mt <- file.path(out_dir, "methods.txt")
      writeLines(c(methods_text(result, "en"), "", "---- Espa\u00f1ol ----", "",
                   methods_text(result, "es")), mt, useBytes = TRUE)
      rp <- file.path(out_dir, "reproduce.R")
      reproduce_script(result, data_path = "input_data.csv", file = rp)
      si <- file.path(out_dir, "sessionInfo.txt")
      writeLines(c(paste("input_sha256:", result$meta$input_sha256), "",
                   utils::capture.output(utils::sessionInfo())), si)
      created_files <- c(created_files, mt, rp, si)
      if (requireNamespace("jsonlite", quietly = TRUE)) {
        pj <- file.path(out_dir, "parameters.json")
        writeLines(jsonlite::toJSON(
          list(parameters = result$meta$params, versions = result$meta$versions,
               input_sha256 = result$meta$input_sha256,
               qc_counts = as.list(result$qc$counts)),
          auto_unbox = TRUE, pretty = TRUE, null = "null", force = TRUE), pj)
        created_files <- c(created_files, pj)
      }
      if (verbose) message("  Reproducibility: methods.txt, reproduce.R, sessionInfo.txt")
    }
  }

  # -- Excel export -----------------------------------------------------------
  if ("excel" %in% format) {

    if (!requireNamespace("openxlsx", quietly = TRUE))
      stop("Package 'openxlsx' is required for Excel export.\n",
           "Install with: install.packages('openxlsx')", call. = FALSE)

    wb <- openxlsx::createWorkbook()

    # Header style
    hdr <- openxlsx::createStyle(
      fontColour = "#FFFFFF", fgFill = "#2C3E50",
      halign = "left", textDecoration = "bold"
    )

    .add_sheet <- function(wb, name, data) {
      if (is.null(data) || nrow(data) == 0L) return(invisible(NULL))
      openxlsx::addWorksheet(wb, name)
      openxlsx::writeData(wb, name, data, headerStyle = hdr)
      openxlsx::freezePane(wb, name, firstRow = TRUE)
      openxlsx::setColWidths(wb, name, cols = seq_len(ncol(data)),
                             widths = "auto")
    }

    .add_sheet(wb, "LSEA_combined",lsea_slot$combined)
    .add_sheet(wb, "Lipid_table",  result$lipid_table)
    .add_sheet(wb, "LSEA_KS",      lsea_slot$ks)
    .add_sheet(wb, "LSEA_fgsea",   lsea_slot$fgsea)
    .add_sheet(wb, "LSEA_camera",  lsea_slot$camera)
    .add_sheet(wb, "camera_sensitivity", lsea_slot$camera_sensitivity)
    .add_sheet(wb, "Structure_sets", result$structure$combined)
    .add_sheet(wb, "QC_removed",   result$qc$removed)
    .add_sheet(wb, "Chain_trends", chains_slot$trends)
    .add_sheet(wb, "Chain_summary", chains_slot$summary)
    .add_sheet(wb, "Chain_parsed",  chains_slot$parsed)
    .add_sheet(wb, "Chain_wide",    chains_slot$wide)

    # Metadata sheet
    openxlsx::addWorksheet(wb, "Metadata")
    if (inherits(result, "easyLSEA_result")) {
      meta_df <- data.frame(
        Field = c("Date", "Case", "Reference", "Engines run", "Primary engine",
                  "Rank metric", "FDR threshold", "Annotator", "Input lipids",
                  "Analysed lipids", "easyLSEA version", "Input SHA-256"),
        Value = c(
          format(result$meta$date, "%Y-%m-%d %H:%M"),
          result$meta$case_lbl,
          result$meta$ref_lbl,
          result$meta$engine,
          result$meta$primary_engine,
          result$lsea$params$rank_metric,
          as.character(result$meta$fdr_thresh),
          result$meta$params$annotator,
          as.character(result$meta$n_lipids),
          as.character(result$meta$n_analysed),
          as.character(result$meta$versions$easyLSEA),
          as.character(result$meta$input_sha256)
        ),
        stringsAsFactors = FALSE
      )
      openxlsx::writeData(wb, "Metadata", meta_df, headerStyle = hdr)
    }

    xl_path <- file.path(out_dir, "results.xlsx")
    openxlsx::saveWorkbook(wb, xl_path, overwrite = TRUE)
    created_files <- c(created_files, xl_path)

    if (verbose) message("  Excel: results.xlsx")
  }

  # -- PDF / PNG plot export --------------------------------------------------
  plot_formats <- intersect(format, c("pdf", "png"))

  if (length(plot_formats) > 0L && !is.null(plots_slot)) {

    plt_dir <- file.path(out_dir, "plots")

    # Subdirectory routing: lsea/ | chains/tile/ | chains/trend/
    .plot_subdir <- function(name) {
      if (grepl("^structure_", name)) file.path(plt_dir, "structure")
      else if (grepl("^running_sum", name)) file.path(plt_dir, "lsea", "running_sum")
      else if (grepl("^barplot", name)) file.path(plt_dir, "lsea")
      else if (grepl("^bubble.*01_Class",      name)) file.path(plt_dir, "lsea", "01_Class")
      else if (grepl("^bubble.*02_LMAPS", name)) file.path(plt_dir, "lsea", "02_LMAPS")
      else if (grepl("^bubble.*03_Func",  name)) file.path(plt_dir, "lsea", "03_Functional")
      else if (grepl("^dist.*01_Class",   name)) file.path(plt_dir, "lsea", "01_Class")
      else if (grepl("^dist.*02_LMAPS",   name)) file.path(plt_dir, "lsea", "02_LMAPS")
      else if (grepl("^dist.*03_Func",    name)) file.path(plt_dir, "lsea", "03_Functional")
      else if (grepl("^bubble",           name)) file.path(plt_dir, "lsea")
      else if (grepl("^dist_",            name)) file.path(plt_dir, "lsea")
      else if (grepl("^tile_",            name)) file.path(plt_dir, "chains", "tile")
      else if (grepl("^trend_",           name)) file.path(plt_dir, "chains", "trend")
      else                                       plt_dir
    }

    # Build named list: lsea plots + chain plots
    lsea_plots   <- if (!is.null(plots_slot$lsea))   plots_slot$lsea   else list()
    chain_plots  <- if (!is.null(plots_slot$chains)) plots_slot$chains else list()
    struct_plots <- if (!is.null(plots_slot$structure)) plots_slot$structure else list()
    all_plots    <- Filter(Negate(is.null), c(lsea_plots, chain_plots, struct_plots))

    if (length(all_plots) == 0L && verbose) {
      message("  Plots: none available (run easyLSEA with plots = TRUE)")
    }

    for (dev in plot_formats) {
      n_saved <- 0L
      for (plt_name in names(all_plots)) {
        plt <- all_plots[[plt_name]]
        if (!inherits(plt, "ggplot")) next

        sub <- .plot_subdir(plt_name)
        dir.create(sub, recursive = TRUE, showWarnings = FALSE)

        path <- file.path(sub, paste0(plt_name, ".", dev))

        tryCatch({
          # Sizing: if the user passed plot_width/plot_height explicitly, use
          # those. Otherwise auto-size based on number of groups (n_sets).
          n_sets   <- attr(plt, "n_sets")
          sig_only <- isTRUE(attr(plt, "sig_only"))
          x_range  <- attr(plt, "x_range")   # data units span of x axis
          is_bubble <- grepl("^bubble", plt_name)

          w <- if (!is.null(plot_width)) {
            plot_width                              # user override
          } else if (is_bubble) {
            # Bubble plot width scales with the x-axis data range, not n_sets.
            # n_sets controls height (groups on y-axis); width is driven by
            # the data span + right-side label text.
            # Formula:
            #   - base: 4.5 in (y-axis labels + legend)
            #   - panel: proportional to x_range (wider data = wider panel)
            #     anchored so that x_range=3.5 (typical 01_Class) -> 5.5 in panel
            #   - floor: 10 in total (covers narrow-range levels like 02_LMAPS)
            x_r <- if (!is.null(x_range) && x_range > 0) x_range else 3.5
            max(10, 4.5 + x_r * 1.6)
          } else if (!is.null(n_sets)) {
            max(8, 1 + n_sets * 0.7)                # dist: 2-line labels
          } else 8                                   # fallback default

          h <- if (!is.null(plot_height)) {
            plot_height                             # user override
          } else if (!is.null(n_sets) && is_bubble) {
            max(5, 1.5 + n_sets * 0.42)             # bubble: vertical room per group
          } else if (!is.null(n_sets) && !is_bubble) {
            if (sig_only) max(7, n_sets * 1.4)      # sig dist: taller
            else 8                                    # full dist
          } else 6                                   # fallback default

          before <- grDevices::dev.cur()
          if (dev == "pdf") {
            .open_pdf(path, width = w, height = h)
          } else {
            grDevices::png(path, width = w, height = h,
                           units = "in", res = plot_dpi)
          }
          if (grDevices::dev.cur() == before)
            stop("the graphics device could not be opened", call. = FALSE)
          opened <- grDevices::dev.cur()
          print(plt)
          grDevices::dev.off(opened)
          created_files <- c(created_files, path)
          n_saved <- n_saved + 1L
        }, error = function(e) {
          if (exists("opened", inherits = FALSE) && opened %in% grDevices::dev.list())
            grDevices::dev.off(opened)
          warning("Could not save plot '", plt_name, "': ",
                  conditionMessage(e), call. = FALSE)
        })
      }
      if (verbose)
        message("  ", toupper(dev), ": ", n_saved,
                " plot(s) -> plots/lsea/ | plots/chains/tile/ | plots/chains/trend/")
    }
  } else if (length(plot_formats) > 0L && is.null(plots_slot) && verbose) {
    message("  Plots: skipped (no plots in result -- ",
            "run easyLSEA with plots = TRUE)")
  }

  # -- HTML report ------------------------------------------------------------
  if ("html" %in% format) {

    for (pkg in c("rmarkdown", "knitr")) {
      if (!requireNamespace(pkg, quietly = TRUE))
        stop("Package '", pkg, "' is required for HTML export.\n",
             "Install with: install.packages('", pkg, "')", call. = FALSE)
    }

    html_path <- file.path(normalizePath(out_dir, winslash = "/", mustWork = TRUE),
                           "report.html")

    # Build the report inline (no external .Rmd template needed)
    rmd_content <- .build_report_rmd(result)
    rmd_tmp     <- tempfile(fileext = ".Rmd")
    writeLines(rmd_content, rmd_tmp)

    tryCatch({
      rmarkdown::render(
        input       = rmd_tmp,
        output_file = html_path,
        quiet       = !verbose,
        envir       = list2env(list(result_data = result),
                               envir = new.env(parent = globalenv()))
      )
      created_files <- c(created_files, html_path)
      if (verbose) message("  HTML: report.html")
    }, error = function(e) {
      warning("HTML report generation failed: ", conditionMessage(e),
              call. = FALSE)
    })

    unlink(rmd_tmp)
  }

  # -- Summary ----------------------------------------------------------------
  if (verbose) {
    message(sprintf("Done. %d file(s) saved to: %s",
                    length(created_files), out_dir))
  }

  invisible(stats::setNames(created_files, basename(created_files)))
}

# -- Internal: build inline Rmd content for HTML report -----------------------

#' @noRd
.build_report_rmd <- function(result) {
  paste0(
    '---\n',
    'title: "easyLSEA report"\n',
    'date: "', format(Sys.Date(), "%Y-%m-%d"), '"\n',
    'output:\n',
    '  html_document:\n',
    '    toc: true\n',
    '    toc_float: true\n',
    '---\n\n',
    '```{r setup, include=FALSE}\n',
    'knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE,\n',
    '                      fig.width = 8, fig.height = 5, dpi = 96)\n',
    'r <- result_data\n',
    'is_res <- inherits(r, "easyLSEA_result")\n',
    'fmt <- function(d) { for (k in names(d)) if (is.numeric(d[[k]]) && !is.integer(d[[k]]))\n',
    '  d[[k]] <- formatC(d[[k]], digits = 3, format = "g"); d }\n',
    'show <- function(p) if (!is.null(p)) print(p)\n',
    '```\n\n',
    '## Summary\n\n',
    '```{r}\n',
    'if (is_res) print(r)\n',
    '```\n\n',
    '## Quality control\n\n',
    '```{r}\n',
    'if (is_res && !is.null(r$qc)) knitr::kable(data.frame(Step = names(r$qc$counts),\n',
    '  Lipids = as.integer(r$qc$counts)), row.names = FALSE)\n',
    '```\n\n',
    '## Lipid set enrichment\n\n',
    '```{r}\n',
    'cmb <- r$lsea$combined\n',
    'keep <- intersect(c("Level", "Group", "Size", "Direction", "P_primary", "FDR_primary",\n',
    '                    "Significant", "NES", "DirectionalScore", "Concordance"), names(cmb))\n',
    'if (!is.null(cmb)) knitr::kable(fmt(cmb[, keep]), row.names = FALSE)\n',
    '```\n\n',
    '```{r}\n',
    'if (is_res) { show(r$plots$lsea$bubble_01_Class); show(r$plots$lsea$dist_01_Class) }\n',
    '```\n\n',
    '## Chain trends\n\n',
    '```{r}\n',
    'tr <- r$chains$trends\n',
    'if (!is.null(tr) && nrow(tr)) knitr::kable(fmt(tr[order(tr$FDR), ]), row.names = FALSE)\n',
    '```\n\n',
    '## Structure-defined sets\n\n',
    '```{r, fig.height = 6}\n',
    'st <- if (is_res) r$structure$combined else NULL\n',
    'if (!is.null(st) && nrow(st)) {\n',
    '  keep <- intersect(c("Set", "Feature", "Size", "Background_size", "Direction",\n',
    '                      "P_primary", "FDR_primary", "Significant"), names(st))\n',
    '  print(knitr::kable(fmt(st[, keep]), row.names = FALSE))\n',
    '  show(r$plots$structure$structure_sets)\n',
    '}\n',
    '```\n\n',
    '## Methods\n\n',
    '```{r, results = "asis"}\n',
    'if (is_res && !is.null(r$meta$params)) cat(methods_text(r))\n',
    '```\n\n',
    '## Session info\n\n',
    '```{r}\n',
    'sessionInfo()\n',
    '```\n'
  )
}

#' Long-format set membership (one row per set member)
#' @noRd
.set_membership <- function(lsea_slot) {
  if (is.null(lsea_slot$sets)) return(NULL)
  do.call(rbind, lapply(names(lsea_slot$sets), function(lv)
    do.call(rbind, lapply(names(lsea_slot$sets[[lv]]), function(g)
      data.frame(Level = lv, Group = g, Lipid = lsea_slot$sets[[lv]][[g]],
                 stringsAsFactors = FALSE)))))
}


# ---- PDF device -------------------------------------------------------------
# cairo_pdf() draws every character, but on macOS it needs XQuartz, which most
# Mac users do not have; there the built-in Quartz PDF device is used, and
# grDevices::pdf() is the last resort. The choice can be forced with
# options(easyLSEA.pdf_device = "cairo" | "quartz" | "pdf").
.easyLSEA_cache <- new.env(parent = emptyenv())

.is_macos <- function() identical(unname(Sys.info()[["sysname"]]), "Darwin")

.device_works <- function(type) {
  if (type == "quartz" && !.is_macos()) return(FALSE)
  f <- tempfile(fileext = ".pdf")
  on.exit(unlink(f), add = TRUE)
  before <- grDevices::dev.cur()
  ok <- tryCatch(suppressWarnings({
    if (type == "cairo") grDevices::cairo_pdf(f, width = 2, height = 2)
    else grDevices::quartz(type = "pdf", file = f, width = 2, height = 2)
    if (grDevices::dev.cur() == before) FALSE else {
      graphics::plot.new()
      grDevices::dev.off()
      file.exists(f) && file.size(f) > 0
    }
  }), error = function(e) FALSE)
  isTRUE(ok)
}

.pdf_backend <- function() {
  forced <- getOption("easyLSEA.pdf_device")
  if (!is.null(forced))
    return(match.arg(forced, c("cairo", "quartz", "pdf")))
  if (is.null(.easyLSEA_cache$pdf_backend))
    .easyLSEA_cache$pdf_backend <-
      if (.device_works("cairo")) "cairo"
      else if (.device_works("quartz")) "quartz"
      else "pdf"
  .easyLSEA_cache$pdf_backend
}

.open_pdf <- function(path, width, height) {
  switch(.pdf_backend(),
    cairo  = grDevices::cairo_pdf(path, width = width, height = height),
    quartz = grDevices::quartz(type = "pdf", file = path, width = width, height = height),
    pdf    = grDevices::pdf(path, width = width, height = height, useDingbats = FALSE))
  invisible(path)
}
