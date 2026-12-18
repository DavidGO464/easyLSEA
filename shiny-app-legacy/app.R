# =============================================================================
# easyLSEA Shiny App  —  professional orange + blue theme
# A point-and-click front end for the CRAN package `easyLSEA`
# (Lipid Set Enrichment Analysis with dual KS and fgsea engines).
#
# Author: David Guardamino Ojeda  <david.guardamino@gmail.com>
# License: MIT (same as the easyLSEA package)
#
# Run locally:   shiny::runApp()   (from this folder)
# Deploy:        see README.md  /  deploy.R
# =============================================================================

# ---- Dependencies -----------------------------------------------------------
library(shiny)
library(bslib)
library(DT)
library(easyLSEA)

# fgsea is a Suggests dependency of easyLSEA (Bioconductor), used by the fgsea
# enrichment engine at runtime. easyLSEA calls it internally, so it never
# appears as an explicit reference here — which means rsconnect's dependency
# scanner would skip it and the deployed app would silently lose the fgsea
# engine. This never-run reference forces rsconnect to bundle it.
if (FALSE) fgsea::fgsea

# Optional at runtime: bsicons (icons), colourpicker (colour inputs),
# openxlsx / rmarkdown / knitr (export formats).
has_pkg <- function(p) requireNamespace(p, quietly = TRUE)

# null-coalescing (base R has it from 4.4.0; define for older versions)
if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

# --- Internationalisation (EN / Latin-American ES) --------------------------
# Uses shiny.i18n when available; otherwise tr() is a no-op (English only).
HAS_I18N <- requireNamespace("shiny.i18n", quietly = TRUE) &&
  file.exists("translation.json")
if (HAS_I18N) {
  i18n <- shiny.i18n::Translator$new(translation_json_path = "translation.json")
  i18n$set_translation_language("en")
  tr <- function(x) i18n$t(x)
} else {
  tr <- function(x) x
}

options(shiny.maxRequestSize = 30 * 1024^2)

RANK_CHOICES <- c("A", "B", "C", "D", "E", "P")

# -----------------------------------------------------------------------------
# App theme
# -----------------------------------------------------------------------------
# The signature brand orange + blue, with clean typography.
BRAND <- list(
  primary   = "#F7931E",  # brand orange
  secondary = "#3499CD",  # brand blue
  accent    = "#3499CD",  # blue (hero gradient end)
  ink       = "#1A1A1A",  # near-black text
  mist      = "#FFF4E8"   # soft orange tint
)

FONT_CHOICES <- c("Inter", "Nunito Sans", "Source Sans 3",
                  "Roboto", "Lato", "Work Sans")

# Friendly labels for the LSEA plot level suffixes and plot-type prefixes.
LSEA_LEVELS <- c("01_Class" = "Lipid class",
                 "02_LMAPS" = "LIPID MAPS category",
                 "03_Functional" = "Functional category")
LSEA_TYPES <- c("bubble_ks" = "Bubble (KS)",
                "bubble_fgsea" = "Bubble (fgsea)",
                "bubble_combined" = "Bubble (combined)",
                "bubble_ks_sig" = "Bubble (KS) — significant only",
                "bubble_fgsea_sig" = "Bubble (fgsea) — significant only",
                "bubble_combined_sig" = "Bubble (combined) — significant only",
                "barplot" = "Barplot",
                "running_sum" = "Running sum",
                "dist" = "Distribution — all sets",
                "dist_sig" = "Distribution — significant only")

# Groups that are annotation catch-alls, not biologically coherent sets.
UNKNOWN_GROUPS <- c("Unknown", "Unclassified")

# The full convergence scheme used by easyLSEA::plot_distribution (exact labels).
CONV_CANON <- c("KS+fgsea [strongest]",
                "KS only [distributed effect]",
                "fgsea only [extreme-driven]",
                "Neither")

# Map the plot-name level suffix to the actual grouping column in the data.
LEVEL_TO_COL <- c("01_Class" = "LipidClass",
                  "02_LMAPS" = "LipidCategory_LMAPS",
                  "03_Functional" = "LipidCategory_functional")

# Custom CSS. Colours reference Bootstrap CSS vars so they follow the theme.
brand_css <- function(mode = "light") {
  surface <- if (mode == "dark") "#0b1220" else "#ffffff";
  soft    <- if (mode == "dark") "rgba(56,189,248,.10)" else BRAND$mist
  sprintf('
    .brand-hero {
      background: linear-gradient(135deg, var(--bs-primary), %s);
      color: #fff; border-radius: .85rem;
      padding: .75rem 1.3rem; margin-bottom: .6rem;
      box-shadow: 0 6px 16px rgba(14,165,233,.22);
      display: flex; align-items: center; justify-content: space-between;
      gap: 1.25rem; flex-wrap: wrap;
    }
    .brand-hero-main { flex: 1 1 320px; }
    .brand-hero h2 { margin: 0; font-weight: 800; letter-spacing:-.5px;
      font-size: 1.55rem; line-height: 1.15; }
    .brand-hero p  { margin: .2rem 0 0; opacity: .92; font-size: .9rem; }
    .brand-hero-logo { flex: 0 0 auto; }
    .brand-hero-logo img {
      height: 86px; width: auto; background: #fff;
      border-radius: 12px; padding: 5px;
      box-shadow: 0 4px 12px rgba(0,0,0,.18);
    }
    .brand-hero a.gh {
      color:#fff; text-decoration:none;
      border-bottom:1px dotted rgba(255,255,255,.75);
    }
    .brand-hero a.gh:hover { border-bottom-style:solid; }
    .brand-badge {
      display:inline-block; background: rgba(255,255,255,.18);
      border:1px solid rgba(255,255,255,.35); color:#fff;
      padding:.15rem .6rem; border-radius:999px; font-size:.78rem;
      margin-right:.35rem;
    }
    .card { border-radius: .9rem; border-color: rgba(2,132,199,.15); }
    .nav-tabs .nav-link { padding: .4rem .55rem; font-size: .9rem; }
    .nav-tabs .nav-link .bi, .nav-tabs .nav-link .fa,
    .nav-tabs .nav-link svg { margin-right: .25rem; }
    .nav-tabs .nav-link.active { color: var(--bs-primary);
      border-bottom: 3px solid var(--bs-primary); font-weight: 600; }
    .btn-primary { --bs-btn-bg: var(--bs-primary);
      --bs-btn-border-color: var(--bs-primary); }
    .accordion-button:not(.collapsed) {
      color: var(--bs-primary); background: %s; }
    .form-label { font-weight: 600; }
    .sidebar { background: %s; }
    /* Breathing room for the DataTables toolbar controls */
    .dtsb-searchBuilder { margin: .25rem 0 .75rem; }
    .dt-buttons { margin: 0 0 .75rem; }
    .dataTables_length { margin: .25rem 0 .75rem; }
    .dataTables_length select { margin: 0 .4rem; }
    .dataTables_length label, .dataTables_filter label { font-weight: 600; }
    .dataTables_filter { margin-bottom: .5rem; }
  ', BRAND$accent, soft, surface)
}

make_theme <- function(primary  = BRAND$primary,
                        secondary = BRAND$secondary,
                        font     = "Inter",
                        base_size = 15,
                        mode      = "light") {
  base_preset <- if (mode == "dark") "darkly" else "flatly"
  ff <- tryCatch(bslib::font_google(font), error = function(e) font)
  bslib::bs_theme(
    version = 5,
    preset  = base_preset,
    primary = primary,
    secondary = secondary,
    "border-radius" = "0.6rem",
    base_font = ff,
    heading_font = ff
  ) |>
    bslib::bs_add_variables("body-bg" = if (mode == "dark") "#0b1220" else "#fbfeff") |>
    bslib::bs_add_rules(brand_css(mode))
}

# ggplot overlay so package graphics match the app theme.
# base_size scales all text; bold = TRUE makes axis/legend text bold.
brand_gg <- function(p, primary = BRAND$primary, mode = "light",
                       base_size = 13, bold = FALSE,
                       title_size = NULL, subtitle_size = NULL,
                       title_pos = "tl", title_col = NULL) {
  if (is.null(title_col))
    title_col <- if (mode == "dark") "#E5E7EB" else BRAND$ink
  fg <- if (mode == "dark") "#E5E7EB" else BRAND$ink
  bg <- if (mode == "dark") "#0b1220" else "#ffffff"
  grid <- grDevices::adjustcolor(fg, alpha.f = 0.12)
  face <- if (isTRUE(bold)) "bold" else "plain"
  if (is.null(title_size))    title_size    <- base_size + 3
  if (is.null(subtitle_size)) subtitle_size <- base_size - 1
  hj <- switch(title_pos, tl = 0, tr = 1, 0.5)   # tc / bc -> centred
  # Bottom-centre: move the title text into a (bottom) caption slot.
  if (identical(title_pos, "bc") && !is.null(p$labels$title)) {
    ttl <- p$labels$title
    p$labels$title <- NULL
    p <- p + ggplot2::labs(caption = ttl)
  }
  th_extra <- if (identical(title_pos, "bc"))
    ggplot2::theme(
      plot.caption = ggplot2::element_text(hjust = 0.5, face = "bold",
                                           colour = title_col, size = title_size),
      plot.caption.position = "plot")
  else ggplot2::theme()
  p +
    ggplot2::theme(
      plot.title.position = "plot",
      text             = ggplot2::element_text(colour = fg, size = base_size),
      # set axis.text AND the specific x/y children so we override any sizes
      # the package plots set explicitly (otherwise the parent is ignored).
      axis.text        = ggplot2::element_text(colour = fg, size = base_size,
                                               face = face),
      axis.text.x      = ggplot2::element_text(colour = fg, size = base_size,
                                               face = face),
      axis.text.y      = ggplot2::element_text(colour = fg, size = base_size,
                                               face = face),
      axis.title       = ggplot2::element_text(size = base_size + 1, face = face),
      axis.title.x     = ggplot2::element_text(size = base_size + 1, face = face),
      axis.title.y     = ggplot2::element_text(size = base_size + 1, face = face),
      legend.text      = ggplot2::element_text(size = base_size, face = face),
      legend.title     = ggplot2::element_text(size = base_size, face = face),
      strip.text       = ggplot2::element_text(size = base_size, face = face),
      plot.title       = ggplot2::element_text(face = "bold", colour = title_col,
                                               size = title_size, hjust = hj),
      plot.subtitle    = ggplot2::element_text(colour = fg, size = subtitle_size,
                                               hjust = hj),
      panel.background = ggplot2::element_rect(fill = bg, colour = NA),
      plot.background  = ggplot2::element_rect(fill = bg, colour = NA),
      legend.background = ggplot2::element_rect(fill = bg, colour = NA),
      legend.key       = ggplot2::element_rect(fill = bg, colour = NA),
      panel.grid.major = ggplot2::element_line(colour = grid),
      panel.grid.minor = ggplot2::element_blank()
    ) +
    th_extra
}

# Adjust the in-plot text layers (e.g. tile counts, bubble labels) of a ggplot
# that was built elsewhere (the easyLSEA package plots). Lets the user resize,
# embolden, or hide those annotations without rebuilding the plot.
tweak_text <- function(g, size = NULL, bold = FALSE, show = TRUE, angle = 0,
                       recenter = FALSE) {
  tryCatch({
    if (length(g$layers)) {
      keep <- rep(TRUE, length(g$layers))
      for (i in seq_along(g$layers)) {
        ly <- g$layers[[i]]
        is_text <- inherits(ly$geom, "GeomText") ||
                   inherits(ly$geom, "GeomLabel")
        if (is_text) {
          if (!isTRUE(show)) { keep[i] <- FALSE; next }
          if (!is.null(size)) ly$aes_params$size <- size
          ly$aes_params$fontface <- if (isTRUE(bold)) "bold" else "plain"
          if (!is.null(angle)) {
            ly$aes_params$angle <- angle
            # Only re-centre on rotation where asked (distribution boxplots),
            # so we don't clobber label offsets used elsewhere (e.g. bars).
            if (isTRUE(recenter) && angle != 0) {
              ly$aes_params$hjust <- 0.5
              ly$aes_params$vjust <- 0.5
            }
          }
        }
      }
      g$layers <- g$layers[keep]
    }
    g
  }, error = function(e) g)
}

# Nudge the stat-label layers of a plot by (dx, dy) so they sit at an
# adjustable distance from the bubble/box. Only touches label position (never
# the data); clip = "off" lets labels extend into the margin.
nudge_labels <- function(g, dx = 0, dy = 0, left_align = FALSE) {
  tryCatch({
    changed <- FALSE
    for (i in seq_along(g$layers)) {
      gm <- g$layers[[i]]$geom
      if (inherits(gm, "GeomText") || inherits(gm, "GeomLabel")) {
        g$layers[[i]]$position <- ggplot2::position_nudge(x = dx, y = dy)
        if (isTRUE(left_align)) g$layers[[i]]$aes_params$hjust <- 0
        changed <- TRUE
      }
    }
    if (changed) g <- g + ggplot2::coord_cartesian(clip = "off")
    g
  }, error = function(e) g)
}

# Grow the y-scale so nudged labels stay inside the panel.
# ggplot trains the scale BEFORE position adjustments are applied, so a label
# pushed up by position_nudge() ends up outside the plotting area (and with
# clip = "off" it is drawn over the title). Build the plot, look at where the
# label layers actually landed, and expand the limits to include them plus a
# small margin for the text height.
fit_label_headroom <- function(g, pad = 0.12) {
  tryCatch({
    b <- ggplot2::ggplot_build(g)
    ys <- unlist(lapply(b$data, function(d) {
      if (!is.data.frame(d) || !nrow(d)) return(numeric(0))
      cols <- intersect(c("y", "ymin", "ymax", "yend"), names(d))
      v <- suppressWarnings(as.numeric(unlist(d[cols])))
      v[is.finite(v)]
    }))
    if (!length(ys)) return(g)
    rng  <- range(ys)
    span <- diff(rng)
    if (!is.finite(span) || span <= 0) span <- max(abs(rng), 1)
    g + ggplot2::expand_limits(y = rng[2] + pad * span)
  }, error = function(e) g)
}

# Remove rows belonging to given group labels (e.g. Unknown / Unclassified)
# from a built ggplot's data and layers, and drop the now-empty factor levels
# so the category disappears from the axis. Best-effort, wrapped in tryCatch.
drop_groups <- function(g, labels) {
  if (!length(labels)) return(g)
  tryCatch({
    filt <- function(d) {
      if (!is.data.frame(d) || !nrow(d)) return(d)
      keep <- rep(TRUE, nrow(d))
      for (col in names(d)) {
        v <- d[[col]]
        if (is.character(v) || is.factor(v))
          keep <- keep & !(as.character(v) %in% labels)
      }
      # Never empty a layer: if every row would be dropped, leave it untouched
      # (the column probably isn't the group column we intended to filter).
      if (!any(keep)) return(d)
      d <- d[keep, , drop = FALSE]
      d[] <- lapply(d, function(v) if (is.factor(v)) droplevels(v) else v)
      d
    }
    if (is.data.frame(g$data)) g$data <- filt(g$data)
    for (i in seq_along(g$layers)) {
      if (is.data.frame(g$layers[[i]]$data))
        g$layers[[i]]$data <- filt(g$layers[[i]]$data)
    }
    g
  }, error = function(e) g)
}

# --- Distribution convergence filtering (whole-box, group-based) ------------
# Extract the base variable name of an aesthetic mapping (handles reorder()).
map_var <- function(m, aes) {
  if (is.null(m)) return(NULL)
  q <- m[[aes]]; if (is.null(q)) return(NULL)
  tryCatch({
    v <- all.vars(rlang::quo_get_expr(q))
    if (length(v)) v[1] else NULL
  }, error = function(e) NULL)
}
# Column holding the convergence category, found by its characteristic values.
conv_col_of <- function(g) {
  scan <- function(d) {
    if (!is.data.frame(d) || !ncol(d)) return(NULL)
    for (col in names(d)) {
      v <- d[[col]]
      if (is.character(v) || is.factor(v)) {
        if (any(grepl("Neither|fgsea|KS only|KS\\+", unique(as.character(v)))))
          return(col)
      }
    }
    NULL
  }
  cc <- scan(g$data); if (!is.null(cc)) return(cc)
  for (ly in g$layers) { cc <- scan(ly$data); if (!is.null(cc)) return(cc) }
  NULL
}
# The x/group column (lipid set), from the plot or a layer mapping.
group_col_of <- function(g) {
  gc <- map_var(g$mapping, "x"); if (!is.null(gc)) return(gc)
  for (ly in g$layers) { gc <- map_var(ly$mapping, "x"); if (!is.null(gc)) return(gc) }
  NULL
}
# Distinct convergence labels present in a distribution plot.
conv_values_of <- function(g) {
  cc <- conv_col_of(g); if (is.null(cc)) return(character(0))
  gather <- function(d)
    if (is.data.frame(d) && cc %in% names(d)) as.character(d[[cc]]) else character(0)
  vals <- gather(g$data)
  for (ly in g$layers) vals <- c(vals, gather(ly$data))
  sort(unique(vals[!is.na(vals)]))
}
# Keep only the lipid sets (whole boxes) whose convergence is in `keep`,
# using ggplot's own discrete x-scale limits (no fragile layer-data surgery).
# Which x categories (ordered) a distribution plot should keep, given the
# convergence selection and whether Unknown/Unclassified are hidden. Removing a
# category from the x-scale drops its whole box AND its axis tick. Returns the
# keep-vector (possibly empty), or NULL when nothing should be removed.
dist_keep_x <- function(g, conv_keep, hide_unknown) {
  tryCatch({
    gc <- group_col_of(g); if (is.null(gc)) return(NULL)
    ord <- tryCatch(
      ggplot2::ggplot_build(g)$layout$panel_params[[1]]$x$get_labels(),
      error = function(e) NULL)
    if (is.null(ord) || !length(ord)) return(NULL)
    keep <- ord
    if (length(conv_keep)) {
      cc <- conv_col_of(g)
      if (!is.null(cc)) {
        dfs <- c(list(g$data), lapply(g$layers, function(l) l$data))
        conv_groups <- character(0)
        for (d in dfs) {
          if (is.data.frame(d) && cc %in% names(d) && gc %in% names(d) && nrow(d))
            conv_groups <- unique(c(conv_groups,
              as.character(d[[gc]])[as.character(d[[cc]]) %in% conv_keep]))
        }
        keep <- keep[keep %in% conv_groups]
      }
    }
    if (isTRUE(hide_unknown)) keep <- setdiff(keep, UNKNOWN_GROUPS)
    if (length(keep) < length(ord)) keep else NULL
  }, error = function(e) NULL)
}

# Tile-specific label handling: rebuilds the count-number layer of a tile plot
# so we can set its size, weight and — importantly — its colour based on each
# tile's actual fill luminance (dark tiles get white text, light tiles black).
# mode: "auto" (per-tile contrast), "white", "black", "outline" (black + halo).
relative_luminance <- function(hex) {
  v <- grDevices::col2rgb(hex) / 255
  0.299 * v[1, ] + 0.587 * v[2, ] + 0.114 * v[3, ]
}
style_tiles <- function(g, size = 3.2, bold = FALSE, show = TRUE,
                        mode = "auto") {
  tryCatch({
    is_txt <- function(l) inherits(l$geom, "GeomText") ||
                          inherits(l$geom, "GeomLabel")
    text_i <- which(vapply(g$layers, is_txt, logical(1)))
    if (!length(text_i)) return(g)
    if (!isTRUE(show)) { g$layers[text_i] <- NULL; return(g) }

    built <- ggplot2::ggplot_build(g)
    ld <- built$data
    txtd <- ld[[text_i[1]]]
    if (is.null(txtd) || !nrow(txtd)) return(g)
    face <- if (isTRUE(bold)) "bold" else "plain"

    if (mode %in% c("white", "black")) {
      col <- rep(mode, nrow(txtd))
    } else {
      # auto / outline: derive contrast colour from the underlying tile fill
      is_tile <- function(l) inherits(l$geom, "GeomTile") ||
                             inherits(l$geom, "GeomRect")
      tile_i <- which(vapply(g$layers, is_tile, logical(1)))
      col <- rep("black", nrow(txtd))
      if (length(tile_i)) {
        td <- ld[[tile_i[1]]]
        for (r in seq_len(nrow(txtd))) {
          j <- which.min((td$x - txtd$x[r])^2 + (td$y - txtd$y[r])^2)
          L <- as.numeric(relative_luminance(td$fill[j]))
          col[r] <- if (!is.na(L) && L < 0.5) "white" else "black"
        }
      }
    }

    newlab <- data.frame(x = txtd$x, y = txtd$y,
                         label = as.character(txtd$label),
                         col = col, stringsAsFactors = FALSE)
    g$layers[text_i] <- NULL

    if (mode == "outline" && has_pkg("shadowtext")) {
      g + shadowtext::geom_shadowtext(
        data = newlab, ggplot2::aes(x = x, y = y, label = label),
        colour = "black", bg.colour = "white", bg.r = 0.16,
        size = size, fontface = face, inherit.aes = FALSE,
        show.legend = FALSE)
    } else {
      g + ggplot2::geom_text(
        data = newlab,
        ggplot2::aes(x = x, y = y, label = label, colour = col),
        size = size, fontface = face, inherit.aes = FALSE,
        show.legend = FALSE) +
        ggplot2::scale_colour_identity()
    }
  }, error = function(e) g)
}

# small helper: colour input that degrades to a text field if colourpicker absent
colour_field <- function(id, label, value) {
  if (has_pkg("colourpicker")) {
    colourpicker::colourInput(id, label, value = value)
  } else {
    tags$div(class = "mb-2",
      tags$label(class = "form-label", label),
      tags$input(type = "color", id = id, value = value,
                 class = "form-control form-control-color"))
  }
}

icon_or_null <- function(name) if (has_pkg("bsicons")) bsicons::bs_icon(name) else NULL

# Per-plot appearance controls (unique IDs via prefix) so each plot tab can be
# styled independently, right next to its figure.
plot_style_ui <- function(p) {
  htmltools::tagList(
    sliderInput(paste0(p, "_width"),  tr("Plot width (px)"),  400, 1200, 800, 20),
    sliderInput(paste0(p, "_height"), tr("Plot height (px)"), 380, 900, 560, 20),
    sliderInput(paste0(p, "_font"),   tr("Axis / legend font size"), 9, 24, 13, 1),
    sliderInput(paste0(p, "_title"),  tr("Title font size"), 10, 32, 16, 1),
    selectInput(paste0(p, "_titlepos"), tr("Title position"),
                stats::setNames(c("tl", "tc", "tr", "bc"),
                                c(tr("Top left"), tr("Top center"),
                                  tr("Top right"), tr("Bottom center"))),
                selected = "tl"),
    colour_field(paste0(p, "_titlecol"), tr("Title color"), BRAND$ink),
    sliderInput(paste0(p, "_subtitle"), tr("Subtitle font size"), 8, 24, 12, 1),
    checkboxInput(paste0(p, "_bold"), tr("Bold axis text"), FALSE),
    tags$hr(),
    checkboxInput(paste0(p, "_show_labels"), tr("Show data labels"), TRUE),
    sliderInput(paste0(p, "_label_size"), tr("Label size"), 2, 10, 4, 0.1),
    sliderInput(paste0(p, "_label_angle"), tr("Label angle (°)"), 0, 90, 0, 15),
    checkboxInput(paste0(p, "_label_bold"), tr("Bold labels"), FALSE),
    tags$div(class = "mt-1",
             actionLink(paste0(p, "_reset"), tr("↺ Reset plot settings")))
  )
}

# Default values for the per-plot style controls (used by the reset buttons).
PLOT_STYLE_DEFAULTS <- list(
  width = 800, height = 560, font = 13, title = 16, titlepos = "tl",
  subtitle = 12, bold = FALSE, show_labels = TRUE, label_size = 4,
  label_angle = 0, label_bold = FALSE)

# The easyLSEA `$plots` slot can be a nested list (lsea / chains groups, with
# chain plots nested under tile / trend). Flatten it to a single named list of
# ggplot objects, keyed by each plot's own name (e.g. "bubble_ks", "tile_PC").
collect_ggplots <- function(x) {
  found <- list()
  rec <- function(node, name) {
    if (inherits(node, "ggplot")) {
      key <- if (nzchar(name)) name else paste0("plot_", length(found) + 1L)
      found[[key]] <<- node
    } else if (is.list(node)) {
      nms <- names(node)
      if (is.null(nms)) nms <- rep("", length(node))
      for (i in seq_along(node)) {
        child <- if (nzchar(nms[i])) nms[i] else name
        rec(node[[i]], child)
      }
    }
  }
  rec(x, "")
  found
}

# Build a volcano plot from a limma-style table (logFC + p/FDR column).
build_volcano <- function(df, fc_col, p_col, label_col,
                          fc_cut = 1, sig_cut = 0.05,
                          col_up = BRAND$primary, col_down = BRAND$secondary,
                          col_ns = "#B0B0B0",
                          point_size = 3, point_alpha = 0.85,
                          show_lines = TRUE, n_labels = 10,
                          y_lab = "-log10(p-value)", title = "Volcano plot",
                          primary = BRAND$primary, mode = "light",
                          base_size = 13, bold = FALSE,
                          title_size = NULL, subtitle_size = NULL,
                          label_size = 4, label_bold = FALSE,
                          show_labels = TRUE,
                          dash_lwd = 1, dash_col = "grey55",
                          title_pos = "tl", title_col = NULL,
                          colour_by = "sig", class_col = NULL,
                          keep_groups = NULL, class_name = "Lipid class") {
  stopifnot(fc_col %in% names(df), p_col %in% names(df))
  has_class <- !is.null(class_col) && class_col %in% names(df)
  d <- data.frame(
    VX  = suppressWarnings(as.numeric(df[[fc_col]])),
    VP  = suppressWarnings(as.numeric(df[[p_col]])),
    LAB = as.character(df[[label_col]]),
    CLASS = if (has_class) as.character(df[[class_col]]) else NA_character_,
    stringsAsFactors = FALSE
  )
  d <- d[is.finite(d$VX) & is.finite(d$VP), , drop = FALSE]
  if (!nrow(d))
    stop(tr("No numeric rows for the chosen fold-change / significance columns."))
  pos <- d$VP[d$VP > 0]
  floor_p <- if (length(pos)) min(pos) / 10 else 1e-300
  d$VP[d$VP <= 0] <- floor_p                    # avoid -log10(0) = Inf
  d$VY <- -log10(d$VP)
  d$VSIG <- ifelse(abs(d$VX) >= fc_cut & d$VP <= sig_cut,
                   ifelse(d$VX > 0, "Up", "Down"), "NS")
  d$VSIG <- factor(d$VSIG, levels = c("Up", "Down", "NS"))

  by_class <- !identical(colour_by, "sig") && has_class && !all(is.na(d$CLASS))
  # Optional filter: keep only selected annotation groups.
  if (by_class && length(keep_groups)) {
    d <- d[!is.na(d$CLASS) & d$CLASS %in% keep_groups, , drop = FALSE]
    if (!nrow(d)) stop(tr("No lipids in the selected group(s)."))
  }
  if (by_class) {
    d$CLASS <- factor(d$CLASS)
    lv  <- levels(d$CLASS)
    pal <- grDevices::hcl.colors(max(3L, length(lv)), "Dark 3")[seq_along(lv)]
    g <- ggplot2::ggplot(d, ggplot2::aes(x = VX, y = VY, colour = CLASS)) +
      ggplot2::geom_point(size = point_size, alpha = point_alpha) +
      ggplot2::scale_colour_manual(values = stats::setNames(pal, lv),
                                   name = class_name) +
      ggplot2::labs(x = "log2 fold-change", y = y_lab, title = title)
  } else {
    cols <- c(Up = col_up, Down = col_down, NS = col_ns)
    g <- ggplot2::ggplot(d, ggplot2::aes(x = VX, y = VY, colour = VSIG)) +
      ggplot2::geom_point(size = point_size, alpha = point_alpha) +
      ggplot2::scale_colour_manual(values = cols, drop = FALSE, name = NULL) +
      ggplot2::labs(x = "log2 fold-change", y = y_lab, title = title)
  }

  if (isTRUE(show_lines)) {
    g <- g +
      ggplot2::geom_vline(xintercept = c(-fc_cut, fc_cut),
                          linetype = "dashed", colour = dash_col,
                          linewidth = dash_lwd) +
      ggplot2::geom_hline(yintercept = -log10(sig_cut),
                          linetype = "dashed", colour = dash_col,
                          linewidth = dash_lwd)
  }
  lab_face <- if (isTRUE(label_bold)) "bold" else "plain"
  lab_col  <- if (mode == "dark") "#E5E7EB" else BRAND$ink
  if (isTRUE(show_labels) && n_labels > 0) {
    lab <- d[d$VSIG != "NS", , drop = FALSE]
    if (nrow(lab)) {
      lab <- lab[order(lab$VY, decreasing = TRUE), , drop = FALSE]
      lab <- lab[seq_len(min(n_labels, nrow(lab))), , drop = FALSE]
      if (has_pkg("ggrepel")) {
        g <- g + ggrepel::geom_text_repel(
          data = lab, ggplot2::aes(label = LAB),
          size = label_size, fontface = lab_face,
          max.overlaps = Inf, show.legend = FALSE, colour = lab_col)
      } else {
        g <- g + ggplot2::geom_text(
          data = lab, ggplot2::aes(label = LAB),
          size = label_size, fontface = lab_face,
          vjust = -0.6, show.legend = FALSE, colour = lab_col)
      }
    }
  }
  brand_gg(g, primary = primary, mode = mode,
             base_size = base_size, bold = bold,
             title_size = title_size, subtitle_size = subtitle_size,
             title_pos = title_pos, title_col = title_col)
}

# Lipidome composition bar plots (diversity by species count, or abundance from
# an AveExpr-style column). Returns a raw ggplot (themed by the caller).
build_composition <- function(df, level_col, lipid_col,
                              metric = "count", abund_col = NULL,
                              is_log = TRUE, view = "per_group", top_n = 20,
                              primary = BRAND$primary,
                              level_name = "Lipid class",
                              hide_unknown = FALSE, label_gap = 0.3) {
  if (!level_col %in% names(df)) stop(tr("Grouping column not found."))
  df <- df[!is.na(df[[level_col]]) &
             nzchar(as.character(df[[level_col]])), , drop = FALSE]
  if (isTRUE(hide_unknown))
    df <- df[!(as.character(df[[level_col]]) %in% UNKNOWN_GROUPS), , drop = FALSE]
  if (!nrow(df)) stop(tr("No rows to summarize."))

  if (identical(metric, "count")) {
    tb <- as.data.frame(table(grp = as.character(df[[level_col]])),
                        stringsAsFactors = FALSE)
    names(tb) <- c("grp", "val")
    tb <- tb[order(tb$val), , drop = FALSE]
    tb$grp <- factor(tb$grp, levels = tb$grp)
    return(
      ggplot2::ggplot(tb, ggplot2::aes(x = val, y = grp)) +
        ggplot2::geom_col(fill = primary) +
        ggplot2::geom_text(ggplot2::aes(label = val), hjust = -label_gap,
                           size = 3.2) +
        ggplot2::labs(x = "Number of species", y = level_name,
                      title = "Lipidome composition — species per group") +
        ggplot2::scale_x_continuous(
          expand = ggplot2::expansion(mult = c(0, 0.06 + 0.12 * label_gap))))
  }

  if (is.null(abund_col) || !abund_col %in% names(df))
    stop(tr("Pick a valid abundance (AveExpr) column."))
  ab <- suppressWarnings(as.numeric(df[[abund_col]]))
  if (isTRUE(is_log)) ab <- 2^ab
  df$.ab <- ab
  df <- df[is.finite(df$.ab), , drop = FALSE]
  if (!nrow(df)) stop(tr("No finite abundance values in that column."))

  if (identical(view, "top_lipids")) {
    lc <- if (lipid_col %in% names(df)) lipid_col else names(df)[1]
    d2 <- df[order(df$.ab, decreasing = TRUE), , drop = FALSE]
    d2 <- d2[seq_len(min(top_n, nrow(d2))), , drop = FALSE]
    d2$.lab <- factor(as.character(d2[[lc]]),
                      levels = rev(as.character(d2[[lc]])))
    lv <- sort(unique(as.character(d2[[level_col]])))
    pal <- grDevices::hcl.colors(max(3L, length(lv)), "Dark 3")[seq_along(lv)]
    ggplot2::ggplot(d2, ggplot2::aes(x = .ab, y = .lab,
                                     fill = .data[[level_col]])) +
      ggplot2::geom_col() +
      ggplot2::scale_fill_manual(values = stats::setNames(pal, lv),
                                 name = level_name) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
      ggplot2::labs(x = "Relative abundance (linear)", y = NULL,
                    title = sprintf("Top %d most abundant lipids", nrow(d2)))
  } else {
    tot <- tapply(df$.ab, as.character(df[[level_col]]), sum)
    tb <- data.frame(grp = names(tot), val = as.numeric(tot),
                     stringsAsFactors = FALSE)
    tb$pct <- 100 * tb$val / sum(tb$val)
    tb <- tb[order(tb$pct), , drop = FALSE]
    tb$grp <- factor(tb$grp, levels = tb$grp)
    ggplot2::ggplot(tb, ggplot2::aes(x = pct, y = grp)) +
      ggplot2::geom_col(fill = primary) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", pct)),
                         hjust = -label_gap, size = 3.2) +
      ggplot2::labs(x = "Relative abundance (%)", y = level_name,
                    title = "Lipidome composition — abundance per group") +
      ggplot2::scale_x_continuous(
        expand = ggplot2::expansion(mult = c(0, 0.08 + 0.14 * label_gap)))
  }
}

# -----------------------------------------------------------------------------
# UI
# -----------------------------------------------------------------------------
ui <- function(request) {
  # Read the chosen language from ?lang= and build the whole UI in it, so the
  # entire interface is translated consistently (not just some elements).
  lang <- "en"
  if (HAS_I18N) {
    q <- shiny::parseQueryString(request$QUERY_STRING)
    if (!is.null(q$lang) && q$lang %in% c("en", "es")) lang <- q$lang
    i18n$set_translation_language(lang)
  }
  page_sidebar(
  title = NULL,
  theme = make_theme(),

  sidebar = sidebar(
    width = 350,
    open = "open",

    if (HAS_I18N) radioButtons(
      "lang", NULL,
      c("\U0001F1FA\U0001F1F8 English" = "en", "\U0001F1EA\U0001F1F8 Español" = "es"),
      selected = lang, inline = TRUE),

    accordion(
      open = "Data",

      accordion_panel(
        tr("Data"), icon = icon_or_null("table"),
        radioButtons(
          "data_source", tr("Input data"),
          stats::setNames(c("example", "example2", "upload"),
                          c(tr("Example 1"),
                            tr("Example 2"),
                            tr("Upload my own CSV"))),
          selected = character(0)
        ),
        conditionalPanel(
          "input.data_source == 'upload'",
          fileInput("file", tr("CSV file"), accept = c(".csv", ".txt", ".tsv")),
          checkboxInput("header", tr("First row is a header"), TRUE),
          radioButtons("sep", tr("Separator"),
                       c(Comma = ",", Semicolon = ";", Tab = "\t"),
                       selected = ",", inline = TRUE)
        )
      ),

      accordion_panel(
        tr("Columns"), icon = icon_or_null("list-columns"),
        selectInput("lipid_col", tr("Lipid name column"), choices = NULL),
        selectInput("fc_col", tr("log2 fold-change column"), choices = NULL),
        selectInput("pval_col", tr("P-value column (optional)"), choices = NULL),
        textInput("case_lbl", tr("Case label"), value = "Case"),
        textInput("ref_lbl", tr("Reference label"), value = "Reference")
      ),

      accordion_panel(
        tr("Enrichment"), icon = icon_or_null("sliders"),
        radioButtons("engine", tr("Engine"),
                     stats::setNames(c("both", "ks", "fgsea"),
                                     c(tr("Both (KS + fgsea)"), tr("KS only"),
                                       tr("fgsea only"))), selected = "both"),
        selectInput("annotator", tr("Annotator"),
                    stats::setNames(c("internal", "lipidAnnotator"),
                                    c(tr("Internal (built-in)"),
                                      tr("lipidAnnotator (optional pkg)")))),
        numericInput("min_n", tr("Minimum set size"), 3, min = 2, step = 1),
        numericInput("n_perm", tr("KS permutations"), 2000, min = 100, step = 100),
        numericInput("fgsea_nperm", tr("fgsea permutations"), 10000,
                     min = 1000, step = 1000),
        numericInput("fdr_thresh", tr("FDR threshold (plots)"), 0.05,
                     min = 0.001, max = 0.5, step = 0.005),
        numericInput("seed", tr("Random seed"), 42, step = 1),
        checkboxGroupInput("bubble_label", tr("Bubble labels"),
                           c("FDR", "DS", "NES", "n"),
                           selected = c("FDR", "DS", "NES", "n"), inline = TRUE)
      ),

      accordion_panel(
        tr("Chain analysis"), icon = icon_or_null("diagram-3"),
        checkboxInput("run_chains", tr("Run fatty-acid chain analysis"), TRUE),
        conditionalPanel(
          "input.run_chains == true",
          selectInput("conf_col", tr("Confidence-rank column"), choices = NULL),
          conditionalPanel(
            "input.conf_col != '__none__'",
            selectInput("min_rank", tr("Minimum confidence rank"),
                        RANK_CHOICES, selected = "E")
          ),
          uiOutput("conf_note"),
          div(class = "text-muted small",
              tr("Smoothing, ribbon and trend options are on the Chain plots tab."))
        )
      ),

      accordion_panel(
        tr("Appearance"), icon = icon_or_null("palette"),
        radioButtons("mode", tr("Mode"),
                     stats::setNames(c("light", "dark"),
                                     c(tr("Light"), tr("Dark"))),
                     selected = "light", inline = TRUE),
        colour_field("primary", tr("Primary color"), BRAND$primary),
        colour_field("secondary", tr("Accent color"), BRAND$secondary),
        selectInput("font", tr("Font"), FONT_CHOICES, selected = "Inter"),
        sliderInput("base_size", tr("Base text size"), min = 12, max = 18,
                    value = 15, step = 1),
        checkboxInput("style_plots", tr("Match plots to theme"), TRUE),
        radioButtons("dl_format", tr("Download plots as"),
                     c("PNG" = "png", "PDF" = "pdf"),
                     selected = "png", inline = TRUE),
        div(class = "text-muted small",
            tr("Size, fonts and labels of each plot are set inside its own tab.")),
        actionLink("reset_theme", tr("Reset to default theme"))
      )
    ),

    hr(),
    input_task_button("run", tr("Run analysis"), icon = icon("play")),
    actionButton("reset_all", tr("Start over"), icon = icon("arrows-rotate"),
                 class = "btn-outline-secondary btn-sm mt-2 w-100"),
    div(class = "text-muted small mt-2",
        tr("Tip: start with the bundled example to see expected output."))
  ),

  # Hero header (logo appears automatically once www/logo.png exists)
  htmltools::div(
    class = "brand-hero",
    htmltools::div(
      class = "brand-hero-main",
      htmltools::tags$h2("easyLSEA"),
      htmltools::tags$p(tr("Lipid Set Enrichment Analysis — dual KS + fgsea engines")),
      htmltools::div(
        htmltools::span(class = "brand-badge", tr("Class")),
        htmltools::span(class = "brand-badge", tr("LIPID MAPS category")),
        htmltools::span(class = "brand-badge", tr("Functional category")),
        htmltools::span(class = "brand-badge", tr("Chain analysis"))
      ),
      htmltools::tags$p(
        class = "mt-2 mb-0 small",
        htmltools::tags$a(
          class = "gh", target = "_blank", rel = "noopener",
          href = "https://github.com/DavidGO464/easyLSEA",
          "github.com/DavidGO464/easyLSEA"
        )
      )
    ),
    if (file.exists(file.path("www", "logo.png")))
      htmltools::div(
        class = "brand-hero-logo",
        htmltools::tags$img(src = "logo.png", alt = "easyLSEA logo")
      )
  ),

  navset_card_tab(
    id = "main_tabs",

    nav_panel(
      tr("Overview"), icon = icon_or_null("info-circle"),
      uiOutput("status_box"),
      uiOutput("overview_report"),
      uiOutput("overview_tail")
    ),
    nav_panel(
      tr("LSEA results"), icon = icon_or_null("table"),
      div(
        class = "d-flex flex-wrap align-items-center gap-3",
        radioButtons("res_which", NULL,
                     c("Combined (merged + convergence)" = "combined",
                       "Full statistics table" = "results"),
                     selected = "combined", inline = TRUE),
        conditionalPanel(
          "input.res_which == 'results'",
          radioButtons("res_engine", NULL,
                       c("KS" = "ks", "fgsea" = "fgsea"),
                       selected = "ks", inline = TRUE)
        ),
        checkboxInput("res_show_unknown",
                      tr("Show Unknown / Unclassified groups"), FALSE)
      ),
      DT::DTOutput("results_tbl", fill = FALSE)
    ),
    nav_panel(
      tr("LSEA plots"), icon = icon_or_null("graph-up"),
      layout_sidebar(
        sidebar = sidebar(
          title = tr("Plot settings"), width = 300, open = "open",
          selectInput("lsea_level", tr("Annotation level"), choices = NULL),
          selectInput("lsea_type", tr("Plot type"), choices = NULL),
          checkboxInput("lsea_show_unknown",
                        tr("Show Unknown / Unclassified"), FALSE),
          conditionalPanel(
            "input.lsea_type == 'dist' || input.lsea_type == 'dist_sig'",
            checkboxGroupInput("conv_keep", tr("Show convergence (whole boxes)"),
                               choices = NULL)
          ),
          conditionalPanel(
            "/^(bubble|dist)/.test(input.lsea_type)",
            sliderInput("l_label_gap", tr("Label distance"), min = 0, max = 0.6,
                        value = 0.15, step = 0.03, ticks = FALSE)
          ),
          hr(),
          plot_style_ui("l")
        ),
        div(style = "overflow:auto;", uiOutput("lsea_plot_ui")),
        div(class = "mt-2",
            downloadButton("dl_lsea", tr("Download this plot"),
                           class = "btn-primary"))
      )
    ),
    nav_panel(
      tr("Chain plots"), icon = icon_or_null("bar-chart-steps"),
      layout_sidebar(
        sidebar = sidebar(
          title = tr("Plot settings"), width = 320, open = "open",
          radioButtons("chain_type", tr("Analysis"),
                       stats::setNames(
                         c("tile", "trend_length", "trend_unsat"),
                         c(tr("Unified: Chain Unsaturation × Chain Length"),
                           tr("Chain Length Trend: Chain Length × FC"),
                           tr("Chain Unsaturation Trend: Chain Unsaturation × FC"))),
                       selected = "tile"),
          selectInput("chain_class", tr("Lipid class"), choices = NULL),
          tags$hr(),
          conditionalPanel(
            "input.chain_type == 'tile'",
            selectInput("c_tilelabel", tr("Cell text"),
                        stats::setNames(
                          c("both", "n", "sig", "none"),
                          c(tr("Count + significant"), tr("Count only"),
                            tr("Significant only"), tr("None"))),
                        selected = "both"),
            selectInput("c_tile_col", tr("Number color"),
                        stats::setNames(
                          c("auto", "white", "black", "outline"),
                          c(tr("Auto (contrast with fill)"), tr("White"),
                            tr("Black"), tr("Black + white outline"))),
                        selected = "auto"),
            div(class = "text-muted small",
                tr("Auto picks white or black per cell from the tile's darkness."))
          ),
          conditionalPanel(
            "input.chain_type != 'tile'",
            radioButtons("c_smooth", tr("Smoothing"),
                         stats::setNames(c("loess", "lm"),
                                         c(tr("loess (curve)"), tr("lm (line)"))),
                         selected = "loess", inline = TRUE),
            conditionalPanel(
              "input.c_smooth == 'loess'",
              sliderInput("c_span", tr("loess span"), 0.3, 1.2, 0.75, 0.05)
            ),
            checkboxInput("c_se", tr("Show 95% CI ribbon"), TRUE),
            checkboxInput("c_points", tr("Show individual lipids"), TRUE),
            radioButtons("c_trend", tr("Trend statistic"),
                         stats::setNames(c("spearman", "lm", "none"),
                                         c(tr("Spearman"), tr("Linear (lm)"),
                                           tr("None"))),
                         selected = "spearman", inline = TRUE)
          ),
          tags$hr(),
          plot_style_ui("c")
        ),
        div(style = "overflow:auto;", uiOutput("chain_plot_ui")),
        div(class = "mt-2",
            downloadButton("dl_chain", tr("Download this plot"),
                           class = "btn-primary"))
      )
    ),

    nav_panel(
      tr("Volcano"), icon = icon("volcano"),
      layout_sidebar(
        sidebar = sidebar(
          title = tr("Volcano settings"), width = 300, open = "open",
          selectInput("v_fc", tr("log2FC column"), choices = NULL),
          radioButtons("v_metric", tr("Significance metric"),
                       stats::setNames(c("fdr", "raw"),
                                       c(tr("FDR / adj. p-value"),
                                         tr("Raw p-value"))),
                       selected = "fdr"),
          selectInput("v_sigcol", tr("Significance column"), choices = NULL),
          hr(),
          numericInput("v_fc_cut", tr("Fold-change cutoff (FC)"), 2,
                       min = 1, step = 0.25),
          div(class = "text-muted small mb-2",
              textOutput("v_fc_note", inline = TRUE)),
          numericInput("v_sig_cut", tr("Cutoff (p / FDR)"), 0.05,
                       min = 0, max = 1, step = 0.005),
          numericInput("v_nlab", tr("Label top N hits"), 10, min = 0, step = 1),
          numericInput("v_psize", tr("Point size"), 3, min = 0.5, step = 0.1),
          sliderInput("v_alpha", tr("Point opacity"), 0.2, 1, 0.85, 0.05),
          checkboxInput("v_lines", tr("Show threshold lines"), TRUE),
          sliderInput("dash_lwd", tr("Dashed line width"), 0.2, 2, 1, 0.1),
          colour_field("dash_col", tr("Dashed line color"), "#8C8C8C"),
          hr(),
          radioButtons("v_colour_by", tr("Color points by"),
                       stats::setNames(c("sig", "annotation"),
                                       c(tr("Significance (Up/Down/NS)"),
                                         tr("Lipid annotation (explore)"))),
                       selected = "sig"),
          conditionalPanel(
            "input.v_colour_by == 'annotation'",
            selectInput("v_annlevel", tr("Annotation level"),
                        stats::setNames(
                          c("LipidClass", "LipidCategory_LMAPS", "LipidCategory"),
                          c(tr("Lipid class"), tr("LIPID MAPS category"),
                            tr("Functional category"))),
                        selected = "LipidClass"),
            selectizeInput("v_keep", tr("Show groups (empty = all)"),
                           choices = NULL, multiple = TRUE),
            div(class = "text-muted small",
                tr("Groups come from easyLSEA's annotate_lipids()."))
          ),
          conditionalPanel(
            "input.v_colour_by == 'sig'",
            colour_field("v_up", tr("Up color"), BRAND$primary),
            colour_field("v_down", tr("Down color"), BRAND$secondary),
            colour_field("v_ns", tr("Non-sig. color"), "#B0B0B0")
          ),
          hr(),
          plot_style_ui("v")
        ),
        p(class = "text-muted",
          tr("Drawn straight from your uploaded (e.g. limma) table — no need to run the LSEA pipeline first.")),
        div(style = "overflow:auto;", uiOutput("volcano_plot_ui")),
        div(class = "mt-2",
            downloadButton("dl_volcano", tr("Download volcano"),
                           class = "btn-primary"))
      )
    ),

    nav_panel(
      tr("Composition"), icon = icon_or_null("bar-chart"),
      layout_sidebar(
        sidebar = sidebar(
          title = tr("Composition settings"), width = 320, open = "open",
          radioButtons("comp_metric", tr("Show"),
                       stats::setNames(c("count", "abundance"),
                                       c(tr("Species count (diversity)"),
                                         tr("Abundance (AveExpr)"))),
                       selected = "count"),
          selectInput("comp_level", tr("Group by"),
                      stats::setNames(
                        c("LipidClass", "LipidCategory_LMAPS", "LipidCategory"),
                        c(tr("Lipid class"), tr("LIPID MAPS category"),
                          tr("Functional category"))),
                      selected = "LipidClass"),
          checkboxInput("comp_show_unknown",
                        tr("Show Unknown / Unclassified"), FALSE),
          colour_field("comp_bar_col", tr("Bar color"), BRAND$primary),
          sliderInput("comp_label_gap", tr("Label distance"), min = 0, max = 1.5,
                      value = 0.3, step = 0.1, ticks = FALSE),
          conditionalPanel(
            "input.comp_metric == 'abundance'",
            selectInput("abund_col", tr("Abundance column (AveExpr)"),
                        choices = NULL),
            checkboxInput("abund_log", tr("Values are log2 (back-transform)"), TRUE),
            radioButtons("abund_view", tr("View"),
                         stats::setNames(c("per_group", "top_lipids"),
                                         c(tr("Relative abundance per group"),
                                           tr("Top N most abundant lipids"))),
                         selected = "per_group"),
            conditionalPanel(
              "input.abund_view == 'top_lipids'",
              numericInput("comp_topn", tr("Top N"), 20, min = 5, step = 5)
            ),
            div(class = "text-muted small",
                tr("Relative abundance from the MS signal (e.g. limma AveExpr) — a within-dataset proportion, not an absolute concentration."))
          ),
          hr(),
          plot_style_ui("comp")
        ),
        p(class = "text-muted",
          "Descriptive view of the measured lipidome — built from the ",
          "annotation, independent of the enrichment."),
        div(style = "overflow:auto;", uiOutput("comp_plot_ui")),
        div(class = "mt-2",
            downloadButton("dl_comp", tr("Download this plot"),
                           class = "btn-primary"))
      )
    ),

    nav_panel(
      tr("Annotation"), icon = icon_or_null("tags"),
      p(tr("Unified per-chain table: each lipid's annotation (class, LIPID MAPS & functional category, from"), " ",
        tags$code("annotate_lipids()"), " ",
        tr("joined with its acyl-chain breakdown (from"), " ",
        tags$code("parse_lipid_chains()"), " ",
        tr(") — one row per fatty-acyl chain, with sn position, carbons and double bonds. Built straight from your uploaded table.")),
      div(
        class = "mb-3",
        downloadButton("dl_unified", tr("Download unified table (CSV)"),
                       class = "btn-primary"),
        downloadButton("dl_annot", tr("Download per-lipid annotation (CSV)"),
                       class = "btn-outline-primary ms-2")
      ),
      h6(tr("Unified table (preview)")),
      DT::DTOutput("annot_tbl", fill = FALSE)
    ),

    nav_panel(
      tr("Export"), icon = icon_or_null("download"),
      p(tr("Download a timestamped results bundle produced by"), " ",
        tags$code("export_lsea()"), "."),
      checkboxGroupInput("export_fmt", tr("Formats"),
                         stats::setNames(
                           c("csv", "excel", "pdf", "png", "html"),
                           c(tr("CSV tables"), tr("Excel workbook"),
                             tr("PDF plots"), tr("PNG plots"),
                             tr("HTML report"))),
                         selected = c("csv", "pdf"), inline = TRUE),
      uiOutput("export_notes"),
      downloadButton("download_bundle", tr("Download results (.zip)"),
                     class = "btn-primary")
    ),

    nav_panel(
      tr("Cite"), icon = icon_or_null("quote"),
      h5(tr("How to cite easyLSEA")),
      p(tr("If you find"), " ", tags$b("easyLSEA"), " ",
        tr("useful for your research, please cite it as follows:")),
      h6(tr("Reference")),
      tags$blockquote(
        class = "blockquote",
        "Guardamino Ojeda, D., et al. (2026). easyLSEA: biology-aware lipid ",
        "set enrichment analysis with dual KS and fgsea engines. GitHub: ",
        tags$a(href = "https://github.com/DavidGO464/easyLSEA",
               target = "_blank", rel = "noopener",
               "https://github.com/DavidGO464/easyLSEA"),
        ". DOI: ",
        tags$a(href = "https://doi.org/10.5281/zenodo.20341372",
               target = "_blank", rel = "noopener",
               "10.5281/zenodo.20341372")
      ),
      h6(tr("BibTeX")),
      tags$pre(
"@misc{easyLSEA,
  title  = {easyLSEA: biology-aware lipid set enrichment analysis with dual KS and fgsea engines},
  author = {Guardamino Ojeda, David and others},
  year   = {2026},
  doi    = {10.5281/zenodo.20341372},
  url    = {https://github.com/DavidGO464/easyLSEA},
}"
      ),
      h6(tr("Underlying methods")),
      tags$ul(
        tags$li("Subramanian et al. (2005) PNAS. doi:10.1073/pnas.0506580102 ",
                tr("— gene set enrichment analysis (KS-based).")),
        tags$li("Korotkevich et al. (2021) bioRxiv. doi:10.1101/060012 ",
                tr("— fast gene set enrichment analysis (fgsea)."))
      ),
      tags$p(class = "text-muted small",
             tr("Source & issues:"), " ",
             tags$a(href = "https://github.com/DavidGO464/easyLSEA",
                    target = "_blank", rel = "noopener",
                    "github.com/DavidGO464/easyLSEA"))
    )
  )
  )
}

# -----------------------------------------------------------------------------
# Server
# -----------------------------------------------------------------------------
server <- function(input, output, session) {

  # Language switch: reload the app under ?lang= so the whole UI rebuilds in
  # the chosen language (reliable full translation; resets the current run).
  if (HAS_I18N) observeEvent(input$lang, {
    cur <- shiny::parseQueryString(session$clientData$url_search)$lang %||% "en"
    if (!identical(input$lang, cur)) {
      updateQueryString(paste0("?lang=", input$lang), mode = "replace")
      session$reload()
    }
  }, ignoreInit = TRUE)

  # --- Plot helpers (defined first so all sections can use them) ----------
  # Read the per-plot appearance settings for a tab (prefix "l"/"c"/"v").
  style_of <- function(p) {
    gv <- function(s, d) input[[paste0(p, s)]] %||% d
    list(
      width    = gv("_width", 800),
      height   = gv("_height", 560),
      font     = gv("_font", 13),
      title    = gv("_title", 16),
      titlepos = gv("_titlepos", "tl"),
      titlecol = gv("_titlecol", BRAND$ink),
      subtitle = gv("_subtitle", 12),
      bold     = isTRUE(input[[paste0(p, "_bold")]]),
      show_labels = if (is.null(input[[paste0(p, "_show_labels")]])) TRUE
                    else isTRUE(input[[paste0(p, "_show_labels")]]),
      label_size = gv("_label_size", 4),
      label_angle = gv("_label_angle", 0),
      label_bold = isTRUE(input[[paste0(p, "_label_bold")]])
    )
  }
  # Apply theme + per-plot font/label settings to a package ggplot.
  # tiles_mode != NULL routes label handling through style_tiles (contrast).
  # Replace the ratio-looking " / " in case/reference labels with " vs ".
  relabel_vs <- function(g) {
    tryCatch({
      for (k in c("x", "y", "title", "subtitle", "caption")) {
        v <- g$labels[[k]]
        if (is.character(v) && length(v) == 1)
          g$labels[[k]] <- gsub(" / ", " vs ", v, fixed = TRUE)
      }
      g
    }, error = function(e) g)
  }
  themed <- function(g, st, tiles_mode = NULL, recenter = FALSE) {
    g <- relabel_vs(g)
    if (isTRUE(input$style_plots))
      g <- brand_gg(g, input$primary %||% BRAND$primary,
                      input$mode %||% "light",
                      base_size = st$font, bold = st$bold,
                      title_size = st$title, subtitle_size = st$subtitle,
                      title_pos = st$titlepos, title_col = st$titlecol)
    if (is.null(tiles_mode))
      tweak_text(g, size = st$label_size, bold = st$label_bold,
                 show = st$show_labels, angle = st$label_angle,
                 recenter = recenter)
    else
      style_tiles(g, size = st$label_size, bold = st$label_bold,
                  show = st$show_labels, mode = tiles_mode)
  }
  # Save any ggplot honouring the plot's width/height and PNG/PDF format.
  save_plot <- function(file, g, st) {
    fmt  <- input$dl_format %||% "png"
    w_in <- max(3, (st$width  %||% 800) / 96)
    h_in <- max(3, (st$height %||% 560) / 96)
    bg   <- if (identical(input$mode, "dark")) "#0b1220" else "white"
    ggplot2::ggsave(file, g, device = fmt, width = w_in, height = h_in,
                    dpi = 300, bg = bg, limitsize = FALSE)
  }
  ext <- function() input$dl_format %||% "png"

  # Container that reserves the plot's chosen on-screen width/height, so the
  # download button always sits below (never over) the figure.
  plot_box <- function(plot_id, p) renderUI({
    st <- style_of(p)
    plotOutput(plot_id,
               width  = paste0(st$width,  "px"),
               height = paste0(st$height, "px"))
  })

  # Register a "reset plot settings" handler for a style prefix.
  register_reset <- function(p) {
    force(p)   # bind p now, not lazily (avoids all observers seeing the last p)
    observeEvent(input[[paste0(p, "_reset")]], {
      d <- PLOT_STYLE_DEFAULTS
      updateSliderInput(session, paste0(p, "_width"), value = d$width)
      updateSliderInput(session, paste0(p, "_height"), value = d$height)
      updateSliderInput(session, paste0(p, "_font"), value = d$font)
      updateSliderInput(session, paste0(p, "_title"), value = d$title)
      updateSelectInput(session, paste0(p, "_titlepos"), selected = d$titlepos)
      updateSliderInput(session, paste0(p, "_subtitle"), value = d$subtitle)
      updateCheckboxInput(session, paste0(p, "_bold"), value = d$bold)
      updateCheckboxInput(session, paste0(p, "_show_labels"),
                          value = d$show_labels)
      updateSliderInput(session, paste0(p, "_label_size"), value = d$label_size)
      updateSliderInput(session, paste0(p, "_label_angle"), value = d$label_angle)
      updateCheckboxInput(session, paste0(p, "_label_bold"), value = d$label_bold)
      cpick <- has_pkg("colourpicker")
      if (cpick)
        colourpicker::updateColourInput(session, paste0(p, "_titlecol"),
                                        value = BRAND$ink)
      # Per-tab extras (appearance + the tab's own plot options).
      if (identical(p, "l")) {
        updateSliderInput(session, "l_label_gap", value = 0.15)
        updateCheckboxInput(session, "lsea_show_unknown", value = FALSE)
      } else if (identical(p, "comp")) {
        updateSliderInput(session, "comp_label_gap", value = 0.3)
        updateCheckboxInput(session, "comp_show_unknown", value = FALSE)
        if (cpick)
          colourpicker::updateColourInput(session, "comp_bar_col",
                                          value = BRAND$primary)
      } else if (identical(p, "c")) {
        updateSelectInput(session, "c_tile_col", selected = "auto")
      } else if (identical(p, "v")) {
        # Appearance
        updateNumericInput(session, "v_psize", value = 3)
        updateSliderInput(session, "v_alpha", value = 0.85)
        updateSliderInput(session, "dash_lwd", value = 1)
        if (cpick) {
          colourpicker::updateColourInput(session, "v_up", value = BRAND$primary)
          colourpicker::updateColourInput(session, "v_down", value = BRAND$secondary)
          colourpicker::updateColourInput(session, "v_ns", value = "#B0B0B0")
          colourpicker::updateColourInput(session, "dash_col", value = "#8C8C8C")
        }
        # Plot options / selections
        updateRadioButtons(session, "v_colour_by", selected = "sig")
        updateSelectInput(session, "v_annlevel", selected = "LipidClass")
        updateSelectizeInput(session, "v_keep", selected = character(0))
        updateRadioButtons(session, "v_metric", selected = "fdr")
        updateNumericInput(session, "v_fc_cut", value = 2)
        updateNumericInput(session, "v_sig_cut", value = 0.05)
        updateNumericInput(session, "v_nlab", value = 10)
        updateCheckboxInput(session, "v_lines", value = TRUE)
      }
    }, ignoreInit = TRUE)
  }
  for (pfx in c("l", "c", "v", "comp")) register_reset(pfx)

  # --- Live theming -------------------------------------------------------
  # The initial theme is already set by page_sidebar(theme = make_theme()), so
  # we only re-theme when the user actually changes an Appearance control
  # (ignoreInit = TRUE). Wrapped in tryCatch so a theming hiccup never crashes
  # the whole app.
  observeEvent(
    list(input$primary, input$secondary, input$font,
         input$base_size, input$mode),
    {
      tryCatch(
        session$setCurrentTheme(
          make_theme(
            primary   = input$primary   %||% BRAND$primary,
            secondary = input$secondary %||% BRAND$secondary,
            font      = input$font      %||% "Inter",
            base_size = input$base_size %||% 15,
            mode      = input$mode      %||% "light"
          )
        ),
        error = function(e) warning("Theme update skipped: ", conditionMessage(e))
      )
    },
    ignoreInit = TRUE
  )

  # Full restart: reload the app to a clean state (clears data + results).
  observeEvent(input$reset_all, {
    showNotification(tr("Starting over…"), duration = 2, type = "message")
    session$reload()
  })

  observeEvent(input$reset_theme, {
    updateRadioButtons(session, "mode", selected = "light")
    updateSelectInput(session, "font", selected = "Inter")
    updateSliderInput(session, "base_size", value = 15)
    if (has_pkg("colourpicker")) {
      colourpicker::updateColourInput(session, "primary", value = BRAND$primary)
      colourpicker::updateColourInput(session, "secondary", value = BRAND$secondary)
    }
  })

  # --- Data ---------------------------------------------------------------
  raw_data <- reactive({
    if (identical(input$data_source, "example")) {
      # Bundled example ships as a CSV next to app.R (self-contained for deploy).
      return(utils::read.csv("example_data.csv", stringsAsFactors = FALSE,
                             check.names = FALSE))
    }
    if (identical(input$data_source, "example2")) {
      return(utils::read.csv("example_data2.csv", stringsAsFactors = FALSE,
                             check.names = FALSE))
    }
    req(input$file)
    utils::read.csv(input$file$datapath, header = isTRUE(input$header),
                    sep = input$sep, stringsAsFactors = FALSE,
                    check.names = FALSE)
  })

  observeEvent(raw_data(), {
    cols <- names(raw_data())
    guess <- function(cands, pool) {
      hit <- pool[tolower(pool) %in% tolower(cands)]
      if (length(hit)) hit[1] else pool[1]
    }
    updateSelectInput(session, "lipid_col", choices = cols,
                      selected = guess(c("LipidName", "Lipid", "Molecule", "name"), cols))
    updateSelectInput(session, "fc_col", choices = cols,
                      selected = guess(c("logFC", "log2FC", "FC"), cols))
    updateSelectInput(session, "pval_col", choices = c("(none)", cols),
                      selected = guess(c("P.Value", "pvalue", "p"),
                                       c("(none)", cols)))
    # Confidence-rank column: user picks it explicitly, or "(none)".
    has_conf <- "Confidence_rank" %in% cols
    conf_choices <- stats::setNames(
      c("__none__", cols),
      c(tr("(none — analyze all lipids)"), cols))
    updateSelectInput(session, "conf_col", choices = conf_choices,
                      selected = if (has_conf) "Confidence_rank" else "__none__")
  }, ignoreInit = FALSE)

  output$conf_note <- renderUI({
    cc <- input$conf_col %||% "__none__"
    if (identical(cc, "__none__"))
      div(class = "text-muted small",
          tr("No confidence column → all lipids included in chain analysis."))
    else
      div(class = "text-muted small",
          sprintf(tr("Filtering chain analysis by “%s” at rank ≥ %s."),
                  cc, input$min_rank %||% "E"))
  })

  # Apply the confidence-rank choice: rename the chosen column to the name the
  # package expects ("Confidence_rank"), or remove it so all lipids are kept.
  prepared_data <- reactive({
    df <- raw_data()
    cc <- input$conf_col %||% "__none__"
    if (!identical(cc, "__none__") && cc %in% names(df)) {
      df$Confidence_rank <- df[[cc]]
    } else if ("Confidence_rank" %in% names(df)) {
      df$Confidence_rank <- NULL
    }
    df
  })

  output$preview_tbl <- DT::renderDT({
    DT::datatable(head(raw_data(), 50), rownames = FALSE,
                  options = list(scrollX = TRUE, pageLength = 10))
  })

  # Technical summary (only after a run) and input preview (only once data is
  # chosen) — keeps the welcome screen clean until the user engages.
  output$overview_tail <- renderUI({
    res <- safe_result()
    df  <- tryCatch(raw_data(), error = function(e) NULL)
    tagList(
      if (!is.null(res)) tags$details(
        class = "mt-3",
        tags$summary(class = "text-muted", tr("Technical summary (raw print)")),
        verbatimTextOutput("summary_txt")),
      if (!is.null(df) && nrow(df)) tagList(
        h5(class = "mt-3", tr("Input preview")),
        DT::DTOutput("preview_tbl", fill = FALSE))
    )
  })

  # --- Volcano column mapping --------------------------------------------
  guess_col <- function(cands, pool) {
    hit <- pool[tolower(pool) %in% tolower(cands)]
    if (length(hit)) hit[1] else pool[1]
  }
  observeEvent(raw_data(), {
    cols <- names(raw_data())
    updateSelectInput(session, "v_fc", choices = cols,
                      selected = guess_col(c("logFC", "log2FC", "FC"), cols))
    sel <- if (identical(input$v_metric, "raw"))
      guess_col(c("P.Value", "pvalue", "p"), cols)
    else guess_col(c("adj.P.Val", "FDR", "padj", "adj.pval"), cols)
    updateSelectInput(session, "v_sigcol", choices = cols, selected = sel)
  }, ignoreInit = FALSE)

  # Annotate lipids (class + LIPID MAPS + functional categories) for colouring.
  annotated <- reactive({
    df <- prepared_data(); req(input$lipid_col %in% names(df))
    tryCatch(
      easyLSEA::annotate_lipids(df, lipid_col = input$lipid_col,
                                verbose = FALSE),
      error = function(e) {
        showNotification(paste(tr("Annotation:"), conditionMessage(e)),
                         type = "warning")
        df
      }
    )
  })

  # Populate the group filter from the chosen annotation level.
  observeEvent(list(annotated(), input$v_annlevel), {
    lvl <- input$v_annlevel %||% "LipidClass"
    ann <- annotated()
    grp <- if (lvl %in% names(ann)) sort(unique(as.character(ann[[lvl]]))) else character(0)
    updateSelectizeInput(session, "v_keep", choices = grp,
                         selected = intersect(input$v_keep, grp), server = FALSE)
  }, ignoreInit = FALSE)

  observeEvent(input$v_metric, {
    cols <- names(raw_data())
    sel <- if (identical(input$v_metric, "raw"))
      guess_col(c("P.Value", "pvalue", "p"), cols)
    else guess_col(c("adj.P.Val", "FDR", "padj", "adj.pval"), cols)
    updateSelectInput(session, "v_sigcol", selected = sel)
  }, ignoreInit = TRUE)

  volcano_gg <- reactive({
    by_ann <- identical(input$v_colour_by, "annotation")
    df <- if (by_ann) annotated() else raw_data()
    req(df)
    req(input$v_fc %in% names(df), input$v_sigcol %in% names(df))
    y_lab <- if (identical(input$v_metric, "raw"))
      "-log10(p-value)" else "-log10(FDR)"
    lab_col <- if (!is.null(input$lipid_col) &&
                   input$lipid_col %in% names(df))
      input$lipid_col else names(df)[1]
    lvl <- input$v_annlevel %||% "LipidClass"
    lvl_name <- switch(lvl,
                       LipidClass = "Lipid class",
                       LipidCategory_LMAPS = "LIPID MAPS category",
                       LipidCategory = "Functional category", "Group")
    # User enters a linear fold-change (e.g. 2); threshold is log2(FC).
    fc_lin <- input$v_fc_cut %||% 2
    log2fc_cut <- log2(max(fc_lin, 1))
    st <- style_of("v")
    tryCatch(
      build_volcano(
        df, fc_col = input$v_fc, p_col = input$v_sigcol, label_col = lab_col,
        fc_cut = log2fc_cut, sig_cut = input$v_sig_cut %||% 0.05,
        col_up = input$v_up %||% BRAND$primary,
        col_down = input$v_down %||% BRAND$secondary,
        col_ns = input$v_ns %||% "#B0B0B0",
        point_size = input$v_psize %||% 3,
        point_alpha = input$v_alpha %||% 0.85,
        show_lines = isTRUE(input$v_lines),
        n_labels = input$v_nlab %||% 10,
        y_lab = y_lab,
        title = sprintf("Volcano: %s vs %s",
                        input$case_lbl %||% "Case", input$ref_lbl %||% "Reference"),
        primary = input$primary %||% BRAND$primary,
        mode = input$mode %||% "light",
        base_size = st$font, bold = st$bold,
        title_size = st$title, subtitle_size = st$subtitle,
        title_pos = st$titlepos, title_col = st$titlecol,
        label_size = st$label_size, label_bold = st$label_bold,
        show_labels = st$show_labels,
        dash_lwd = input$dash_lwd %||% 1,
        dash_col = input$dash_col %||% "grey55",
        colour_by = input$v_colour_by %||% "sig",
        class_col = if (by_ann) lvl else NULL,
        keep_groups = if (by_ann) input$v_keep else NULL,
        class_name = lvl_name
      ),
      error = function(e) {
        showNotification(conditionMessage(e), type = "warning")
        NULL
      }
    )
  })

  output$v_fc_note <- renderText({
    fc <- input$v_fc_cut %||% 2
    sprintf("→ dashed line at ±%.2f log2FC", log2(max(fc, 1)))
  })

  output$volcano_plot_ui <- plot_box("volcano_plot", "v")
  output$volcano_plot <- renderPlot({
    g <- volcano_gg()
    validate(need(!is.null(g), "Pick numeric fold-change and significance columns."))
    print(g)
  })

  output$dl_volcano <- downloadHandler(
    filename = function()
      sprintf("volcano_%s.%s", format(Sys.time(), "%Y%m%d_%H%M"), ext()),
    content = function(file) {
      g <- volcano_gg()
      validate(need(!is.null(g), "Nothing to save yet."))
      save_plot(file, g, style_of("v"))
    }
  )

  # --- Composition (diversity / abundance) --------------------------------
  observeEvent(raw_data(), {
    cols <- names(raw_data())
    updateSelectInput(
      session, "abund_col", choices = c("(none)", cols),
      selected = guess_col(c("AveExpr", "AvgExpr", "AverageExpr",
                             "AverageExpression", "meanExpr", "abundance",
                             "intensity", "mean_intensity"),
                           c("(none)", cols)))
  }, ignoreInit = FALSE)

  comp_gg <- reactive({
    df <- annotated(); req(df)
    lvl <- input$comp_level %||% "LipidClass"
    req(lvl %in% names(df))
    lvl_name <- switch(lvl,
                       LipidClass = "Lipid class",
                       LipidCategory_LMAPS = "LIPID MAPS category",
                       LipidCategory = "Functional category", "Group")
    ab <- if (identical(input$comp_metric, "abundance") &&
              !identical(input$abund_col, "(none)")) input$abund_col else NULL
    tryCatch(
      build_composition(
        df, level_col = lvl, lipid_col = input$lipid_col %||% "LipidName",
        metric = input$comp_metric %||% "count", abund_col = ab,
        is_log = isTRUE(input$abund_log),
        view = input$abund_view %||% "per_group",
        top_n = as.integer(input$comp_topn %||% 20),
        primary = input$comp_bar_col %||% BRAND$primary, level_name = lvl_name,
        hide_unknown = !isTRUE(input$comp_show_unknown),
        label_gap = input$comp_label_gap %||% 0.3),
      error = function(e) {
        showNotification(paste(tr("Composition:"), conditionMessage(e)),
                         type = "warning")
        NULL
      }
    )
  })
  comp_current <- reactive({
    g <- comp_gg(); req(!is.null(g)); themed(g, style_of("comp"))
  })
  output$comp_plot_ui <- plot_box("comp_plot", "comp")
  output$comp_plot <- renderPlot({
    validate(need(!is.null(comp_gg()),
                  "Pick a valid abundance column (or use species count)."))
    print(comp_current())
  })
  output$dl_comp <- downloadHandler(
    filename = function()
      sprintf("composition_%s.%s", input$comp_metric %||% "count", ext()),
    content = function(file) {
      validate(need(!is.null(comp_gg()), "Nothing to save yet."))
      save_plot(file, comp_current(), style_of("comp"))
    }
  )

  # --- Annotation tables --------------------------------------------------
  chains_parsed <- reactive({
    ann <- annotated(); req(input$lipid_col %in% names(ann))
    validate(need("LipidClass" %in% names(ann),
                  "Annotation did not produce a LipidClass column."))
    tryCatch(
      easyLSEA::parse_lipid_chains(
        ann, lipid_col = input$lipid_col, class_col = "LipidClass",
        rank_col = if ("Confidence_rank" %in% names(ann))
          "Confidence_rank" else NULL),
      error = function(e) {
        showNotification(paste(tr("Chain parsing:"), conditionMessage(e)),
                         type = "warning")
        NULL
      }
    )
  })

  # Unified table = annotation + acyl-chain fields (one row per chain).
  # Falls back to the per-lipid annotation if chain parsing is unavailable.
  unified_tbl <- reactive({
    ch <- chains_parsed()
    if (!is.null(ch) && !is.null(ch$parsed) && nrow(ch$parsed))
      ch$parsed else annotated()
  })

  output$annot_tbl <- DT::renderDT({
    df <- unified_tbl()
    lc <- input$lipid_col %||% "LipidName"
    # Type coercion so column filters behave sensibly:
    #  numeric-looking text -> numeric (range slider + SearchBuilder operators)
    #  low-cardinality text -> factor  (dropdown filter)
    #  identifiers stay free text.
    for (col in names(df)) {
      v <- df[[col]]
      if (is.character(v)) {
        num <- suppressWarnings(as.numeric(v))
        fully_num <- any(!is.na(num)) && !any(is.na(num) & !is.na(v))
        if (fully_num) df[[col]] <- num
        else if (!identical(col, lc) && length(unique(v)) <= 60)
          df[[col]] <- as.factor(v)
      }
    }
    num_cols <- names(df)[vapply(df, is.numeric, logical(1))]
    # Integer-valued columns (carbon counts, double bonds, sn positions, counts)
    # get no decimals; genuinely continuous columns keep 4 significant digits.
    is_int_col <- function(v) {
      v <- v[!is.na(v)]
      length(v) > 0 && all(v == round(v))
    }
    int_cols <- num_cols[vapply(df[num_cols], is_int_col, logical(1))]
    flt_cols <- setdiff(num_cols, int_cols)
    num_idx <- match(num_cols, names(df)) - 1L   # 0-based, rownames = FALSE
    # Hide the low-value per-column filter box on numeric columns (they only do
    # text matching); numeric filtering is done with SearchBuilder instead.
    hide_num_js <- DT::JS(paste0(
      "function(settings, json) {",
      "  var num = [", paste(num_idx, collapse = ","), "];",
      "  var w = $(settings.nTableWrapper);",
      "  var sh = w.find('.dataTables_scrollHead');",
      "  var scope = sh.length ? sh : w;",
      "  var frow = scope.find('thead tr').filter(function(){",
      "    return $(this).find('input,select').length > 0; }).last();",
      "  num.forEach(function(i){",
      "    frow.children().eq(i).find('input,select').css('visibility','hidden');",
      "  });",
      "}"))
    dt <- DT::datatable(
      df, rownames = FALSE,
      filter = list(position = "top", plain = TRUE),
      extensions = c("Buttons", "SearchBuilder"),
      options = list(
        scrollX = TRUE, scrollY = "55vh", scrollCollapse = TRUE,
        pageLength = 25,
        dom = "QBlfrtip",
        buttons = list(list(extend = "colvis", text = "Show/hide columns")),
        searchBuilder = TRUE,
        columnDefs = list(list(className = "dt-center", targets = num_idx)),
        initComplete = hide_num_js
      )
    )
    if (length(int_cols)) dt <- DT::formatRound(dt, columns = int_cols, digits = 0)
    if (length(flt_cols)) dt <- DT::formatSignif(dt, columns = flt_cols, digits = 4)
    dt
  })

  output$dl_unified <- downloadHandler(
    filename = function() "easyLSEA_unified_annotation_chains.csv",
    content = function(file)
      utils::write.csv(unified_tbl(), file, row.names = FALSE)
  )

  output$dl_annot <- downloadHandler(
    filename = function() "easyLSEA_lipid_annotation.csv",
    content = function(file)
      utils::write.csv(annotated(), file, row.names = FALSE)
  )

  # --- Run ----------------------------------------------------------------
  result <- eventReactive(input$run, {
    df <- prepared_data()
    validate(need(nrow(df) > 0, "No rows in the input data."))
    validate(need(input$lipid_col %in% names(df), "Pick a lipid name column."))
    validate(need(input$fc_col %in% names(df), "Pick a fold-change column."))

    pval <- if (identical(input$pval_col, "(none)")) NULL else input$pval_col
    labels <- if (length(input$bubble_label)) input$bubble_label else "FDR"

    withProgress(message = "Running easyLSEA...", value = 0.4, {
      easyLSEA(
        data        = df,
        lipid_col   = input$lipid_col,
        fc_col      = input$fc_col,
        pval_col    = pval,
        case_lbl    = input$case_lbl,
        ref_lbl     = input$ref_lbl,
        engine      = input$engine,
        annotator   = input$annotator,
        run_chains  = isTRUE(input$run_chains),
        min_rank    = input$min_rank,
        min_n       = as.integer(input$min_n),
        n_perm      = as.integer(input$n_perm),
        fgsea_nperm = as.integer(input$fgsea_nperm),
        plots       = TRUE,
        bubble_label = labels,
        seed        = as.integer(input$seed),
        verbose     = FALSE
      )
    })
  })

  safe_result <- reactive({
    tryCatch(
      result(),
      # Before the Run button is clicked (or during validate()), eventReactive
      # raises a silent stop signal — ignore it, don't show an error toast.
      shiny.silent.error = function(e) NULL,
      error = function(e) {
        showNotification(paste(tr("Analysis error:"), conditionMessage(e)),
                         type = "error", duration = NULL)
        NULL
      }
    )
  })

  # --- Overview -----------------------------------------------------------
  output$status_box <- renderUI({
    if (is.null(safe_result())) {
      # Welcome / what-this-does landing view (shown before the first run).
      div(
        class = "card p-4",
        h4(class = "mb-1", tr("Welcome to easyLSEA")),
        tags$p(class = "text-muted mb-3",
               tr("Biology-aware Lipid Set Enrichment Analysis for lipidomics.")),
        tags$p(tr(paste(
          "easyLSEA takes a differential-abundance table (e.g. a limma result",
          "with log2 fold-changes) and tests whether lipid groups shift",
          "coordinately between two conditions, using two engines — the",
          "Kolmogorov-Smirnov test and fgsea — across three biological levels:",
          "lipid class, LIPID MAPS category and functional category. Beyond",
          "class-level enrichment, it adds what generic tools lack — a",
          "lipid-structure-specific analysis that resolves trends by fatty-acyl",
          "chain length and unsaturation."))),
        tags$p(class = "mb-2 fw-semibold", tr("What you can do here:")),
        tags$ul(
          class = "mb-3",
          tags$li(tr(paste(
            "LSEA results & plots — enrichment per level, with KS/fgsea",
            "convergence, bubble, running-sum and distribution plots."))),
          tags$li(tr(paste(
            "Chain plots — chain-length and unsaturation trends, weighted",
            "by abundance."))),
          tags$li(tr(paste(
            "Volcano — explore your table, colored by significance or by",
            "lipid annotation."))),
          tags$li(tr(paste(
            "Composition — species diversity and relative abundance per",
            "class."))),
          tags$li(tr(paste(
            "Annotation — per-lipid annotation + acyl-chain breakdown,",
            "filterable and downloadable."))),
          tags$li(tr(paste(
            "Overview, Export & Cite — QC metrics, reproducible bundles,",
            "and how to cite.")))),
        tags$p(
          class = "text-muted small mb-3",
          tr(paste(
            "Example 1 and Example 2 are real data, not simulated: two",
            "contrasts from the murine serum lipidomics dataset bundled with",
            "the lipidr package (mice on a normal or high-fat diet, with or",
            "without the bile acid deoxycholic acid). Cite:")),
          " Mohamed A, Molendijk J, Hill MM (2020). ",
          tags$i("lipidr"),
          ": a software tool for data mining and analysis of lipidomics ",
          "datasets. ", tags$i("J Proteome Res"), " 19(7):2890-2897. ",
          tags$a(href = "https://doi.org/10.1021/acs.jproteome.0c00082",
                 target = "_blank", rel = "noopener",
                 "doi:10.1021/acs.jproteome.0c00082")),
        div(class = "alert alert-info mb-2",
            tr(paste(
              "Get started: map your columns on the left (or keep the bundled",
              "example dataset), set your options, and press Run analysis."))),
        tags$p(class = "text-muted small mb-0",
               "Package: ",
               tags$a(href = "https://github.com/DavidGO464/easyLSEA",
                      target = "_blank", rel = "noopener",
                      "github.com/DavidGO464/easyLSEA"),
               " · CRAN: install.packages(\"easyLSEA\")")
      )
    } else {
      div(class = "alert alert-success", tr(paste(
        "Analysis complete. Browse the tabs; download from the Export tab.")))
    }
  })

  output$summary_txt <- renderPrint({
    res <- safe_result(); req(res); print(res)
  })

  # --- QC / reproducibility metrics for the Overview ----------------------
  qc_metrics <- reactive({
    res <- safe_result(); req(res)
    lc <- input$lipid_col %||% "LipidName"
    dat <- tryCatch(res$input$data, error = function(e) NULL)
    total <- if (is.data.frame(dat)) nrow(dat) else NA_integer_
    unknown <- if (is.data.frame(dat) && "LipidClass" %in% names(dat))
      sum(as.character(dat$LipidClass) %in% UNKNOWN_GROUPS) else NA_integer_
    annot <- if (!is.na(total) && !is.na(unknown)) total - unknown else NA_integer_
    cov <- if (!is.na(annot) && !is.na(total) && total > 0)
      round(100 * annot / total, 1) else NA_real_
    parsed <- tryCatch(res$chains$parsed, error = function(e) NULL)
    chain_obs <- if (is.data.frame(parsed)) nrow(parsed) else NA_integer_
    lip_with <- if (is.data.frame(parsed) && lc %in% names(parsed))
      length(unique(parsed[[lc]])) else NA_integer_
    lip_without <- if (!is.na(total) && !is.na(lip_with)) total - lip_with else NA_integer_
    n_class <- if (is.data.frame(parsed) && "LipidClass" %in% names(parsed))
      length(unique(as.character(parsed$LipidClass))) else NA_integer_
    list(total = total, unknown = unknown, annot = annot, cov = cov,
         chain_obs = chain_obs, lip_with = lip_with, lip_without = lip_without,
         n_class = n_class)
  })

  output$overview_report <- renderUI({
    res <- safe_result()
    if (is.null(res)) return(NULL)
    m <- qc_metrics()
    fmt <- function(x) if (is.na(x)) "—" else format(x, big.mark = ",")
    stat <- function(label, value, sub = NULL, warn = FALSE) {
      div(class = "card p-3 h-100",
          div(class = "text-muted small fw-semibold", label),
          div(style = sprintf("font-size:1.7rem;font-weight:800;color:%s",
                              if (warn) "#B54708" else "var(--bs-primary)"),
              value),
          if (!is.null(sub)) div(class = "text-muted small", sub))
    }
    ver <- tryCatch(as.character(utils::packageVersion("easyLSEA")),
                    error = function(e) "?")
    params <- tags$ul(
      class = "mb-0 small",
      tags$li(tags$b(tr("Comparison:")), " ",
              sprintf("%s vs %s", input$case_lbl %||% "Case",
                      input$ref_lbl %||% "Reference")),
      tags$li(tags$b(tr("Engine:")), " ", input$engine %||% "both",
              " | ", tr("Annotator:"), " ", input$annotator %||% "internal"),
      tags$li(tags$b(tr("KS permutations:")), " ", input$n_perm %||% 2000,
              " | ", tr("fgsea permutations:"), " ", input$fgsea_nperm %||% 10000),
      tags$li(tags$b(tr("FDR threshold:")), " ", input$fdr_thresh %||% 0.05,
              " | ", tr("Min set size:"), " ", input$min_n %||% 3,
              " | ", tr("Seed:"), " ", input$seed %||% 42),
      tags$li(tags$b("easyLSEA "), ver, " · R ",
              paste(R.version$major, R.version$minor, sep = "."),
              " · ", format(Sys.Date()))
    )
    tagList(
      layout_columns(
        col_widths = c(3, 3, 3, 3),
        stat(tr("Lipids analyzed"), fmt(m$total)),
        stat(tr("Annotation coverage"),
             if (is.na(m$cov)) "—" else paste0(m$cov, "%"),
             sprintf(tr("%s annotated"), fmt(m$annot))),
        stat(tr("Unknown / Unclassified"), fmt(m$unknown),
             tr("excluded from set interpretation"), warn = TRUE),
        stat(tr("Lipids in chain analysis"), fmt(m$lip_with),
             sprintf(tr("%s classes · %s acyl chains parsed"),
                     fmt(m$n_class), fmt(m$chain_obs)),
             warn = FALSE)
      ),
      div(class = "card p-3 mt-3",
          h6(class = "mb-2", tr("Analysis parameters & reproducibility")),
          params),
      div(class = "mt-3",
          downloadButton("dl_unannot", tr("Unannotated lipids (CSV)"),
                         class = "btn-outline-primary btn-sm"),
          downloadButton("dl_unparsed",
                         sprintf(tr("Not chain-analyzed (%s) (CSV)"),
                                 fmt(m$lip_without)),
                         class = "btn-outline-primary btn-sm ms-2"),
          downloadButton("dl_parse_log", tr("Full parsing log (CSV)"),
                         class = "btn-outline-primary btn-sm ms-2"),
          div(class = "text-muted small mt-1",
              tr("“Not chain-analyzed” = lipids with no parsed acyl chain (excluded class or low confidence). The full parsing log adds the status/reason per lipid — useful QC for reviewers."))),
      {
        sm <- tryCatch(res$chains$summary, error = function(e) NULL)
        status_ui <- if (is.data.frame(sm) && "status" %in% names(sm)) {
          cnt <- sort(table(as.character(sm$status)), decreasing = TRUE)
          tags$ul(class = "small mb-2",
            lapply(names(cnt), function(s)
              tags$li(tags$b(s), ": ", as.integer(cnt[[s]]), " ", tr("lipids"))))
        } else {
          tags$p(class = "text-muted small",
                 tr("Run with chain analysis on to see the status breakdown."))
        }
        tags$details(
          class = "mt-3",
          tags$summary(class = "text-muted",
                       tr("Why aren't all lipids chain-analyzed?")),
          div(class = "card p-3 mt-2",
            div(class = "alert alert-info small py-2",
                tags$b(tr("These exclusions apply only to the chain analysis.")),
                " ",
                tr("The LSEA enrichment was run on all annotated lipids — chain length/unsaturation is a class-specific sub-analysis that, by design, only applies to lipids with resolved acyl chains. Nothing is dropped from the enrichment.")),
            h6(class = "mb-2", tr("Package status (per lipid)")),
            status_ui,
            h6(class = "mb-2 mt-2", tr("Common reasons")),
            tags$ul(
              class = "small mb-0",
              tags$li(tags$b(tr("Sum-composition notation")),
                      tr(" (e.g. “SM 33:1;3O”) — the individual acyl chains aren't resolved, so none can be extracted.")),
              tags$li(tags$b(tr("Class not routed for chain analysis")),
                      tr(" — e.g. PE-Cer, FAHFA, LNAPE, MGDG/DGDG, SHexCer, MG, and ether PC/PS/PG (O-).")),
              tags$li(tags$b(tr("Trivial / common names")),
                      tr(" — e.g. “16-Hydroxyhexadecanoic acid”, prostaglandins — no XX:Y shorthand to parse (a Shorthand column can recover some).")),
              tags$li(tags$b(tr("Non-acyl species")),
                      tr(" — bile acids, sterol sulfates, sugars — no acyl chains to analyse."))))
        )
      }
    )
  })

  output$dl_unannot <- downloadHandler(
    filename = function() "easyLSEA_unannotated_lipids.csv",
    content = function(file) {
      res <- safe_result(); validate(need(!is.null(res), "Run first."))
      dat <- res$input$data
      un <- if (is.data.frame(dat) && "LipidClass" %in% names(dat))
        dat[as.character(dat$LipidClass) %in% UNKNOWN_GROUPS, , drop = FALSE]
      else dat[0, , drop = FALSE]
      utils::write.csv(un, file, row.names = FALSE)
    }
  )

  output$dl_unparsed <- downloadHandler(
    filename = function() "easyLSEA_lipids_not_chain_analyzed.csv",
    content = function(file) {
      res <- safe_result(); validate(need(!is.null(res), "Run first."))
      dat <- res$input$data
      parsed <- tryCatch(res$chains$parsed, error = function(e) NULL)
      lc <- input$lipid_col %||% "LipidName"
      not <- if (is.data.frame(dat) && is.data.frame(parsed) &&
                 lc %in% names(dat) && lc %in% names(parsed))
        dat[!(as.character(dat[[lc]]) %in%
                unique(as.character(parsed[[lc]]))), , drop = FALSE]
      else if (is.data.frame(dat)) dat[0, , drop = FALSE] else data.frame()
      utils::write.csv(not, file, row.names = FALSE)
    }
  )

  output$dl_parse_log <- downloadHandler(
    filename = function() "easyLSEA_chain_parsing_log.csv",
    content = function(file) {
      res <- safe_result(); validate(need(!is.null(res), "Run first."))
      sm <- tryCatch(res$chains$summary, error = function(e) NULL)
      validate(need(is.data.frame(sm), "No chain parsing log available."))
      utils::write.csv(sm, file, row.names = FALSE)
    }
  )

  # --- Results ------------------------------------------------------------
  output$results_tbl <- DT::renderDT({
    res <- safe_result(); req(res)
    if (identical(input$res_which, "combined")) {
      tbl <- res$lsea$combined
      if (is.null(tbl) || !nrow(tbl)) tbl <- res$lsea$results
    } else {
      # Full statistics table for a single engine (KS or fgsea).
      base <- res$lsea$results
      if (is.null(base) || !nrow(base)) base <- res$lsea$combined
      eng <- input$res_engine %||% "ks"
      tbl <- tryCatch({
        # Long format with an engine/method column? filter rows.
        ecol <- names(base)[tolower(names(base)) %in%
                              c("engine", "method", "test")]
        if (length(ecol)) {
          rows <- grepl(eng, tolower(as.character(base[[ecol[1]]])), fixed = TRUE)
          if (any(rows)) base[rows, , drop = FALSE] else base
        } else {
          # Wide format: drop the OTHER engine's columns.
          fgsea_pat <- "NES|fgsea|leadingEdge|log2err"
          ks_pat    <- "KS|DirectionalScore|DS_perm|(^|_)DS($|_)"
          drop <- if (eng == "ks")
            grepl(fgsea_pat, names(base), ignore.case = TRUE)
          else grepl(ks_pat, names(base), ignore.case = TRUE)
          keep <- !drop
          if (sum(keep) >= 3) base[, keep, drop = FALSE] else base
        }
      }, error = function(e) base)
    }
    validate(need(!is.null(tbl) && nrow(tbl) > 0, "No results to show."))
    if (!isTRUE(input$res_show_unknown) && "Group" %in% names(tbl))
      tbl <- tbl[!(as.character(tbl$Group) %in% UNKNOWN_GROUPS), , drop = FALSE]
    validate(need(nrow(tbl) > 0, "All groups were Unknown/Unclassified."))
    num <- names(tbl)[vapply(tbl, is.numeric, logical(1))]
    dt <- DT::datatable(tbl, rownames = FALSE, filter = "top",
                        options = list(scrollX = TRUE, pageLength = 15))
    if (length(num)) dt <- DT::formatRound(dt, columns = num, digits = 4)
    dt
  })

  # --- Plots --------------------------------------------------------------
  all_plots <- reactive({
    res <- safe_result(); req(res)
    collect_ggplots(res$plots)
  })

  lsea_plots <- reactive({
    p <- all_plots()
    # LSEA tab = every enrichment plot (anything that isn't a chain plot)
    p[!grepl("^(tile|trend)", names(p))]
  })

  # Parse plot names like "bubble_ks_01_Class" into (type, level) so the tab
  # offers a two-step choice: annotation level, then plot type.
  lsea_parsed <- reactive({
    nm <- names(lsea_plots())
    m <- regmatches(nm, regexec("^(.*)_(0[0-9]_[A-Za-z]+)$", nm))
    ty <- vapply(m, function(x) if (length(x) == 3) x[2] else NA_character_, "")
    lv <- vapply(m, function(x) if (length(x) == 3) x[3] else NA_character_, "")
    data.frame(name = nm,
               type = ifelse(is.na(ty), nm, ty),
               level = lv, stringsAsFactors = FALSE)
  })
  labelled <- function(vals, map) {
    stats::setNames(vals, ifelse(vals %in% names(map), map[vals], vals))
  }
  observeEvent(lsea_parsed(), {
    lv <- unique(stats::na.omit(lsea_parsed()$level))
    updateSelectInput(
      session, "lsea_level", choices = labelled(lv, LSEA_LEVELS),
      selected = if (isTRUE(input$lsea_level %in% lv)) input$lsea_level
                 else if (length(lv)) lv[1] else NULL)
  })
  observeEvent(list(lsea_parsed(), input$lsea_level), {
    pp <- lsea_parsed()
    ty <- unique(pp$type[pp$level %in% (input$lsea_level %||% "")])
    updateSelectInput(
      session, "lsea_type", choices = labelled(ty, LSEA_TYPES),
      selected = if (isTRUE(input$lsea_type %in% ty)) input$lsea_type
                 else if (length(ty)) ty[1] else NULL)
  })

  lsea_name <- reactive({
    nm <- paste0(input$lsea_type %||% "", "_", input$lsea_level %||% "")
    if (!nm %in% names(lsea_plots()) &&
        (input$lsea_type %||% "") %in% names(lsea_plots()))
      nm <- input$lsea_type      # plot without a level suffix
    nm
  })
  # Show the full convergence scheme (all four categories), plus any extra
  # label the plot happens to use. Absent categories simply match no boxes.
  observeEvent(list(lsea_plots(), input$lsea_type, input$lsea_level), {
    if (!grepl("^dist", input$lsea_type %||% "")) return()
    nm <- lsea_name(); p <- lsea_plots()
    if (!(nm %in% names(p))) return()
    choices <- unique(c(CONV_CANON, conv_values_of(p[[nm]])))
    # "significant only" excludes non-significant sets, so "Neither" makes no sense.
    if (identical(input$lsea_type, "dist_sig"))
      choices <- setdiff(choices, "Neither")
    sel <- intersect(input$conv_keep, choices)
    if (!length(sel)) sel <- choices
    updateCheckboxGroupInput(session, "conv_keep", choices = choices,
                             selected = sel)
  })

  lsea_current <- reactive({
    p <- lsea_plots(); req(lsea_name() %in% names(p))
    g <- p[[lsea_name()]]
    gap <- input$l_label_gap %||% 0.15
    if (grepl("^dist", input$lsea_type %||% "")) {
      # Distribution: convergence + hide-unknown both act on the x-scale, so a
      # removed category loses its box AND its axis tick.
      keep_x <- dist_keep_x(g, input$conv_keep,
                            !isTRUE(input$lsea_show_unknown))
      if (!is.null(keep_x))
        g <- g + ggplot2::scale_x_discrete(limits = keep_x)
      g <- themed(g, style_of("l"), recenter = TRUE)
      # Push stat labels up, away from the boxes, by the chosen distance, then
      # grow the y-axis so they never spill outside the panel.
      if (gap > 0) g <- fit_label_headroom(nudge_labels(g, dy = gap))
    } else {
      g <- themed(g, style_of("l"))
      if (!isTRUE(input$lsea_show_unknown)) g <- drop_groups(g, UNKNOWN_GROUPS)
      # Bubble plots: push the stat labels to the right of the bubble.
      if (grepl("^bubble", input$lsea_type %||% ""))
        g <- nudge_labels(g, dx = gap, left_align = TRUE)
    }
    g
  })
  output$lsea_plot_ui <- plot_box("lsea_plot", "l")
  output$lsea_plot <- renderPlot({ print(lsea_current()) })
  output$dl_lsea <- downloadHandler(
    filename = function()
      paste0(if (nzchar(lsea_name())) lsea_name() else "lsea_plot", ".", ext()),
    content = function(file) save_plot(file, lsea_current(), style_of("l"))
  )

  # Regenerate chain plots live from the parsed chains, so smoothing / ribbon /
  # points / trend-test choices apply without re-running the whole pipeline.
  chain_plots <- reactive({
    res <- safe_result(); req(res)
    ch <- res$chains
    validate(need(!is.null(ch),
                  "Chain analysis is off — enable it in the sidebar and re-run."))
    tryCatch(
      collect_ggplots(easyLSEA::plot_chains(
        ch,
        case_lbl      = input$case_lbl %||% "Case",
        ref_lbl       = input$ref_lbl %||% "Reference",
        fdr_thresh    = input$fdr_thresh %||% 0.05,
        smooth_method = input$c_smooth %||% "loess",
        smooth_span   = input$c_span %||% 0.75,
        smooth_se     = if (is.null(input$c_se)) TRUE else isTRUE(input$c_se),
        show_points   = if (is.null(input$c_points)) TRUE else isTRUE(input$c_points),
        tile_label    = input$c_tilelabel %||% "both",
        trend_test    = input$c_trend %||% "spearman"
      )),
      error = function(e) {
        showNotification(paste(tr("Chain plots:"), conditionMessage(e)),
                         type = "warning")
        list()
      }
    )
  })

  # Populate the class dropdown for the chosen analysis type.
  observeEvent(list(chain_plots(), input$chain_type), {
    nm <- names(chain_plots())
    pref <- paste0(input$chain_type %||% "tile", "_")
    cls <- sub(paste0("^", pref), "", nm[startsWith(nm, pref)])
    updateSelectInput(
      session, "chain_class", choices = cls,
      selected = if (!is.null(input$chain_class) && input$chain_class %in% cls)
        input$chain_class else if (length(cls)) cls[1] else NULL)
  }, ignoreInit = FALSE)

  chain_current <- reactive({
    p <- chain_plots()
    validate(need(length(p) > 0,
                  "No chain plots for these settings (too few chains?)."))
    nm <- paste0(input$chain_type %||% "tile", "_", input$chain_class %||% "")
    req(nm %in% names(p))
    tiles_mode <- if (identical(input$chain_type, "tile"))
      input$c_tile_col %||% "auto" else NULL
    themed(p[[nm]], style_of("c"), tiles_mode = tiles_mode)
  })
  output$chain_plot_ui <- plot_box("chain_plot", "c")
  output$chain_plot <- renderPlot({ print(chain_current()) })
  output$dl_chain <- downloadHandler(
    filename = function()
      paste0(input$chain_type %||% "chain", "_",
             input$chain_class %||% "plot", ".", ext()),
    content = function(file) save_plot(file, chain_current(), style_of("c"))
  )

  # --- Export -------------------------------------------------------------
  output$export_notes <- renderUI({
    msgs <- character(0)
    if ("excel" %in% input$export_fmt && !has_pkg("openxlsx"))
      msgs <- c(msgs, "Excel export needs the 'openxlsx' package.")
    if ("html" %in% input$export_fmt &&
        !(has_pkg("rmarkdown") && has_pkg("knitr")))
      msgs <- c(msgs, "HTML report needs 'rmarkdown' and 'knitr'.")
    if (!length(msgs)) return(NULL)
    div(class = "alert alert-warning small", lapply(msgs, function(m) div(m)))
  })

  output$download_bundle <- downloadHandler(
    filename = function()
      sprintf("easyLSEA_results_%s.zip", format(Sys.time(), "%Y%m%d_%H%M")),
    content = function(file) {
      res <- safe_result()
      validate(need(!is.null(res), "Run the analysis first."))
      fmts <- input$export_fmt
      validate(need(length(fmts) > 0, "Select at least one format."))
      out_dir <- file.path(tempdir(),
                           paste0("easyLSEA_export_", as.integer(Sys.time())))
      dir.create(out_dir, showWarnings = FALSE)
      withProgress(message = "Exporting...", value = 0.5, {
        export_lsea(res, dir = out_dir, format = fmts,
                    overwrite = TRUE, verbose = FALSE)
      })
      wd <- setwd(out_dir); on.exit(setwd(wd), add = TRUE)
      utils::zip(zipfile = file, files = list.files(out_dir, recursive = TRUE))
    },
    contentType = "application/zip"
  )
}

shinyApp(ui, server)
