# R/reporting.R
# Methods text, figure legends and a standalone reproduction script, all
# generated from the parameters stored in an easyLSEA_result.

.rank_desc <- function(m, lang) {
  en <- c(t = "the limma moderated t-statistic",
          signed_logp = "sign(log2FC) x -log10(P)",
          pi = "the pi-value, log2FC x -log10(P) (Xiao et al. 2014)",
          logFC = "log2 fold change")
  es <- c(t = "el estad\u00edstico t moderado de limma",
          signed_logp = "signo(log2FC) x -log10(P)",
          pi = "el valor pi, log2FC x -log10(P) (Xiao et al. 2014)",
          logFC = "el log2 fold change")
  (if (lang == "es") es else en)[[m]]
}

.lvl_desc <- function(lv, lang) {
  en <- c(LipidClass = "lipid class", LipidCategory_LMAPS = "LIPID MAPS category",
          LipidCategory_functional = "functional category")
  es <- c(LipidClass = "clase lip\u00eddica", LipidCategory_LMAPS = "categor\u00eda LIPID MAPS",
          LipidCategory_functional = "categor\u00eda funcional")
  d <- if (lang == "es") es else en
  ifelse(lv %in% names(d), d[lv], lv)
}

.and <- function(x, lang) {
  x <- as.character(x)
  if (length(x) <= 1L) return(x)
  paste(paste(x[-length(x)], collapse = ", "), if (lang == "es") "y" else "and", x[length(x)])
}

#' Ready-to-paste Methods paragraph
#'
#' Writes a Methods paragraph from the parameters, QC counts and package
#' versions stored in an \code{easyLSEA_result}, including the assumptions
#' of the tests used and the references to cite.
#'
#' @param result An \code{easyLSEA_result}.
#' @param lang \code{"en"} or \code{"es"}.
#' @return A character string (paragraphs separated by blank lines).
#' @examples
#' f <- system.file("extdata", "lipidr_example1.csv", package = "easyLSEA")
#' d <- subset(read.csv(f), Class %in% c("LPC", "LPE", "PG"))
#' res <- easyLSEA(d, lipid_col = "Molecule", engine = "ks",
#'                 n_perm = 100L, run_chains = FALSE, plots = FALSE, verbose = FALSE)
#' cat(methods_text(res))
#' @export
methods_text <- function(result, lang = c("en", "es")) {
  lang <- match.arg(lang)
  stopifnot(inherits(result, "easyLSEA_result"))
  m <- result$meta; p <- m$params; v <- m$versions; k <- result$qc$counts
  lp <- result$lsea$params; es <- lang == "es"
  prim <- lp$primary_engine; eng <- lp$engine
  lv <- .and(.lvl_desc(m$levels_tested, lang), lang)
  skipped <- result$lsea$skipped_levels
  fg_txt <- if (es) "fgsea multinivel preordenado (eps = 0; Korotkevich et al. 2021)" else
    "preranked multilevel fgsea (eps = 0; Korotkevich et al. 2021)"
  ks_txt <- if (es) "una prueba de Kolmogorov-Smirnov de dos muestras sobre el mismo ranking" else
    "a two-sample Kolmogorov-Smirnov test on the same ranking"
  cam_txt <- if (es) "limma camera, que estima la correlaci\u00f3n entre l\u00edpidos dentro de cada conjunto (Wu y Smyth 2012)" else
    "limma camera, which estimates the inter-lipid correlation within each set (Wu & Smyth 2012)"
  engines <- c(if (isTRUE(m$sample_mode)) cam_txt,
               if (eng %in% c("both", "fgsea")) fg_txt,
               if (eng %in% c("both", "ks")) ks_txt)
  prim_name <- c(fgsea = "fgsea", ks = "KS", camera = "camera")[[prim]]

  if (!es) {
    s1 <- sprintf(paste0(
      "Lipid set enrichment analysis was performed with easyLSEA %s (R %s; fgsea %s; limma %s)."),
      v$easyLSEA, sub("^R version ([0-9.]+).*$", "\\1", v$R), v$fgsea %||% "NA", v$limma %||% "NA")
    s0 <- if (isTRUE(m$sample_mode)) sprintf(
      " Differential abundance between %s (n = %d) and %s (n = %d) was estimated with limma (Ritchie et al. 2015)%s.",
      m$case_lbl, m$design$n_case, m$ref_lbl, m$design$n_ref,
      if (length(m$design$covariates)) paste0(", adjusting for ", .and(m$design$covariates, lang)) else "") else ""
    s2 <- sprintf(paste0(
      " Of %d features, %d internal standards%s were removed, %d repeated measurements of the same lipid were collapsed",
      " (keeping the most abundant), and %d features with identical statistics (one peak annotated as isobaric species)",
      " were merged, leaving %d lipids. Lipids were assigned to %s (Fahy et al. 2009; Liebisch et al. 2020)%s."),
      k[["input"]], k[["internal_standard"]],
      if (k[["unannotated"]] > 0) sprintf(" and %d features that could not be assigned to a lipid class", k[["unannotated"]]) else "",
      k[["duplicate_measurement"]], k[["identical_statistics"]], k[["analysed"]], lv,
      if (identical(p$ether, "separate")) "; ether lipids formed separate classes" else "")
    s3 <- sprintf(paste0(
      " Lipids were ranked by %s. Each set with at least %d lipids was compared with all other analysed lipids using %s.",
      " The %s result was pre-specified as primary: P values were adjusted with the Benjamini-Hochberg method within each %s,",
      " and sets with FDR < %g were called significant%s.%s"),
      .rank_desc(lp$rank_metric, lang), lp$min_n, .and(engines, lang), prim_name,
      if (lp$p_adjust_scope == "global") "engine across all levels" else "level and engine",
      lp$fdr_thresh,
      if (length(engines) > 1L) "; the other engines are reported as sensitivity analyses" else "",
      if (nrow(skipped)) sprintf(" The %s level defined the same sets as the %s level and was not tested again.",
                                 .and(.lvl_desc(skipped$Level, lang), lang),
                                 .and(.lvl_desc(skipped$identical_to, lang), lang)) else "")
    s4 <- if (prim != "camera") sprintf(paste0(
      " These are competitive tests that treat lipids as independent; because lipids of the same class are usually",
      " positively correlated, false positives can exceed the nominal rate (Gatti et al. 2010), and the results are",
      " exploratory.%s"),
      if (!is.null(result$lsea$camera_sensitivity)) sprintf(
        " As a sensitivity analysis, limma cameraPR was run on the moderated t-statistics with fixed inter-lipid correlations of %s.",
        .and(lp$camera_sensitivity, lang)) else "") else
      " camera accounts for correlation between lipids of the same set, so its error rate does not rely on independent lipids."
    s5 <- sprintf(" Permutation-based steps used random seed %s.", lp$seed)
    tr <- result$chains$trends
    if (!is.null(tr) && nrow(tr)) s5 <- paste0(s5, sprintf(paste0(
      " Trends of log2 fold change with chain length and with the number of double bonds were tested within each",
      " class by Spearman correlation with a two-sided permutation p-value (%s permutations, seed %s; p = (b + 1)/(B + 1))",
      " in which the chains of one lipid are permuted together, and adjusted by Benjamini-Hochberg across all trend",
      " tests. The fold changes are those of the intact lipid molecules that carry a chain, not concentrations of",
      " the fatty acid."), attr(tr, "n_perm") %||% lp$trend_n_perm, attr(tr, "seed") %||% lp$trend_seed))
    pa <- result$chains$parsed
    n_as <- if (!is.null(pa) && "sn_position" %in% names(pa))
      length(unique(pa[[1L]][pa$sn_position %in% "assumed"])) else 0L
    if (n_as > 0L) s5 <- paste0(s5, sprintf(paste0(
      " For %d lipid(s) written with '_' the sn-position is not stated; the second chain was taken as sn-2,",
      " which is an assumption."), n_as))
  } else {
    s1 <- sprintf("El an\u00e1lisis de enriquecimiento de conjuntos lip\u00eddicos se realiz\u00f3 con easyLSEA %s (R %s; fgsea %s; limma %s).",
                  v$easyLSEA, sub("^R version ([0-9.]+).*$", "\\1", v$R), v$fgsea %||% "NA", v$limma %||% "NA")
    s0 <- if (isTRUE(m$sample_mode)) sprintf(
      " La abundancia diferencial entre %s (n = %d) y %s (n = %d) se estim\u00f3 con limma (Ritchie et al. 2015)%s.",
      m$case_lbl, m$design$n_case, m$ref_lbl, m$design$n_ref,
      if (length(m$design$covariates)) paste0(", ajustando por ", .and(m$design$covariates, lang)) else "") else ""
    s2 <- sprintf(paste0(
      " De %d variables, se eliminaron %d est\u00e1ndares internos%s, se consolidaron %d mediciones repetidas del mismo",
      " l\u00edpido (conservando la m\u00e1s abundante) y se fusionaron %d variables con estad\u00edsticos id\u00e9nticos (un mismo pico",
      " anotado como especies isob\u00e1ricas), quedando %d l\u00edpidos. Los l\u00edpidos se asignaron a %s (Fahy et al. 2009;",
      " Liebisch et al. 2020)%s."),
      k[["input"]], k[["internal_standard"]],
      if (k[["unannotated"]] > 0) sprintf(" y %d variables que no pudieron asignarse a una clase lip\u00eddica", k[["unannotated"]]) else "",
      k[["duplicate_measurement"]], k[["identical_statistics"]], k[["analysed"]], lv,
      if (identical(p$ether, "separate")) "; los l\u00edpidos \u00e9ter formaron clases propias" else "")
    s3 <- sprintf(paste0(
      " Los l\u00edpidos se ordenaron seg\u00fan %s. Cada conjunto con al menos %d l\u00edpidos se compar\u00f3 con todos los dem\u00e1s",
      " l\u00edpidos analizados mediante %s. El resultado de %s se defini\u00f3 a priori como principal: los valores P se",
      " ajustaron con el m\u00e9todo de Benjamini-Hochberg dentro de cada %s y se consideraron significativos los conjuntos",
      " con FDR < %g%s.%s"),
      .rank_desc(lp$rank_metric, lang), lp$min_n, .and(engines, lang), prim_name,
      if (lp$p_adjust_scope == "global") "motor en todos los niveles" else "nivel y motor",
      lp$fdr_thresh,
      if (length(engines) > 1L) "; los dem\u00e1s motores se informan como an\u00e1lisis de sensibilidad" else "",
      if (nrow(skipped)) sprintf(" El nivel %s defini\u00f3 los mismos conjuntos que el nivel %s y no se volvi\u00f3 a evaluar.",
                                 .and(.lvl_desc(skipped$Level, lang), lang),
                                 .and(.lvl_desc(skipped$identical_to, lang), lang)) else "")
    s4 <- if (prim != "camera") sprintf(paste0(
      " Son pruebas competitivas que tratan a los l\u00edpidos como independientes; como los l\u00edpidos de una misma clase",
      " suelen estar correlacionados positivamente, los falsos positivos pueden superar la tasa nominal (Gatti et al. 2010),",
      " por lo que los resultados son exploratorios.%s"),
      if (!is.null(result$lsea$camera_sensitivity)) sprintf(
        " Como an\u00e1lisis de sensibilidad, se aplic\u00f3 limma cameraPR a los estad\u00edsticos t moderados con correlaciones fijas entre l\u00edpidos de %s.",
        .and(lp$camera_sensitivity, lang)) else "") else
      " camera tiene en cuenta la correlaci\u00f3n entre l\u00edpidos del mismo conjunto, por lo que su tasa de error no depende de que los l\u00edpidos sean independientes."
    s5 <- sprintf(" Los pasos basados en permutaciones usaron la semilla aleatoria %s.", lp$seed)
    tr <- result$chains$trends
    if (!is.null(tr) && nrow(tr)) s5 <- paste0(s5, sprintf(paste0(
      " Las tendencias del log2 del cambio con la longitud de cadena y con el n\u00famero de dobles enlaces se evaluaron",
      " dentro de cada clase mediante la correlaci\u00f3n de Spearman con un valor p bilateral por permutaci\u00f3n",
      " (%s permutaciones, semilla %s; p = (b + 1)/(B + 1)), en la que las cadenas de un mismo l\u00edpido se permutan",
      " juntas, y se ajustaron por Benjamini-Hochberg sobre todas las pruebas de tendencia. Los cambios corresponden",
      " a las mol\u00e9culas lip\u00eddicas intactas que contienen la cadena, no a concentraciones del \u00e1cido graso."),
      attr(tr, "n_perm") %||% lp$trend_n_perm, attr(tr, "seed") %||% lp$trend_seed))
    pa <- result$chains$parsed
    n_as <- if (!is.null(pa) && "sn_position" %in% names(pa))
      length(unique(pa[[1L]][pa$sn_position %in% "assumed"])) else 0L
    if (n_as > 0L) s5 <- paste0(s5, sprintf(paste0(
      " En %d l\u00edpido(s) escritos con '_' la posici\u00f3n sn no est\u00e1 indicada; se tom\u00f3 la segunda cadena",
      " como sn-2, lo cual es un supuesto."), n_as))
  }
  refs <- c(
    "Fahy E, et al. (2009) J Lipid Res 50:S9-S14. doi:10.1194/jlr.R800095-JLR200",
    "Liebisch G, et al. (2020) J Lipid Res 61:1539-1555. doi:10.1194/jlr.S120001025",
    if (eng != "ks") "Korotkevich G, et al. (2021) bioRxiv. doi:10.1101/060012",
    "Subramanian A, et al. (2005) PNAS 102:15545-15550. doi:10.1073/pnas.0506580102",
    if (isTRUE(m$sample_mode)) "Ritchie ME, et al. (2015) Nucleic Acids Res 43:e47. doi:10.1093/nar/gkv007",
    if (isTRUE(m$sample_mode) || !is.null(result$lsea$camera_sensitivity))
      "Wu D, Smyth GK (2012) Nucleic Acids Res 40:e133. doi:10.1093/nar/gks461",
    if (prim != "camera") "Gatti DM, et al. (2010) BMC Genomics 11:574. doi:10.1186/1471-2164-11-574",
    "Benjamini Y, Hochberg Y (1995) J R Stat Soc B 57:289-300. doi:10.1111/j.2517-6161.1995.tb02031.x",
    if (lp$rank_metric == "pi") "Xiao Y, et al. (2014) Bioinformatics 30:801-807. doi:10.1093/bioinformatics/btr671")
  paste0(s1, s0, s2, s3, s4, s5, "\n\n", if (es) "Referencias:\n" else "References:\n",
         paste0("- ", refs, collapse = "\n"))
}

#' Figure legend for an easyLSEA plot
#'
#' @param result An \code{easyLSEA_result}.
#' @param plot Name of a plot in \code{result$plots}: an enrichment plot
#'   (\code{"bubble_01_Class"}, \code{"dist_01_Class"}, ...), a chain plot
#'   (\code{"tile_Cer"}, \code{"trend_length_species_PC"}, ...) or
#'   \code{"structure_sets"}.
#' @param lang \code{"en"} or \code{"es"}.
#' @return A character string.
#' @export
figure_legend <- function(result, plot, lang = c("en", "es")) {
  lang <- match.arg(lang); es <- lang == "es"
  m <- result$meta; lp <- result$lsea$params; k <- result$qc$counts
  lvl <- if (grepl("01_Class", plot)) "LipidClass" else if (grepl("02_LMAPS", plot))
    "LipidCategory_LMAPS" else if (grepl("03_Functional", plot)) "LipidCategory_functional" else NA
  lv <- if (is.na(lvl)) "" else .lvl_desc(lvl, lang)
  cmp <- paste0(m$case_lbl, if (es) " frente a " else " vs ", m$ref_lbl)
  type <- sub("_(0[1-3]_.*|[^_]*)$", "", plot)
  fdr <- sprintf("FDR < %g (Benjamini-Hochberg)", lp$fdr_thresh)
  n <- sprintf(if (es) "%d l\u00edpidos analizados" else "%d lipids analysed", k[["analysed"]])
  cls <- sub("^(tile|trend_length|trend_unsat)_(species_)?", "", plot)
  sp <- grepl("^(tile|trend_length|trend_unsat)_species_", plot)
  lev <- if (sp) (if (es) "composici\u00f3n total (carbonos y dobles enlaces totales)" else
    "sum composition (total carbons and double bonds)") else
    (if (es) "la cadena analizada seg\u00fan la estructura de la clase" else
      "the chain analysed for that class (structure-aware)")
  if (grepl("^tile_", plot)) return(if (es) sprintf(
    "%s: longitud de cadena (y) frente a n\u00famero de dobles enlaces (x), %s; %s. Color: log2FC medio sobre las apariciones de la cadena en la celda. Texto: n\u00famero de l\u00edpidos, cada uno contado una vez, y, entre par\u00e9ntesis con *, los significativos (valor p ajustado < %g).",
    cls, cmp, lev, lp$fdr_thresh) else sprintf(
    "%s: chain length (y) by number of double bonds (x), %s; %s. Colour: mean log2FC over the chain appearances in the cell. Text: number of lipids, each counted once, and, in parentheses with *, those significant (adjusted p < %g).",
    cls, cmp, lev, lp$fdr_thresh))
  if (grepl("^trend_(length|unsat)_", plot)) {
    ax <- if (grepl("^trend_length", plot)) (if (es) "la longitud de cadena" else "chain length") else
      (if (es) "el n\u00famero de dobles enlaces" else "the number of double bonds")
    return(if (es) sprintf(
      "%s: log2FC frente a %s, %s; %s. Cada punto es una cadena de un l\u00edpido, en el log2FC de ese l\u00edpido intacto, coloreada seg\u00fan la significancia del l\u00edpido (valor p ajustado < %g). La curva es un resumen descriptivo. Rho de Spearman con valor p por permutaci\u00f3n a nivel de l\u00edpido y FDR de Benjamini-Hochberg sobre todas las pruebas de tendencia. An\u00e1lisis exploratorio: supone l\u00edpidos independientes.",
      cls, ax, cmp, lev, lp$fdr_thresh) else sprintf(
      "%s: log2FC against %s, %s; %s. Each point is a chain of a lipid, at the log2FC of that intact lipid, coloured by the lipid's significance (adjusted p < %g). The curve is a descriptive summary. Spearman's rho with a lipid-level permutation p-value and Benjamini-Hochberg FDR across all trend tests. Exploratory analysis: assumes independent lipids.",
      cls, ax, cmp, lev, lp$fdr_thresh))
  }
  if (identical(plot, "structure_sets")) return(if (es) sprintf(
    "Conjuntos definidos por estructura, %s. Cada conjunto se compara con todos los dem\u00e1s l\u00edpidos elegibles de su grupo (n del conjunto frente a n de los dem\u00e1s). Eje x: efecto (%s). Puntos rellenos: FDR < %g (Benjamini-Hochberg sobre todos los conjuntos definidos por estructura); vac\u00edos: no significativos.%s",
    cmp, lp$primary_engine, lp$fdr_thresh, if (lp$primary_engine != "camera") " An\u00e1lisis exploratorio: supone l\u00edpidos independientes." else "") else sprintf(
    "Structure-defined lipid sets, %s. Each set is compared with all the other eligible lipids of its parent group (n in the set versus n of the others). x-axis: effect (%s). Filled points: FDR < %g (Benjamini-Hochberg across all structure-defined sets); open points: not significant.%s",
    cmp, lp$primary_engine, lp$fdr_thresh, if (lp$primary_engine != "camera") " Exploratory analysis: assumes independent lipids." else ""))
  txt <- switch(sub("^(bubble_combined|bubble_ks|bubble_fgsea|bubble|barplot|dist_sig|dist|running_sum).*$", "\\1", type),
    bubble = if (es) sprintf("Enriquecimiento de conjuntos lip\u00eddicos por %s, %s (%s). Cada punto es un conjunto; el tama\u00f1o indica el n\u00famero de l\u00edpidos y el eje x el efecto (%s). Puntos rellenos: %s en el motor principal (%s); vac\u00edos: no significativos.", lv, cmp, n, lp$primary_engine, fdr, lp$primary_engine) else
      sprintf("Lipid set enrichment by %s, %s (%s). Each point is a set; size shows the number of lipids and the x-axis the effect (%s). Filled points: %s in the primary engine (%s); open points: not significant.", lv, cmp, n, lp$primary_engine, fdr, lp$primary_engine),
    bubble_ks = if (es) sprintf("Prueba de Kolmogorov-Smirnov por %s, %s. Eje x: g de Hedges del log2FC del conjunto frente a los dem\u00e1s l\u00edpidos. Rellenos: %s en KS.", lv, cmp, fdr) else
      sprintf("Kolmogorov-Smirnov test by %s, %s. x-axis: Hedges' g of the set's log2FC versus all other lipids. Filled: KS %s.", lv, cmp, fdr),
    bubble_fgsea = if (es) sprintf("fgsea por %s, %s. Eje x: puntuaci\u00f3n de enriquecimiento normalizada (NES). Rellenos: %s en fgsea.", lv, cmp, fdr) else
      sprintf("fgsea by %s, %s. x-axis: normalized enrichment score (NES). Filled: fgsea %s.", lv, cmp, fdr),
    bubble_combined = if (es) sprintf("Concordancia entre KS y fgsea por %s, %s. La forma indica en qu\u00e9 prueba el conjunto tiene %s; la significancia del resultado la decide el motor principal (%s).", lv, cmp, fdr, lp$primary_engine) else
      sprintf("Concordance of KS and fgsea by %s, %s. Shape shows in which test each set has %s; the result's significance is decided by the primary engine (%s).", lv, cmp, fdr, lp$primary_engine),
    barplot = if (es) sprintf("Efecto de cada conjunto por %s, %s, seg\u00fan el motor principal (%s). Color: direcci\u00f3n de los conjuntos con %s; gris: no significativos.", lv, cmp, lp$primary_engine, fdr) else
      sprintf("Effect of each set by %s, %s, from the primary engine (%s). Colour: direction of sets with %s; grey: not significant.", lv, cmp, lp$primary_engine, fdr),
    dist = , dist_sig = if (es) sprintf("Distribuci\u00f3n del log2FC de cada l\u00edpido por %s, %s. Cajas ordenadas por mediana; borde negro grueso: %s en el motor principal (%s).", lv, cmp, fdr, lp$primary_engine) else
      sprintf("Distribution of each lipid's log2FC by %s, %s. Boxes ordered by median; thick black border: %s in the primary engine (%s).", lv, cmp, fdr, lp$primary_engine),
    running_sum = if (es) sprintf("Puntuaci\u00f3n de enriquecimiento acumulada a lo largo del ranking (%s), %s. Las marcas verticales son los l\u00edpidos del conjunto.", .rank_desc(lp$rank_metric, lang), cmp) else
      sprintf("Running enrichment score along the ranking (%s), %s. Vertical ticks mark the set's lipids.", .rank_desc(lp$rank_metric, lang), cmp),
    if (es) "Leyenda no disponible para este gr\u00e1fico." else "No legend available for this plot.")
  if (lp$primary_engine != "camera" && !grepl("running_sum", plot))
    txt <- paste(txt, if (es) "An\u00e1lisis exploratorio: supone l\u00edpidos independientes." else
      "Exploratory analysis: assumes independent lipids.")
  txt
}

#' Standalone R script that reproduces an analysis
#'
#' Writes a script that reads the input table, checks its SHA-256 against the
#' one stored in the result, re-runs \code{easyLSEA()} with the exact
#' parameters and writes every result table.
#'
#' @param result An \code{easyLSEA_result} from DE-table mode.
#' @param data_path Path of the input table (CSV) as seen by the script.
#' @param file Optional file to write the script to.
#' @return The script as a character vector (invisibly if written to a file).
#' @export
reproduce_script <- function(result, data_path = "input.csv", file = NULL) {
  stopifnot(inherits(result, "easyLSEA_result"))
  p <- result$meta$params
  drop <- c("plots", "verbose", "output", "data", "expr", "samples", "style",
            "primary_engine_used", "rank_metric_used", "sample_mode")
  args <- p[setdiff(names(p), drop)]
  args$primary_engine <- result$meta$primary_engine
  args$group_cols <- result$meta$group_cols
  arg_txt <- vapply(names(args), function(nm)
    paste0("  ", nm, " = ", paste(deparse(args[[nm]], width.cutoff = 500L), collapse = "")),
    character(1L))
  v <- result$meta$versions
  s <- c(
    "# Reproduces an easyLSEA analysis. Generated by easyLSEA::reproduce_script().",
    sprintf("# Original run: %s; easyLSEA %s; fgsea %s; limma %s; %s",
            format(result$meta$date, "%Y-%m-%d %H:%M"), v$easyLSEA, v$fgsea, v$limma, v$R),
    if (isTRUE(result$meta$sample_mode))
      c("# NOTE: this analysis was run in sample mode. A table of differential statistics alone",
        "# does not reproduce it: supply the abundance matrix and the sample sheet as",
        "# easyLSEA(expr = , samples = ) with the same group, id and covariate columns."),
    "library(easyLSEA)",
    sprintf("data <- read.csv(%s, check.names = FALSE)", deparse(data_path)),
    sprintf("expected_sha256 <- %s", deparse(result$meta$input_sha256)),
    "if (requireNamespace('digest', quietly = TRUE) && !is.na(expected_sha256)) {",
    "  txt <- paste(utils::capture.output(utils::write.csv(data, row.names = FALSE)), collapse = '\\n')",
    "  if (!identical(digest::digest(txt, algo = 'sha256', serialize = FALSE), expected_sha256))",
    "    warning('The input differs from the one originally analysed (SHA-256 mismatch).')",
    "}",
    "res <- easyLSEA(",
    "  data = data,",
    paste0(paste(arg_txt, collapse = ",\n"), ","),
    "  plots = FALSE, verbose = TRUE",
    ")",
    "dir.create('reproduced', showWarnings = FALSE)",
    "write.csv(res$lsea$combined, 'reproduced/lsea_combined.csv', row.names = FALSE)",
    "write.csv(res$qc$removed, 'reproduced/qc_removed.csv', row.names = FALSE)",
    "if (!is.null(res$chains)) write.csv(res$chains$summary, 'reproduced/chains_summary.csv', row.names = FALSE)",
    "if (!is.null(res$chains$trends) && nrow(res$chains$trends)) write.csv(res$chains$trends, 'reproduced/chain_trends.csv', row.names = FALSE)",
    "writeLines(methods_text(res), 'reproduced/methods.txt')",
    "print(res)")
  if (!is.null(file)) { writeLines(s, file); return(invisible(s)) }
  s
}
