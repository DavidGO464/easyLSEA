# easyLSEA 0.3.0

This release changes results. See "Why results differ from 0.2.1" below.

## Fixes made during review of this release

* `export_lsea(format = "html")` failed when `dir` was a relative path; the
  report now also contains the QC counts, the main figures, the chain trends,
  the structure-defined sets and the Methods text.
* With `class_col`, a lipid whose class cell is empty keeps the built-in
  annotation instead of being dropped as unannotated.
* Sphingoid bases and their phosphates get the same class (`SPB`, `SPBP`)
  with either annotator.
* `figure_legend()` covers chain plots and the structure-set plot.
* Long subtitles and captions are wrapped (`lsea_style(wrap_width = )`);
  the bubble plot legends no longer run past the panel.
* Chain plot titles use one format; shorter y-axis label in
  `compare_chains()`.
* Spanish text prints correctly when the manual is built in a non-UTF-8
  locale.
* Sample mode failed when a level had a single testable set, because
  `limma::camera()` then returns no FDR column; structure-defined sets in
  that situation were dropped without notice. Failed structure tests are
  now listed in `$structure$failed` with a warning.
* Lysophospholipids were labelled `diacyl` in the linkage feature and so
  sat in the reference group of the ether contrasts; they are now
  `lyso (monoacyl)`.
* A set that contains every ranked lipid is not tested (a competitive test
  needs lipids outside the set); before, it stopped the analysis.
* PDF export on macOS without XQuartz wrote no figures (`cairo_pdf()`
  needs XQuartz there); the Quartz PDF device is now used, and `pdf()` as
  a last resort. Chain-plot annotations no longer use the Greek beta.

## New

* `prepare_lipids()`: one logged quality-control step before any test.
  Removes internal standards, collapses repeated measurements, merges
  features with identical statistics, separates ether lipids, and never
  tests unannotated features.
* One **primary engine** decides significance (`primary_engine`,
  `fdr_thresh`). fgsea by default; `limma::camera` in sample mode.
* **Sample mode**: `easyLSEA(expr = , samples = )` runs limma and camera,
  which accounts for correlation between lipids of a set.
* `limma::cameraPR` sensitivity analysis in DE-table mode
  (`$lsea$camera_sensitivity`).
* `rank_metric`: `"t"`, `"signed_logp"`, `"pi"`, `"logFC"`.
* `chain_trends()`: lipid-level permutation tests for chain length and
  unsaturation, at molecular and species (sum composition) level.
* `run_structure_sets()`, `structure_features()`, `plot_structure_sets()`:
  sets defined by linkage, sphingoid base and position-specific chain
  features, tested within their parent group.
* `methods_text()`, `figure_legend()` (English and Spanish) and
  `reproduce_script()`.
* New plots: primary-engine bubble, combined concordance bubble, effect
  barplot, running-sum plot.
* `lsea_style()`: one style (palette, colours, font, size, titles, axis
  labels, legend, theme) accepted by every plot function and by
  `easyLSEA(style = )`. Palettes: default, brand, purple_green, grey.
* User manual in English and Spanish (`vignette("easyLSEA-manual")`,
  `vignette("easyLSEA-manual-es")`): every feature and every output,
  with results computed from the example data.
* `compare_chains()`: chain plots of two or more chosen lipid classes side
  by side, on shared axes and one colour scale (tile, length trend or
  unsaturation trend; molecular or species level).
* `lipid_table()`: structural summary with one row per lipid: class,
  linkage, sphingoid base, sum composition, each fatty acyl chain in its
  own column, double-bond positions when the name gives them, and what the
  chain analysis did with the lipid. Also in `result$lipid_table` and the
  exports.
* `class_col` and `istd_col` to use annotations made upstream.
* Example data: the two lipidr contrasts in `inst/extdata`.

## Changed

* Ether lipids in any notation (`PC(O-34:1)`, `PE(P-38:4)`, `PC 16:0e/18:1`)
  are classed as `PC O`, `PE O`, ...; previously parenthesised forms were
  classed as diacyl. `ether = "merge"` restores pooling.
* Ether PC, PS, PG and PI are analysed at sn-2 like ether PE.
* Sphingoid bases and their phosphates are annotated (`SPB`, `SPBP`).
* KS and fgsea use the same ranking (`ks_stat = "logFC"` restores 0.2.1).
* `DirectionalScore` is Hedges' g; `DS_perm_pval` is (b + 1)/(B + 1).
* Default `min_n` is 5 (was 3).
* A level identical to one already tested is not tested again.
* Result columns: `N_group` -> `Size`; `FDR_LSEA` -> `FDR_KS`;
  `N_leading` -> `Size` and `N_leadingEdge`; `Convergence` ->
  `Concordance` (Both, fgsea only, KS only, Neither); new `P_primary`,
  `FDR_primary`, `Significant`, `Direction`.
* `$meta` stores resolved parameters, versions and the input SHA-256.
* Plots mark significance with filled versus open symbols and use
  colour-blind-safe palettes; PDFs are written with cairo.
* Chain plots colour lipids from the adjusted p-value and `fdr_thresh`;
  tile means are unweighted by default; minimum counts refer to lipids.

## Fixed

* Internal standards and an "Unknown" set were tested and used as
  background.
* Duplicate names were kept although the warning said otherwise.
* Lipids with a 20:0, 30:0 or 40:0 chain were excluded as "lyso".
* `Cer d18:1/C16:0` (C-prefixed acyl chains) could not be parsed.
* The trend test ran on per-position means although the documentation said
  individual lipids.
* `fdr_thresh` in `plot_chains()` only changed the legend.
* `rank_metric = "pi_value"` was sign(log2FC) x -log10(p), not Xiao's
  pi-value; it is now called `"signed_logp"` (old name kept as an alias).
* `annotate_lipid()` did not split chains written with "_"
  (`TG 16:0_18:1_18:2` was read as 16:0).
* Cardiolipin (CL), MLCL and BMP were not recognised by the default
  annotator.
* `print()` pointed to a table that did not exist; the HTML report failed.
* `plot_lsea(which =)` listed plots that were not implemented.

## Why results differ from 0.2.1

On the lipidr example (HighFat_water vs NormalDiet_water): 278 features
become 249 lipids (10 standards, 3 repeated measurements, 16 isobaric
duplicates). PC splits into diacyl PC (not significant) and ether PC
(lower in high fat); PE splits into diacyl PE (lower) and ether PE (not
significant). LPE, "KS only" in 0.2.1, is not significant under the
primary engine. The frozen 0.2.1 outputs are in
`inst/benchmarks/baseline_0.2.1`.
