# easyLSEA 0.3.1

Bug-fix release. On the two example data sets the numbers of 0.3.0 are
reproduced with the default settings: the enrichment, QC, structure-set,
lipid and chain tables are equal, and the trend table is equal in every
column both versions have (it gains a `note` column and attributes).
Results can differ in the situations listed under "Who should run their
analysis again".

## Fixed

* **Chosen columns were not used in the chain analysis.** The chain tables
  always read columns called `logFC`, `adj.P.Val` and `AveExpr`. With
  another fold-change column the trend tests returned nothing, and when a
  `logFC` column also existed they used it silently instead of `fc_col`.
  `parse_lipid_chains()` gains `fc_col`, `adj_pval_col` and `aveexpr_col`;
  `easyLSEA()` passes its own, and the lipid table shows the chosen
  statistics columns (`lipid_table(stat_cols = )`). In
  `compare_chains(fc_col = )` another column is plotted with trend tests
  computed on that column, never with stored ones, and with the
  permutations and seed of the analysis.
* **The choice of columns was lost when an object was passed on.**
  `run_lsea()` and `run_structure_sets()` called on the output of
  `prepare_lipids()` went back to a column called `logFC` (also in 0.3.0),
  which could reverse the direction of a set when the table held two
  effect columns. They, `parse_lipid_chains()`, `structure_features()`,
  `lipid_table()` and `plot_distribution()` now use the columns recorded
  in the prepared object or the result unless a column is given; an
  explicit argument, also `NULL`, always wins, and a plain data.frame
  keeps the defaults. Inside the chain tables the chosen effect is
  `logFC`; `chain_trends()`, `plot_chains()` and `compare_chains()` also
  accept the names the columns had in the data (`fc_col`, `adj_pval_col`).
  A chosen column that does not exist is an error everywhere.
* **Two different trend tests could be taken for one.** A species-level
  test was dropped when it had the same class, axis, number of lipids and
  rounded rho as the molecular-level test, although the ranks, and so the
  hypothesis, could differ. Identity is now decided from the observations.
  See `?chain_trends`; the table gains a `note` column.
* **Trend permutations could not be controlled.** `easyLSEA()` gains
  `trend_n_perm` and `trend_seed` (defaults 2000 and 42, the values 0.3.0
  always used), separate from `n_perm` and `seed`. They are stored in
  `$meta$params`, in the Methods text and in the reproduction script, which
  now also writes the trend table.
* **Effect size and direction without spread.** When the fold changes had
  no spread in the set and in the other lipids, Hedges' g was reported as 0
  with a permutation p of 1 and the direction as "up in case" whatever the
  data. `DirectionalScore` and `DS_perm_pval` are now `NA` there, and
  `Direction_KS` is the sign of the difference in mean log2FC ("no
  difference in mean log2FC" when it is exactly zero). Plots leave such
  sets out and name them in a warning; `plot_structure_sets()` returns
  `NULL` when no set can be drawn.
* **The bar plot could contradict the table.** A set that is significant
  with equal means (the distributions differ, the means do not) was drawn
  as "up in" the reference group (also in 0.3.0). The bars now take the
  direction of the result table and such a set has a label of its own.
* Plots failed with ggplot2 3.5 when no set was significant ("Discrete
  values supplied to continuous scale"; also in 0.3.0), and
  `plot_distribution()` warned about an unknown `linewidth` there.
* **Chain plots said things they did not do.**
  `smooth_weighted = FALSE` did not remove the weights of the curve;
  `tile_weight = "abundance"` was labelled as weighted when no weights
  existed, and a linear `weight` column was labelled `2^weight`; with
  `trend_test = "lm"` the Spearman permutation p-value was printed next to
  the slope as if it belonged to it. Weights are now validated for each
  class and each kind of plot (missing, infinite, negative or zero-sum
  weights give the plain mean for that class only, with one warning that
  names the classes and a matching label; `easyLSEA()` passes that warning
  on), and labels state the mean of each position and the weight of the
  curve fit separately.
* `plot_chains()` now honours `tile_label` in heatmap cells and subtitles.
  Previously all four options displayed the default labels. In `"sig"`
  mode a blank cell label means significance information is unavailable,
  while zero means no lipid met the criterion. The colours and statistical
  results are unchanged.
* `run_structure_sets(verbose = )` made every structure-defined test fail.
  Arguments that the function sets itself (`group_cols`, `lipid_id_col`,
  `camera_sensitivity`) are refused with a clear message.
* Optional column names (`pval_col`, `t_col`, `aveexpr_col`,
  `adj_pval_col`) that the user chose and that are absent, repeated or not
  numeric are now errors; before, they were ignored.
* A failure of the trend tests or of the lipid table is reported as a
  warning instead of giving an empty result.

## Documentation

* Structure-defined sets compare each group with all the other eligible
  lipids of its parent group (plasmalogens against diacyl, lyso and
  alkyl-ether glycerophospholipids together), not with diacyl lipids alone.
* With `_` the order of the chains in the name decides which one is read
  as sn-2 (`PC 20:4_16:0` gives sn-2 = 16:0). `parse_lipid_chains()` now
  gives a message with the number of such lipids, and `print()` shows it.
* Tile colour is the mean over chain appearances; the cell label counts
  each lipid once. Fold changes belong to the intact lipids that carry a
  chain; they are not fatty-acid concentrations.
* The permutation p-value of a trend is a Monte Carlo estimate. For a
  given table and seed it is reproducible, but it depends on the order of
  the lipids in the table; rho, the slope and which tests are reported do
  not. `?chain_trends` says how to check a result near the threshold.

## Who should run their analysis again

* Anyone whose fold-change column is not called `logFC`, or whose table has
  both `logFC` and another fold-change column: chain trends and chain plots.
* Anyone whose adjusted p-value or abundance column has another name:
  significance colouring and abundance-weighted means in chain plots.
* Anyone who called `run_lsea()` or `run_structure_sets()` on the output
  of `prepare_lipids()` with a fold-change column other than `logFC`:
  directions and effect sizes (this was also wrong in 0.3.0).
* Anyone who used `run_structure_sets()` directly with `verbose =`.
* Data sets where a species-level trend had the same rho as the
  molecular-level one by coincidence: the species row now appears, and
  because the FDR family grows, FDR values of other trends can rise
  slightly.
* Data sets with no spread of the fold changes in a set and its background
  (rare): direction and effect size.
* Bar plots of a set that was significant with exactly equal means (rare).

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
