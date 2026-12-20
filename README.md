# easyLSEA

<img src="man/figures/logo.png" align="right" height="126" alt="easyLSEA logo" />

<!-- badges: start -->
[![CRAN version](https://www.r-pkg.org/badges/version/easyLSEA)](https://CRAN.R-project.org/package=easyLSEA)
[![R CMD check](https://github.com/DavidGO464/easyLSEA/actions/workflows/R-CMD-check.yaml/badge.svg?branch=master)](https://github.com/DavidGO464/easyLSEA/actions/workflows/R-CMD-check.yaml)
[![License MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/DavidGO464/easyLSEA/blob/master/LICENSE.md)
<!-- badges: end -->

**easyLSEA** is an R package for structure-aware lipid set enrichment
analysis (LSEA). It tests for enrichment of lipid classes and LIPID MAPS
categories. Within each class, it relates log2 fold changes to chain length
and unsaturation. It also compares structural subsets within a parent group.

[**Open the easyLSEA Shiny app**](https://9x7mz1-david-guardamino.shinyapps.io/easyLSEA/)
to explore the example datasets in your browser without installing R.

In the [mouse serum example](#mouse-serum-example), all 29 ceramides had
positive log2 fold changes. **Ceramides with longer N-acyl chains tended
to show smaller increases.**

![Mean log2 fold changes for 29 ceramides and 25 sphingomyelins by N-acyl carbon count and number of double bonds. Among ceramides, the mean is 2.71 at 18:0 and 0.89 at 24:0.](man/figures/README-n-acyl-heatmap.png)

*Each cell shows the mean log2 fold change of intact lipids sharing an
N-acyl chain length and double-bond count. Both panels share a scale centred
at zero (white). Red indicates higher abundance in the high-fat group and
blue indicates lower abundance. Blank cells have no observations.*

[English manual](https://CRAN.R-project.org/package=easyLSEA/vignettes/easyLSEA-manual.html) ·
[Manual en español](https://CRAN.R-project.org/package=easyLSEA/vignettes/easyLSEA-manual-es.html) ·
[Release notes](https://github.com/DavidGO464/easyLSEA/blob/master/NEWS.md) ·
[Report an issue](https://github.com/DavidGO464/easyLSEA/issues)

## Installation

For R 4.1 or later, install easyLSEA from CRAN and the analysis packages from Bioconductor.

```r
install.packages("easyLSEA")
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(c("fgsea", "limma"), update = FALSE, ask = FALSE)
```

**Using custom columns?** Version 0.3.1 fixes a bug that could make chain
trends use `logFC` instead of the selected column.
[Check which analyses to rerun](https://github.com/DavidGO464/easyLSEA/blob/be080ee/NEWS.md#who-should-run-their-analysis-again).

<details>
<summary>Install the GitHub revision used below (0.3.1)</summary>

Replace the first line above with this block.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("DavidGO464/easyLSEA", ref = "be080ee", upgrade = "never")
```

</details>

## Choose your input

| Input | Default primary test |
|---|---|
| [Log2 abundances and sample metadata](#sample-level-analysis) (preferred) | `limma::camera` estimates inter-lipid correlation for each set. |
| [Differential results](#mouse-serum-example) with lipid names and log2 fold changes | Preranked `fgsea` when available, otherwise a two-sample Kolmogorov–Smirnov (KS) test. |

Keep nonsignificant lipids in the input. Each set is compared with the
remaining eligible lipids in its reference group. Specify `primary_engine`
to keep the planned test fixed across installations.

## Mouse serum example

The bundled [lipidr](https://doi.org/10.1021/acs.jproteome.0c00082) table
compares `HighFat_water` with `NormalDiet_water`. Positive log2 fold changes
indicate higher abundance in the high-fat group.

```r
library(easyLSEA)

f <- system.file("extdata", "lipidr_example1.csv", package = "easyLSEA")
d <- read.csv(f)

res <- easyLSEA(
  data = d, lipid_col = "Molecule", fc_col = "logFC",
  case_lbl = "HighFat_water", ref_lbl = "NormalDiet_water",
  primary_engine = "fgsea", rank_metric = "t", seed = 42L
)

res
res$qc$counts
```

<details>
<summary>Reproduce the N-acyl heatmaps above</summary>

Run the mouse serum example first. The two cells for ceramides with
saturated 18:0 and 24:0 N-acyl chains each contain two lipids. Their mean
log2 fold changes are 2.71 and 0.89, respectively.

```r
compare_chains(res, classes = c("Cer", "SM"), type = "tile", tile_label = "n") +
  ggplot2::theme_classic()
```

The example above labels each cell with the number of lipids. To display
the mean log2 fold change in each cell, as in the opening figure, use
the default easyLSEA palette and add the numeric labels with ggplot2.

```r
library(ggplot2)

st <- lsea_style(
  palette = "default",
  title = "High-fat vs normal diet in mouse serum", subtitle = "",
  x_lab = "N-acyl double bonds", y_lab = "N-acyl carbons"
)
tiles <- compare_chains(res, classes = c("Cer", "SM"), type = "tile",
                        tile_label = "none", shared_scales = TRUE, style = st)
names_full <- function(x) {
  x <- sub("^Cer\nN-acyl, ", "Ceramides (", x)
  x <- sub("^SM\nN-acyl, ", "Sphingomyelins (", x)
  paste0(x, ")")
}
heatmap_plot <- tiles +
  facet_wrap(~panel, nrow = 1, labeller = as_labeller(names_full)) +
  geom_tile(fill = NA, colour = "grey75", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f", mean_fc),
                colour = ifelse(abs(mean_fc) > 0.8 * max(abs(mean_fc)), "white", "black")),
            size = 4) +
  scale_colour_identity() +
  scale_x_discrete(expand = expansion(add = 0.5)) +
  scale_y_discrete(expand = expansion(add = 0.5)) +
  guides(fill = guide_colourbar(title = "Mean log2 fold change", barwidth = 15, barheight = 0.7)) +
  theme_classic(base_size = 13) +
  theme(strip.text = element_text(face = "bold", size = 13),
        plot.title = element_text(face = "bold", size = 16),
        axis.text = element_text(colour = "black"),
        legend.position = "bottom", panel.spacing = grid::unit(1.2, "lines"))
heatmap_plot

# Optional export at the size used here
# ggsave("README-n-acyl-heatmap.png", heatmap_plot, width = 10, height = 4.5, dpi = 192, bg = "white")
```

</details>

### Three questions about ceramides

Quality control retained 249 of 278 input rows. These exploratory results
use the original row order, easyLSEA 0.3.1 and fgsea 1.36.2.
NES is the normalised enrichment score.

| Question | Comparison | Result |
|---|---|---|
| Where do ceramides rank? | 29 ceramides vs 220 other lipids | Enriched toward the high-fat end of the ranking (NES = 2.67, adjusted *p* < 0.001) |
| Do changes vary with N-acyl length? | Carbon count vs log2 fold change across 29 ceramides | Spearman ρ = −0.73, adjusted *p* = 0.004 |
| Is a predefined length group enriched? | 11 C14–C20 ceramides vs 18 other ceramides | Adjusted *p* = 0.125 |

The trend uses the full ordering of chain lengths. The subgroup test uses a
cutoff and a separate multiple-testing adjustment. The data support a
trend but provide insufficient evidence for enrichment of the C14–C20 group
at the 5% threshold.

![Ceramide log2 fold changes are positive across all chain lengths and tend to be smaller at greater N-acyl lengths. The sphingomyelin trend is weaker.](man/figures/README-n-acyl-length.png)

*Output from `compare_chains()` in easyLSEA 0.3.1. The points represent individual lipids. The fitted lines are descriptive.*

<details>
<summary>Inspect the three results and plot ceramides alongside sphingomyelins</summary>

```r
subset(res$lsea$combined, Group == "Cer",
       select = c(Size, Direction, NES, FDR_primary))

subset(res$chains$trends, LipidClass == "Cer" & level == "molecular",
       select = c(axis, n_lipids, spearman_rho, FDR))

subset(res$structure$combined, Parent == "Cer",
       select = c(Group, Size, Background_size, FDR_primary))

library(ggplot2)

st <- lsea_style(
  palette = "default", curve = "black", base_size = 13,
  title = "Fold change by N-acyl chain length",
  subtitle = "High-fat vs normal diet in mouse serum",
  x_lab = "N-acyl chain length (carbons)"
)
names_full <- function(x) {
  x <- sub("^Cer\nN-acyl, ", "Ceramides (", x)
  x <- sub("^SM\nN-acyl, ", "Sphingomyelins (", x)
  paste0(x, ")")
}
trend_plot <- compare_chains(res, classes = c("Cer", "SM"),
                             type = "trend_length", style = st) +
  facet_wrap(~panel, nrow = 1, labeller = as_labeller(names_full)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  theme_classic(base_size = 13) +
  theme(strip.text = element_text(face = "bold", size = 13),
        plot.title = element_text(face = "bold", size = 16),
        axis.text = element_text(colour = "black"),
        legend.position = "bottom", panel.spacing = grid::unit(1.2, "lines"))
trend_plot

# Optional export at the size used here
# ggsave("README-n-acyl-length.png", trend_plot, width = 10, height = 4.7, dpi = 192, bg = "white")
```

The fitted lines describe the data. The panels report Spearman correlations
with adjusted permutation *p* values. Point colours refer to individual
lipids.

</details>

## Sample-level analysis

Supply a log2 abundance matrix with lipids in rows and samples in columns.
Match column names to unique sample IDs. Use `covariates` to adjust for
variables such as batch.

<details>
<summary>Run CAMERA on synthetic data with 12 samples and no group effect</summary>

```r
library(easyLSEA)
set.seed(42)
samples <- data.frame(
  id = paste0("S", 1:12),
  Group = rep(c("Control", "Case"), each = 6)
)
acyl <- c("16:0", "18:0", "18:1", "20:0", "22:0", "24:1")
lipids <- c(paste0("PC 16:0/", acyl), paste0("Cer d18:1/", acyl),
            paste0("SM d18:1/", acyl))
x <- matrix(rnorm(length(lipids) * nrow(samples), mean = 15),
            nrow = length(lipids), dimnames = list(lipids, samples$id))

fit <- easyLSEA(
  expr = x, samples = samples, sample_id_col = "id",
  sample_group_col = "Group", case_lbl = "Case", ref_lbl = "Control",
  primary_engine = "camera", plots = FALSE
)
fit$lsea$combined[, c("Group", "Size", "Correlation", "FDR_primary")]
```

</details>

## How lipid names affect the analysis

| Reported name | What easyLSEA uses |
|---|---|
| `PC 16:0/20:4` | The name states 20:4 at sn-2 (`sn_position = "stated"`). |
| `PC 16:0_20:4` | Positions are unknown. The second listed chain, 20:4, is assumed to be sn-2 (`"assumed"`). |
| `PC 20:4_16:0` | Reversing the order changes the assumed sn-2 chain to 16:0. |
| `PC 36:4` | Only the sum composition is available for chain trends. |
| `Cer d18:1/24:1` | The N-acyl chain is 24:1. The sphingoid base d18:1 is recorded separately. |
| `TG 16:0_16:0_18:1` | Three chain observations share one intact lipid's log2 fold change. |

Check your software's [naming convention](https://doi.org/10.1194/jlr.S120001025).
The separator reflects the reported annotation. With `_`, the name alone
cannot establish sn-position.

<details>
<summary>Default chain rules, structural sets and heatmaps</summary>

| Lipid classes | Molecular-level trend analysis |
|---|---|
| PC, PE and ether PC, PE, PS, PG, PI | sn-2 acyl chain |
| SM, Cer, HexCer, GlcCer, Hex2Cer, Hex3Cer | N-acyl chain |
| TG, DG, PS, PG, PA, PI, CL | Each resolved acyl chain |
| LPC, LPE, LPI, LPG, LPA, LPS, CAR, FA, FFA, CE | Single chain |

Species-level trends use the sum composition wherever available.

**Structural sets** compare each subset with other eligible lipids in its
parent group. In all-chain classes, the longest chain sets the length
group and the most unsaturated chain sets the unsaturation group. These
can be different chains. Plasmalogens are compared with all other eligible
glycerophospholipids, including lyso and alkyl ethers. Sphingoid bases
are compared within sphingolipids.

**Heatmaps** use the arithmetic mean of log2 fold changes over chain
occurrences by default. The TG above contributes twice to the 16:0 cell
but counts once in its label. In `plot_chains()`, `tile_weight = "abundance"`
requests abundance weighting. This changes the display only. Fold changes
refer to the intact lipids carrying a chain, so they cannot quantify the
free fatty acid.

</details>

## Check the results

| Inspect | Where to look |
|---|---|
| Exclusions, repeated measurements and possible duplicate annotations | `res$qc$removed`, `res$qc$duplicates`, `res$qc$identical` |
| Lipid structure and the chain chosen for analysis | `res$lipid_table`, `res$chains$summary` |
| Individual chain observations and sum compositions | `res$chains$parsed`, `res$chains$species` |
| Structural tests that failed to run | `res$structure$failed` |
| Parameters and software versions | `res$meta$params`, `res$meta$versions` |

QC removes flagged internal standards and separates ether and diacyl
classes by default. For repeated measurements it keeps the row with the
highest average abundance, or the first row if that column is absent.

**Check potential duplicate annotations.** Matching statistics alone
cannot establish that two rows represent the same peak. Review feature
IDs, *m/z* and retention times for entries in `res$qc$identical`.
Use `collapse_identical = FALSE` to disable this step.

## Statistical interpretation

- **Enrichment.** One primary test determines significance. By default,
  Benjamini–Hochberg (BH) adjustment applies separately to each level and
  engine. Structural sets form a separate BH family across parents.
- **Correlation.** Correlated lipids can inflate false positives for fgsea
  and KS. With moderated *t* statistics and limma, differential tables
  also yield `cameraPR` sensitivity analyses at fixed correlations
  (`res$lsea$camera_sensitivity`).
- **Trends.** Spearman's ρ uses all eligible chain observations. Permutations
  shuffle fold changes between lipids, keeping each lipid's chains together.
  Correlation between distinct lipids remains unmodelled even in sample mode.
  BH adjustment spans distinct trends across classes, axes and levels.
  In `easyLSEA()` 0.3.1, `trend_n_perm` and `trend_seed` default to 2,000
  and 42, independently of `n_perm` and `seed`.

<details>
<summary>What happened in the 0.3.0 simulation?</summary>

Each scenario simulated 200 lipids in 11 classes with six samples per group.
Under the global null, the entries give the **percentage of 500 runs with
at least one significant class** at BH-adjusted *p* < 0.05.

| Within-class correlation | fgsea | KS | CAMERA |
|---|---:|---:|---:|
| 0 | 4.6% | 4.0% | 0.0% |
| 0.2 | 82.6% | 81.8% | 4.2% |
| 0.5 | 99.2% | 99.4% | 5.2% |

Power depended on the signal pattern. With independent lipids and a
two-standard-deviation shift in 6 of 40 PC species, fgsea detected PC in
39.2% of runs and CAMERA in 6.0%. These rates are specific to this design.

[Simulation code](https://github.com/DavidGO464/easyLSEA/blob/d348615/inst/benchmarks/simulation.R) ·
[Summary data](https://github.com/DavidGO464/easyLSEA/blob/d348615/inst/benchmarks/simulation_0.3.0/summary.csv)

</details>

## Reporting and citation

```r
cat(methods_text(res, lang = "en"))
export_lsea(res, dir = "results", format = "csv")
```

Use `lang = "es"` in `methods_text()` and `figure_legend()` for Spanish output.
For differential tables, `reproduce_script()` generates an R script.
Excel export requires **openxlsx**. See the manuals for PDF, PNG and HTML export.

### Cite easyLSEA

Guardamino Ojeda D. *easyLSEA: Structure-Aware Lipid Set Enrichment Analysis*.
R package. [doi:10.32614/CRAN.package.easyLSEA](https://doi.org/10.32614/CRAN.package.easyLSEA).
Report the version used and, for GitHub installations, the commit.

### Data and methods

[Example data preparation](https://github.com/DavidGO464/easyLSEA/blob/d348615/data-raw/lipidr_examples.R) ·
[GSEA](https://doi.org/10.1073/pnas.0506580102) ·
[fgsea](https://doi.org/10.1101/060012) ·
[CAMERA](https://doi.org/10.1093/nar/gks461) ·
[Within-set correlation](https://doi.org/10.1186/1471-2164-11-574)

[MIT license](https://github.com/DavidGO464/easyLSEA/blob/master/LICENSE.md)
