# easyLSEA 

<img src="man/figures/logo.png" align="right" height="138" alt="easyLSEA logo"/>

<!-- badges: start -->
[![R-CMD-check](https://github.com/DavidGO464/easyLSEA/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/DavidGO464/easyLSEA/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
 
 [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20341372.svg)](https://doi.org/10.5281/zenodo.20341372)

 [![GitHub Downloads](https://img.shields.io/github/downloads/DavidGO464/easyLSEA/total?style=flat-square&color=orange)](https://github.com/DavidGO464/easyLSEA/releases)

<!-- badges: end -->

**easyLSEA** is an R package for structure-aware **Lipid Set Enrichment
Analysis (LSEA)** of lipidomics data. It tests lipid sets defined by the
LIPID MAPS hierarchy, and analyses fatty acyl chains at the position that
varies biologically in each lipid class.

---

## What it does

1. **Quality control** (`prepare_lipids()`). Removes internal standards,
   collapses repeated measurements, merges features that are one peak
   annotated twice, separates ether from diacyl lipids, and logs every
   decision.
2. **Lipid set enrichment** (`run_lsea()`). Lipid class and LIPID MAPS
   category, with one pre-specified primary engine: fgsea for a
   differential-analysis table, `limma::camera` when sample-level data are
   supplied. A two-sample KS test is reported as a sensitivity analysis.
3. **Structure-aware chain analysis** (`parse_lipid_chains()`,
   `chain_trends()`, `plot_chains()`).

   | Classes | Chain analysed | Why |
   |---|---|---|
   | PC, PE, ether PC/PE/PS/PG/PI | sn-2 | main site of acyl remodelling; in ether lipids sn-1 is the ether chain |
   | SM, Cer, HexCer, GlcCer, Hex2Cer, Hex3Cer | N-acyl | the sphingoid base is conserved |
   | TG, DG, PS, PG, PA, PI, CL | every acyl chain | no single remodelled position |
   | LPC, LPE, LPI, LPG, LPA, LPS, CAR, FA, CE | the single chain | |

   Trends of log2FC with chain length and unsaturation are tested per class
   with the lipid as the unit. Lipids whose names give only a sum
   composition are analysed at species level.
4. **Structure-defined sets** (`run_structure_sets()`). Linkage (diacyl,
   alkyl ether, plasmalogen), sphingoid base, and the unsaturation and
   length of the analysed chain, each tested within its parent group (for
   example, PC with a polyunsaturated sn-2 chain versus other PC). Each set
   is compared with all the other eligible lipids of its parent group:
   plasmalogens with the diacyl, lyso and alkyl-ether glycerophospholipids
   together, not with the diacyl lipids alone.
5. **Reporting**. `methods_text()` and `figure_legend()` in English and
   Spanish, `reproduce_script()`, and `export_lsea()` (CSV, Excel, PDF, PNG,
   HTML).

## Lipid names and what they allow

Shorthand notation (Liebisch et al. 2020) encodes how much of the structure
was measured. easyLSEA uses it as follows:

| Name | Meaning | Analysis |
|---|---|---|
| `PC 16:0/20:4` | chains and sn-positions known | sn-2 = 20:4 |
| `PC 16:0_20:4` | chains known, sn-positions not | second chain taken as sn-2, flagged `sn_position = "assumed"` in the tables and on the plots, with a message and a count. The order in the name decides: `PC 20:4_16:0` is read as sn-2 = 16:0 |
| `PC 36:4` | sum composition only | species-level analysis only |

Many tools write "_" for chains ordered by convention, and some write "/"
loosely. Check how your software orders chains before interpreting sn-2
results from "_" names.

Other naming rules:

- `PC O-`, `PC(O-…)`, `PC P-`, `PC(P-…)`, `16:0e`, `18:1p` are ether lipids
  and form the classes `PC O`, `PE O`, … (`ether = "merge"` pools them).
- `PC(O-38:2)` and `PC(P-38:1)` are isobaric. If both rows have identical
  statistics they are one peak and are merged into one feature.
- `(d7)`, `-d9`, `13C`, `ISTD` mark internal standards. `d18:1` does not.
- `PE 34:1` and `PE 34:1 NEG` are the same lipid measured twice; the more
  abundant row is kept.

## Installation

```r
install.packages("easyLSEA")                       # CRAN release
# remotes::install_github("DavidGO464/easyLSEA")   # development version
BiocManager::install(c("fgsea", "limma"))          # engines
```

## Quick start

```r
library(easyLSEA)
d <- read.csv(system.file("extdata", "lipidr_example1.csv", package = "easyLSEA"))

res <- easyLSEA(d, lipid_col = "Molecule",
                case_lbl = "HighFat_water", ref_lbl = "NormalDiet_water")
res                         # summary
res$qc$removed              # what was removed, and why
res$lsea$combined           # set results
res$lipid_table             # one row per lipid: class, chains, sum, positions
res$chains$trends           # chain length / unsaturation trends
res$structure$combined      # structure-defined sets
cat(methods_text(res))      # Methods paragraph
export_lsea(res, dir = "results", format = c("csv", "excel", "pdf"))
```

With sample-level data (recommended):

```r
res <- easyLSEA(expr = log2_matrix, samples = sample_sheet,
                sample_group_col = "Group",
                case_lbl = "NASH", ref_lbl = "Control")
```

## The lipid table

`lipid_table()` gives one row per lipid, for reading, filtering and
supplementary tables:

| Lipid | Class | Sum | Chain_1 | Chain_2 | Chain_3 | Chain_roles | Double_bond_positions |
|---|---|---|---|---|---|---|---|
| TG 16:0_18:1(9Z)_18:2(9Z,12Z) | TG | 52:3 | 16:0 | 18:1 | 18:2 | positions not specified | 18:1(9Z); 18:2(9Z,12Z) |
| TG 52:2 | TG | 52:2 | | | | | |
| DG 16:0/18:1 | DG | 34:1 | 16:0 | 18:1 | | sn-1 \| sn-2 | |
| PC O-16:0/20:4 | PC O | 36:4 | 16:0 | 20:4 | | sn-1 (ether) \| sn-2 | |
| Cer d18:1/24:1 | Cer | 42:2 | d18:1 | 24:1 | | sphingoid base \| N-acyl | |

Each chain also has its own numeric columns (`Chain_1_carbons`,
`Chain_1_double_bonds`, ...), so "double bonds in the first, second and
third fatty acid" can be filtered and plotted directly. The table also
reports linkage, sphingoid base, how much structure the name gives,
which chain was analysed and why a lipid was not chain-analysed. The
one-row-per-chain table used for the statistics is `res$chains$parsed`.

## Comparing classes side by side

```r
compare_chains(res, classes = c("Cer", "SM"))                       # two classes
compare_chains(res, classes = c("PC", "PC O", "PE", "PE O", "PI"),  # five classes
               type = "trend_length", level = "species")
```

The classes you name are drawn as panels of one figure, in your order, on
the same axes and one colour scale. `type` is `"tile"` (chain length by
double bonds), `"trend_length"` or `"trend_unsat"`.

## Customizing figures

Every plot function, and `easyLSEA()` itself, takes a `style`:

```r
st <- lsea_style(palette = "brand",          # or "default", "purple_green", "grey"
                 high = "#C0392B",           # override any colour
                 font_family = "Arial", base_size = 12,
                 legend_position = "bottom", grid = FALSE)

res <- easyLSEA(d, lipid_col = "Molecule", style = st)       # all plots
plot_lsea(res$lsea, which = "bubble",                        # one plot, own labels
          style = lsea_style(title = "Lipid classes", x_lab = "NES"),
          publication = TRUE)
plot_chains(res$chains, smooth_method = "lm", show_points = TRUE,
            tile_label = "n", style = st)
```

Plots are ordinary ggplot objects, so `+ ggplot2::theme(...)` also works.

## Statistical notes and limitations

- **Competitive tests.** Each set is compared with the other measured
  lipids. A result depends on which lipids were measured.
- **Independence.** fgsea and KS treat lipids as independent. Lipids of one
  class are usually correlated, and then these tests give too many false
  positives. In our simulation (200 lipids, 11 classes, 6 vs 6 samples, no
  true difference, 500 runs) at least one class was called significant in:

  | Within-class correlation | fgsea | KS | camera |
  |---|---|---|---|
  | 0 | 4.6% | 4.0% | 0.0% |
  | 0.2 | 82.6% | 81.8% | 4.2% |
  | 0.5 | 99.2% | 99.4% | 5.2% |

  Results from a differential-analysis table are therefore labelled
  exploratory, and a `cameraPR` sensitivity analysis is reported. Use sample
  mode when you have the abundance matrix. Code: `inst/benchmarks`.
- **Power.** camera is more conservative: with all 40 PC shifted by 0.5 SD
  it detected PC in 82% of runs (fgsea 96%); with 6 of 40 PC shifted by
  2 SD, in 6% (fgsea 39%).
- **One primary engine** decides significance. "Significant in either
  engine" is not offered: it gave a false set in 8.8% of null runs.
- **Semi-quantitative data.** Abundance-based weights and compositions
  reflect ionisation efficiency as well as amount.
- **Annotation.** Results depend on the names your software reports. The
  parsing log (`res$chains$summary`) shows how every lipid was read.

## Documentation

- **User manual** (every feature and every output explained, with worked
  results): `vignette("easyLSEA-manual")` in English,
  `vignette("easyLSEA-manual-es")` in Spanish.
- Short introduction: `vignette("easyLSEA-intro")`,
  `vignette("easyLSEA-intro-es")`.
- Function help: `?easyLSEA`, `?run_lsea`, `?lipid_table`, ...

## Functions

| Step | Function |
|---|---|
| Full pipeline | `easyLSEA()` |
| QC and annotation | `prepare_lipids()`, `annotate_lipids()`, `annotate_lipid()` |
| Enrichment | `run_lsea()`, `plot_lsea()`, `plot_distribution()` |
| Chains | `parse_lipid_chains()`, `chain_trends()`, `plot_chains()`, `compare_chains()`, `default_chain_config()` |
| Structure sets | `run_structure_sets()`, `structure_features()`, `plot_structure_sets()` |
| Lipid summary table | `lipid_table()` |
| Figure style | `lsea_style()` |
| Reporting | `methods_text()`, `figure_legend()`, `reproduce_script()`, `export_lsea()` |

## Example data

`inst/extdata/lipidr_example1.csv` and `lipidr_example2.csv` are
differential-analysis tables of the murine serum dataset distributed with
lipidr (Mohamed, Molendijk & Hill 2020, J Proteome Res 19:2890-2897),
contrasts HighFat_water - NormalDiet_water and HighFat_DCA - NormalDiet_DCA.
`data-raw/lipidr_examples.R` rebuilds them.

## Citation

Guardamino Ojeda D. easyLSEA: Lipid Set Enrichment Analysis.
doi:10.5281/zenodo.20341372

## References

- Gatti DM, et al. (2010) BMC Genomics 11:574. doi:10.1186/1471-2164-11-574
- Korotkevich G, et al. (2021) bioRxiv. doi:10.1101/060012
- Liebisch G, et al. (2020) J Lipid Res 61:1539-1555. doi:10.1194/jlr.S120001025
- Subramanian A, et al. (2005) PNAS 102:15545-15550. doi:10.1073/pnas.0506580102
- Wu D, Smyth GK (2012) Nucleic Acids Res 40:e133. doi:10.1093/nar/gks461

## License

MIT
