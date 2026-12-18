# easyLSEA 0.3.0: changes for review

Rebuilt in December 2026 from easyLSEA 0.2.1 (CRAN / GitHub `master`) and the
written 0.3.0 specification, after the development laptop was reset. The
unpushed `release-0.3.0` work from October was lost; this is a fresh
implementation of the same specification, with the structure-aware chain
analysis kept as the default and extended.

Environment used for every number below: R 4.5.3, fgsea 1.36.2, limma 3.66.0,
lipidr 2.24.0, ggplot2 4.0.5, Linux.

## Verification summary

| Check | Result |
|---|---|
| Unit tests (`tests/testthat`) | all pass |
| `R CMD check --as-cran` | 0 errors; remaining warnings/notes are from the offline build machine (no CRAN/Bioconductor access, locale) |
| Null calibration, independent lipids (500 runs) | any false class: fgsea 4.6%, KS 4.0%, camera 0.0% |
| Null, within-class correlation 0.2 / 0.5 | fgsea 82.6% / 99.2%; KS 81.8% / 99.4%; **camera 4.2% / 5.2%** |
| Power, all 40 PC +0.5 SD | fgsea 95.8%, KS 91.2%, camera 82.2% |
| Power, 6 of 40 PC +2 SD | fgsea 39.2%, KS 2.8%, camera 6.0% |
| "Either engine" rule of 0.2.1, null | 8.8% (removed) |
| Structure-defined sets, shuffled null on real names (300 runs) | any false set 5.3% (21 sets per run) |
| Chain trend tests, same null | raw p < 0.05 in 4.9% of tests; any FDR < 0.05 in 3.7% of runs |
| Planted effects recovered | PC sn-2 PUFA set (unit test); known N-acyl slope inside its 95% CI (unit test); camera finds a shifted PC class and equals `limma::camera` run directly |
| Reproduce script | recreates the tables to 1e-10 (unit test) |

Monte Carlo standard errors are at most 2.2 percentage points (500 runs) and
1.3 (300 runs). Code and summaries: `inst/benchmarks/`.

## Effect on the examples (lipid class level, fgsea primary, FDR < 0.05)

**Example 1, HighFat_water vs NormalDiet_water.** 278 features -> 249 lipids.

| Set | 0.2.1 | 0.3.0 |
|---|---|---|
| Cer | up, KS+fgsea | up (FDR 1.5e-9) |
| SM | up, KS+fgsea | up (2.8e-6) |
| PG | up, KS+fgsea | up (9.3e-4) |
| PI | down, KS+fgsea | down (6.8e-4) |
| PC (80, diacyl + ether) | down, KS+fgsea | split: diacyl PC (36) not significant (0.72); **PC O (35) down (2.1e-6)** |
| PE (61, diacyl + ether) | KS only | split: **diacyl PE (23) down (9.6e-3)**; PE O (29) not significant (0.98) |
| LPE | KS only | not significant (0.10); KS alone still 0.028 |
| LPC | not significant | not significant |
| Unknown (11) | tested | not tested: 10 internal standards removed, sphingoid-base phosphates annotated |

Chain trends (FDR < 0.05): Cer N-acyl length (rho -0.73, 29 lipids); PI sum
length; PE O sum length and unsaturation. No structure-defined set is
significant.

**Example 2, HighFat_DCA vs NormalDiet_DCA.** Cer, SM, PG up; PC O and PI
down; diacyl PC, PE, PE O, LPC, LPE not significant. Structure-defined sets:
plasmalogens lower and diacyl higher among glycerophospholipids; C14-C20
N-acyl Cer and SM higher than their very-long-chain counterparts; PG with a
polyunsaturated chain higher (5 vs 6 lipids, small). Chain trends: Cer
N-acyl length (rho -0.69) and five species-level trends.

All of these are DE-table results and therefore exploratory (independence
assumption). The lipidr sample-level matrix can be run in sample mode to get
camera results; that is listed under "Not done".

## Items

| ID | Change | Test |
|---|---|---|
| P1 | Internal standards and unannotated features removed before testing; QC log | `test-prepare.R` |
| P2 | Repeated measurements collapsed (max abundance; never by p); identical-statistic features merged; mixed-class merges become Ambiguous | `test-prepare.R` |
| P3 | Ether classes in every notation (48 names tested); `ether = "merge"` | `test-prepare.R` |
| P4 | Sphingoid bases annotated; C-prefixed acyl chains parsed; trailing e/p read as ether | `test-prepare.R`, `test-chains.R` |
| P5 | `class_col`, `istd_col` | `test-prepare.R` |
| P6 | `rank_metric` (t, signed_logp, pi, logFC); `pi_value` deprecated alias | `test-lsea.R` |
| P7 | `primary_engine`, `fdr_thresh`; neutral `Concordance` | `test-lsea.R` |
| P8 | KS on the same ranking; KS D equals unweighted GSEA ES; Hedges' g; (b+1)/(B+1) | `test-lsea.R` |
| P9 | `Size` and `N_leadingEdge`; ties jittered only when tied; serial fgsea | `test-lsea.R` |
| P10 | Assumptions stated in docs, print, plots, Methods text | `test-easyLSEA.R` |
| P11 | Identical levels tested once; `p_adjust_scope`; `min_n = 5`; `Small_set` | `test-lsea.R` |
| P12 | `meta$params/versions/input_sha256`; `methods_text()`, `figure_legend()`, `reproduce_script()`; print fixed | `test-easyLSEA.R` |
| P13 | 0:0 bug; significance from adjusted p; consistent weights; thresholds count lipids | `test-chains.R` |
| P14 | Species-level analysis added **alongside** the position-specific one (which stays the default) | `test-chains.R` |
| P15 | `chain_trends()`: lipid-level permutation test, slope with CI, BH | `test-chains.R` |
| P16 | Filled/open symbols, ordered distribution plot, barplot, combined bubble, running sum, cairo PDF | `test-lsea.R`, `test-easyLSEA.R` |
| N1 | Sample mode with limma + camera; cameraPR sensitivity | `test-easyLSEA.R`, simulation |
| New | Structure-defined sets (`run_structure_sets()`) | `test-chains.R`, null simulation |
| New | `lipid_table()`: one row per lipid (class, linkage, sum, each chain, double-bond positions, analysis status); `annotate_lipid()` "_" fix; CL/MLCL/BMP annotated | `test-lipid-table.R` |
| New | `compare_chains()`: chosen classes side by side on shared scales | `test-chain-compare.R` |
| New | `lsea_style()`: shared plot styling (palette, colours, font, labels, legend, theme) | `test-style.R` |
| New | Ether PC/PS/PG/PI analysed at sn-2; `sn_position` = stated ("/") or assumed ("_") | `test-chains.R` |

## Decisions taken with the author (December 2026)

* Position-specific chain analysis stays the default; sum composition is an
  additional level, not a replacement.
* "_" names: second chain is still read as sn-2, flagged as assumed, and
  explained in the README and vignettes.
* PC O (and PS O, PG O, PI O) analysed at sn-2 like PE O; TG O and DG O stay
  excluded.
* Structure-defined sets are part of 0.3.0.

## Known limitations of this build

* P- and O- ether species share one class (`PC O`); they are separated only
  in the structure-defined "Linkage" sets.
* `lipid_example` (the synthetic dataset from 0.2.1) is unchanged; it has
  no t or abundance columns.
* Internal standards without a label in their name (for example "So1P 17:1"
  in the lipidr data) are removed only when a flag column is supplied. The
  app's `example_data.csv` has no such column, so two standards stay in.
* The chain-trend and structure-set tests assume independent lipids, like
  the DE-table set tests.
* Structure-defined chain features need at least 5 lipids in the set and 5
  others in the class, so they are only tested in well-covered classes.

## Not done yet

* Shiny app update to the 0.3.0 API. The recovered app (as deployed, built
  for 0.2.1) is preserved unchanged in `shiny-app-legacy/`.
* Curated 200-name annotation fixture and accuracy table (V2); Biocrates
  notation; splitting Cer by sphingoid base at class level.
* Real-data case study in sample mode (V3b); agreement table with
  `lipidr::lsea()`; performance benchmarks (V5).
* GitHub Actions, CITATION files, CONTRIBUTING, paper material.
* `R CMD check` on macOS and Windows; URL and spelling checks (need network).
* Novelty of the position-specific approach has not been checked against
  the literature.
* Version is 0.3.0; the branch is on GitHub as a draft pull request; nothing was sent to CRAN or shinyapps.io.
