## Submission

This is an update from 0.2.1 to 0.3.0.

The release adds a logged quality-control step, a single primary engine that
decides significance, a sample-level mode based on limma::camera,
structure-defined lipid sets, a lipid summary table, a shared plot style and
user manuals in English and Spanish. It also fixes annotation and parsing
errors. Some results therefore differ from 0.2.1; NEWS.md lists every change
and explains the differences on the example data.

## R CMD check results

0 errors | 0 warnings | 0 notes on GitHub Actions (R-CMD-check, --as-cran):

* macOS-latest (R release, aarch64)
* windows-latest (R release)
* ubuntu-latest (R devel)
* ubuntu-latest (R release)
* ubuntu-latest (R oldrel-1)

win-builder (R-devel): TO BE FILLED IN after devtools::check_win_devel().

## Notes that may appear

Possibly misspelled words in DESCRIPTION: LSEA (Lipid Set Enrichment
Analysis), fgsea (Bioconductor package name, intentionally lowercase),
lipidomics, sphingoid, acyl. These are standard terms of the field.

## Downstream dependencies

None.
