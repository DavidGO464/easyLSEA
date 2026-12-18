## Resubmission

This replaces my submission of easyLSEA 0.3.0 made on 2026-12-18, which is
still pending manual inspection. After submitting I found three errors and
would rather not have them published:

* sample mode failed when a level had a single testable set
  (limma::camera() returns no FDR column in that case);
* lysophospholipids were labelled diacyl in the linkage feature;
* a set that contains every ranked lipid stopped the analysis.

Each has a regression test. I apologise for the extra work.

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
macOS-latest (R release, aarch64), windows-latest (R release),
ubuntu-latest (R devel, release, oldrel-1).

CRAN pretest of the first 0.3.0 submission (Windows and Debian, R-devel):
0 errors | 0 warnings | 1 note (possibly misspelled words, see below).

## Notes that may appear

Possibly misspelled words in DESCRIPTION: Smyth (author name in a
reference), diacyl, phosphatidylcholine, phosphatidylethanolamine,
sphingoid, sphingolipids, unsaturation (standard lipid terms), preranked
and pre (as in "pre-specified"; "preranked" is the name of the fgsea mode).
All are spelled as intended.

## Downstream dependencies

None.
