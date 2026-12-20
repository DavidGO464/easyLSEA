## Submission

This is a bug-fix update from 0.3.0 to 0.3.1, sent soon after 0.3.0
because several of the fixes concern results that could be wrong without
a warning:

* the chain analysis ignored the user's fold-change, adjusted p-value and
  abundance columns and could silently use other columns; the same could
  happen when a prepared object was passed to run_lsea() or
  run_structure_sets();
* two different trend tests could be treated as one;
* with no spread of the fold changes, an effect size of 0 and a direction
  were reported that the data did not support;
* three plot options were labelled differently from what was drawn.

With the default settings the numbers of 0.3.0 are reproduced on the
package's example data (the trend table gains one column). Each fix has a
regression test. NEWS.md says who should rerun an analysis.

## R CMD check results

TO BE FILLED IN (GitHub Actions on 5 platforms; win-builder R-devel).

## Notes that may appear

Possibly misspelled words in DESCRIPTION: Smyth (author name in a
reference), diacyl, phosphatidylcholine, phosphatidylethanolamine,
sphingoid, sphingolipids, unsaturation (standard lipid terms), preranked
and pre (as in "pre-specified"; "preranked" is the name of the fgsea mode).
All are spelled as intended.

## Downstream dependencies

None.
