## Submission

This is an update of 'ascent' from 0.5.0 to 0.5.1. It adds permutation
within blocks of matched samples for the sampling null model, adjusted
p-values, a choice of two-tailed convention, an axis-standardised statistic
for the trait null model and a descriptive summary of which traits changed,
and it changes the default number of retained axes to the minimum mean
squared deviation rule (Maire et al. 2015), following a simulation study.
Results can therefore differ from 0.5.0; NEWS.md explains how to reproduce
them (`dim_retention = "variance"` and the element `b_position_norm`).
Classes were renamed after the functions that create them; objects saved
with 0.5.0 keep working. 'ascent' has no reverse dependencies on CRAN.

## R CMD check results

0 errors | 0 warnings | 0 notes

* Local, R 4.5.3, Windows 11, `R CMD check --as-cran`: 0 errors,
  0 warnings, 0 notes.
* win-builder, R-devel (2026-11-17 r90926 ucrt): Status OK.
