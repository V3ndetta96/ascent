## Submission

This is an update of 'ascent' from 0.1.1 to 0.5.0 (versions 0.2.0 to 0.4.0
were development snapshots archived on Zenodo, never released on CRAN). The null models in
`asc_null()` were rewritten after a simulation study (see NEWS.md), so the
update has breaking changes. 'ascent' has no reverse dependencies on CRAN.

## R CMD check results

0 errors | 0 warnings | 0 notes

* win-builder, R-devel (2026-10-14 r90673 ucrt), Windows Server 2022:
  Status OK.
* Local, R 4.5.3, Windows 11, `R CMD check --as-cran`: 0 errors,
  0 warnings, 1 note ("Files 'README.md' or 'NEWS.md' cannot be checked
  without 'pandoc' being installed"), which comes from the local setup only
  and does not appear on win-builder.
