## Submission

This is a major update of rtmpinvi (3.1.0; the version on CRAN is 2.0.0,
and version 3.0.0 was not submitted). Version 3.1.0 implements the
methodology of version 5.1.0 of the Python implementation (pytmpinvi) and
requires rtmpinv (>= 3.1.0), which was submitted first (and through it
rclsp 3.1.0): the bounds on the cells are enforced exactly, `ibounds` may be
a function, and the result carries the replaced cells, the number of block
sweeps and the convergence of the reduced model. The changes, including the
breaking ones, are listed in NEWS.md under 3.0.0 and 3.1.0.

## R CMD check results

0 errors | 0 warnings | 0 notes (locally)

* Checked locally with `R CMD check --as-cran`, including the PDF manual,
  on macOS (arm64), R 4.5.3, rtmpinv 3.1.0, rclsp 3.1.0, CVXR 1.9.3,
  S7 1.0.0, highs 1.15.1.2.
* The test suite also passes with R 4.5.3 on Windows 11 and on Linux
  (aarch64).
* The incoming pre-tests are expected to show one NOTE, "Possibly
  misspelled words in DESCRIPTION: Bolotov": it is the author's surname in
  the method reference, which is new in the Description of this version.

## Reverse dependencies

There are no reverse dependencies.
