## Submission

This is a major update of rtmpinvi (3.0.0, previously 2.0.0). Version 3.0.0
implements the methodology of version 5.0.0 of the Python implementation
(pytmpinvi) and requires rtmpinv 3.0.0 (and hence rclsp 3.0.0): the bounds
on the cells are enforced exactly, `ibounds` may be a function, and the
result carries the replaced cells and the number of block sweeps. The
changes, including the breaking ones, are listed in NEWS.md.

## R CMD check results

0 errors | 0 warnings | 0 notes

* Checked locally with `R CMD check --as-cran --no-manual` on macOS (arm64),
  R 4.5.3, CVXR 1.9.3, S7 1.0.0, rclsp 3.0.0 (which requires
  CVXR >= 1.9.3), rtmpinv 3.0.0.

## Reverse dependencies

There are no reverse dependencies.
