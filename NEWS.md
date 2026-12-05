# rtmpinvi 3.1.0

Version 3.1.0 implements the methodology of pytmpinvi 5.1.0 (the Python
implementation of TMPinvi) and, through rtmpinv 3.1.0 and rclsp 3.1.0, of
pytmpinv 5.1.0 and pyclsp 5.1.0. It also includes the documentation fixes
of pytmpinvi 5.0.1, which were published on GitHub after rtmpinvi 3.0.0 as
the development version and never released in a numbered version of
rtmpinvi.

The preparation of version 3.1.0 — code changes, tests and documentation —
was assisted by Claude (Anthropic), an AI assistant.

## Added
* Elements `converged` and `check` of the result (pytmpinvi 5.1.0),
  copied from the result of `rtmpinv::tmpinv()`: in the reduced model,
  `converged` is `TRUE` if the sweeps met their stopping rule within
  `sweep_limit`, every block fit of the last sweep converged and no cell
  was replaced, and `check` is `list(change, residual)`, the stopping
  criterion of the last sweep and the largest residual of a total or known
  value of `x`, each in units of its tolerance (at most 1: settled, met;
  `NaN` if a cell was replaced); both are `NULL` in the full model (and
  with an rtmpinv that does not return them). `print()` adds "not
  converged" to its header if `converged` is `FALSE`.

## Changed
* Requires rtmpinv >= 3.1.0 (Imports) and rclsp >= 3.1.0 (Suggests): see
  their NEWS for componentwise tolerances, connected blocks and range-safe
  norms; estimates of tables whose cells or totals differ widely in scale
  can change.
* Documentation: the stopping rule and the check of the reduced model
  (`?tmpinvi`, details and limitations; README: The Estimator,
  `sweep_limit`, `tolerance`, Value, Example 6, Warnings and Limitations),
  the new warning "Reduced model: after ... sweeps, a total or known value
  of the table is unmet ..." and the error "bounds must be real, not
  complex." of rtmpinv 3.1.0 (`?tmpinviError`, README); the limitation
  *Units* now says that the tolerances of the sweeps scale with the cells,
  the totals and the known values.
* Documentation: the trade panel (README Example 1 and the example of
  `?tmpinvi`) is structured as in pytmpinvi 5.0.1: it reports the fitted
  table (`x`) and the completed data (`data`) separately, compares the
  tables of the two passes cell by cell and computes R² over all cells,
  over the initially missing cells and over the initially missing
  off-diagonal cells; the README explains the bounds, the fit and the
  accuracy.
* Tests: the version test, a test of the dimension check of `ival` for
  totals given as vectors, one-row and one-column matrices (pytmpinvi
  5.0.1; R needed no change, since `length()` counts the entries of such a
  matrix) and the tests of the stopping rule and the check of the reduced
  model and of the result elements `converged` and `check` (pytmpinvi
  5.1.0).
* Documentation for the CRAN submission: the trade panel of the example of
  `?tmpinvi` runs inside `\donttest{}` (the other examples, which do not use
  its objects, still run in checks), and its number of years is named
  `n_years` instead of `T` (also in README Example 1); the Description field
  of DESCRIPTION cites the CLSP article in the form
  `Bolotov (2025) <doi:...>`; three passages of `?tmpinvi` (an item of
  Details, the list of arguments in `...` and a limitation) are reworded or
  reordered so that they fit the page of the PDF manual.

## Fixed
* Through rtmpinv 3.1.0, the sweeps of the reduced model stop when the
  change of every cell is within `tolerance` of its own scale (plus a
  rounding floor; times q/(1 - q) while they contract slowly by a factor
  q), instead of `tolerance` * max|x|, which stopped small cells next to
  large ones far from the fit without a warning (a 4 x 4 table
  diag(1e8, 1, 1, 1) with its diagonal known and `reduced = c(3, 3)`
  stopped after 22 sweeps at 0 to 0.22 instead of 1 on the unit
  diagonal, and is now met to 2e-9 after 27 sweeps; README Example 6 takes
  7 sweeps instead of 35); a total or known value left unmet while the row
  and column totals agree issues a warning. Found in an external review.
* Through rtmpinv 3.1.0, a complex side in `ibounds` (also in a list or a
  data frame) signals the `tmpinvError` "bounds must be real, not
  complex." (one of the other bound messages before). Found in an external
  review.
* Documentation of the trade panel (Example 1): the upper bounds are
  normal-approximation confidence limits of a mean (illustrative caps); the
  fitted tables of the two passes are compared cell by cell; the returned
  `data` keeps the observed values, which may lie above their caps; R²
  refers to all cells; the reduced model supports `r` = 1 only with more
  than one block (from TMPinv 5.0.1 and its ports).
* Documentation: the sweeps of the reduced model converge toward a
  least-squares fit of the full problem if every block keeps the nonzero
  singular directions needed for its least-squares update (as with the
  default cutoff); with a cutoff `rcond`, applied to each block, the fit
  depends on the partition `reduced`. Found in a second external review.

# rtmpinvi 3.0.0

Version 3.0.0 implements the methodology of pytmpinvi 5.0.0 (the Python
implementation of TMPinvi) and, through rtmpinv 3.0.0 and rclsp 3.0.0, of
pytmpinv 5.0.0 and pyclsp 5.0.0, which enforce bounds on the cells exactly.

The preparation of version 3.0.0 — code changes, tests and documentation —
was assisted by Claude (Anthropic), an AI assistant.

## Added
* Runnable examples on the help page of `summary.tmpinvi()` (full and
  reduced model). Found in an external review.
* Elements `full`, `model`, `x`, `replaced` and `sweeps` of the result (the
  attributes of pytmpinvi's `TMPinviResult`): `replaced` is the logical
  m x p matrix of the cells of `x` set to `replace_value` in `tmpinv()`
  (all `FALSE` if the result of `tmpinv()` has no such element), and
  `sweeps` the number of block sweeps of the reduced model (`NULL` in the
  full model). The `"tmpinv"` object `result` and `data` are kept; new
  element `call`.
* Function-valued `ibounds`: a function `ibounds(ival)`, called after
  `preestimation()`, whose return value is used as the bounds (`NULL`
  leaves the cells unbounded).
* Programmatic `ibounds`: `ibounds` is evaluated after `preestimation()`, so
  that the hook can create or modify the object passed as `ibounds` in the
  calling environment (e.g. with `<<-`); a matrix (or data frame) with the
  dimensions of `ival` returned by `preestimation()` replaces `ival` (R
  objects are not modified in place).
* Validation of `ival` before the estimation: an `ival` that is not a
  numeric (or logical) matrix or data frame signals a `tmpinviError` ("ival
  must be a 2D matrix or data.frame (numeric)."), and so do `Inf` ("ival
  must not contain inf.") and dimensions different from (`length(b_row)` *
  `i`, `length(b_col)` * `j`) if `b_row` and `b_col` are given ("Dimensions
  of ival and the table (b_row, b_col, i, j) do not match.").
* All errors of `tmpinvi()` are conditions of class `c("tmpinviError",
  "error", "condition")` (documented in `?tmpinviError`), with the messages
  of pytmpinvi's `TMPinviInputError`.
* `summary(object, i = NULL)` with an explicit block index `i` (1-based).
* Documentation of the pass-through of all arguments of rtmpinv 3.0.0 and
  rclsp 3.0.0 (e.g. `zero_diagonal = "exact"`, `sweep_limit`, `slack_sign`,
  `r`, `Z`, `rcond`, `final`, `alpha`, `scale` and CVXR solver arguments)
  and of the elements of the `"clsp"` object passed to `postestimation()`
  (`status`, `rho`, `residual`, `fixed`, ...).
* Test suite: 26 tests ported from the 25 of pytmpinvi 5.0.0 (its check of
  the `ival` selection rows is split in two, and its check of a complex
  `ival` is covered by the input checks of `ival`; references computed with
  base R, rtmpinv's `tmpinv()`
  and rclsp, covering `ival` with missing entries, static, programmatic and
  function-valued `ibounds`, `NA`/`NaN` sides, exact bounds, the
  propagation of `replaced` to `data`, the hooks, the reduced model (block
  sweeps, `sweeps`, `sweep_limit`), `summary()`, the error cases and the
  validation of `alpha`); `rclsp` in Suggests.
* README with a description of the method (what TMPinvi adds, the order of
  operations, prior cell information, dynamic bounds, hooks, `update`,
  `replace_value` and `replaced`), six runnable examples with their output,
  a user reference, warnings and troubleshooting, limitations, the
  R-specific differences, a cross-check against pytmpinvi 5.0.0 and
  citation; `cran-comments.md`.

## Changed
* The bounds in `ibounds` (and `bounds`) are enforced exactly by CLSP
  through rtmpinv 3.0.0: by bounded-variable least squares in Step 1 and as
  constraints in Step 2, also in the reduced model. `NA`, `NaN`, `NULL`
  (inside a list pair) and `Inf`/`-Inf` denote an unbounded side,
  (m p) x 2 matrices and lists of pairs are accepted, and malformed bounds
  signal a `tmpinvError`.
* `replace_value` (rtmpinv 3.0.0) applies only to the cells of
  non-converged fits and to bound violations after the symmetrization, and
  `NULL` keeps the estimate; with `update = TRUE`, the replaced cells are
  carried into `data` only where `ival` is missing.
* `alpha` is a single value in [0, 1] and `NULL` means alpha = 1 (rclsp
  3.0.0).
* Reduced model (rtmpinv 3.0.0): the full problem is solved by
  block-coordinate sweeps, each block fitted by CLSP with the other blocks
  fixed, so that the result is the least-squares fit of the full model
  (the totals and the known cells are reproduced if they are consistent
  with each other and with the bounds); `model`
  holds the block fits of the last sweep, and `postestimation(model[[i]],
  i)` is called for them.
* `...` comes first in the signature of `tmpinvi()`, and all arguments must
  be named: `i = ` (and `p = `) were matched partially to `ival` and
  `ibounds` (or to the hooks), so that grouped totals could not be passed.
* `print()` shows the call, the type of the model, `data`, the replaced
  cells and the statuses of the fit(s) (previously only "Call:").
* Documentation: the known values of `ival` are described as least-squares
  rows, the bounds as exactly enforced; the example uses a fixed range of
  years (reproducible output), passes the bounds as an (m m) x 2 matrix with
  `NA` sides, sets an exact zero diagonal and records
  rho of every fit with a postestimation hook.
* Imports: `rtmpinv (>= 3.0.0)`; Suggests: `rclsp (>= 3.0.0)`, `testthat
  (>= 3.1.7)`.
* Documentation: the README, the help pages (roxygen) and the comments were
  fact-checked and restyled (shorter paragraphs and lists); the code, the
  comments and the examples are wrapped at 80 characters. No change in
  behavior.

## Fixed
* A hook or a function `ibounds` with fewer formal arguments than it is
  called with (`preestimation = function() NULL`, or `postestimation` with
  one argument in the reduced model) signaled R's "unused argument" error
  inside `tmpinvi()`; it now signals a `tmpinviError` before the estimation
  ("preestimation must accept one argument (ival).", "postestimation must
  accept two arguments (model, i) in the reduced model."). A function
  `ibounds` is checked after `preestimation()`, so that it stays lazy, and
  an error signaled inside a hook is passed on unchanged. Through rtmpinv
  3.0.0, `reduced = c(3.9, 3)` and `sweep_limit = 1.9` were truncated and
  complex values, strings and dates accepted; they now signal a
  `tmpinvError`. Found in an external review.
* Through rtmpinv 3.0.0, a class whose `as.double()` method fails as
  `b_row` or `b_col` signaled its own error; it now signals a
  `tmpinvError` ("b_row must be a numeric vector."). Found in an external
  review.
* Through rtmpinv 3.0.0, `tolerance = NULL` gave an `NA` replacement mask,
  and `print()` signaled "missing value where TRUE/FALSE needed"; it is now
  the default. An `S` without columns (a warning of `max()` before) is
  `S = NULL`, and a `Date`, `POSIXct`, `POSIXlt` or `difftime` as `b_row`
  or `b_col` (days or seconds since 1970 before) signals a `tmpinvError`.
  Through rclsp 3.0.0, a vector of solvers signals a `clspError` instead of
  "the condition has length > 1". Found in an external review.
* Through rtmpinv 3.0.0, totals of more than one dimension were flattened
  (an 8 x 2 table), factors became their level codes, `i = 1e300` signaled
  "invalid 'length.out' value" and a data frame as `zero_diagonal` a
  coercion error; they now signal a `tmpinvError`. With `ival`,
  `i = 1e300` became `NA` in `as.integer()` and signaled "missing value
  where TRUE/FALSE needed"; it now signals the `tmpinviError` "Dimensions of
  ival and the table (b_row, b_col, i, j) do not match.". Through rclsp
  3.0.0, the bound tolerance of Step 1 and the equality rows of Step 2
  follow the units of `A` as well as those of `b`. The README notes that an
  abbreviated argument name matching several arguments (e.g.
  `tmpinvi(b = ...)`) signals R's own error "argument 1 matches multiple
  formal arguments". Found in an external review.
* `summary(object, i)` of a reduced model converted `i` with
  `as.integer()` before checking it: a function, an environment, a list
  containing a function or an unevaluated expression signaled an internal
  R error ("cannot coerce type 'closure' to vector of type 'integer'"),
  and `TRUE`, `"1"`, `list(1)`, `1+0i` and `factor(1)` were accepted as
  block 1; `i` must now be a single numeric (not logical) whole number in
  1..`length(model)`, else a `tmpinviError` ("i must be in 1..4 for reduced
  model."). Found in a rerun of an external stress test.
* Through rclsp 3.0.0 and rtmpinv 3.0.0: bounds that no Step 2 minimizer
  can reach (e.g. 1e12) are no longer passed to the solver, whose accuracy
  they degraded, and a function or an environment as `S` or `reduced` (in
  `...`) signals a `tmpinvError`. Found in a rerun of an external stress
  test.
* The README notes that the effect of 0 < alpha < 1 depends on the units
  of the table (see the limitations of rclsp). Through rclsp 3.0.0, a
  matrix, a list of vectors or logical values as the candidates `alphas`
  of `rclsp::cv_alpha()` on the `"clsp"` objects in `model` signal a
  `clspError` (previously flattened or read as 1).
* Through rclsp 3.0.0 and rtmpinv 3.0.0: Step 2 also checks its equality
  error in the units of z, and ragged totals signal a `tmpinvError`; the
  README reports the memory of the full and the reduced model measured in
  an external stress test.
* An unevaluated expression as an argument (e.g. `ibounds = quote(x)`) was
  evaluated by `do.call()` ("object 'x' not found"); it now signals the
  `tmpinviError` "ibounds must be data, not an unevaluated expression.".
  `ibounds` is still evaluated lazily, after `preestimation()`, and may
  be a function. Found in the rerun of an external stress test.
* `update = "no"` was read by `isTRUE()` as `FALSE` (pytmpinvi: truthy);
  it now signals the `tmpinviError` "update must be TRUE or FALSE.".
  Found in a fourth external review.
* Through rclsp 3.0.0 and rtmpinv 3.0.0: the KKT check of the bounded
  Step 1 is weighted by the column lengths, and a malformed
  `replace_value` signals a `tmpinvError`; see their NEWS.
* Through rclsp 3.0.0: the bound tolerances of Steps 1 and 2, the CVXR
  bounded least-squares fallback and the residual-sign cutoff of `r` > 1
  follow the scale of the problem, so that tables in small units give the
  same estimate; see the rclsp NEWS.
* Fractional, non-positive, missing or non-scalar `i` and `j` were
  truncated by `as.integer()`; they now signal "<name> must be a positive
  whole number." (a `tmpinviError` when `ival`, `b_row` and `b_col` are
  all given, otherwise a `tmpinvError` from rtmpinv).
* Through rclsp 3.0.0: a fit no longer changes the session's
  random-number state.
* An `ival` with the number of cells of the table but different dimensions
  (e.g. transposed) was flattened into a model matrix for the wrong cells;
  with `update = TRUE`, the mismatch was detected only after the
  estimation.
* An `ival` with `Inf` failed in `tmpinv()` with a message about `b_val`.
* The selection rows `M` of the known cells were cut from a dense
  (m p) x (m p) identity, about 800 MB for a 100 x 100 table even with one
  known cell and also in the reduced model; only the k rows are built now
  (k x m p), with identical results (found in an external review).
* The grouping arguments `i` and `j` of `tmpinv()` could not be passed (see
  Changed).
* Through rtmpinv 3.0.0: the reduced model did not reproduce the totals,
  since the blocks were fitted independently.
* Through rtmpinv 3.0.0: the reduced model keeps every repeated known-cell
  row (passed via `M` in `...`).
* Through rtmpinv 3.0.0 and rclsp 3.0.0: with `zero_diagonal = TRUE`, a known
  diagonal cell in `ival` silently removed its soft row x_kk = 0 (full and
  reduced model); both rows are now fitted.
* Through rclsp 3.0.0: the dependency range admitted CVXR 1.8.2 with the
  current S7 1.0.0, in which `CVXR::Variable()` fails and every second step
  fell back to zhat; rclsp now requires CVXR >= 1.9.3 (README updated, a
  regression test checks a bounded Ridge fit). Found in an external review.

## Removed
* The unused `print.summary.tmpinvi()` method (`summary()` returns a
  `"summary.clsp"` object).
* Through rtmpinv 3.0.0 and rclsp 3.0.0: the iterative bound-handling
  heuristic of `tmpinv()`, vectors of `alpha` and the NRMSE rule for
  `alpha = NULL`.

## Breaking
* rtmpinv >= 3.0.0 (and hence rclsp >= 3.0.0 and CVXR >= 1.9.3) is
  required.
* Estimates with `ibounds` differ from 2.0.0: they are exact bounded
  least-squares estimates (Step 1) and, with `final = TRUE`, the bounded
  table selected by alpha (Step 2), instead of the result of the heuristic;
  out-of-bound cells are no longer set to `NA` in `x` and `data`.
* `replace_value` has a new scope (non-converged fits and bound violations
  after the symmetrization), and `replace_value = NULL` keeps the estimate.
* Vectors and lists of `alpha` signal a `clspError`, and `alpha = NULL`
  means alpha = 1.
* `ival` with `Inf`, with non-numeric values or with dimensions different
  from the table signals a `tmpinviError` before the estimation; errors are
  `tmpinviError` conditions.
* All arguments of `tmpinvi()` must be named (an unnamed argument signals a
  `tmpinviError`).
* `S` must have `length(b_row)` + `length(b_col)` rows and uses signed
  slacks by default, and the reduced model is estimated by block sweeps
  (different estimates, no block slacks, `model` from the last sweep) and
  rejects grouped totals (rtmpinv 3.0.0).

# rtmpinvi 2.0.0

## Changes
* Synchronized the package with `rtmpinv` 2.0.0.

# rtmpinvi 1.1.0

## Changes
* Updated the minimum R version to R 4.3 to match CVXR 1.8.x requirements.
* Synchronized the package with `rtmpinv` 1.1.0.

## Bug fixes
* Fixed handling of all-missing `ival` inputs so that `b_val` and `M` are not
  passed to `rtmpinv::tmpinv()` when no usable prior cell information is
  available. `b_val`, `M`, and `bounds` are also no longer passed as explicit
  `NULL` values to `rtmpinv::tmpinv()`.

# rtmpinvi 1.0.0

## Changes
* Synchronized the package with `rtmpinv` 1.0.0.

# rtmpinvi 0.2.0

## Bug fixes
* Updated CVXR integration for CVXR 1.8.x compatibility.

# rtmpinvi 0.1.0

* Initial CRAN release.
