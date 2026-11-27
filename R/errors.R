#' Conditions signaled by TMPinvi
#'
#' @description
#' Invalid inputs of the Interactive Tabular Matrix Problems via
#' Pseudoinverse Estimation (TMPinvi) routines are signaled as R conditions
#' of class \code{c("tmpinviError", "error", "condition")} (the counterpart
#' of \code{TMPinviInputError} in the Python package \pkg{pytmpinvi}). They
#' can be caught selectively, e.g.
#' \code{tryCatch(tmpinvi(...), tmpinviError = function(e) ...)}. The
#' condition carries the elements \code{message} and \code{code}
#' (\code{NULL} unless an error code is given).
#'
#' Invalid arguments passed on to \code{\link[rtmpinv]{tmpinv}} (e.g.
#' \code{ibounds}, \code{zero_diagonal} or the totals) signal a condition of
#' class \code{"tmpinvError"} (see \code{\link[rtmpinv]{tmpinvError}}), and
#' invalid arguments of the CLSP estimator (e.g. \code{alpha}) a condition of
#' class \code{"clspError"} (see \code{\link[rclsp]{clspError}}). Numerical
#' steps that do not reach their target issue ordinary warnings and still
#' return a result; the outcome is recorded in the \code{status} element of
#' the fitted CLSP object(s).
#'
#' @section Messages and warnings:
#' Invalid inputs of `tmpinvi()` signal a condition of class `tmpinviError` (`?tmpinviError`, the counterpart of *TMPinviInputError*; with the elements `message` and `code`); invalid arguments of `tmpinv()` (e.g. `ibounds`, `zero_diagonal`, the totals) signal a `tmpinvError` of rtmpinv, and invalid arguments of CLSP (e.g. `alpha`) a `clspError` of rclsp. All three are errors and can be caught with `tryCatch()`. A numerical step that does not reach its target issues an ordinary warning, and the result is still returned; the outcome is recorded in `model$status`.
#'
#' | Message | Cause and remedy |
#' |---|---|
#' | *tmpinviError*: ival must be a 2D matrix or data.frame (numeric). / ival must not contain inf. | `ival` must be a numeric m x p matrix with `NA` for the missing cells. |
#' | *tmpinviError*: i must be a positive whole number. / j must be a positive whole number. | `i` or `j` is not a single positive whole number (checked by `tmpinvi()` only when `ival`, `b_row` and `b_col` are all given; otherwise rtmpinv signals the same message as a *tmpinvError*). |
#' | *tmpinviError*: Dimensions of ival and the table (b_row, b_col, i, j) do not match. / Dimensions of ival and result$x do not match. | `ival` must have the dimensions (`length(b_row)`*`i`, `length(b_col)`*`j`). |
#' | *tmpinviError*: preestimation must be a function. / postestimation must be a function. | A hook that is not a function. |
#' | *tmpinviError*: preestimation must accept one argument (ival). / ibounds must accept one argument (ival). / postestimation must accept one argument (model). / postestimation must accept two arguments (model, i) in the reduced model. | A hook (or a function `ibounds`) with fewer formal arguments than it is called with and no `...`, e.g. `preestimation = function() NULL`; it is checked before the estimation (R's "unused argument" error was signaled inside `tmpinvi()`, for `postestimation` after the estimation). A function `ibounds` is checked after `preestimation()`, so that it stays lazy. A primitive without formals is not checked, and an error signaled inside a hook is passed on unchanged. |
#' | *tmpinviError*: All arguments of tmpinvi() must be named. | An unnamed argument, e.g. `tmpinvi(X, ...)` instead of `tmpinvi(ival = X, ...)`. |
#' | *tmpinviError*: Reduced model: please supply the block index using i=#. / i must be in 1..n for reduced model. | `summary()` of a reduced model without or with an invalid block index (not a single whole number in range, e.g. `TRUE`, `"1"`, `list(1)` or a function). |
#' | *tmpinvError*: Bounds length ... does not match number of variables .... / bounds must be NULL, a (low, high) pair, or a sequence of (low, high) pairs. / bounds must satisfy low <= high. | Malformed `ibounds` (or return value of a function `ibounds`): the number of pairs must be 1 or m*p. |
#' | *tmpinvError*: zero_diagonal must be TRUE, FALSE or "exact". / zero_diagonal = "exact" requires bounds that admit 0 on the diagonal. | Invalid `zero_diagonal`, or bounds of a diagonal cell that exclude 0. |
#' | *tmpinvError*: Both b_row and b_col must be provided. / Minimum length for b_row and b_col is 2. / b_row and b_col must not contain inf or NaN. | Missing, too short or non-finite totals. |
#' | *tmpinvError*: b_row must be numeric, not a factor. / b_row must be numeric, not a date or time (convert it to numbers explicitly). / b_row must be a vector (or a matrix of one row or column), got shape (...). / i and j are too large: the table would have more than 2147483647 cells. | A factor (read as its level codes before), a `Date`, `POSIXct`, `POSIXlt` or `difftime` (read as days or seconds since 1970), totals of more than one dimension (a 2 x 2 x 2 array gave 8 row totals), or `i`, `j` for which the m*p columns do not fit in an R matrix (e.g. `i = 1e300`); with `ival`, the dimension check of `ival` comes first. A class whose `as.double()` method fails signals "b_row must be a numeric vector." (its own error was signaled before). |
#' | *simpleError*: argument 1 matches multiple formal arguments | An abbreviated argument name that matches several arguments of `tmpinv()`, e.g. `tmpinvi(b = ...)` for `b_row`, `b_col` and `b_val`. R matches the names before the package code runs, so this error is R's own, not a `tmpinvError`; use the full names. |
#' | *tmpinvError*: reduced must be a pair of whole numbers (rows, columns), each >= 3. / Each reduced block must be at least (3, 3) .... / Grouped totals (i, j > 1) are not supported in the reduced model. / M must consist of rows of the identity matrix in the reduced model. / sweep_limit must be a positive whole number. | Unsupported reduced-model inputs; `reduced = c(3.9, 3)` and `sweep_limit = 1.9` were truncated, and complex values, strings, dates and `TRUE` were accepted. `sweep_limit` is checked in the reduced model only. |
#' | *tmpinvError*: S must have ... rows. / S must be a zero-padded subset of +-I. / symmetric = TRUE requires a square matrix (m == p). | Invalid `S` or `symmetric = TRUE` for a non-square table; an `S` without columns (e.g. `matrix(numeric(), 4, 0)`, which warned in `max()`) is `S = NULL`. |
#' | *clspError*: alpha must be a single value in \[0, 1\] .... | A vector or list of alpha, or an invalid alpha. |
#' | *clspError*: solver must be NULL or the name of a CVXR solver (a string). / tolerance must be a finite positive number. | A `solver` that is not one string (`c("OSQP", "CLARABEL")` signaled "the condition has length > 1"), or an invalid `tolerance`; `tolerance = NULL` is the default (through rtmpinv, it gave an `NA` replacement mask, and `print()` signaled "missing value where TRUE/FALSE needed"). |
#' | Warning: User-provided S is ignored in the reduced model. | `S` together with `reduced`. |
#' | Warning: Reduced model: the block sweeps did not converge in ... sweeps (...); increase sweep_limit. | The last table is returned; it may not reproduce the totals. Increase `sweep_limit` or use larger blocks. |
#' | Warning: Bounded least-squares active set did not converge (...); using CVXR BVLS | The result is a verified bounded least-squares solution (`status$step1` = *"bvls fallback"*); usually nothing to do. |
#' | Warning: Bounded least-squares active set did not converge (...); the last feasible estimate is kept | Not a verified least-squares solution: the cells of this (block) model are set to `replace_value` (`result$replaced`). Try `scale = TRUE`, a larger `iteration_limit` or a larger `rcond`. |
#' | Warning: Step 2 failed (...); falling back to zhat | The Step 1 estimate (a bounded least-squares solution) is returned; try `scale = TRUE` or another solver (`solver = "CLARABEL"`). |
#'
#' @examples
#' e <- tryCatch(tmpinvi(ival = matrix(1, 2, 2), b_row = c(2, 2, 2), b_col = c(3, 3)),
#'               tmpinviError = function(e) e)
#' class(e)
#' conditionMessage(e)
#'
#' @name tmpinviError
#' @aliases tmpinviError
NULL
.error <- function(message="An error occurred in TMPinvi", code=NULL) {
  full <- if (is.null(code)) message else sprintf("%s [Code: %s]", message,
                                                  as.character(code))
  structure(class=c("tmpinviError", "error", "condition"),
            list(message=full, call=NULL, code=code))
}
