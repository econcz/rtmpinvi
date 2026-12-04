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
#' The messages are grouped by the class of the condition; "..." stands for
#' the variable part of a message. All three classes are errors and can be
#' caught with \code{tryCatch()}. A numerical step that does not reach its
#' target issues an ordinary warning, and the result is still returned; the
#' outcome is recorded in \code{model$status}.
#'
#' \strong{Errors of \code{tmpinvi()} (\code{tmpinviError})}
#' \itemize{
#'   \item \strong{ival must be a 2D matrix or data.frame (numeric). / ival
#'     must not contain inf.} \code{ival} must be a numeric
#'     \eqn{m \times p} matrix with \code{NA} for the missing cells.
#'   \item \strong{i must be a positive whole number. / j must be a positive
#'     whole number.} \code{i} or \code{j} is not a single positive whole
#'     number (checked by \code{tmpinvi()} only when \code{ival},
#'     \code{b_row} and \code{b_col} are all given; otherwise rtmpinv
#'     signals the same message as a \code{tmpinvError}).
#'   \item \strong{Dimensions of ival and the table (b_row, b_col, i, j) do
#'     not match. / Dimensions of ival and result$x do not match.}
#'     \code{ival} must have the dimensions
#'     \code{(length(b_row) * i, length(b_col) * j)}.
#'   \item \strong{preestimation must be a function. / postestimation must be
#'     a function.} A hook that is not a function.
#'   \item \strong{preestimation must accept one argument (ival). / ibounds
#'     must accept one argument (ival). / postestimation must accept one
#'     argument (model). / postestimation must accept two arguments
#'     (model, i) in the reduced model.} A hook (or a function
#'     \code{ibounds}) with fewer formal arguments than it is called with
#'     and no \code{...}, e.g. \code{preestimation = function() NULL}. It is
#'     checked before the estimation (R's "unused argument" error was
#'     signaled inside \code{tmpinvi()}, for \code{postestimation} after the
#'     estimation). A function \code{ibounds} is checked after
#'     \code{preestimation()}, so that it stays lazy. A primitive without
#'     formals is not checked, and an error signaled inside a hook is passed
#'     on unchanged.
#'   \item \strong{All arguments of tmpinvi() must be named.} An unnamed
#'     argument, e.g. \code{tmpinvi(X, ...)} instead of
#'     \code{tmpinvi(ival = X, ...)}.
#'   \item \strong{Reduced model: please supply the block index using i=#. /
#'     i must be in 1..n for reduced model.} \code{summary()} of a reduced
#'     model without or with an invalid block index (not a single whole
#'     number in range, e.g. \code{TRUE}, \code{"1"}, \code{list(1)} or a
#'     function).
#' }
#'
#' \strong{Errors passed on from rtmpinv (\code{tmpinvError}), rclsp
#' (\code{clspError}) and R}
#' \itemize{
#'   \item \strong{Bounds length ... does not match number of variables
#'     .... / bounds must be NULL, a (low, high) pair, or a sequence of
#'     (low, high) pairs. / bounds must satisfy low <= high. / bounds must
#'     be real, not complex.} Malformed \code{ibounds} (or return value of a
#'     function \code{ibounds}): the number of pairs must be 1 or
#'     \eqn{m p}. Through rtmpinv 3.1.0, a complex side (also in a list or
#'     a data frame) signals the last message (one of the others before,
#'     e.g. a length mismatch for \code{list(0, 2+7i)}).
#'   \item \strong{zero_diagonal must be TRUE, FALSE or "exact". /
#'     zero_diagonal = "exact" requires bounds that admit 0 on the
#'     diagonal.} Invalid \code{zero_diagonal}, or bounds of a diagonal cell
#'     that exclude 0.
#'   \item \strong{Both b_row and b_col must be provided. / Minimum length
#'     for b_row and b_col is 2. / b_row and b_col must not contain inf or
#'     NaN.} Missing, too short or non-finite totals.
#'   \item \strong{b_row must be numeric, not a factor. / b_row must be
#'     numeric, not a date or time (convert it to numbers explicitly). /
#'     b_row must be a vector (or a matrix of one row or column), got shape
#'     (...). / i and j are too large: the table would have more than
#'     2147483647 cells.} A factor (read as its level codes before); a
#'     \code{Date}, \code{POSIXct}, \code{POSIXlt} or \code{difftime} (read
#'     as days or seconds since 1970); totals of more than one dimension (a
#'     2 x 2 x 2 array gave 8 row totals); or \code{i}, \code{j} for which
#'     the \eqn{m p} columns do not fit in an R matrix (e.g.
#'     \code{i = 1e300}). With \code{ival}, the dimension check of
#'     \code{ival} comes first. A class whose \code{as.double()} method
#'     fails signals "b_row must be a numeric vector." (its own error was
#'     signaled before).
#'   \item \strong{argument 1 matches multiple formal arguments}
#'     (\emph{simpleError}). An abbreviated argument name that matches
#'     several arguments of \code{tmpinv()}, e.g. \code{tmpinvi(b = ...)}
#'     for \code{b_row}, \code{b_col} and \code{b_val}. R matches the names
#'     before the package code runs, so this error is R's own, not a
#'     \code{tmpinvError}; use the full names.
#'   \item \strong{reduced must be a pair of whole numbers (rows, columns),
#'     each >= 3. / Each reduced block must be at least (3, 3) .... /
#'     Grouped totals (i, j > 1) are not supported in the reduced model. /
#'     r > 1 (the residual-sign refinement) is not supported in the reduced
#'     model with more than one block; .... / M must consist of rows of the
#'     identity matrix in the reduced model. / sweep_limit must be a
#'     positive whole number.} Unsupported reduced-model inputs;
#'     \code{reduced = c(3.9, 3)} and \code{sweep_limit = 1.9} were
#'     truncated, and complex values, strings, dates and \code{TRUE} were
#'     accepted. \code{sweep_limit} is checked in the reduced model only.
#'   \item \strong{S must have ... rows. / S must be a zero-padded subset
#'     of +-I. / symmetric = TRUE requires a square matrix (m == p).} Invalid
#'     \code{S} or \code{symmetric = TRUE} for a non-square table; an
#'     \code{S} without columns (e.g. \code{matrix(numeric(), 4, 0)}, which
#'     warned in \code{max()}) is \code{S = NULL}.
#'   \item \strong{alpha must be a single value in \[0, 1\] ....}
#'     (\code{clspError}). A vector or list of \eqn{\alpha}, or an invalid
#'     \eqn{\alpha}.
#'   \item \strong{solver must be NULL or the name of a CVXR solver (a
#'     string). / tolerance must be a finite positive number.}
#'     (\code{clspError}). A \code{solver} that is not one string
#'     (\code{c("OSQP", "CLARABEL")} signaled "the condition has length >
#'     1"), or an invalid \code{tolerance}. \code{tolerance = NULL} is the
#'     default (through rtmpinv, it gave an \code{NA} replacement mask, and
#'     \code{print()} signaled "missing value where TRUE/FALSE needed").
#' }
#'
#' \strong{Warnings}
#' \itemize{
#'   \item \strong{User-provided S is ignored in the reduced model.}
#'     \code{S} together with \code{reduced}.
#'   \item \strong{Reduced model: the block sweeps did not converge in ...
#'     sweeps (largest change of a cell ... times its tolerance...); increase
#'     sweep_limit.} The last table is returned (\code{converged}
#'     \code{FALSE}); it may not reproduce the totals. Increase
#'     \code{sweep_limit} or use larger blocks.
#'   \item \strong{Reduced model: after ... sweeps, a total or known value
#'     of the table is unmet by ... times its tolerance, although the row
#'     and column totals agree (...); compare with the full model.} Known
#'     cells of \code{ival} or bounds that conflict with the totals, or
#'     sweeps that stopped far from the fit (\code{check}). Compare with the
#'     full model (\code{reduced = NULL}), whose least-squares fit shows
#'     whether the data conflict.
#'   \item \strong{Bounded least-squares active set did not converge (...);
#'     using CVXR BVLS.} The result is a verified bounded least-squares
#'     solution (\code{status$step1} = \code{"bvls fallback"}); usually
#'     nothing to do.
#'   \item \strong{Bounded least-squares active set did not converge (...);
#'     the last feasible estimate is kept.} Not a verified least-squares
#'     solution: the cells of this (block) model are set to
#'     \code{replace_value} (\code{result$replaced}). Try
#'     \code{scale = TRUE}, a larger \code{iteration_limit} or a larger
#'     \code{rcond}.
#'   \item \strong{Step 2 failed (...); falling back to zhat.} The Step 1
#'     estimate (a bounded least-squares solution) is returned; try
#'     \code{scale = TRUE} or another solver
#'     (\code{solver = "CLARABEL"}).
#' }
#'
#' @examples
#' e <- tryCatch(tmpinvi(ival = matrix(1, 2, 2), b_row = c(2, 2, 2),
#'                       b_col = c(3, 3)),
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
