#' Solve an interactive tabular matrix estimation problem via Convex Least
#' Squares Programming (CLSP)
#'
#' @description
#' \code{tmpinvi()} estimates the same model as \code{\link[rtmpinv]{tmpinv}},
#' an allocation problem, AP (TM), of CLSP with row and column totals,
#' optional known values, bounds, a zero diagonal, symmetry or reduced
#' blocks. It adds four options for interactive and repeated use: prior cell
#' information (\code{ival}), dynamic bounds (\code{ibounds}), pre- and
#' post-estimation hooks and the completion of \code{ival} by the estimate
#' (\code{update}). Bounds on the cells are enforced exactly by CLSP; the
#' totals and the known cell values are fitted in least squares.
#'
#' @details
#' A call of \code{tmpinvi()} performs the following steps:
#' \enumerate{
#'   \item \code{ival} is converted to a numeric matrix and checked (2-D, no
#'     \code{Inf} and, if \code{b_row} and \code{b_col} are given, the
#'     dimensions of the table \code{(length(b_row) * i,
#'     length(b_col) * j)}); if \code{ival} is supplied, \code{M} and
#'     \code{b_val} in \code{...} are discarded.
#'   \item \code{preestimation(ival)} is called. Since R objects are not
#'     modified in place, a matrix (or data frame) with the dimensions of
#'     \code{ival} returned by \code{preestimation()} replaces \code{ival}
#'     (and is checked again); any other return value is ignored.
#'   \item The known cells of \code{ival} (row-major, i.e. in the order of
#'     \code{as.vector(t(ival))}) become the model rows: \code{M} is the
#'     corresponding row subset of the identity matrix and \code{b_val}
#'     their values. If all cells are missing, no model rows are passed.
#'   \item \code{ibounds} is evaluated after \code{preestimation()}, so that
#'     the hook can create or modify the object passed as \code{ibounds} in
#'     the calling environment, e.g. with \code{<<-}. If it is not
#'     \code{NULL}, \code{bounds} in \code{...} is discarded; if it is a
#'     function, it is called as \code{ibounds(ival)}, and its return value
#'     is used as the bounds (\code{NULL} leaves the cells unbounded).
#'   \item \code{rtmpinv::tmpinv(bounds = ibounds, M = M, b_val = b_val,
#'     ...)} is solved.
#'   \item \code{postestimation(model)} is called with the CLSP object of the
#'     full model, or, for each block \code{i} (1-based) of the reduced model,
#'     \code{postestimation(model[[i]], i)} (the block fits of the last
#'     sweep).
#'   \item \code{data} is built: \code{ival} with its missing cells filled
#'     from \code{x} (\code{update = TRUE}), or \code{x}.
#' }
#'
#' \strong{Known cells.} The known cells of \code{ival} are least-squares
#' rows like the totals: they are reproduced exactly only if they are
#' consistent with the totals and the bounds (and no direction needed to
#' reproduce them is discarded by the cutoff \code{rcond}). To impose a
#' known value exactly, fix the cell through its bounds (low = high), e.g.
#' with a function \code{ibounds}.
#'
#' \strong{Fitted table and completed data.} \code{x} is the fitted table:
#' every cell comes from the fit, including the observed cells of
#' \code{ival}. \code{data} (with \code{update = TRUE}) is \code{ival} with
#' only its missing cells filled from \code{x}, so that the observed cells
#' keep their observed values. A simulation in which \code{data} recovers
#' the true table does not show that the totals, the known cells and the
#' bounds identify the table.
#'
#' \strong{Reduced model.} As in \code{rtmpinv::tmpinv()}, the sweeps of a
#' reduced model (\code{reduced}, \code{sweep_limit}) stop when the change
#' of every cell is within \code{tolerance} of its own scale plus a rounding
#' floor (times q/(1 - q) while they contract slowly by a factor q), with a
#' warning at \code{sweep_limit} (default 100). The known values of
#' \code{ival} and the totals are then checked (\code{check}): a warning is
#' issued if one is unmet while the row and column totals agree (known
#' values or bounds that conflict with the totals, or sweeps that stopped
#' far from the fit); totals that disagree are fitted by least squares
#' without a warning.
#'
#' Version 3.1.0 of \pkg{rtmpinvi} implements the methodology of version
#' 5.1.0 of the Python package \pkg{pytmpinvi} (and of \pkg{pytmpinv} and
#' \pkg{pyclsp} 5.1.0 through \pkg{rtmpinv} and \pkg{rclsp} 3.1.0).
#'
#' @param ival \code{NULL}, numeric matrix or data.frame.
#'   Prior information on known cell values, an \eqn{m \times p} matrix with
#'   \code{NA} for the missing cells. If supplied and not entirely missing,
#'   \code{ival} is flattened (row-major) and used to construct \code{b_val}
#'   and the corresponding identity-subset model matrix \code{M}
#'   internally. Missing entries (\code{NA}, \code{NaN}) are ignored. If all
#'   entries of \code{ival} are missing, no prior information is used, and
#'   \code{b_val} and \code{M} are not passed to \code{rtmpinv::tmpinv()}.
#'   When \code{ival} is provided, it overrides any \code{b_val} or \code{M}
#'   arguments supplied through \code{...}. \code{ival} must not contain
#'   \code{Inf} and, if \code{b_row} and \code{b_col} are given, must have
#'   the dimensions \code{(length(b_row) * i, length(b_col) * j)}.
#'
#' @param ibounds \code{NULL}, a pair \code{c(low, high)}, a list of pairs,
#'   an \eqn{(m p) \times 2} matrix or a function.
#'   Dynamic cell-value bounds passed to \code{tmpinv(bounds = ...)}. The
#'   object supplied to \code{ibounds} may be created or modified
#'   programmatically (e.g. within \code{preestimation()}). A single pair
#'   \code{c(low, high)} applies to all cells; a list of \eqn{m p} pairs
#'   (row-major) or a matrix with one row per cell gives cell-specific
#'   bounds. \code{NA}, \code{NaN}, \code{NULL} (inside a list pair) and
#'   \eqn{\pm}\code{Inf} denote an unbounded side, and low = high fixes a
#'   cell. A function is called as \code{ibounds(ival)} after
#'   \code{preestimation()}, and its return value is used as the bounds. The
#'   bounds are enforced exactly by CLSP. When \code{ibounds} is not
#'   \code{NULL}, it overrides any \code{bounds} argument supplied through
#'   \code{...}.
#'
#' @param preestimation \code{NULL} or function.
#'   A function executed prior to model estimation. If supplied, it is
#'   called as \code{preestimation(ival)} and may perform arbitrary
#'   preparatory steps, such as constructing dynamic bounds or modifying
#'   objects in the calling environment. A returned matrix (or data frame)
#'   with the dimensions of \code{ival} replaces \code{ival}; any other
#'   return value is ignored. A function \code{ibounds},
#'   \code{preestimation} or \code{postestimation} that cannot take these
#'   arguments signals a \code{tmpinviError} before the estimation; an error
#'   signaled inside it is passed on unchanged.
#'
#' @param postestimation \code{NULL} or function.
#'   A function executed after model estimation. For a full model, it is
#'   called as \code{postestimation(model)}; for a reduced (block-wise)
#'   model, as \code{postestimation(model[[i]], i)} for each block index
#'   \code{i} (1-based; the block fits of the last sweep). The model is the
#'   fitted \code{"clsp"} object (with \code{x}, \code{status}, \code{rho},
#'   \code{residual}, \code{fixed}, ...), before the symmetrization and the
#'   replacement of \code{tmpinv()}. The return value is ignored.
#'
#' @param update logical scalar, default = \code{FALSE}.
#'   If \code{TRUE} and \code{ival} is supplied, the missing entries
#'   (\code{NA}) of \code{ival} are replaced by the corresponding fitted
#'   values of \code{x}, and the updated matrix is returned as \code{data}.
#'   If \code{FALSE}, \code{data} is the fitted table \code{x}. Cells set to
#'   \code{replace_value} in \code{x} are carried into \code{data} only
#'   where \code{ival} is missing.
#'
#' @param ... Additional (named) arguments passed to
#'   \code{\link[rtmpinv]{tmpinv}} and, through it, to
#'   \code{\link[rclsp]{clsp}}, e.g. \code{b_row}, \code{b_col}, \code{S},
#'   \code{i}, \code{j}, \code{zero_diagonal} (\code{TRUE}, \code{FALSE} or
#'   \code{"exact"}), \code{reduced}, \code{sweep_limit}, \code{symmetric},
#'   \code{replace_value}, \code{tolerance}, \code{r}, \code{Z},
#'   \code{iteration_limit}, \code{cond_tolerance}, \code{slack_sign},
#'   \code{rcond}, \code{final}, \code{alpha}, \code{scale} and \pkg{CVXR}
#'   solver arguments. All arguments of \code{tmpinvi()} must be named;
#'   \code{...} comes first in the signature, so that \code{i}, \code{j} or
#'   \code{p} are not matched partially to \code{ival}, \code{ibounds} or
#'   the hooks.
#'
#' @return
#' An object of class \code{"tmpinvi"}, a list with the elements
#' \describe{
#'   \item{\code{full}}{\code{TRUE} for the full model, \code{FALSE} for the
#'     reduced model.}
#'   \item{\code{model}}{A fitted \code{"clsp"} object (full model) or a
#'     list of them, one per block (the fits of the last sweep; reduced
#'     model).}
#'   \item{\code{x}}{The fitted \eqn{m \times p} table: every cell comes from
#'     the fit, including the observed cells of \code{ival}.}
#'   \item{\code{data}}{The processed matrix: \code{ival} with only its
#'     missing entries replaced by the fitted values of \code{x} if
#'     \code{update = TRUE} and \code{ival} is supplied, otherwise
#'     \code{x}.}
#'   \item{\code{replaced}}{Logical \eqn{m \times p} matrix of the cells of
#'     \code{x} set to \code{replace_value} in \code{tmpinv()} (all
#'     \code{FALSE} if none).}
#'   \item{\code{sweeps}}{Number of block sweeps in the reduced model
#'     (\code{NULL} in the full model).}
#'   \item{\code{converged}}{Reduced model: \code{TRUE} if the sweeps met
#'     their stopping rule within \code{sweep_limit}, every block fit of the
#'     last sweep converged and no cell was replaced (\code{NULL} in the full
#'     model), copied from the result of \code{tmpinv()}. The totals and the
#'     known values are not part of it (see \code{check}).}
#'   \item{\code{check}}{Reduced model: a list with \code{change}, the
#'     stopping criterion of the last sweep, and \code{residual}, the largest
#'     residual of a total or known value of \code{x}, each in units of its
#'     tolerance (at most 1: settled, met; \code{NaN} if a cell was
#'     replaced); \code{NULL} in the full model. Copied from the result of
#'     \code{tmpinv()}.}
#'   \item{\code{result}}{The fitted object of class \code{"tmpinv"}.}
#'   \item{\code{call}}{The matched call.}
#' }
#' A condition of class \code{"tmpinviError"} (see
#' \code{\link{tmpinviError}}) is signaled for malformed inputs of
#' \code{tmpinvi()}.
#'
#' @section Limitations:
#' TMPinvi inherits the limitations of rtmpinv and rclsp:
#' \itemize{
#'   \item \strong{Soft totals and known values.} The totals, the known cells
#'     of \code{ival} and the rows of \code{zero_diagonal = TRUE} are
#'     least-squares rows: in an inconsistent system, they are traded off
#'     against each other. Individual rows may still be met exactly. Exact
#'     restrictions are available only as bounds (non-negativity, upper
#'     limits, fixed cells via low = high, \code{zero_diagonal = "exact"}).
#'     A hard-constraint mode is not implemented in CLSP, and \code{S} with
#'     signed slacks makes a total an inequality only on its feasible side.
#'   \item \strong{Reduced model.} With \code{r = 1}, the sweeps of a reduced
#'     model converge toward a least-squares fit of the full problem only if
#'     every block keeps the nonzero singular directions needed for its
#'     least-squares update (as with the default cutoff, which removes only
#'     numerically negligible singular values). The fit reached is not
#'     necessarily the minimum-norm (Step 2) solution of the full model, so
#'     that the estimate differs from the full-model estimate when the
#'     least-squares solution is not unique. The convergence is linear and
#'     can be slow (one CLSP fit per block and sweep): the stopping rule
#'     allows for a slow contraction, a sweep limit reached issues a
#'     warning, and a total or known cell left unmet although the totals
#'     agree issues another (\code{check}). \code{M} (i.e. the known cells
#'     of \code{ival}) must select cells; \code{r > 1} (with more than one
#'     block), \code{S} and grouped totals (\code{i}, \code{j > 1}) are not
#'     supported; \code{result$model} holds the block fits of the last sweep
#'     only.
#'   \item \strong{Blockwise rank cutoffs.} \code{rcond} is applied to the
#'     singular values of each block separately, not of the full design, so
#'     that the result depends on the partition into blocks.
#'   \item \strong{Units.} The tolerances of the sweeps scale with the
#'     cells, the totals and the known values, so that the units of the
#'     table hardly change the number of sweeps of a reduced model; for
#'     \eqn{0 < \alpha < 1}, the Elastic Net estimate of Step 2 depends on
#'     the units (in the full model as well).
#'   \item \strong{Symmetrization after the fit.} \code{symmetric = TRUE}
#'     averages the estimate with its transpose after the fit: asymmetric
#'     bounds can then be violated (the cells are set to
#'     \code{replace_value}), and known cells are preserved only if their
#'     mirror cells are known with the same values.
#'   \item \strong{Step 2 needs active bounds.} Without bounds (and signed
#'     slacks), Step 2 returns the Step 1 estimate for every \eqn{\alpha}.
#'   \item \strong{Heuristic diagnostics.} The t-tests
#'     (\code{rclsp::ttest()}), the correlogram (\code{rclsp::corr()}) and the
#'     sensitivity bands (in \code{summary()}) of rclsp are heuristic
#'     diagnostics without statistical coverage (see the rclsp
#'     documentation).
#'   \item \strong{Hooks are not sandboxed.} \code{preestimation()}, a
#'     function \code{ibounds} and \code{postestimation()} run arbitrary
#'     user code, e.g. assignments with \code{<<-} in the calling
#'     environment.
#'   \item \strong{Dense matrices.} All matrices are dense, and the number of
#'     unknowns is \eqn{m p}: the canonical matrix of a full model has
#'     \eqn{(m + p + k) \times m p} entries, and rclsp computes its SVD and
#'     stores an \eqn{m p \times m p} projector \code{Z}. A 40 x 40 table
#'     takes about 2 s in the full model; much larger tables require the
#'     reduced model or another method. In an external stress test (peak
#'     process memory, one run each), the full model exceeded 1 GB from a
#'     64 x 64 table on, while the reduced model completed 128 x 128 in
#'     about 200 MB.
#' }
#'
#' @references
#' Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular
#' Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems.
#' \emph{Mathematics}, \emph{13}(21), 3476. \doi{10.3390/math13213476}
#'
#' @seealso \link[rtmpinv]{tmpinv}, \link[rclsp]{clsp},
#'   \code{\link{tmpinviError}}
#'
#' @examples
#' \donttest{
#' # Panel of ten 5 x 5 export matrices with a zero diagonal, about half
#' # of whose cells are observed, completed year by year from the exports
#' # (row totals), the imports (column totals), the observed cells and
#' # regression-based upper bounds, in two passes
#'
#' # Reproducibility
#' set.seed(123456789)
#'
#' iso2    <- c("CN", "DE", "JP", "NL", "US")
#' n_years <- 10
#' year    <- 2016:(2016 + n_years - 1)
#' m       <- length(iso2)
#'
#' # Panel-like data frame: one row per year and exporter
#' df <- expand.grid(iso2 = iso2, year = year, stringsAsFactors = FALSE)[, 2:1]
#'
#' ex_cols     <- paste0("EX_", iso2)
#' df[ex_cols] <- NA_real_
#' df$EX       <- NA_real_
#' df$IM       <- NA_real_
#'
#' X_true <- list()
#'
#' # True transaction matrices (zero diagonal) and incomplete observations
#' for (t in seq_along(year)) {
#'   scale <- 1000 * 1.05^(t - 1)
#'
#'   X       <- matrix(runif(m * m, 0, scale), m, m)
#'   diag(X) <- 0
#'
#'   X_true[[t]] <- X
#'
#'   rows        <- df$year == year[t]
#'   df$EX[rows] <- rowSums(X)
#'   df$IM[rows] <- colSums(X)
#'
#'   X_obs <- X
#'   X_obs[matrix(runif(m * m), m, m) > 0.5] <- NA
#'
#'   df[rows, ex_cols] <- X_obs
#' }
#'
#' # Upper bounds: fitted mean + 1.95996 standard errors of a linear model by
#' # country and year
#' cv <- qnorm(0.975)
#'
#' for (nm in ex_cols) {
#'   fit <- lm(df[[nm]] ~ year * iso2, data = df, na.action = na.exclude)
#'   pr  <- predict(fit, df, se.fit = TRUE)
#'
#'   ub  <- pr$fit + cv * pr$se.fit
#'   ub[ub < 0] <- NA  # NA: no upper bound
#'
#'   df[[paste0("_", nm, "_lb")]] <- 0
#'   df[[paste0("_", nm, "_ub")]] <- ub
#' }
#'
#' lb_cols <- paste0("_EX_", iso2, "_lb")
#' ub_cols <- paste0("_EX_", iso2, "_ub")
#'
#' # Two passes of completion: pass 1 fills the missing cells, pass 2 refits the
#' # completed tables
#' df_out <- df
#' fits   <- list()
#' x_fit  <- list()
#'
#' for (step in 1:2) {
#'   for (y in year) {
#'     idx <- df_out$year == y
#'     d   <- df_out[idx, ]
#'
#'     lb  <- as.vector(t(as.matrix(d[lb_cols])))  # row-major
#'     ub  <- as.vector(t(as.matrix(d[ub_cols])))
#'
#'     fit <- tmpinvi(
#'       ival           = as.matrix(d[ex_cols]),
#'       ibounds        = cbind(lb, ub),  # (m * m) x 2, NA = unbounded
#'       b_row          = d$EX,
#'       b_col          = d$IM,
#'       zero_diagonal  = "exact",        # x_kk = 0 via bounds
#'       alpha          = 1,
#'       update         = TRUE,
#'       postestimation = function(model)
#'         fits[[paste(step, y)]] <<- list(step1 = model$status$step1,
#'                                         rho = model$rho)
#'     )
#'
#'     x_fit[[paste(step, y)]] <- fit$x      # fitted table
#'     df_out[idx, ex_cols]    <- fit$data   # completed data
#'   }
#' }
#'
#' # results: fitted x (pass 2) and completed data vs. the true tables
#' tab   <- function(d, y) as.matrix(d[d$year == y, ex_cols])
#' Xf    <- lapply(year, function(y) x_fit[[paste(2, y)]])
#' Xd    <- lapply(year, function(y) tab(df_out, y))
#' miss  <- lapply(year, function(y) is.na(tab(df, y)))  # initially missing
#' off   <- lapply(miss, function(k) k & diag(m) == 0)   # ... off-diagonal
#' cells <- lapply(miss, function(k) k | TRUE)           # all cells
#'
#' sums  <- function(X, f) max(mapply(function(A, B) max(abs(f(A) - f(B))),
#'                                    X, X_true))
#' r2    <- function(X, mask) {
#'   e <- unlist(Map(`[`, X, mask))
#'   v <- unlist(Map(`[`, X_true, mask))
#'   1 - sum((v - e)^2) / sum((v - mean(v))^2)
#' }
#'
#' cat("missing cells left in the completed data:", sum(is.na(unlist(Xd))),
#'     "\n")
#' for (name in c("fitted x", "completed data")) {
#'   X <- if (name == "fitted x") Xf else Xd
#'   cat(sprintf("%s: max |row sums - EX| = %.2e, max |col sums - IM| = %.2e\n",
#'               name, sums(X, rowSums), sums(X, colSums)))
#' }
#' cat("fitted x: min =", min(unlist(Xf)), " max |diagonal| =",
#'     max(abs(unlist(lapply(Xf, diag)))), "\n")
#' cat("step 1 status:", unique(vapply(fits, `[[`, "", "step1")), "\n")
#' cat("rho, pass 1:", sprintf("%.1f", vapply(year, function(y)
#'     fits[[paste(1, y)]]$rho, 0)), "\n")
#' d12   <- vapply(year, function(y)
#'   max(abs(x_fit[[paste(2, y)]] - x_fit[[paste(1, y)]])), 0)
#' cat(sprintf("max |x pass 2 - x pass 1| over all cells: %.1e\n", max(d12)))
#' cat(sprintf("R2, all %d cells, completed data vs. true: %.4f\n",
#'             sum(unlist(cells)), r2(Xd, cells)))
#' cat(sprintf("R2, all %d cells, fitted x vs. true: %.4f\n",
#'             sum(unlist(cells)), r2(Xf, cells)))
#' cat(sprintf(paste0("R2, %d initially missing cells, completed data ",
#'                    "(= fitted x) vs. true: %.4f\n"),
#'             sum(unlist(miss)), r2(Xd, miss)))
#' cat(sprintf(paste0("R2, %d initially missing off-diagonal cells, ",
#'                    "completed data vs. true: %.4f\n"),
#'             sum(unlist(off)), r2(Xd, off)))
#' }
#'
#' # AP (TM) 4 x 5 table with known row and column sums, known cells (ival)
#' # and x >= 0
#'
#' set.seed(9)
#'
#' # sample (dataset)
#' m      <- 4; p <- 5                                   # dimensions (m x p)
#' X_true <- round(matrix(runif(m * p, 0, 10), m, p), 1) # non-negative X_true
#' X_true[matrix(runif(m * p), m, p) < 0.4] <- 0         # empty cells
#' ival   <- X_true                                      # prior information
#' ival[matrix(runif(m * p), m, p) < 0.6] <- NA          # missing cells (NA)
#'
#' # model
#' result <- tmpinvi(
#'   ival    = ival,                     # known cells -> M, b_val
#'   ibounds = c(0, NA),                 # x >= 0, enforced exactly
#'   b_row   = rowSums(X_true), b_col = colSums(X_true),
#'   update  = TRUE                      # fill the missing cells
#' )
#' # the same model without bounds
#' x_free <- tmpinvi(ival = ival, b_row = rowSums(X_true),
#'                   b_col = colSums(X_true))$x
#'
#' # results
#' cat("true X:\n"); print(X_true)
#' cat("ival:\n");   print(ival)
#' cat("result$data (ival with the missing cells filled):\n")
#' print(round(result$data, 4))
#' known <- !is.na(ival)
#' cat("known cells:", sum(known), " model rows:",
#'     nrow(result$model$A) - result$model$C_idx[1],
#'     " cells at 0 in Step 1:", sum(result$model$fixed), "\n")
#' cat("min(X_hat)             :", min(result$x), "\n")
#' cat("min(X_hat), unbounded  :", round(min(x_free), 4), "\n")
#' cat("max |X_hat - X_true|   :",
#'     sprintf("%.2e", max(abs(result$data - X_true))), "\n")
#' cat("max |known - ival|     :",
#'     sprintf("%.2e", max(abs(result$x[known] - ival[known]))), "\n")
#' cat("max |row sums - b_row| :", sprintf("%.2e",
#'     max(abs(rowSums(result$data) - rowSums(X_true)))), "\n")
#' cat("max |col sums - b_col| :", sprintf("%.2e",
#'     max(abs(colSums(result$data) - colSums(X_true)))), "\n")
#' cat("status:", result$model$status$step1, "/", result$model$status$final,
#'     sprintf("rho = %.2e, replaced = %d\n", result$model$rho,
#'             sum(result$replaced)))
#'
#' # AP (TM) 4 x 4 table with known totals and a noisy prior for the first
#' # row (ival): static, programmatic and callable bounds (ibounds)
#'
#' set.seed(3)
#'
#' # sample (dataset)
#' m      <- 4; p <- 4                                     # dimensions (m x p)
#' X_true <- round(matrix(runif(m * p, 1, 9), m, p), 1)    # positive X_true
#' ival   <- matrix(NA_real_, m, p)
#' ival[1, ] <- round(X_true[1, ] * runif(p, 0.7, 1.3), 1) # noisy prior, row 1
#' b_row  <- rowSums(X_true)                               # row sums
#' b_col  <- colSums(X_true)                               # column sums
#' known  <- !is.na(ival)
#' cat("first row: true =", X_true[1, ], " prior =", ival[1, ], " b_row[1] =",
#'     round(b_row[1], 1), " sum(prior) =", round(sum(ival[1, ]), 1), "\n")
#'
#' report <- function(label, result) {
#'   cat(sprintf("%s: rho = %.4f, fixed = %d\n", label, result$model$rho,
#'               sum(result$model$fixed)))
#'   cat("    first row:", round(result$x[1, ], 4),
#'       "  row sums - b_row:", round(rowSums(result$x) - b_row, 4), "\n")
#' }
#'
#' # (a) static bounds: an (m * p) x 2 matrix, NA = unbounded side
#' lohi  <- cbind(rep(0, m * p), NA)
#' res_a <- tmpinvi(ival = ival, ibounds = lohi, b_row = b_row, b_col = b_col)
#' report("(a) static, x >= 0             ", res_a)
#'
#' # (b) programmatic bounds: an object created by preestimation(ival);
#' #     ibounds is evaluated after preestimation() (lazy evaluation)
#' bounds <- NULL
#' build_bounds <- function(ival)
#'   bounds <<- lapply(as.vector(t(ival)), function(v)  # prior +- 1%
#'     if (is.na(v)) c(0, NA) else c(0.99 * v, 1.01 * v))
#' res_b <- tmpinvi(ival = ival, ibounds = bounds, preestimation = build_bounds,
#'                  b_row = b_row, b_col = b_col)
#' report("(b) list, prior +- 1%          ", res_b)
#'
#' # (c) callable bounds: ibounds(ival) is called after preestimation()
#' res_c <- tmpinvi(ival = ival,
#'                  ibounds = function(v) lapply(as.vector(t(v)), function(x)
#'                    if (is.na(x)) c(0, NA) else c(x, x)),  # prior cells fixed
#'                  b_row = b_row, b_col = b_col)
#' report("(c) callable, prior cells fixed", res_c)
#' cat("    prior cells reproduced exactly:",
#'     all(res_c$x[known] == ival[known]), "\n")
#'
#' # Three 5 x 5 tables with incomplete prior information (ival), estimated in
#' # a loop: the hooks log the share of missing cells and the outcome of each
#' # CLSP fit
#'
#' set.seed(42)
#' log <- list()
#'
#' # called as preestimation(ival)
#' pre <- function(ival)
#'   log[[length(log) + 1]] <<- list(missing = mean(is.na(ival)))
#'
#' # called as postestimation(model)
#' post <- function(model)
#'   log[[length(log)]] <<- c(log[[length(log)]], list(
#'     step1 = model$status$step1, final = model$status$final,
#'     solver = model$status$solver, rho = model$rho,
#'     residual = model$residual, fixed = sum(model$fixed)))
#'
#' for (t in 0:2) {
#'   X_true <- matrix(runif(25, 0, 5), 5, 5) * (matrix(runif(25), 5, 5) > 0.3)
#'   ival   <- ifelse(matrix(runif(25), 5, 5) < 0.4, X_true, NA)
#'   result <- tmpinvi(ival = ival, ibounds = c(0, NA), preestimation = pre,
#'                     postestimation = post, update = TRUE,
#'                     b_row = rowSums(X_true),
#'                     # inconsistent for t > 0
#'                     b_col = colSums(X_true) * (1 + 0.02 * t))
#' }
#'
#' for (t in seq_along(log)) {
#'   e <- log[[t]]
#'   cat(sprintf(paste0("t = %d: missing = %.2f, step1 = %s, ",
#'                      "final = %s (%s), rho = %.4f, residual = %.4f, ",
#'                      "fixed = %d\n"), t - 1,
#'               e$missing, e$step1, e$final, e$solver, e$rho, e$residual,
#'               e$fixed))
#' }
#' print(summary(result))
#'
#' # AP (TM) 3 x 3 symmetric table with an asymmetric cell-specific bound and
#' # a known cell: replace_value, replaced and update
#'
#' X_true     <- matrix(c(0, 2, 1,
#'                        2, 0, 3,
#'                        1, 3, 0), 3, byrow = TRUE)
#' ival       <- matrix(NA_real_, 3, 3)
#' ival[2, 1] <- 2                        # a known cell (x_21)
#' lohi       <- rep(list(c(0, NA)), 9)   # x >= 0
#' lohi[[2]]  <- c(0, 0.1)                # x_12 <= 0.1, but not x_21
#' for (replace_value in list(NA_real_, NULL)) {
#'   result <- tmpinvi(ival = ival, ibounds = lohi, update = TRUE,
#'                     symmetric = TRUE, replace_value = replace_value,
#'                     b_row = rowSums(X_true), b_col = colSums(X_true))
#'   rc     <- which(result$replaced, arr.ind = TRUE)  # replaced cells
#'   rc     <- rc[order(rc[, 1], rc[, 2]), , drop = FALSE]
#'   cat("replace_value =", deparse(replace_value), ": replaced cells =",
#'       if (nrow(rc)) sprintf("(%d, %d)", rc[, 1], rc[, 2]) else "none", "\n")
#'   cat("result$x:\n");    print(round(result$x, 4))
#'   cat("result$data:\n"); print(round(result$data, 4))
#' }
#' cat("CLSP estimate before the symmetrization (x_12 <= 0.1 holds):\n")
#' print(round(result$model$x, 4))
#'
#' # AP (TM) 12 x 12 trade matrix with a zero diagonal and 30% of known cells
#' # (ival), estimated as reduced models of (7, 7), i.e. 2 x 2 blocks of
#' # 6 x 6 cells
#'
#' set.seed(123456789)
#'
#' # sample (dataset)
#' m      <- 12; p <- 12                                       # dimensions
#' X_true <- abs(matrix(rnorm(m * p), m, p)) * (1 - diag(m))   # zero diagonal
#' # 30% known cells
#' ival   <- ifelse(matrix(runif(m * p), m, p) < 0.3, X_true, NA)
#'
#' # model
#' blocks <- list()
#' result <- tmpinvi(
#'   ival = ival, ibounds = c(0, NA), update = TRUE,
#'   postestimation = function(model, i)        # called for each block i
#'     blocks[[i]] <<- list(dim = dim(model$x), step1 = model$status$step1,
#'                          residual = model$residual),
#'   b_row = rowSums(X_true), b_col = colSums(X_true),
#'   zero_diagonal = "exact",                   # x_kk = 0 via bounds
#'   reduced = c(7, 7)                          # reduced models of (7, 7)
#' )
#'
#' # results
#' for (i in seq_along(blocks))                 # last sweep
#'   cat(sprintf("block %d: dim = (%d, %d), step1 = %s, residual = %.1e\n", i,
#'               blocks[[i]]$dim[1], blocks[[i]]$dim[2], blocks[[i]]$step1,
#'               blocks[[i]]$residual))
#' known <- !is.na(ival)
#' cat("full:", result$full, " sweeps:", result$sweeps, "\n")
#' cat("min(X_hat) =", min(result$x), " max |diag(X_hat)| =",
#'     max(abs(diag(result$x))), "\n")
#' cat("max |known - ival|:",
#'     sprintf("%.2e", max(abs(result$x[known] - ival[known]))), "\n")
#' cat("max |row sums - b_row|:",
#'     sprintf("%.1e", max(abs(rowSums(result$x) - rowSums(X_true)))), "\n")
#' s1 <- summary(result, i = 1)
#' cat("summary(result, i = 1): n_fixed =", s1$n_fixed, ", rank =", s1$rank,
#'     "\n")
#'
#' full <- tmpinvi(ival = ival, ibounds = c(0, NA), zero_diagonal = "exact",
#'                 b_row = rowSums(X_true), b_col = colSums(X_true))
#' cat("full model: max |row sums - b_row| =",
#'     sprintf("%.1e", max(abs(rowSums(full$x) - rowSums(X_true)))), "\n")
#' cat("max |X_hat - X_full|:",
#'     sprintf("%.4f", max(abs(result$x - full$x))), "\n")
#'
#' @export
tmpinvi <- function(..., ival=NULL, ibounds=NULL, preestimation=NULL,
                    postestimation=NULL, update=FALSE) {
  call <- match.call()
  dots <- list(...)
  # data, not code: do.call() would evaluate it; ibounds stays lazy (see below)
  lang <- Filter(is.language,
                 c(list(ival=ival,
                        preestimation=preestimation,
                        postestimation=postestimation,
                        update=update), dots))
  if (length(lang))
    stop(.error(sprintf("%s must be data, not an unevaluated expression.",
                        names(lang)[1L])))
  if (length(dots) > 0L && (is.null(names(dots)) || any(names(dots) == "")))
    stop(.error("All arguments of tmpinvi() must be named."))
  if (!((is.logical(update) && length(update) == 1L && !is.na(update)) ||
        (is.numeric(update) && length(update) == 1L && update %in% c(0, 1))))
    stop(.error("update must be TRUE or FALSE."))      # "no" is not FALSE

  # ival (it replaces M and b_val) and the hooks
  if (!is.null(ival)) {
    ival <- .ival(ival, dots)
    dots <- dots[setdiff(names(dots), c("b_val", "M"))]
  }
  if (!is.null(preestimation)  && !is.function(preestimation))
    stop(.error("preestimation must be a function."))
  if (!is.null(postestimation) && !is.function(postestimation))
    stop(.error("postestimation must be a function."))
  if (!is.null(preestimation)  && !.accepts(preestimation, 1L))
    stop(.error("preestimation must accept one argument (ival)."))
  # called as (model) or (model[[i]], i)
  if (!is.null(postestimation)) {
    if (is.null(dots[["reduced"]])) {
      if (!.accepts(postestimation, 1L))
        stop(.error("postestimation must accept one argument (model)."))
    } else if (!.accepts(postestimation, 2L))
      stop(.error(paste0("postestimation must accept two arguments ",
                         "(model, i) in the reduced model.")))
  }

  # preestimation(ival); a returned matrix replaces ival
  if (!is.null(preestimation)) {
    out <- preestimation(ival)
    if (!is.null(ival) && (is.matrix(out) || is.data.frame(out)) &&
        identical(dim(out), dim(ival)))
      ival <- .ival(out, dots)
  }

  # the known cells of ival become the model rows (M, b_val)
  if (!is.null(ival) && !all(is.na(ival))) {
    b_raw      <- as.vector(t(ival))                   # row-major
    # rows of I only, not the full I
    cells      <- which(!is.na(b_raw))
    dots$M     <- matrix(0, length(cells), length(b_raw))
    dots$M[cbind(seq_along(cells), cells)] <- 1
    dots$b_val <- b_raw[!is.na(b_raw)]
  }

  # ibounds, evaluated after preestimation(); it replaces bounds
  if (!is.null(ibounds)) {
    dots <- dots[setdiff(names(dots), "bounds")]
    # checked here, not above: ibounds is lazy
    if (is.function(ibounds)) {
      if (!.accepts(ibounds, 1L))
        stop(.error("ibounds must accept one argument (ival)."))
      ibounds <- ibounds(ival)
    }
    if (is.language(ibounds))                          # data, not code
      stop(.error("ibounds must be data, not an unevaluated expression."))
    if (!is.null(ibounds))
      dots["bounds"] <- list(ibounds)
  }

  # estimation by rtmpinv::tmpinv()
  result <- do.call(rtmpinv::tmpinv, dots)

  # postestimation() of the full model or of each block of the last sweep
  if (!is.null(postestimation)) {
    if (isTRUE(result$full)) postestimation(result$model)
    else for (i in seq_along(result$model))
      postestimation(result$model[[i]], i)
  }

  # data: ival with its missing cells filled from x (update), or x
  x <- as.matrix(result$x)
  if (isTRUE(update) && !is.null(ival)) {
    if (!identical(dim(ival), dim(x)))
      stop(.error("Dimensions of ival and result$x do not match."))
    data          <- ival
    missing       <- is.na(data)
    data[missing] <- x[missing]
  } else {
    data          <- x
  }

  out      <- .tmpinvi.result(result, data)
  out$call <- call
  out
}
#' @export
print.tmpinvi <- function(x, ...) {
  if (!is.null(x$call)) {                              # at most 4 lines
    txt <- deparse(x$call, width.cutoff=70L, nlines=4L)
    cat("Call:\n", paste(txt, collapse="\n"),
        if (length(txt) == 4L) " ...", "\n", sep="")
  }
  cat(sprintf("<TMPinvi: %s model, %d x %d table%s%s>\n",
              if (isTRUE(x$full)) "full" else "reduced",
              nrow(x$x), ncol(x$x),
              if (isTRUE(x$full) || is.null(x$sweeps)) "" else
              sprintf(", %d blocks, %d sweeps", length(x$model),
                      as.integer(x$sweeps)),
              if (isFALSE(x$converged)) ", not converged" else ""))
  cat("data:\n")
  print(x$data, ...)
  if (any(x$replaced))
    cat(sprintf("replaced: %d cells\n", sum(x$replaced)))
  models <- if (inherits(x$model, "clsp")) list(x$model) else x$model
  if (length(models) > 0L) {
    step1  <- unique(vapply(models, function(v) as.character(
                              v$status$step1), character(1L)))
    fin    <- unique(vapply(models, function(v) as.character(
                              v$status$final), character(1L)))
    cat(sprintf("status: step1 = %s, final = %s\n",
                paste(step1, collapse=" | "), paste(fin, collapse=" | ")))
  }
  invisible(x)
}
#' Summary of a fitted TMPinvi object
#'
#' Returns the summary of the underlying CLSP fit
#' (\code{\link[rclsp]{clsp}}): of the full model, or of block \code{i} of a
#' reduced model.
#'
#' @param object An object of class \code{"tmpinvi"}.
#' @param i integer or \code{NULL}, default = \code{NULL}.
#'   Index (1-based) of a reduced-block model in \code{object$model};
#'   required in the reduced model. A single whole number in
#'   \code{1..length(object$model)}; logical values, strings, lists,
#'   complex numbers and functions signal a \code{tmpinviError}.
#' @param ... Unused.
#'
#' @return An object of class \code{"summary.clsp"}.
#'
#' @examples
#' ## 4 x 4 table with two known cells (NA: unknown), x >= 0
#' ival <- matrix(NA, 4, 4)
#' ival[1, 1] <- 2
#' ival[3, 2] <- 1
#' result <- tmpinvi(ival = ival, b_row = c(4, 5, 6, 5),
#'                   b_col = c(5, 5, 5, 5), ibounds = c(0, NA))
#' class(summary(result))                              # full model
#'
#' ## reduced model: 4 blocks of at most 2 x 2 cells, summary of block 2
#' result <- tmpinvi(ival = ival, b_row = c(4, 5, 6, 5),
#'                   b_col = c(5, 5, 5, 5), ibounds = c(0, NA),
#'                   reduced = c(3, 3))
#' summary(result, i = 2)
#' @export
summary.tmpinvi <- function(object, i=NULL, ...) {
  if (inherits(object$model, "clsp"))
    return(summary(object$model))
  if (is.null(i))
    stop(.error("Reduced model: please supply the block index using i=#."))
  # no logical, string, list, complex, closure
  if (!is.numeric(i) || length(i) != 1L || !is.finite(i) ||
      i != round(i) || i < 1 || i > length(object$model))
    stop(.error(sprintf("i must be in 1..%d for reduced model.",
                        length(object$model))))
  summary(object$model[[as.integer(i)]])
}
################################################################################
# Ancillary functions
################################################################################
.whole <- function(x, name) {
  # a scalar, finite, positive whole number as an integer, else an error
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 1 ||
      x != round(x))
    stop(.error(sprintf("%s must be a positive whole number.", name)))
  # 1e300: no NA (as.integer)
  if (x <= .Machine$integer.max) as.integer(x) else as.numeric(x)
}
.accepts <- function(f, n) {
  # FALSE if the function f cannot be called with n positional arguments
  # (e.g. function() NULL as preestimation, called with ival: "unused
  # argument"), TRUE otherwise, also if its formals cannot be read (some
  # primitives); an error signaled inside f is not caught by tmpinvi()
  a <- args(f)
  if (is.null(a)) return(TRUE)                         # e.g. `[`
  fm <- formals(a)
  # missing formals are lazy
  "..." %in% names(fm) || length(fm) >= n
}
.ival <- function(ival, dots) {
  # ival as a numeric matrix, checked for Inf and the dimensions of the table
  if (is.data.frame(ival)) ival <- as.matrix(ival)
  if (!is.matrix(ival) || length(dim(ival)) != 2L ||
      !(is.numeric(ival) || is.logical(ival)))
    stop(.error("ival must be a 2D matrix or data.frame (numeric)."))
  storage.mode(ival) <- "double"
  if (any(is.infinite(ival)))
    stop(.error("ival must not contain inf."))
  if (!is.null(dots$b_row) && !is.null(dots$b_col)) {
    i <- if (is.null(dots$i)) 1L else .whole(dots$i, "i")
    j <- if (is.null(dots$j)) 1L else .whole(dots$j, "j")
    if (nrow(ival) != length(dots$b_row) * i ||
        ncol(ival) != length(dots$b_col) * j)
      stop(.error(paste0("Dimensions of ival and the table (b_row, b_col, ",
                         "i, j) do not match.")))
  }
  ival
}
.tmpinvi.result <- function(result, data) {
  # the "tmpinvi" object of a fitted "tmpinv" object (or a list with the
  # elements full, model and x) and the processed matrix data
  x        <- as.matrix(result$x)
  storage.mode(x) <- "double"
  replaced <- if (is.null(result$replaced))
                matrix(FALSE, nrow=nrow(x), ncol=ncol(x)) else
                matrix(as.logical(result$replaced), nrow=nrow(x),
                       ncol=ncol(x))
  # converged and check: reduced model (rtmpinv 3.1.0), NULL in the full
  # model and in the result of an older rtmpinv
  structure(list(full=result$full, model=result$model, x=x, data=data,
                 replaced=replaced, sweeps=result$sweeps,
                 converged=result$converged, check=result$check,
                 result=result),
            class="tmpinvi")
}
# an extra line to even the total number
