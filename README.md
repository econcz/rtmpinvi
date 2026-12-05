# rtmpinvi — Interactive Tabular Matrix Problems via Pseudoinverse Estimation

**Interactive Tabular Matrix Problems via Pseudoinverse Estimation (TMPinvi)** is an interactive wrapper for the `tmpinv()` function of the [rtmpinv](https://github.com/econcz/rtmpinv "Tabular Matrix Problems via Pseudoinverse Estimation") package. It extends `tmpinv()` with pre- and post-estimation processing and a streamlined way to pass prior cell information.

Tabular Matrix Problems via Pseudoinverse Estimation (TMPinv) is a two-step estimation method that reformulates structured table-based systems — such as allocation problems, transaction matrices and input–output tables — as structured least-squares problems. Based on the [Convex Least Squares Programming (CLSP)](https://github.com/econcz/rclsp "Convex Least Squares Programming") framework, TMPinv solves systems with row and column constraints, block structure and optionally reduced dimensionality in two steps ([The Estimator](#the-estimator)): (1) it constructs a canonical constraint form and applies a pseudoinverse-based projection; (2) a convex-programming correction stage then selects, among the equally well-fitting solutions, the one closest to the pseudoinverse estimate in a Lasso, Ridge or Elastic Net sense.

Bounds on the cells (e.g. non-negativity, upper limits or fixed cells) are enforced exactly by CLSP; the totals and the known cell values are fitted in least squares (see [How TMPinvi Works](#how-tmpinvi-works) and [Limitations](#limitations)). All calculations use double precision.

The method is described in Bolotov (2025), see [Bibliography](#bibliography).

Version 3.1.0 of rtmpinvi implements the methodology of version 5.1.0 of the Python package [pytmpinvi](https://github.com/econcz/pytmpinvi) (and, through rtmpinv 3.1.0 and rclsp 3.1.0, of pytmpinv 5.1.0 and pyclsp 5.1.0); the [R-specific differences](#r-specific-differences) are listed below. Changes between versions are listed in [NEWS.md](NEWS.md).

## Contents

- [Installation](#installation)
- [How TMPinvi Works](#how-tmpinvi-works): [The Estimator](#the-estimator), [What TMPinvi Adds](#what-tmpinvi-adds), [The Order of Operations](#the-order-of-operations), [Prior Cell Information](#prior-cell-information-ival), [Dynamic Bounds](#dynamic-bounds-ibounds), [Hooks](#pre--and-post-estimation-hooks), [Fitted Table and Completed Data](#fitted-table-and-completed-data-update-replace_value-replaced)
- [Examples](#examples):
  [1. Quick Example](#1-quick-example-completing-a-panel-of-trade-matrices),
  [2. Prior Cell Information](#2-prior-cell-information-and-update),
  [3. Bounds](#3-static-programmatic-and-callable-bounds),
  [4. Hooks](#4-pre--and-post-estimation-hooks),
  [5. `replace_value`](#5-replace_value-replaced-and-update),
  [6. Reduced Models](#6-reduced-block-wise-models)
- [User Reference](#user-reference): [TMPinvi Arguments](#tmpinvi-arguments), [TMPinv Arguments](#tmpinv-arguments), [CLSP Arguments](#clsp-arguments), [Value](#value), [Methods](#methods)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Limitations](#limitations)
- [R-Specific Differences](#r-specific-differences)
- [What's New in 3.1.0](#whats-new-in-310) · [What's New in 3.0.0](#whats-new-in-300)
- [Citing](#citing)
- [Acknowledgements](#acknowledgements) · [Bibliography](#bibliography) · [License](#license)

## Installation

```r
install.packages("rtmpinvi")
```

The package requires R ≥ 4.3 and depends on [rtmpinv](https://cran.r-project.org/package=rtmpinv) ≥ 3.1.0, which installs [rclsp](https://cran.r-project.org/package=rclsp) ≥ 3.1.0 together with [CVXR](https://cran.r-project.org/package=CVXR) ≥ 1.9.3 and its solvers OSQP, CLARABEL and HiGHS. The examples use base R only (the Quick Example uses `lm()` and `predict()` of the stats package).

## How TMPinvi Works

### The Estimator

TMPinv treats the table as an allocation problem, AP (TM), of [CLSP](https://github.com/econcz/rclsp "Convex Least Squares Programming") and solves it in two steps:

1. **Step 1** finds the best least-squares fit of the totals and the known cells: the minimum-norm pseudoinverse solution or, with bounds on the cells, a bounded least-squares solution (bounded-variable least squares, BVLS).
2. **Step 2** (`final = TRUE`, the default) keeps this fit and selects, among all tables that attain it, the one closest to the unbounded pseudoinverse estimate (`model$zhat0`) in a Lasso, Ridge or Elastic Net sense (α), subject to the bounds.

The properties that matter most in practice:

- **Soft rows, exact bounds.** The totals and the known cells are *least-squares rows*, met exactly only if they are consistent with each other and with the bounds ([Limitations](#limitations)). Bounds on the cells (non-negativity, upper limits, fixed cells) are enforced exactly in both steps.
- **ρ and `residual`.** ρ (`model$rho`) is the smallest residual attainable under the bounds on the *retained* system, i.e. after the singular-value cutoff `rcond`; ρ = 0 means feasibility within this numerical rank, not that the rows hold exactly. `model$residual` is the residual of the returned table on the original rows; it equals ρ up to solver accuracy unless singular values were discarded (a fallback to the Step 1 estimate has the same fit on the retained system).
- **α.** All values of α attain the same ρ and only select among the equally well-fitting tables; the default α = 1 (Ridge) gives the minimum-norm one (for `Z` = I). Without active bounds (or signed slacks), Step 2 returns the Step 1 estimate for every α.
- **Working set.** `model$fixed` reports the final working set of Step 1, i.e. the cells that the active-set method fixed at a bound; it is not the set of cells at a bound (Example 2).
- **Reduced models.** With `reduced`, the table is estimated by block-coordinate sweeps, one block at a time with the others fixed, until the change of every cell is within the tolerance of its own scale (rtmpinv's [Reduced Models](https://github.com/econcz/rtmpinv#reduced-block-wise-models)); the totals and known values are then checked (`result$check`, `result$converged`).

The canonical form, Step 2, the zero diagonal, symmetry and the reduced models are documented in [rtmpinv](https://github.com/econcz/rtmpinv "Tabular Matrix Problems via Pseudoinverse Estimation") and [rclsp](https://github.com/econcz/rclsp "Convex Least Squares Programming").

### What TMPinvi Adds

`tmpinvi()` estimates the same model as `rtmpinv::tmpinv()` (an allocation problem, AP (TM), of CLSP with row and column totals, optional known values, bounds, a zero diagonal, symmetry or reduced blocks) and adds four options for interactive and repeated use, e.g. in loops over years, regions or iterations of a data-completion workflow:

- **Prior cell information** (`ival`): an m × p matrix of known cell values with `NA` for the missing cells, instead of a model matrix `M` and a vector `b_val` ([details](#prior-cell-information-ival)).
- **Dynamic bounds** (`ibounds`): cell-value bounds that can be computed from the data, created or modified by `preestimation()` or supplied as a function `ibounds(ival)` ([details](#dynamic-bounds-ibounds)).
- **Hooks** (`preestimation`, `postestimation`): functions called before and after the estimation, e.g. to prepare the inputs or to record the diagnostics of every fit ([details](#pre--and-post-estimation-hooks)).
- **Updating** (`update`): the matrix `ival` with its missing cells filled by the estimate, returned as `result$data` ([details](#fitted-table-and-completed-data-update-replace_value-replaced)).

All other arguments (`b_row`, `b_col`, `S`, `i`, `j`, `zero_diagonal`, `reduced`, `sweep_limit`, `symmetric`, `replace_value`, `tolerance`, `iteration_limit`, `cond_tolerance`, `slack_sign`, `r`, `final`, `alpha`) are passed to `tmpinv()`, and the further arguments of CLSP (`Z`, `rcond`, `scale`, solver arguments) are passed on by `tmpinv()` to `rclsp::clsp()`. All arguments must be named.

### The Order of Operations

A call of `tmpinvi()` performs the following steps:

1. `ival` is converted to a numeric matrix (a data frame is converted with `as.matrix()`) and checked (2-D, no `Inf` and, if `b_row` and `b_col` are given, the dimensions of the table (m, p) = (`length(b_row)`·`i`, `length(b_col)`·`j`)); if `ival` is supplied, `M` and `b_val` in `...` are discarded.
2. `preestimation(ival)` is called. It receives the matrix of step 1 (or `NULL`). Since R objects are not modified in place, a matrix (or data frame) with the dimensions of `ival` returned by `preestimation()` replaces `ival` (and is checked again); any other return value is ignored.
3. The known cells of `ival` (row-major, i.e. in the order of `as.vector(t(ival))`) become the model rows: `M` is the corresponding row subset of the identity matrix and `b_val` their values. If all cells are missing, no model rows are passed.
4. `ibounds` is evaluated — after `preestimation()`, so that the hook can create or modify the object passed as `ibounds` (R's lazy evaluation of arguments). If it is not `NULL`, `bounds` in `...` is discarded; if it is a function, it is called as `ibounds(ival)`, and its return value is used as the bounds.
5. `rtmpinv::tmpinv(bounds = ibounds, M = M, b_val = b_val, ...)` is solved: `tmpinv()` normalizes the bounds, builds the CLSP problem(s), solves them with `rclsp::clsp(problem = "ap", ...)` and applies `symmetric` and `replace_value`.
6. `postestimation(model)` is called with the `"clsp"` object of the full model, or `postestimation(model[[i]], i)` for each block fit (i = 1, 2, …) of the last sweep of the reduced model.
7. `result$data` is built: `ival` with the missing cells filled from `result$x` (`update = TRUE`), or `result$x`.

### Prior Cell Information (`ival`)

The known cells of `ival` are model rows of CLSP, i.e. *least-squares rows* like the totals:

- **Consistent known cells** (with the totals and the bounds) are reproduced exactly up to rounding (Example 2), unless a cutoff `rcond` discards a direction needed to reproduce them (then ρ > 0, although a table meeting them exists).
- **Inconsistent known cells** are traded off against the totals (Example 3).
- **Exact values.** To impose a known value exactly, fix the cell through its bounds, low = high, e.g. with a function `ibounds` that returns `c(v, v)` for the known cells (Example 3 (c)).
- **Reduced model.** The known cells are mapped to the blocks (`M` is a row subset of the identity matrix, as required by `tmpinv()`) and fitted together with the totals by the block sweeps.

### Dynamic Bounds (`ibounds`)

`ibounds` accepts every form of `tmpinv(bounds = ...)`: a single pair `c(low, high)` for all cells, a list of one pair or of m·p pairs (row-major; a pair may also be a list such as `list(0, NULL)`), or an (m·p) × 2 matrix or data frame.

- `NA`, `NaN`, `NULL` (inside a list pair) and ±`Inf` denote an unbounded side, so that the columns of a data frame with missing bounds can be passed directly (`cbind(lb, ub)`, Example 1); low = high fixes a cell.
- The bounds are enforced exactly by CLSP in both steps, also in the reduced model; malformed bounds signal a `tmpinvError`.

"Dynamic" bounds can be supplied in three ways (Example 3):

- **static**: a pair, list or matrix computed before the call, e.g. from a regression (Example 1);
- **programmatic**: an object that `preestimation(ival)` creates or modifies in the calling environment (e.g. with `<<-`), passed by name as `ibounds`: since the argument is evaluated only after `preestimation()`, the new value is used;
- **callable**: a function `ibounds(ival)` that returns the bounds; it is called after `preestimation()` and receives the same `ival` (`NULL` if no `ival` is supplied). A return value of `NULL` leaves the cells unbounded.

### Pre- and Post-Estimation Hooks

`preestimation(ival)` is called once before the estimation, and `postestimation(model)` after it with the fitted `"clsp"` object (`result$model`), or `postestimation(model[[i]], i)` for each block `i` of a reduced model (the block fits of the last sweep). The return value of `postestimation()` is ignored, and that of `preestimation()` too, unless it is a matrix with the dimensions of `ival` (see [The Order of Operations](#the-order-of-operations)).

The `"clsp"` object holds the outcome of the fit (rclsp 3.1.0), so that a postestimation hook can log or check every fit (Example 4):

- `model$status` (`step1`, `final`, `solver`, …), `model$rho` and `model$residual` (see [The Estimator](#the-estimator));
- `model$fixed`, the components in the final working set of Step 1, i.e. fixed at a bound;
- `model$zhat0`, `model$rank` and the goodness-of-fit statistics.

Results are collected outside the hook with `<<-` or in an environment. `model$x` is the CLSP estimate before the symmetrization and the replacement of `tmpinv()`.

### Fitted Table and Completed Data (`update`, `replace_value`, `replaced`)

- **Fitted table.** `result$x` is the fitted table: every cell comes from the fit, including the cells that were observed in `ival`.
- **Completed data.** With `update = TRUE` and `ival` supplied, `result$data` is `ival` with only its missing cells replaced by the corresponding cells of `result$x`, so that the known cells keep their values from `ival`, even where the fit differs from them (soft rows, Example 1) or is symmetrized (Example 5). Without `ival` or with `update = FALSE`, `result$data` is `result$x`.
- **Identification.** A simulation in which `result$data` recovers the true table does not show that the totals, the known cells and the bounds identify the table: when several tables attain the same fit, the estimator selects one of them ([The Estimator](#the-estimator)). Example 2 shows why its table is identified.

Since rtmpinv 3.0.0, `replace_value` (`NA_real_` by default; `NULL` keeps the estimate) applies only to

- the cells of a (full or block) model whose bounded Step 1 did not converge (`model$status$step1` starting with *"not converged"*) and
- the cells that violate their bounds after the symmetrization (`symmetric = TRUE` with asymmetric bounds).

The replaced cells are reported in the logical matrix `result$replaced` (copied from the result of `tmpinv()`), and they are carried into `result$data` only where `ival` is missing (Example 5). A replaced cell in `result$data` therefore marks a missing cell that could not be estimated reliably.

## Examples

Each example below is self-contained; the output shown was produced by running it with rtmpinvi 3.1.0, rtmpinv 3.1.0 and rclsp 3.1.0 (R 4.5.3, CVXR 1.9.3, S7 1.0.0, macOS arm64; the last digits of solver-dependent values may differ across platforms and solver versions). The random tables are drawn with R's random number generator and differ from those of the pytmpinvi examples.

### 1. Quick Example: Completing a Panel of Trade Matrices

A panel of ten 5 × 5 export matrices with a zero diagonal, about half of whose cells are observed, is completed year by year from the exports (`EX`, row totals), the imports (`IM`, column totals), the observed cells and regression-based upper bounds, in two passes.

```r
library(rtmpinvi)

# Reproducibility
set.seed(123456789)

iso2    <- c("CN", "DE", "JP", "NL", "US")
n_years <- 10
year    <- 2016:(2016 + n_years - 1)
m       <- length(iso2)

# Panel-like data frame: one row per year and exporter
df <- expand.grid(iso2 = iso2, year = year, stringsAsFactors = FALSE)[, 2:1]

ex_cols     <- paste0("EX_", iso2)
df[ex_cols] <- NA_real_
df$EX       <- NA_real_
df$IM       <- NA_real_

X_true <- list()

# True transaction matrices (zero diagonal) and incomplete observations
for (t in seq_along(year)) {
  scale <- 1000 * 1.05^(t - 1)

  X       <- matrix(runif(m * m, 0, scale), m, m)
  diag(X) <- 0

  X_true[[t]] <- X

  rows        <- df$year == year[t]
  df$EX[rows] <- rowSums(X)
  df$IM[rows] <- colSums(X)

  X_obs <- X
  X_obs[matrix(runif(m * m), m, m) > 0.5] <- NA

  df[rows, ex_cols] <- X_obs
}

# Upper bounds: fitted mean + 1.95996 standard errors of a linear model by
# country and year
cv <- qnorm(0.975)

for (nm in ex_cols) {
  fit <- lm(df[[nm]] ~ year * iso2, data = df, na.action = na.exclude)
  pr  <- predict(fit, df, se.fit = TRUE)

  ub  <- pr$fit + cv * pr$se.fit
  ub[ub < 0] <- NA  # NA: no upper bound

  df[[paste0("_", nm, "_lb")]] <- 0
  df[[paste0("_", nm, "_ub")]] <- ub
}

lb_cols <- paste0("_EX_", iso2, "_lb")
ub_cols <- paste0("_EX_", iso2, "_ub")

# Two passes of completion: pass 1 fills the missing cells, pass 2 refits the
# completed tables
df_out <- df
fits   <- list()
x_fit  <- list()

for (step in 1:2) {
  for (y in year) {
    idx <- df_out$year == y
    d   <- df_out[idx, ]

    lb  <- as.vector(t(as.matrix(d[lb_cols])))  # row-major
    ub  <- as.vector(t(as.matrix(d[ub_cols])))

    fit <- tmpinvi(
      ival           = as.matrix(d[ex_cols]),
      ibounds        = cbind(lb, ub),  # (m * m) x 2, NA = unbounded
      b_row          = d$EX,
      b_col          = d$IM,
      zero_diagonal  = "exact",        # x_kk = 0 via bounds
      alpha          = 1,
      update         = TRUE,
      postestimation = function(model)
        fits[[paste(step, y)]] <<- list(step1 = model$status$step1,
                                        rho = model$rho)
    )

    x_fit[[paste(step, y)]] <- fit$x      # fitted table
    df_out[idx, ex_cols]    <- fit$data   # completed data
  }
}

# results: fitted x (pass 2) and completed data vs. the true tables
tab   <- function(d, y) as.matrix(d[d$year == y, ex_cols])
Xf    <- lapply(year, function(y) x_fit[[paste(2, y)]])
Xd    <- lapply(year, function(y) tab(df_out, y))
miss  <- lapply(year, function(y) is.na(tab(df, y)))  # initially missing
off   <- lapply(miss, function(k) k & diag(m) == 0)   # ... off-diagonal
cells <- lapply(miss, function(k) k | TRUE)           # all cells

sums  <- function(X, f) max(mapply(function(A, B) max(abs(f(A) - f(B))),
                                   X, X_true))
r2    <- function(X, mask) {
  e <- unlist(Map(`[`, X, mask))
  v <- unlist(Map(`[`, X_true, mask))
  1 - sum((v - e)^2) / sum((v - mean(v))^2)
}

cat("missing cells left in the completed data:", sum(is.na(unlist(Xd))),
    "\n")
for (name in c("fitted x", "completed data")) {
  X <- if (name == "fitted x") Xf else Xd
  cat(sprintf("%s: max |row sums - EX| = %.2e, max |col sums - IM| = %.2e\n",
              name, sums(X, rowSums), sums(X, colSums)))
}
cat("fitted x: min =", min(unlist(Xf)), " max |diagonal| =",
    max(abs(unlist(lapply(Xf, diag)))), "\n")
cat("step 1 status:", unique(vapply(fits, `[[`, "", "step1")), "\n")
cat("rho, pass 1:", sprintf("%.1f", vapply(year, function(y)
    fits[[paste(1, y)]]$rho, 0)), "\n")
d12   <- vapply(year, function(y)
  max(abs(x_fit[[paste(2, y)]] - x_fit[[paste(1, y)]])), 0)
cat(sprintf("max |x pass 2 - x pass 1| over all cells: %.1e\n", max(d12)))
cat(sprintf("R2, all %d cells, completed data vs. true: %.4f\n",
            sum(unlist(cells)), r2(Xd, cells)))
cat(sprintf("R2, all %d cells, fitted x vs. true: %.4f\n",
            sum(unlist(cells)), r2(Xf, cells)))
cat(sprintf(paste0("R2, %d initially missing cells, completed data ",
                   "(= fitted x) vs. true: %.4f\n"),
            sum(unlist(miss)), r2(Xd, miss)))
cat(sprintf(paste0("R2, %d initially missing off-diagonal cells, ",
                   "completed data vs. true: %.4f\n"),
            sum(unlist(off)), r2(Xd, off)))
```

Output:

```text
missing cells left in the completed data: 0 
fitted x: max |row sums - EX| = 7.34e+02, max |col sums - IM| = 2.64e+02
completed data: max |row sums - EX| = 9.64e+02, max |col sums - IM| = 6.65e+02
fitted x: min = 0  max |diagonal| = 0 
step 1 status: converged 
rho, pass 1: 97.2 27.8 16.3 573.7 207.5 591.0 428.6 1134.4 338.1 749.9 
max |x pass 2 - x pass 1| over all cells: 8.6e-12
R2, all 250 cells, completed data vs. true: 0.8530
R2, all 250 cells, fitted x vs. true: 0.8214
R2, 124 initially missing cells, completed data (= fitted x) vs. true: 0.7087
R2, 101 initially missing off-diagonal cells, completed data vs. true: 0.5783
```

**Bounds.** The upper bounds are normal-approximation upper confidence limits of the fitted mean of a linear model by country and year (the fitted mean plus 1.95996 standard errors, `qnorm(0.975)`; t-based limits would be somewhat wider). They bound a mean, not individual flows, and serve as illustrative assumptions; negative limits become `NA` (no upper bound), and the lower bounds are 0. They are passed as an (m·m) × 2 matrix with `NA` sides.

**Fit.** Every missing cell is filled, and the fitted tables respect the bounds and the exact zero diagonal.

- In every year, the totals, the observed cells and the bounds cannot all be met (ρ > 0, recorded by the postestimation hook; the totals and the bounds alone conflict in 2021, 2023 and 2025 only): the bounds are kept, and the totals and the observed cells are fitted in least squares, so that the row and column sums deviate from `EX` and `IM`.
- The completed data deviate more, because they keep the observed values, 14 of which (in six years) lie above their caps (by up to 393.06).
- In pass 2, every cell is known, and the refit reproduces the pass-1 tables cell by cell, up to rounding (the printed maximum difference); the equal values of ρ alone would not show this.

**Accuracy.** The first two R² values cover all 250 cells, observed ones included, so they do not measure the accuracy of the imputation; the completed data score higher because their observed cells are the true values. The imputation is measured over the 124 initially missing cells (0.7087), where the completed data equal the fitted x, and over the 101 initially missing off-diagonal cells (0.5783), which exclude the diagonal zeros fixed by the bounds.

### 2. Prior Cell Information and `update`

```r
library(rtmpinvi)

# AP (TM) 4 x 5 table with known row and column sums, known cells (ival)
# and x >= 0

set.seed(9)

# sample (dataset)
m      <- 4; p <- 5                                   # dimensions (m x p)
X_true <- round(matrix(runif(m * p, 0, 10), m, p), 1) # non-negative X_true
X_true[matrix(runif(m * p), m, p) < 0.4] <- 0         # empty cells
ival   <- X_true                                      # prior information
ival[matrix(runif(m * p), m, p) < 0.6] <- NA          # missing cells (NA)

# model
result <- tmpinvi(
  ival    = ival,                     # known cells -> M, b_val
  ibounds = c(0, NA),                 # x >= 0, enforced exactly
  b_row   = rowSums(X_true), b_col = colSums(X_true),
  update  = TRUE                      # fill the missing cells
)
# the same model without bounds
x_free <- tmpinvi(ival = ival, b_row = rowSums(X_true),
                  b_col = colSums(X_true))$x

# results
cat("true X:\n"); print(X_true)
cat("ival:\n");   print(ival)
cat("result$data (ival with the missing cells filled):\n")
print(round(result$data, 4))
known <- !is.na(ival)
cat("known cells:", sum(known), " model rows:",
    nrow(result$model$A) - result$model$C_idx[1],
    " cells at 0 in Step 1:", sum(result$model$fixed), "\n")
cat("min(X_hat)             :", min(result$x), "\n")
cat("min(X_hat), unbounded  :", round(min(x_free), 4), "\n")
cat("max |X_hat - X_true|   :",
    sprintf("%.2e", max(abs(result$data - X_true))), "\n")
cat("max |known - ival|     :",
    sprintf("%.2e", max(abs(result$x[known] - ival[known]))), "\n")
cat("max |row sums - b_row| :", sprintf("%.2e",
    max(abs(rowSums(result$data) - rowSums(X_true)))), "\n")
cat("max |col sums - b_col| :", sprintf("%.2e",
    max(abs(colSums(result$data) - colSums(X_true)))), "\n")
cat("status:", result$model$status$step1, "/", result$model$status$final,
    sprintf("rho = %.2e, replaced = %d\n", result$model$rho,
            sum(result$replaced)))
```

Output:

```text
true X:
     [,1] [,2] [,3] [,4] [,5]
[1,]  2.2  4.4  6.7  8.8  4.0
[2,]  0.0  1.3  9.9  3.0  9.8
[3,]  0.0  0.0  0.0  0.0  0.0
[4,]  0.0  0.0  0.1  5.0  4.9
ival:
     [,1] [,2] [,3] [,4] [,5]
[1,]  2.2   NA   NA   NA  4.0
[2,]  0.0   NA  9.9    3  9.8
[3,]   NA    0  0.0   NA  0.0
[4,]   NA    0   NA    5   NA
result$data (ival with the missing cells filled):
     [,1] [,2] [,3] [,4] [,5]
[1,]  2.2  4.4  6.7  8.8  4.0
[2,]  0.0  1.3  9.9  3.0  9.8
[3,]  0.0  0.0  0.0  0.0  0.0
[4,]  0.0  0.0  0.1  5.0  4.9
known cells: 11  model rows: 11  cells at 0 in Step 1: 3 
min(X_hat)             : 0 
min(X_hat), unbounded  : -0.3667 
max |X_hat - X_true|   : 3.26e-14 
max |known - ival|     : 1.24e-14 
max |row sums - b_row| : 4.09e-14 
max |col sums - b_col| : 2.49e-14 
status: converged / optimal rho = 2.27e-14, replaced = 0
```

The 11 known cells of `ival` become 11 model rows (a row subset of the identity matrix). Without bounds, the minimum-norm estimate has negative cells (−0.3667). With `ibounds = c(0, NA)`, the totals and the known cells, which are consistent, are reproduced up to rounding (ρ ≈ 0).

The 3 cells printed as "cells at 0 in Step 1" are the final working set of Step 1 (`model$fixed`), not the zero cells: 8 cells of the fitted table are within 5·10⁻¹⁴ of 0.

**Identification.** Here, the totals, the known cells and x ≥ 0 identify the table. Row 3 sums to 0, so that x ≥ 0 fixes its two missing cells at 0; each of the other missing cells then follows in turn from a row or column total in which it is the only missing cell (rows 1, 2 and 4, columns 1, 2, 4 and 5). Hence `result$data`, i.e. `ival` with the 9 missing cells filled, equals the true table up to rounding. In general, recovering the true table in a simulation does not show identification ([Fitted Table and Completed Data](#fitted-table-and-completed-data-update-replace_value-replaced)).

### 3. Static, Programmatic and Callable Bounds

```r
library(rtmpinvi)

# AP (TM) 4 x 4 table with known totals and a noisy prior for the first
# row (ival): static, programmatic and callable bounds (ibounds)

set.seed(3)

# sample (dataset)
m      <- 4; p <- 4                                     # dimensions (m x p)
X_true <- round(matrix(runif(m * p, 1, 9), m, p), 1)    # positive X_true
ival   <- matrix(NA_real_, m, p)
ival[1, ] <- round(X_true[1, ] * runif(p, 0.7, 1.3), 1) # noisy prior, row 1
b_row  <- rowSums(X_true)                               # row sums
b_col  <- colSums(X_true)                               # column sums
known  <- !is.na(ival)
cat("first row: true =", X_true[1, ], " prior =", ival[1, ], " b_row[1] =",
    round(b_row[1], 1), " sum(prior) =", round(sum(ival[1, ]), 1), "\n")

report <- function(label, result) {
  cat(sprintf("%s: rho = %.4f, fixed = %d\n", label, result$model$rho,
              sum(result$model$fixed)))
  cat("    first row:", round(result$x[1, ], 4),
      "  row sums - b_row:", round(rowSums(result$x) - b_row, 4), "\n")
}

# (a) static bounds: an (m * p) x 2 matrix, NA = unbounded side
lohi  <- cbind(rep(0, m * p), NA)
res_a <- tmpinvi(ival = ival, ibounds = lohi, b_row = b_row, b_col = b_col)
report("(a) static, x >= 0             ", res_a)

# (b) programmatic bounds: an object created by preestimation(ival);
#     ibounds is evaluated after preestimation() (lazy evaluation)
bounds <- NULL
build_bounds <- function(ival)
  bounds <<- lapply(as.vector(t(ival)), function(v)  # prior +- 1%
    if (is.na(v)) c(0, NA) else c(0.99 * v, 1.01 * v))
res_b <- tmpinvi(ival = ival, ibounds = bounds, preestimation = build_bounds,
                 b_row = b_row, b_col = b_col)
report("(b) list, prior +- 1%          ", res_b)

# (c) callable bounds: ibounds(ival) is called after preestimation()
res_c <- tmpinvi(ival = ival,
                 ibounds = function(v) lapply(as.vector(t(v)), function(x)
                   if (is.na(x)) c(0, NA) else c(x, x)),  # prior cells fixed
                 b_row = b_row, b_col = b_col)
report("(c) callable, prior cells fixed", res_c)
cat("    prior cells reproduced exactly:",
    all(res_c$x[known] == ival[known]), "\n")
```

Output:

```text
first row: true = 2.3 5.8 5.6 5.3  prior = 1.8 6.5 6.9 4.6  b_row[1] = 19  sum(prior) = 19.8 
(a) static, x >= 0             : rho = 0.3623, fixed = 0
    first row: 1.6359 6.3359 6.7359 4.4359   row sums - b_row: 0.1436 -0.0205 -0.0205 -0.0205 
(b) list, prior +- 1%          : rho = 0.6524, fixed = 4
    first row: 1.782 6.435 6.831 4.554   row sums - b_row: 0.602 -0.086 -0.086 -0.086 
(c) callable, prior cells fixed: rho = 0.8552, fixed = 4
    first row: 1.8 6.5 6.9 4.6   row sums - b_row: 0.8 -0.1143 -0.1143 -0.1143 
    prior cells reproduced exactly: TRUE 
```

The prior values of the first row sum to 19.8, whereas the row total is 19, so that the known values and the totals are inconsistent.

- **(a)** With x ≥ 0 only (a matrix with `NA` upper bounds), the prior cells are least-squares rows like the totals and are traded off against them (ρ = 0.3623).
- **(b)** The list `bounds` is created by `preestimation()` with a band of ±1% around the prior values and passed by name as `ibounds`, which is evaluated after the hook. The four cells end at the lower ends of their bands (`fixed` = 4), and ρ = 0.6524.
- **(c)** The function `ibounds(ival)` fixes the prior cells through low = high: they are reproduced exactly, and the misfit is carried by the totals alone (ρ = 0.8552, the first row sum exceeds its total by 0.8).

### 4. Pre- and Post-Estimation Hooks

```r
library(rtmpinvi)

# Three 5 x 5 tables with incomplete prior information (ival), estimated in
# a loop: the hooks log the share of missing cells and the outcome of each
# CLSP fit

set.seed(42)
log <- list()

# called as preestimation(ival)
pre <- function(ival)
  log[[length(log) + 1]] <<- list(missing = mean(is.na(ival)))

# called as postestimation(model)
post <- function(model)
  log[[length(log)]] <<- c(log[[length(log)]], list(
    step1 = model$status$step1, final = model$status$final,
    solver = model$status$solver, rho = model$rho,
    residual = model$residual, fixed = sum(model$fixed)))

for (t in 0:2) {
  X_true <- matrix(runif(25, 0, 5), 5, 5) * (matrix(runif(25), 5, 5) > 0.3)
  ival   <- ifelse(matrix(runif(25), 5, 5) < 0.4, X_true, NA)
  result <- tmpinvi(ival = ival, ibounds = c(0, NA), preestimation = pre,
                    postestimation = post, update = TRUE,
                    b_row = rowSums(X_true),
                    # inconsistent for t > 0
                    b_col = colSums(X_true) * (1 + 0.02 * t))
}

for (t in seq_along(log)) {
  e <- log[[t]]
  cat(sprintf(paste0("t = %d: missing = %.2f, step1 = %s, final = %s (%s), ",
                     "rho = %.4f, residual = %.4f, fixed = %d\n"), t - 1,
              e$missing, e$step1, e$final, e$solver, e$rho, e$residual,
              e$fixed))
}
print(summary(result))
```

Output:

```text
t = 0: missing = 0.48, step1 = converged, final = optimal (OSQP), rho = 0.0000, residual = 0.0000, fixed = 1
t = 1: missing = 0.68, step1 = converged, final = optimal (OSQP), rho = 0.3143, residual = 0.3143, fixed = 2
t = 2: missing = 0.68, step1 = converged, final = optimal (OSQP), rho = 0.4875, residual = 0.4875, fixed = 1
Estimator Configuration:
  Generalized inverse:   Moore-Penrose
  Iterations (r):                    1
  Tolerance:                 1.490e-08
  Final correction:               TRUE
  Regularization (α):           1.0000
  Bounds (x):                 [0, Inf]
  Slack sign (S ≥ 0):            FALSE
  Column scaling:                FALSE
  Fixed variables:                   1

Numerical Stability:
  kappaC:                       1.4142
  kappaB:                       1.0737
  kappaA:                       7.2260
  rank:                             17

Goodness of Fit:
  r2_partial:                   1.0000
  nrmse:                        0.0306
  nrmse_partial:             1.621e-15
  z_lower:        min= 0.000e+00  max=    3.3075  mean=    1.3673  sd=    1.0602
  z_upper:        min= 0.000e+00  max=    4.2995  mean=    1.7774  sd=    1.3782
  x_lower:        min= 0.000e+00  max=    3.3075  mean=    1.3673  sd=    1.0602
  x_upper:        min= 0.000e+00  max=    4.2995  mean=    1.7774  sd=    1.3782
  y_lower:        min=       NaN  max=       NaN  mean=       NaN  sd=       NaN
  y_upper:        min=       NaN  max=       NaN  mean=       NaN  sd=       NaN
```

The preestimation hook records the share of missing cells of each table, and the postestimation hook the outcome of each CLSP fit: the status of both steps and the solver of Step 2 (OSQP here; *"none (anchor feasible)"* when the unbounded anchor already satisfies the bounds, so that no solver is needed), ρ, the residual and the size of the final working set of Step 1 (`fixed`).

The first table is consistent (ρ ≈ 0); the column totals of the second and third tables are scaled by 1.02 and 1.04, so that ρ > 0. `summary()` returns the configuration and the diagnostics of the last fit: the known cells are reproduced (`r2_partial` = 1, `nrmse_partial` ≈ 0), and the misfit is carried by the totals.

### 5. `replace_value`, `replaced` and `update`

```r
library(rtmpinvi)

# AP (TM) 3 x 3 symmetric table with an asymmetric cell-specific bound and
# a known cell: replace_value, replaced and update

X_true     <- matrix(c(0, 2, 1,
                       2, 0, 3,
                       1, 3, 0), 3, byrow = TRUE)
ival       <- matrix(NA_real_, 3, 3)
ival[2, 1] <- 2                        # a known cell (x_21)
lohi       <- rep(list(c(0, NA)), 9)   # x >= 0
lohi[[2]]  <- c(0, 0.1)                # x_12 <= 0.1, but not x_21
for (replace_value in list(NA_real_, NULL)) {
  result <- tmpinvi(ival = ival, ibounds = lohi, update = TRUE,
                    symmetric = TRUE, replace_value = replace_value,
                    b_row = rowSums(X_true), b_col = colSums(X_true))
  rc     <- which(result$replaced, arr.ind = TRUE)  # replaced cells
  rc     <- rc[order(rc[, 1], rc[, 2]), , drop = FALSE]
  cat("replace_value =", deparse(replace_value), ": replaced cells =",
      if (nrow(rc)) sprintf("(%d, %d)", rc[, 1], rc[, 2]) else "none", "\n")
  cat("result$x:\n");    print(round(result$x, 4))
  cat("result$data:\n"); print(round(result$data, 4))
}
cat("CLSP estimate before the symmetrization (x_12 <= 0.1 holds):\n")
print(round(result$model$x, 4))
```

Output:

```text
replace_value = NA_real_ : replaced cells = (1, 2) (2, 1) 
result$x:
       [,1]   [,2]   [,3]
[1,] 0.8933     NA 1.0567
[2,]     NA 2.2267 1.7233
[3,] 1.0567 1.7233 1.2200
result$data:
       [,1]   [,2]   [,3]
[1,] 0.8933     NA 1.0567
[2,] 2.0000 2.2267 1.7233
[3,] 1.0567 1.7233 1.2200
replace_value = NULL : replaced cells = none 
result$x:
       [,1]   [,2]   [,3]
[1,] 0.8933 1.0500 1.0567
[2,] 1.0500 2.2267 1.7233
[3,] 1.0567 1.7233 1.2200
result$data:
       [,1]   [,2]   [,3]
[1,] 0.8933 1.0500 1.0567
[2,] 2.0000 2.2267 1.7233
[3,] 1.0567 1.7233 1.2200
CLSP estimate before the symmetrization (x_12 <= 0.1 holds):
       [,1]   [,2]   [,3]
[1,] 0.8933 0.1000 2.0067
[2,] 2.0000 2.2267 0.7733
[3,] 0.1067 2.6733 1.2200
```

The bound x_12 ≤ 0.1 holds in the CLSP estimate (`result$model$x`), but not after the symmetrization, since the mirror cell x_21 is not bounded: the average 1.05 violates the bound.

- With the default `replace_value = NA_real_`, both cells are replaced in `result$x` and marked in `result$replaced`. In `result$data`, only the missing cell x_12 carries the replacement, while the known cell x_21 keeps its value 2 from `ival`.
- With `replace_value = NULL`, the symmetric estimate is kept, and `result$data` is not symmetric, since the known cell keeps its prior value.

Symmetric bounds (equal bounds for x_12 and x_21) avoid the conflict.

### 6. Reduced (Block-Wise) Models

```r
library(rtmpinvi)

# AP (TM) 12 x 12 trade matrix with a zero diagonal and 30% of known cells
# (ival), estimated as reduced models of (7, 7), i.e. 2 x 2 blocks of
# 6 x 6 cells

set.seed(123456789)

# sample (dataset)
m      <- 12; p <- 12                                       # dimensions
X_true <- abs(matrix(rnorm(m * p), m, p)) * (1 - diag(m))   # zero diagonal
# 30% known cells
ival   <- ifelse(matrix(runif(m * p), m, p) < 0.3, X_true, NA)

# model
blocks <- list()
result <- tmpinvi(
  ival = ival, ibounds = c(0, NA), update = TRUE,
  postestimation = function(model, i)        # called for each block i
    blocks[[i]] <<- list(dim = dim(model$x), step1 = model$status$step1,
                         residual = model$residual),
  b_row = rowSums(X_true), b_col = colSums(X_true),
  zero_diagonal = "exact",                   # x_kk = 0 via bounds
  reduced = c(7, 7)                          # reduced models of (7, 7)
)

# results
for (i in seq_along(blocks))                 # last sweep
  cat(sprintf("block %d: dim = (%d, %d), step1 = %s, residual = %.1e\n", i,
              blocks[[i]]$dim[1], blocks[[i]]$dim[2], blocks[[i]]$step1,
              blocks[[i]]$residual))
known <- !is.na(ival)
cat("full:", result$full, " sweeps:", result$sweeps, "\n")
cat("min(X_hat) =", min(result$x), " max |diag(X_hat)| =",
    max(abs(diag(result$x))), "\n")
cat("max |known - ival|:",
    sprintf("%.2e", max(abs(result$x[known] - ival[known]))), "\n")
cat("max |row sums - b_row|:",
    sprintf("%.1e", max(abs(rowSums(result$x) - rowSums(X_true)))), "\n")
s1 <- summary(result, i = 1)
cat("summary(result, i = 1): n_fixed =", s1$n_fixed, ", rank =", s1$rank,
    "\n")

full <- tmpinvi(ival = ival, ibounds = c(0, NA), zero_diagonal = "exact",
                b_row = rowSums(X_true), b_col = colSums(X_true))
cat("full model: max |row sums - b_row| =",
    sprintf("%.1e", max(abs(rowSums(full$x) - rowSums(X_true)))), "\n")
cat("max |X_hat - X_full|:",
    sprintf("%.4f", max(abs(result$x - full$x))), "\n")
```

Output:

```text
block 1: dim = (6, 6), step1 = converged, residual = 1.2e-14
block 2: dim = (6, 6), step1 = converged, residual = 2.4e-14
block 3: dim = (6, 6), step1 = converged, residual = 1.9e-14
block 4: dim = (6, 6), step1 = converged, residual = 1.5e-14
full: FALSE  sweeps: 7 
min(X_hat) = 0  max |diag(X_hat)| = 0 
max |known - ival|: 3.11e-15 
max |row sums - b_row|: 7.1e-15 
summary(result, i = 1): n_fixed = 8 , rank = 23 
full model: max |row sums - b_row| = 3.0e-14 
max |X_hat - X_full|: 0.5085 
```

With `reduced = c(7, 7)`, the 12 × 12 table is estimated as 4 blocks of 6 × 6 cells by block-coordinate sweeps (rtmpinv 3.1.0). In each sweep, every block is fitted by CLSP with the other blocks fixed, and the sweeps stop when the change of every cell is within `tolerance` of its own scale (here, after 7 sweeps, `result$sweeps`; `result$converged` and `result$check` report whether they settled and whether the totals and the known cells are met). The postestimation hook is called once per block of the last sweep, with the block model and its index.

Every block fit converged with a residual below 10⁻¹³, the bounds (x ≥ 0 and the exact zero diagonal) hold, and both the known cells of `ival` and the totals are reproduced up to rounding; `summary(result, i = 1)` returns the summary of the first block. The estimate is a least-squares fit of the full problem, but not the minimum-norm one selected by the full model, so that it differs from the full-model estimate (here, by up to 0.51 per cell). Use the reduced model when the full model is too large (see [Limitations](#limitations)).

## User Reference

For comprehensive information on the estimator's capabilities, advanced configuration options and implementation details, please refer to the [rtmpinv package](https://github.com/econcz/rtmpinv "Tabular Matrix Problems via Pseudoinverse Estimation") and the [rclsp package](https://github.com/econcz/rclsp "Convex Least Squares Programming"), on which TMPinvi is based, and to `?tmpinvi`.

To ensure cross-platform reproducibility, all CLSP implementations use a modified condition number function based on singular values, with a relative cutoff equal to `cond_tolerance * the largest singular value`.

```r
library(rtmpinvi)
result <- tmpinvi(..., ival = NULL, ibounds = NULL, preestimation = NULL,
                  postestimation = NULL, update = FALSE)
```

All arguments must be named. `...` comes first in the signature, so that the arguments of `tmpinv()` (e.g. `i`, `j`) are not matched partially to `ival`, `ibounds` or the hooks; an unnamed argument signals a `tmpinviError`.

### TMPinvi Arguments

`ival` : *numeric matrix*, *data frame* or `NULL`, default = `NULL`<br>
Prior information on known cell values, an m × p matrix with `NA` for the missing cells. If supplied and not entirely missing, `ival` is flattened (row-major) and used to construct `b_val` and the corresponding identity-subset model matrix `M` internally. Missing entries (`NA`, `NaN`) are ignored. If all entries of `ival` are missing, no prior information is used and `b_val` and `M` are not passed to `tmpinv()`.

When `ival` is provided, it overrides any `b_val` or `M` arguments supplied through `...`. The known values are least-squares rows, like the totals (see [Prior Cell Information](#prior-cell-information-ival)). `ival` must be a numeric 2-D matrix (or data frame), must not contain `Inf` and, if `b_row` and `b_col` are given, must have the dimensions (`length(b_row)`·`i`, `length(b_col)`·`j`).

`ibounds` : `NULL`, a pair `c(low, high)`, a list of pairs, an *(m·p) × 2* matrix or a *function*, default = `NULL`<br>
Dynamic cell-value bounds passed to `tmpinv(bounds = ...)`. The object supplied to `ibounds` may be created or modified programmatically (for example within `preestimation()`; it is evaluated after the hook). If a single pair such as `c(low, high)` is provided, it is applied uniformly to all cells. Alternatively, a list of m·p pairs (row-major) or a matrix with m·p rows and 2 columns may be supplied to specify cell-specific bounds; `NA`, `NaN`, `NULL` (inside a list pair) and ±`Inf` denote an unbounded side, and low = high fixes a cell.

If a function, it is called as `ibounds(ival)` after `preestimation()`, and its return value is used as the bounds. The bounds are enforced exactly by CLSP. When `ibounds` is not `NULL`, it overrides any `bounds` argument supplied through `...`. See [Dynamic Bounds](#dynamic-bounds-ibounds).

`preestimation` : *function* or `NULL`, default = `NULL`<br>
A function executed prior to model estimation. If supplied, it is called as `preestimation(ival)` and may perform arbitrary preparatory steps, such as constructing dynamic bounds or modifying objects in the calling environment. A returned matrix (or data frame) with the dimensions of `ival` replaces `ival`; any other return value is ignored.

`postestimation` : *function* or `NULL`, default = `NULL`<br>
A function executed after model estimation. For a full model, it is called as `postestimation(model)`. For reduced (block-wise) models, it is called as `postestimation(model[[i]], i)` for each block index `i` (1-based; the block fits of the last sweep). The model is the fitted `"clsp"` object (with `x`, `status`, `rho`, `residual`, `fixed`, …), before the symmetrization and the replacement of `tmpinv()`. The return value is ignored.

`update` : *logical*, default = `FALSE`<br>
If `TRUE` and `ival` is supplied, missing entries (`NA`) in `ival` are replaced by the corresponding fitted values from `result$x`. The updated matrix is returned in the `result$data` component. If `FALSE`, the data component contains the fitted solution matrix `result$x`. Cells set to `replace_value` in `result$x` are carried into `result$data` only where `ival` is missing.

### TMPinv Arguments

The following arguments are passed to `rtmpinv::tmpinv()`; see the rtmpinv documentation for the details.

`b_row` : *numeric vector*<br>
Right-hand side vector of row totals (of row groups if `i` > 1). Please note that both `b_row` and `b_col` must be provided, with at least 2 finite entries each.

`b_col` : *numeric vector*<br>
Right-hand side vector of column totals (of column groups if `j` > 1). Please note that both `b_row` and `b_col` must be provided, with at least 2 finite entries each.

`S` : *numeric matrix* with `length(b_row)` + `length(b_col)` rows, optional<br>
A diagonal sign slack (surplus) matrix with entries in *{0, ±1}* (a zero-padded subset of ±I; zero columns may be omitted):<br>
-   *0* enforces equality (== `b_row` or `b_col`),<br>
-  *1* enforces a lower-than-or-equal (≤) condition,<br>
- *–1* enforces a greater-than-or-equal (≥) condition.

The first `length(b_row)` rows correspond to the row totals, and the remaining `length(b_col)` rows to the column totals. The conditions are imposed through slacks y ≥ 0 (`slack_sign`, `TRUE` by default when `S` is supplied): a total with S_kk = ±1 is free on its feasible side and remains a least-squares row on its infeasible side. Please note that, in the reduced model, `S` is ignored.

`M` : *numeric matrix* of size *k × (m·p)*, optional<br>
A model matrix with entries in *{0, 1}*, e.g. the selection of known cells (row-major), with the right-hand side `b_val` (least-squares rows). Overridden by `ival`; in the reduced model, `M` must consist of rows of an identity matrix (a cell may repeat).

`b_val` : *numeric vector* of length *k*<br>
Right-hand side vector of known cell values (finite). Overridden by `ival`.

`i` : *integer*, default = *1*<br>
Number of rows in a row group: each entry of `b_row` is the sum of `i` consecutive rows, and the table has m = `length(b_row)` · `i` rows. Not supported in the reduced model.

`j` : *integer*, default = *1*<br>
Number of columns in a column group: each entry of `b_col` is the sum of `j` consecutive columns, and the table has p = `length(b_col)` · `j` columns. Not supported in the reduced model.

`zero_diagonal` : *logical* or *"exact"*, default = `FALSE`<br>
If `TRUE`, adds the soft model rows x_kk = 0 for the diagonal cells (least-squares rows, traded off against the totals in an inconsistent system). If `"exact"`, sets the bounds of the diagonal cells to `c(0, 0)`, which makes them exactly zero; their bounds in `ibounds` must admit 0.

`reduced` : *integer vector* of length 2, optional<br>
Dimensions of the reduced problem. If specified, the problem is estimated by block-coordinate sweeps over contiguous submatrices of the original table: each block is fitted by CLSP with the other blocks fixed (Example 6). For example, `reduced = c(6, 6)` implies *5×5* data blocks (edge blocks may be smaller). Each dimension must be at least 3. The known cells of `ival` and the bounds are mapped to the blocks. See [Limitations](#limitations).

`sweep_limit` : *integer*, default = *100*<br>
Maximum number of block sweeps in the reduced model (ignored in the full model). The sweeps stop when the change of every cell between two sweeps is at most `tolerance` times its own scale (the larger of |x_ij| and the terms of its smallest row, column or known value) plus a rounding floor, times q/(1 − q) while they contract slowly by a factor q (rtmpinv's [Reduced Models](https://github.com/econcz/rtmpinv#reduced-block-wise-models)); if this is not reached within `sweep_limit` sweeps, a warning is issued and the last table is returned (`result$converged` `FALSE`). The number of sweeps performed is `result$sweeps`.

`symmetric` : *logical*, default = `FALSE`<br>
If `TRUE`, enforces symmetry of the estimated solution matrix as x = 0.5 * (x + t(x)), which requires m = p. Applies to `result$x` only (after the sweeps in the reduced model). For symmetry of `result$model`, add explicit symmetry constraints to `M` in a full-model solve instead of using this flag.

`bounds` : `NULL`, a pair, a list of pairs or a matrix, optional<br>
Bounds on cell values, in the forms of `ibounds` (except a function). Overridden by `ibounds` if `ibounds` is not `NULL`.

`replace_value` : *numeric* or `NULL`, default = `NA_real_`<br>
Replacement value for the cells of a full or block model whose bounded first step did not converge (`model$status$step1` starting with *"not converged"*), and for the cells that violate their bounds by more than `tolerance` after the symmetrization. If `NULL`, no cell is replaced. The replaced cells are marked in `result$replaced`. See [Fitted Table and Completed Data](#fitted-table-and-completed-data-update-replace_value-replaced).

`tolerance` : *numeric*, default = `sqrt(.Machine$double.eps)`<br>
Tolerance passed to CLSP (the bound and KKT tolerances of the bounded first step, the convergence of the refinement for `r` > 1, the verification of the second step), the tolerance of the bound check of `replace_value`, and the tolerances of the stopping rule and the check of the sweeps of the reduced model.

`iteration_limit` : *integer*, default = *50*<br>
Maximum number of passes of the bounded first step (after which the CVXR fallback is used) and of iterations of the refinement loop (`r` > 1) in CLSP.

`slack_sign` : *logical* or `NULL`, default = `NULL`<br>
If `TRUE`, the slacks of `S` must be ≥ 0. If `NULL`, `TRUE` if `S` is supplied, `FALSE` otherwise. Ignored in the reduced model.

`cond_tolerance` : *numeric* or `NULL`, default = `NULL`<br>
Singular-value cutoff for the custom condition number function. If `NULL`, the implementation uses an internal relative cutoff of `1e-14`.

### CLSP Arguments

The following arguments are passed by `tmpinv()` to `rclsp::clsp()` (of every block fit in the reduced model); see the rclsp documentation for the details.

`r` : *integer*, default = *1*<br>
Number of refinement iterations for the pseudoinverse-based estimator (used only with model rows, e.g. the known cells of `ival`). For `r` > 1, the misfit of the model rows is moved into residual slacks, which changes the estimator. In the reduced model with more than one block, only `r` = 1 is supported (an input error otherwise).

`Z` : *numeric matrix* or `NULL`<br>
A symmetric idempotent matrix (projector) defining the subspace for Bott–Duffin pseudoinversion. If `NULL`, the identity matrix is used, reducing the Bott–Duffin inverse to the Moore–Penrose case. With bounds, `Z` must be diagonal (0/1). Of use in the full model only.

`rcond` : *numeric*, *logical* or `NULL`<br>
Relative cutoff on the singular values of `A`·`Z`: the singular values σ ≤ `rcond`·σ_max are treated as zero in both steps (`model$rank`, `model$sv_discarded`). If `NULL` or `FALSE`, the cutoff sqrt(max(dim(`A`))·eps) is applied; if `TRUE`, a cutoff equal to `tolerance`.

`final` : *logical* or `NULL`, default = `NULL` (`TRUE`)<br>
If `TRUE`, Step 2 (the convex correction) is solved; if `FALSE`, `x` is the Step 1 estimate.

`alpha` : *numeric* or `NULL`, default = `NULL`<br>
Regularization parameter (weight) of Step 2, a single value in [0, 1]:<br>
- `α = 0`: Lasso (L1 norm), solved with CLARABEL<br>
- `α = 1`: Tikhonov Regularization/Ridge (L2 norm), solved with OSQP (retried with CLARABEL if needed)<br>
- `0 < α < 1`: Elastic Net, solved with CLARABEL; its effect depends on the units of the table (e.g. thousands instead of units; see the limitations of rclsp)<br>
If `NULL`, α = 1. A vector or list of candidates, `NA`, `NaN`, `Inf` and values outside [0, 1] signal a `clspError` (the selection of α by NRMSE was removed in rclsp 3.0.0; α can be chosen by cross-validation over the model rows with `rclsp::cv_alpha(result$model)`).

All values of α attain the same residual ρ; α only selects among the equally well-fitting tables, and without active bounds (or signed slacks), Step 2 returns the Step 1 estimate for every α.

`scale` : *logical* or `NULL`, default = `NULL` (`FALSE`)<br>
If `TRUE`, the columns of `A` are equilibrated in both steps (useful for totals of very different magnitudes); the minimum-norm selection is then made in the scaled variables.

Further named arguments : optional<br>
CVXR arguments passed to the solver of Step 2 (e.g. `solver = "CLARABEL"` or solver tolerances such as `eps_abs`).

### Value

An object of class `"tmpinvi"`, a list with the elements:

`full` : *logical*<br>
`TRUE` if this result comes from the full (non-reduced) model.

`model` : *"clsp"* or *list* of *"clsp"*<br>
A single `"clsp"` object in the full model, or a list of `"clsp"` objects for each reduced block in the reduced model (row-block by row-block; the fits of the last sweep). Each object holds the CLSP results, e.g. `status`, `rho`, `residual`, `zhat`, `zhat0`, `rank`, `fixed`, the condition numbers and the goodness-of-fit statistics, and can be passed to `rclsp::corr()`, `rclsp::ttest()` and `rclsp::cv_alpha()`.

`x` : *numeric matrix*<br>
Fitted table of size *m × p*: every cell comes from the fit, including the known cells of `ival` (symmetrized if `symmetric = TRUE`, with `replace_value` in the replaced cells).

`data` : *numeric matrix*<br>
Completed data of size *m × p*. If `update = TRUE` and `ival` is supplied, `data` is `ival` with only its missing entries replaced by the fitted values of `x`; the known cells keep their values from `ival`. Otherwise, `data` is the fitted table `x`.

`replaced` : *logical matrix*<br>
Matrix of size *m × p* of the cells of `x` set to `replace_value` in `tmpinv()` (all `FALSE` if none).

`sweeps` : *integer* or `NULL`<br>
Number of block sweeps in the reduced model (`NULL` in the full model), copied from the result of `tmpinv()`.

`converged` : *logical* or `NULL`<br>
Reduced model: `TRUE` if the sweeps met their stopping rule within `sweep_limit`, every block fit of the last sweep converged and no cell was replaced (`NULL` in the full model), copied from the result of `tmpinv()`. The totals and the known values are not part of it (see `check`).

`check` : *list* or `NULL`<br>
Reduced model: `list(change, residual)`, where `change` is the stopping criterion of the last sweep and `residual` the largest residual of a total or known value of `x`, each in units of its tolerance (≤ 1: settled, met; `NaN` if a cell was replaced); `NULL` in the full model. Copied from the result of `tmpinv()`.

`result` : *"tmpinv"*<br>
The fitted object of class `"tmpinv"` returned by `rtmpinv::tmpinv()` (as in rtmpinvi 2.0.0).

`call` : *call*<br>
The matched call.

A fit is usable as intended if `model$status$step1` is *"converged"* or *"bvls fallback"* and `model$status$final` does not start with *"fallback"*.

### Methods

`print(result)`<br>
Prints the call, the type of the model (with the number of blocks and sweeps of a reduced model, and *not converged* if `converged` is `FALSE`), `data`, the number of replaced cells and the statuses of the fit(s).

`summary(result, i = NULL)`<br>
Returns the summary of the underlying CLSP fit (an object of class `"summary.clsp"`, printed by its `print()` method), where `i` is the (1-based) index of a reduced-block model in `result$model`, required in the reduced model.

## Warnings and Troubleshooting

Invalid inputs of `tmpinvi()` signal a condition of class `tmpinviError` (`?tmpinviError`, the counterpart of *TMPinviInputError*; with the elements `message` and `code`). Invalid arguments of `tmpinv()` (e.g. `ibounds`, `zero_diagonal`, the totals) signal a `tmpinvError` of rtmpinv, and invalid arguments of CLSP (e.g. `alpha`) a `clspError` of rclsp. All three are errors and can be caught with `tryCatch()`.

A numerical step that does not reach its target issues an ordinary warning, and the result is still returned; the outcome is recorded in `model$status` (Example 4).

| Message | Cause and remedy |
|---|---|
| *tmpinviError*: ival must be a 2D matrix or data.frame (numeric). / ival must not contain inf. | `ival` must be a numeric m × p matrix with `NA` for the missing cells. |
| *tmpinviError*: i must be a positive whole number. / j must be a positive whole number. | `i` or `j` is not a single positive whole number (checked by `tmpinvi()` only when `ival`, `b_row` and `b_col` are all given; otherwise rtmpinv signals the same message as a *tmpinvError*). |
| *tmpinviError*: Dimensions of ival and the table (b_row, b_col, i, j) do not match. / Dimensions of ival and result$x do not match. | `ival` must have the dimensions (`length(b_row)`·`i`, `length(b_col)`·`j`). |
| *tmpinviError*: preestimation must be a function. / postestimation must be a function. | A hook that is not a function. |
| *tmpinviError*: preestimation must accept one argument (ival). / ibounds must accept one argument (ival). / postestimation must accept one argument (model). / postestimation must accept two arguments (model, i) in the reduced model. | A hook (or a function `ibounds`) with fewer formal arguments than it is called with and no `...`, e.g. `preestimation = function() NULL`; it is checked before the estimation (R's "unused argument" error was signaled inside `tmpinvi()`, for `postestimation` after the estimation). A function `ibounds` is checked after `preestimation()`, so that it stays lazy. A primitive without formals is not checked, and an error signaled inside a hook is passed on unchanged. |
| *tmpinviError*: All arguments of tmpinvi() must be named. | An unnamed argument, e.g. `tmpinvi(X, ...)` instead of `tmpinvi(ival = X, ...)`. |
| *tmpinviError*: Reduced model: please supply the block index using i=#. / i must be in 1..n for reduced model. | `summary()` of a reduced model without or with an invalid block index (not a single whole number in range, e.g. `TRUE`, `"1"`, `list(1)` or a function). |
| *tmpinvError*: Bounds length … does not match number of variables …. / bounds must be NULL, a (low, high) pair, or a sequence of (low, high) pairs. / bounds must satisfy low ≤ high. / bounds must be real, not complex. | Malformed `ibounds` (or return value of a function `ibounds`): the number of pairs must be 1 or m·p. Through rtmpinv 3.1.0, a complex side (also in a list or a data frame) signals the last message (one of the others before, e.g. a length mismatch for `list(0, 2+7i)`). |
| *tmpinvError*: zero_diagonal must be TRUE, FALSE or "exact". / zero_diagonal = "exact" requires bounds that admit 0 on the diagonal. | Invalid `zero_diagonal`, or bounds of a diagonal cell that exclude 0. |
| *tmpinvError*: Both b_row and b_col must be provided. / Minimum length for b_row and b_col is 2. / b_row and b_col must not contain inf or NaN. | Missing, too short or non-finite totals. |
| *tmpinvError*: b_row must be numeric, not a factor. / b_row must be numeric, not a date or time (convert it to numbers explicitly). / b_row must be a vector (or a matrix of one row or column), got shape (…). / i and j are too large: the table would have more than 2147483647 cells. | A factor (read as its level codes before), a `Date`, `POSIXct`, `POSIXlt` or `difftime` (read as days or seconds since 1970), totals of more than one dimension (a 2 × 2 × 2 array gave 8 row totals), or `i`, `j` for which the m·p columns do not fit in an R matrix (e.g. `i = 1e300`); with `ival`, the dimension check of `ival` comes first. A class whose `as.double()` method fails signals "b_row must be a numeric vector." (its own error was signaled before). |
| *simpleError*: argument 1 matches multiple formal arguments | An abbreviated argument name that matches several arguments of `tmpinv()`, e.g. `tmpinvi(b = …)` for `b_row`, `b_col` and `b_val`. R matches the names before the package code runs, so this error is R's own, not a `tmpinvError`; use the full names. |
| *tmpinvError*: reduced must be a pair of whole numbers (rows, columns), each ≥ 3. / Each reduced block must be at least (3, 3) …. / Grouped totals (i, j > 1) are not supported in the reduced model. / r > 1 (the residual-sign refinement) is not supported in the reduced model with more than one block; …. / M must consist of rows of the identity matrix in the reduced model. / sweep_limit must be a positive whole number. | Unsupported reduced-model inputs; `reduced = c(3.9, 3)` and `sweep_limit = 1.9` were truncated, and complex values, strings, dates and `TRUE` were accepted. `sweep_limit` is checked in the reduced model only. |
| *tmpinvError*: S must have … rows. / S must be a zero-padded subset of ±I. / symmetric = TRUE requires a square matrix (m == p). | Invalid `S` or `symmetric = TRUE` for a non-square table; an `S` without columns (e.g. `matrix(numeric(), 4, 0)`, which warned in `max()`) is `S = NULL`. |
| *clspError*: alpha must be a single value in [0, 1] …. | A vector or list of α, or an invalid α. |
| *clspError*: solver must be NULL or the name of a CVXR solver (a string). / tolerance must be a finite positive number. | A `solver` that is not one string (`c("OSQP", "CLARABEL")` signaled "the condition has length > 1"), or an invalid `tolerance`; `tolerance = NULL` is the default (through rtmpinv, it gave an `NA` replacement mask, and `print()` signaled "missing value where TRUE/FALSE needed"). |
| Warning: User-provided S is ignored in the reduced model. | `S` together with `reduced`. |
| Warning: Reduced model: the block sweeps did not converge in … sweeps (largest change of a cell … times its tolerance…); increase sweep_limit. | The last table is returned (`converged` `FALSE`); it may not reproduce the totals. Increase `sweep_limit` or use larger blocks. |
| Warning: Reduced model: after … sweeps, a total or known value of the table is unmet by … times its tolerance, although the row and column totals agree (…); compare with the full model. | Known cells of `ival` or bounds that conflict with the totals, or sweeps that stopped far from the fit (`check`). Compare with the full model (`reduced = NULL`), whose least-squares fit shows whether the data conflict. |
| Warning: Bounded least-squares active set did not converge (…); using CVXR BVLS | The result is a verified bounded least-squares solution (`status$step1` = *"bvls fallback"*); usually nothing to do. |
| Warning: Bounded least-squares active set did not converge (…); the last feasible estimate is kept | Not a verified least-squares solution: the cells of this (block) model are set to `replace_value` (`result$replaced`). Try `scale = TRUE`, a larger `iteration_limit` or a larger `rcond`. |
| Warning: Step 2 failed (…); falling back to zhat | The Step 1 estimate (a bounded least-squares solution) is returned; try `scale = TRUE` or another solver (`solver = "CLARABEL"`). |

## Limitations

TMPinvi inherits the limitations of rtmpinv and rclsp:

- **Soft totals and known values.** The totals, the known cells of `ival` and the rows of `zero_diagonal = TRUE` are least-squares rows: in an inconsistent system, they are traded off against each other (Examples 1, 3 and 4). Individual rows may still be met exactly. Exact restrictions are available only as bounds (non-negativity, upper limits, fixed cells via low = high, `zero_diagonal = "exact"`); a hard-constraint mode is not implemented in CLSP, and `S` with signed slacks makes a total an inequality only on its feasible side.
- **Reduced model: convergence.** With `r` = 1, the sweeps of a reduced model converge toward a least-squares fit of the full problem if every block keeps the nonzero singular directions needed for its least-squares update (as with the default cutoff). The fit reached is not necessarily the minimum-norm (Step 2) solution of the full model, so that the estimate differs from the full-model estimate when the least-squares solution is not unique (Example 6). The convergence is linear and can be slow (one CLSP fit per block and sweep): the stopping rule allows for a slow contraction, a sweep limit reached issues a warning, and a total or known cell left unmet although the totals agree issues another (`check`).
- **Reduced model: restrictions.** `M` (i.e. the known cells of `ival`) must select cells; `r` > 1 (with more than one block), `S` and grouped totals (`i`, `j` > 1) are not supported; `result$model` holds the block fits of the last sweep only.
- **Blockwise rank cutoffs.** A cutoff `rcond` is applied to the singular values of each block separately, not of the full design, so that the sweeps then fit another objective than the full model with the same cutoff, and the result depends on the partition. A 4 × 4 table with unit totals, a known unit diagonal and x ≥ 0 shows this:
  - with `rcond = 0.4`, `reduced = c(3, 3)` gave 0.6213 on the diagonal (and a larger residual on the truncated full design than the full model), `reduced = c(3, 5)` recovered the identity and `reduced = c(4, 4)` gave 0.4130 on three diagonal cells;
  - with the default cutoff, the identity is recovered.
- **Units.** The tolerances of the sweeps scale with the cells, the totals and the known values, so that the units of the table hardly change the number of sweeps of a reduced model. For 0 < α < 1, the Elastic Net estimate of Step 2 depends on the units (in the full model as well, since its L1 and L2 terms scale differently).
- **Symmetrization after the fit.** `symmetric = TRUE` averages the estimate with its transpose after the fit: asymmetric bounds can then be violated (the cells are set to `replace_value`, Example 5), and known cells are preserved only if their mirror cells are known with the same values.
- **Step 2 needs active bounds.** Without bounds (and signed slacks), Step 2 returns the Step 1 estimate for every α.
- **Heuristic diagnostics.** The t-tests, the sensitivity bands and the correlogram of rclsp (`rclsp::ttest()`, `rclsp::corr()`, the bands in `summary()`) are heuristic diagnostics without statistical coverage (see the rclsp documentation).
- **Hooks are not sandboxed.** `preestimation()`, a function `ibounds` and `postestimation()` run arbitrary user code, e.g. assignments with `<<-` in the calling environment.
- **Dense matrices.** All matrices are dense, and the number of unknowns is m·p: the canonical matrix of a full model has (m + p + k) × m·p entries, and rclsp computes its SVD and stores a (m·p) × (m·p) projector `Z`.
  - A 40 × 40 table takes about 2 s in the full model (Example 5 of the rtmpinv README); much larger tables require the reduced model or another method.
  - In an external stress test (peak process memory, one run each), the full model exceeded 1 GB from a 64 × 64 table on, while the reduced model completed 128 × 128 in about 200 MB.

## R-Specific Differences

rtmpinvi 3.1.0 follows pytmpinvi 5.1.0 in its model, defaults, results, errors and warnings. The differences are:

- **Through rtmpinv and rclsp.** scipy's BVLS fallback is replaced by a CVXR fallback (see the R-specific differences of rtmpinv and rclsp).
- **No in-place modification.** R objects are not modified in place. Instead of changing `ival` in place, `preestimation()` returns the new matrix (a returned matrix with the dimensions of `ival` replaces it). Instead of filling a mutable list, it assigns the object passed as `ibounds` in the calling environment (`<<-`), which is used because `ibounds` is evaluated after the hook (lazy evaluation). Results of the hooks are collected with `<<-` or in an environment.
- **Indexing.** The block index passed to `postestimation(model[[i]], i)` and the `i` of `summary()` are 1-based; cells are stored row by row as in pytmpinvi (`as.vector(t(ival))`).
- **Named arguments.** All arguments are passed by name, and `...` comes first in the signature (R matches the beginnings of argument names partially, so that `i =` would otherwise be taken for `ival` or `ibounds`); Python passes positional arguments after `update` to `tmpinv()`.
- **Validation (as in pytmpinvi 5.1.0).** `i` and `j` must be positive whole numbers: a `tmpinviError` "i must be a positive whole number." is signaled if `ival`, `b_row` and `b_col` are all given, otherwise the same message as a `tmpinvError` of rtmpinv. A non-numeric `ival` signals a `tmpinviError` ("ival must be a 2D matrix or data.frame (numeric)."; pytmpinvi: "ival must be a 2D numeric array."). The dimensions of `ival` are checked against `length(b_row)`·`i` and `length(b_col)`·`j`, so that totals given as a matrix of one row or one column count their entries, as in pytmpinvi 5.0.1 (which fixed its check for such totals; R needed no change).
- **Conditions and types.** Errors are conditions of class `tmpinviError` (*TMPinviInputError*), `tmpinvError` or `clspError`; warnings are ordinary R warnings. `NA` replaces *np.nan* in `ival`, `ibounds` and `data`, `NULL` replaces *None*, and a data frame is accepted as `ival`.
- **What matches pytmpinvi.** The fitted vector, ρ, the residual and the Step 2 estimate match the Python results (within numerical tolerance; for α = 0, up to the non-uniqueness of the Lasso). The Step 1 estimates of the CLSP fits (`model$zhat`, `fixed`, `fixed_at`) need not match coefficient by coefficient when the free columns are rank-deficient: the bounded least-squares minimizer of Step 1 is then not unique, and both implementations return one of them with the same fitted vector.
- **Random-number state.** A fit leaves the session's random-number state unchanged (rclsp restores `.Random.seed` after every CVXR solve).
- **Result object.** `tmpinvi()` returns a list of class `"tmpinvi"` with the attributes of *TMPinviResult* as elements, plus the `"tmpinv"` object `result` (kept from rtmpinvi 2.0.0) and `call`; `summary(result, i)` returns the summary of a CLSP fit, an object of class `"summary.clsp"` (there is no `display` argument and no `summarize()` alias; use `print(summary(result, i))`). `print()` of a `"tmpinvi"` result is R-only. `check` is a list (`list(change, residual)`) instead of a *dict*.

A cross-check of rtmpinvi 3.0.0 against pytmpinvi 5.0.0 on 28 random tables gave the same statuses, numbers of sweeps, replaced cells and warnings. The tables covered 20 full and 8 reduced models; `ival` with 30 to 80% missing cells, exact and noisy priors, `update = TRUE` and `FALSE`; static `ibounds` with `NaN` sides and 12 function-valued `ibounds` that fix the known cells, set a ±10% band around them or an upper bound; `zero_diagonal = TRUE` and `"exact"`, `symmetric = TRUE`, inconsistent totals and α ∈ {0.5, 1}. The maximum absolute differences were 7·10⁻¹² for `x` and `data` and 3·10⁻¹² for ρ and the residuals.

For 3.1.0, the table of [Example 6](#6-reduced-block-wise-models), passed to pytmpinvi 5.1.0, takes the same 7 sweeps and converges in both; the reduced model of rtmpinv 3.1.0 is cross-checked against pytmpinv 5.1.0 in the R-specific differences of rtmpinv.

## What's New in 3.1.0

Version 3.1.0 adapts rtmpinvi to rtmpinv 3.1.0 and rclsp 3.1.0 and implements the methodology of pytmpinvi 5.1.0; it also includes the documentation fixes of pytmpinvi 5.0.1. The full list of changes is in [NEWS.md](NEWS.md).

- New elements `converged` and `check` of the result (reduced model; `NULL` in the full model), copied from the result of `rtmpinv::tmpinv()`: whether the sweeps settled, and the stopping criterion of the last sweep and the largest residual of a total or known value, each in units of its tolerance. `print()` adds *not converged* to its header if `converged` is `FALSE`.
- Through rtmpinv 3.1.0, the sweeps of the reduced model stop when the change of every cell is within `tolerance` of its own scale (plus a rounding floor; times q/(1 − q) while they contract slowly by a factor q), instead of `tolerance` · max |x|, which stopped small cells next to large ones far from the fit without a warning; a total or known value left unmet while the row and column totals agree issues a warning. Reduced models can therefore take a different number of sweeps than in 3.0.0 ([Example 6](#6-reduced-block-wise-models): 7 instead of 35).
- Through rtmpinv 3.1.0, a complex side in `ibounds` signals the `tmpinvError` "bounds must be real, not complex.".
- Through rclsp 3.1.0: componentwise tolerances, connected blocks of the canonical matrix solved apart when their scales differ widely, and norms computed without overflow or underflow (see the rclsp NEWS); estimates of tables whose cells or totals differ widely in scale can change.
- Documentation (pytmpinvi 5.0.1): Example 1 (the trade panel) compares the fitted table and the completed data with the true tables, explains the bounds (confidence limits of a mean), the fit and the R² values (all cells, the initially missing cells and the missing off-diagonal cells); the convergence of the reduced model is qualified by the singular directions kept by each block.

## What's New in 3.0.0

Version 3.0.0 adapts rtmpinvi to rtmpinv 3.0.0 and rclsp 3.0.0 and implements the methodology of pytmpinvi 5.0.0; the full list of changes is in [NEWS.md](NEWS.md).

- The bounds in `ibounds` are enforced exactly by CLSP (bounded-variable least squares in Step 1, constraints in Step 2) instead of the iterative heuristic of rtmpinv 2.0.0; `NA`, `NaN` and ±`Inf` denote unbounded sides, (m·p) × 2 matrices and lists of pairs are accepted, and malformed bounds signal a `tmpinvError`.
- `ibounds` can be a function `ibounds(ival)`, called after `preestimation()`, and an object passed as `ibounds` is evaluated after `preestimation()`; a matrix returned by `preestimation()` replaces `ival`.
- New elements `full`, `model`, `x`, `replaced` (the cells set to `replace_value`), `sweeps` and `call`; `replace_value` applies only to non-converged fits and to bound violations after the symmetrization, and `NULL` keeps the estimate.
- `ival` is checked for `Inf` and for the dimensions of the table before the estimation.
- The reduced model of rtmpinv 3.0.0 solves the full problem by block-coordinate sweeps, so that it converges toward a least-squares fit of the full model: the totals and the known cells are reproduced if they are consistent with each other and with the bounds (otherwise, e.g. margins 1 with a known x₁₁ = 10 and x ≥ 0, the fit is a compromise, here diag(4, 1)); `sweep_limit` is passed through.
- All arguments of rtmpinv 3.0.0 and rclsp 3.0.0 are passed through, e.g. `zero_diagonal = "exact"`, `slack_sign`, `r`, `Z`, `rcond`, `final`, `scale` and solver arguments; α is a single value in [0, 1] (α = 1 by default); `i` and `j` can now be passed (`...` first in the signature).
- A test suite ported from pytmpinvi and an extended README.

**Breaking changes:** rtmpinv ≥ 3.0.0 (and hence rclsp ≥ 3.0.0 and CVXR ≥ 1.9.3) is required; the estimates with `ibounds` differ from 2.0.0 (exact bounded least squares instead of the heuristic), and out-of-bound cells are no longer set to `NA` in `x` and `data`; `replace_value` has a new meaning, and `NULL` now keeps the estimate; vectors of `alpha` and the NRMSE rule for `alpha = NULL` are removed (rclsp); `ival` with `Inf` or with dimensions different from the table now signals a `tmpinviError` before the estimation; all arguments must be named; the reduced model is estimated by block sweeps (different estimates, `model` from the last sweep). See [NEWS.md](NEWS.md).

## Citing

If you use TMPinvi in your work, please cite the method:

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

and the version of the package you used (`packageVersion("rtmpinvi")`, `citation("rtmpinvi")`):

rtmpinvi, version 3.1.0: Interactive Tabular Matrix Problems via Pseudoinverse Estimation [R package]. [https://github.com/econcz/rtmpinvi](https://github.com/econcz/rtmpinvi)

```bibtex
@article{bolotov2025clsp,
  author  = {Bolotov, I.},
  title   = {{CLSP}: Linear Algebra Foundations of a Modular Two-Step Convex
             Optimization-Based Estimator for Ill-Posed Problems},
  journal = {Mathematics},
  year    = {2025},
  volume  = {13},
  number  = {21},
  pages   = {3476},
  doi     = {10.3390/math13213476}
}

@manual{rtmpinvi,
  title   = {rtmpinvi: Interactive Tabular Matrix Problems via Pseudoinverse
             Estimation},
  note    = {R package version 3.1.0},
  url     = {https://github.com/econcz/rtmpinvi}
}
```

## Acknowledgements

The preparation of versions 3.0.0 and 3.1.0 — code changes, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

## Bibliography
Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

## License
MIT License — see the [LICENSE](LICENSE) file.
