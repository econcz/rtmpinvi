# Regression and acceptance tests for rtmpinvi 3.1.0, ported from
# tests/test_tmpinvi.py of pytmpinvi 5.1.0. The references are computed with
# base R, rtmpinv's tmpinv() and rclsp's clsp() only (see helper-tmpinvi.R).

# 0. Package under test
test_that("the package under test has version 3.1.0", {
  expect_identical(as.character(utils::packageVersion("rtmpinvi")), "3.1.0")
  expect_identical(utils::packageVersion("rtmpinv")$major, 3L)
  expect_identical(utils::packageVersion("rclsp")$major,   3L)
  expect_true(utils::packageVersion("rtmpinv") >= "3.1.0")
  expect_true(utils::packageVersion("rclsp")   >= "3.1.0")
})

# 1. Prior cell information (ival)
test_that("without ival, tmpinvi() equals tmpinv()", {
  for (bounds in list(NULL, c(0, NA))) {
    res <- tmpinvi(b_row=B_ROW, b_col=B_COL, bounds=bounds)
    ref <- tmp(b_row=B_ROW, b_col=B_COL, bounds=bounds)
    expect_s3_class(res, "tmpinvi")
    expect_true(res$full && inherits(res$model, "clsp"))
    expect_s3_class(res$result, "tmpinv")
    expect_true(.close(res$x, ref$x, 0) && .close(res$data, res$x, 0))
    expect_identical(dim(res$replaced), c(3L, 3L))
    expect_false(any(res$replaced))
  }
  expect_true(.close(tmpinvi(b_row=B_ROW, b_col=B_COL, bounds=c(0, NA))$x,
                     X_AP_NN))
})

test_that("the known cells of ival become model rows", {
  X     <- .table(1, 5, 6)
  ival  <- .ival_na(X, 0.5, 2)
  kn    <- .known(ival)
  kw    <- list(b_row=rowSums(X), b_col=colSums(X), bounds=c(0, NA))
  ref   <- do.call(tmp, c(kw, kn))
  res   <- do.call(tmpinvi, c(kw, list(ival=ival)))
  known <- !is.na(ival)
  expect_true(.close(res$x, ref$x, 0) && .close(res$data, res$x, 0))
  expect_identical(.model_rows(res$model), kn$M)       # identity subset
  expect_true(.close(res$x[known], X[known], 1e-7))    # consistent: exact
  expect_true(.close(rowSums(res$x), rowSums(X), 1e-7))
  expect_true(.converged(res$model))
  res   <- do.call(tmpinvi, c(kw, list(ival=ival, update=TRUE)))
  # known: unchanged
  expect_true(.close(res$data[known], ival[known], 0))
  expect_true(.close(res$data[!known], res$x[!known], 0))
  expect_false(anyNA(res$data))
  expect_true(all(is.na(ival[!known])))                # input not modified
})

test_that("an all-missing ival and the overrides of M and b_val", {
  X    <- .table(3, 4, 4)
  kw   <- list(b_row=rowSums(X), b_col=colSums(X), bounds=c(0, NA))
  kn   <- .known(.ival_na(X, 0.5, 4))
  ref  <- do.call(tmp, kw)
  res  <- do.call(tmpinvi, c(kw, kn, list(ival=matrix(NA_real_, 4L, 4L),
                                          update=TRUE)))
  expect_true(.close(res$x, ref$x, 0))
  expect_identical(nrow(.model_rows(res$model)), 0L)
  expect_true(.close(res$data, res$x, 0))              # all filled
  ival <- .ival_na(X, 0.6, 5)
  # ival overrides M
  res  <- do.call(tmpinvi, c(kw, kn, list(ival=ival)))
  expect_true(.close(res$x, do.call(tmp, c(kw, .known(ival)))$x, 0))
  res  <- do.call(tmpinvi, c(kw, kn))                  # M without ival
  expect_true(.close(res$x, do.call(tmp, c(kw, kn))$x, 0))
})

test_that("inconsistent known values are soft rows", {
  X     <- .table(6, 5, 5)
  ival  <- .ival_na(X, 0.5, 7)                         # 10 known cells
  known <- !is.na(ival)
  ival[known] <- ival[known] + 0.5                     # noisy known values
  res   <- tmpinvi(ival=ival, b_row=rowSums(X), b_col=colSums(X),
                   ibounds=c(0, NA), update=TRUE)
  expect_gt(res$model$rho, 0.1)                        # soft rows
  expect_true(.converged(res$model))
  expect_gte(min(res$x), 0)                            # exact bounds
  expect_true(.close(res$data[known], ival[known], 0))
})

# 2. Dynamic bounds (ibounds)
test_that("ibounds: static forms and overrides", {
  kw  <- list(b_row=B_ROW, b_col=B_COL)
  for (ibounds in list(c(0, NA), c(0, NaN), c(0, Inf), list(0, NULL),
                       list(c(0, NA)), rep(list(c(0, NA)), 9L),
                       rep(list(list(0, NULL)), 9L),
                       matrix(c(0, NA), 9L, 2L, byrow=TRUE))) {
    res <- do.call(tmpinvi, c(kw, list(ibounds=ibounds)))
    expect_true(.close(res$x, X_AP_NN))
    expect_identical(res$model$status$rho, "bvls")
  }
  for (ibounds in list(c(NA, NA), c(NaN, NaN), c(-Inf, Inf),
                       matrix(NA_real_, 9L, 2L))) {
    res <- do.call(tmpinvi, c(kw, list(ibounds=ibounds)))
    expect_null(res$model$bounds)
    expect_lt(res$x[1, 1], 0)
  }
  # overrides
  res <- do.call(tmpinvi, c(kw, list(ibounds=c(0, NA),
                                     bounds=c(NA, 1))))
  expect_true(.close(res$x, X_AP_NN))
  # bounds only
  res <- do.call(tmpinvi, c(kw, list(bounds=c(0, NA))))
  expect_true(.close(res$x, X_AP_NN))
})

test_that("ibounds: cell-specific bounds with NA and NaN sides", {
  X    <- .table(8, 4, 5)
  v    <- .vec(X)
  lb   <- ifelse(v > 1, 0.5, NA)                       # NA: no lower bound
  ub   <- ifelse(v < 2, v + 0.1, NaN)                  # NaN: no upper bound
  lohi <- cbind(lb, ub)
  ref  <- tmp(b_row=rowSums(X), b_col=colSums(X),
              bounds=lapply(seq_along(v), function(k)
                list(if (is.na(lb[k])) NULL else lb[k],
                     if (is.na(ub[k])) NULL else ub[k])))
  res  <- tmpinvi(ibounds=lohi, b_row=rowSums(X), b_col=colSums(X))
  expect_true(.close(res$x, ref$x, 0))
  expect_true(.converged(res$model))
  x    <- .vec(res$x)
  expect_true(all(x[!is.na(lb)] >= lb[!is.na(lb)]))
  expect_true(all(x[!is.na(ub)] <= ub[!is.na(ub)]))
})

test_that("ibounds are enforced exactly", {
  for (seed in 0:3) {
    X    <- .table(20 + seed, 5, 6)
    ival <- .ival_na(X, 0.6, 30 + seed)
    hi   <- max(X)
    lohi <- rep(list(c(0, hi)), 30L)
    lohi[[8]] <- rep(.vec(X)[8], 2L)                   # a fixed cell
    res  <- tmpinvi(ival=ival, ibounds=lohi, b_row=rowSums(X),
                    b_col=colSums(X), update=TRUE)
    expect_true(min(res$x) >= 0 && max(res$x) <= hi)
    expect_identical(.vec(res$x)[8], .vec(X)[8])
    expect_true(.converged(res$model))
    # feasible
    expect_true(.close(rowSums(res$x), rowSums(X), 1e-7))
    expect_gte(min(res$data), 0)
    expect_false(any(res$replaced))
  }
  # infeasible
  res <- tmpinvi(ibounds=c(0, 4.6), b_row=B_ROW, b_col=B_COL)
  expect_true(min(res$x) >= 0 && max(res$x) <= 4.6)
  expect_lt(abs(res$model$rho - 0.4899), 1e-4)
  expect_true(.converged(res$model))
})

test_that("ibounds: programmatic (preestimation) and function forms", {
  X     <- .table(9, 4, 4)
  ival  <- .ival_na(X, 0.5, 10)
  kw    <- list(b_row=rowSums(X), b_col=colSums(X))
  lohi  <- rep(list(c(NA, NA)), 16L)                   # set by preestimation
  pre   <- function(v)
    lohi <<- lapply(.vec(v), function(x) if (is.na(x)) c(0, NA) else c(x, x))
  # lazy
  res   <- tmpinvi(ival=ival, ibounds=lohi, preestimation=pre,
                   b_row=rowSums(X), b_col=colSums(X))
  known <- !is.na(ival)
  expect_gte(min(res$x), 0)
  expect_true(.converged(res$model))
  expect_identical(res$x[known], ival[known])          # fixed by bounds
  calls <- list()
  dyn   <- function(v) {
    calls[[length(calls) + 1L]] <<- v
    lapply(.vec(v), function(x) if (is.na(x)) c(0, NA) else c(x, x))
  }
  res2  <- do.call(tmpinvi, c(kw, list(ival=ival, ibounds=dyn)))
  expect_identical(length(calls), 1L)
  expect_true(.close(calls[[1]], ival, 0))
  expect_true(.close(res2$x, res$x, 0))
  order <- character(0)
  do.call(tmpinvi, c(kw, list(ival=ival,
                              preestimation=function(v)
                                order <<- c(order, "pre"),
                              ibounds=function(v) {
                                order <<- c(order, "ibounds")
                                NULL
                              })))
  expect_identical(order, c("pre", "ibounds"))
  res   <- tmpinvi(ibounds=function(v) NULL,           # overrides
                   bounds=c(0, NA), b_row=B_ROW, b_col=B_COL)
  expect_null(res$model$bounds)
  expect_lt(res$x[1, 1], 0)
  res   <- tmpinvi(ibounds=function(v) if (is.null(v)) c(0, NA) else NULL,
                   b_row=B_ROW, b_col=B_COL)           # ival = NULL is passed
  expect_true(.close(res$x, X_AP_NN))
})

# 3. Pre- and post-estimation hooks
test_that("preestimation receives ival, a returned matrix replaces it", {
  X     <- .table(11, 4, 5)
  ival  <- .ival_na(X, 0.5, 12)
  ival[1, 1] <- NA
  seen  <- list()
  pre   <- function(v) {
    seen[[length(seen) + 1L]] <<- v
    v[1, 1] <- X[1, 1]                                 # adds a known cell
    v
  }
  res   <- tmpinvi(ival=ival, preestimation=pre, b_row=rowSums(X),
                   b_col=colSums(X), bounds=c(0, NA), update=TRUE)
  expect_identical(length(seen), 1L)
  expect_true(.close(seen[[1]], ival, 0))
  expect_identical(nrow(.model_rows(res$model)), sum(!is.na(ival)) + 1L)
  expect_identical(res$data[1, 1], X[1, 1])
  seen  <- list()
  tmpinvi(preestimation=function(v) seen[[1]] <<- list(v), b_row=B_ROW,
          b_col=B_COL)
  expect_identical(seen, list(list(NULL)))
  expect_error(tmpinvi(preestimation=1, b_row=B_ROW, b_col=B_COL),
               "preestimation must be", class="tmpinviError")
})

test_that("postestimation is called for the model or every block", {
  seen  <- list()
  post  <- function(model, ...)
    seen[[length(seen) + 1L]] <<- list(model=model, i=c(...),
                                       step1=model$status$step1,
                                       rho=model$rho,
                                       residual=model$residual,
                                       fixed=model$fixed)
  res   <- tmpinvi(b_row=B_ROW, b_col=B_COL, ibounds=c(0, NA),
                   postestimation=post)
  expect_identical(length(seen), 1L)
  expect_identical(seen[[1]]$model, res$model)
  expect_null(seen[[1]]$i)
  expect_identical(seen[[1]]$step1, "converged")
  expect_lt(seen[[1]]$rho, TOL)
  expect_lt(seen[[1]]$residual, TOL)
  expect_identical(which(seen[[1]]$fixed), 1L)
  X     <- .table(13, 8, 8)
  seen  <- list()
  res   <- tmpinvi(b_row=rowSums(X), b_col=colSums(X), ibounds=c(0, NA),
                   reduced=c(5, 5), postestimation=post)
  expect_identical(lapply(seen, `[[`, "i"), as.list(seq_along(res$model)))
  expect_true(all(mapply(function(s, mod) identical(s$model, mod), seen,
                         res$model)))
  expect_error(tmpinvi(postestimation="x", b_row=B_ROW, b_col=B_COL),
               "postestimation must be", class="tmpinviError")
})

# 4. replace_value and replaced
test_that("replaced cells after symmetrization: x, data and update", {
  X       <- matrix(c(0, 2, 1, 2, 0, 3, 1, 3, 0), 3L, byrow=TRUE)
  lohi    <- rep(list(c(0, NA)), 9L)
  lohi[[2]] <- c(0, 0.1)                               # x_12 <= 0.1 only
  ival    <- matrix(NA_real_, 3L, 3L)
  ival[2, 1] <- 2                                      # a known mirror cell
  kw      <- list(b_row=rowSums(X), b_col=colSums(X), ibounds=lohi,
                  symmetric=TRUE)
  mask    <- matrix(FALSE, 3L, 3L)
  mask[1, 2] <- mask[2, 1] <- TRUE
  res     <- do.call(tmpinvi, c(kw, list(ival=ival, update=TRUE)))
  ref     <- tmp(M=diag(9)[4, , drop=FALSE], b_val=2, b_row=rowSums(X),
                 b_col=colSums(X), bounds=lohi, symmetric=TRUE)
  expect_identical(res$replaced, mask)
  expect_identical(res$replaced, ref$replaced)
  expect_true(.close(res$x, ref$x, 0) && all(is.na(res$x[mask])))
  expect_true(is.na(res$data[1, 2]) && res$data[2, 1] == 2)
  expect_false(anyNA(res$data[!mask]))
  res     <- do.call(tmpinvi, c(kw, list(ival=ival, update=TRUE,
                                         replace_value=NULL)))
  expect_false(any(res$replaced))
  expect_false(anyNA(res$data))
  expect_gt(res$x[1, 2], 0.1)
  expect_true(.close(res$x, t(res$x), 0))
  res     <- do.call(tmpinvi, c(kw, list(ival=ival, update=TRUE,
                                         replace_value=-1)))
  expect_true(res$x[1, 2] == -1 && res$data[1, 2] == -1)
})

test_that("replaced cells of non-converged fits", {
  X     <- .table(14, 8, 8)
  ival  <- .ival_na(X, 0.5, 15)
  kw    <- list(ival=ival, b_row=rowSums(X), b_col=colSums(X),
                ibounds=c(0, NA), update=TRUE)
  known <- !is.na(ival)
  local_mocked_bindings(.bvls=.step1_fails(function() TRUE),
                        .package="rclsp")
  res   <- do.call(tmpinvi, kw)
  expect_identical(res$model$status$step1, "not converged: test")
  expect_true(all(res$replaced) && all(is.na(res$x)))
  expect_true(all(is.na(res$data[!known])))            # missing: replaced
  expect_true(.close(res$data[known], ival[known], 0))
  expect_true(all(is.finite(res$model$x)))             # model kept intact
  res   <- do.call(tmpinvi, c(kw, list(replace_value=NULL)))
  expect_false(any(res$replaced))
  expect_gte(min(res$x), 0)
  env   <- new.env()
  env$calls <- 0L
  local_mocked_bindings(.bvls=.step1_fails(function() {
                          env$calls <- env$calls + 1L
                          env$calls %% 4L == 2L
                        }), .package="rclsp")
  msg   <- character(0)
  res   <- withCallingHandlers(do.call(tmpinvi, c(kw, list(reduced=c(5,
                                                                     5)))),
                               warning=function(w) {
                                 msg <<- c(msg, conditionMessage(w))
                                 invokeRestart("muffleWarning")
                               })
  mask  <- matrix(FALSE, 8L, 8L)
  # the second block fails in every sweep (one Step 1 per block)
  mask[1:4, 5:8] <- TRUE
  expect_identical(env$calls, 4L * res$sweeps)
  expect_true(all(grepl("sweep_limit", msg)))
  expect_identical(res$replaced, mask)
  expect_true(all(is.na(res$data[mask & !known])))
  expect_false(anyNA(res$data[!mask]))
})

test_that("the result object (internal constructor)", {
  result <- list(full=TRUE, model=NULL, x=matrix(c(1L, 3L, 2L, 4L), 2L))
  res    <- rtmpinvi:::.tmpinvi.result(result, NULL)   # no replaced element
  expect_true(is.double(res$x) && is.logical(res$replaced))
  expect_identical(dim(res$replaced), c(2L, 2L))
  expect_false(any(res$replaced))
  expect_null(res$sweeps)
  result$replaced <- matrix(c(TRUE, FALSE, FALSE, FALSE), 2L)
  res    <- rtmpinvi:::.tmpinvi.result(result, NULL)
  expect_true(res$replaced[1, 1])
  expect_identical(sum(res$replaced), 1L)
  # converged and check (pytmpinvi 5.1.0): NULL if tmpinv() returns none
  expect_null(res$converged)
  expect_null(res$check)
  result <- c(result, list(sweeps=3L, converged=FALSE,
                           check=list(change=0.5, residual=NaN)))
  result$full  <- FALSE
  result$model <- list()
  res    <- rtmpinvi:::.tmpinvi.result(result, NULL)
  expect_false(res$converged)
  expect_identical(res$check, list(change=0.5, residual=NaN))
  expect_output(print(res), "3 sweeps, not converged>", fixed=TRUE)
  res$converged <- TRUE
  expect_output(print(res), "3 sweeps>", fixed=TRUE)
})

# 5. Reduced model and summary()
test_that("reduced model: options passed through to tmpinv()", {
  X     <- .table(16, 10, 10) * (1 - diag(10))
  ival  <- .ival_na(X, 0.7, 17)
  kn    <- .known(ival)
  kw    <- list(b_row=rowSums(X), b_col=colSums(X), reduced=c(6, 6))
  ref   <- do.call(tmp, c(kw, kn, list(bounds=c(0, NA),
                                       zero_diagonal="exact")))
  res   <- do.call(tmpinvi, c(kw, list(ival=ival, ibounds=c(0, NA),
                                       zero_diagonal="exact",
                                       update=TRUE)))
  known <- !is.na(ival)
  expect_false(res$full)
  expect_identical(length(res$model), 4L)
  expect_true(.close(res$x, ref$x, 0))
  expect_identical(res$sweeps, ref$sweeps)
  expect_true(min(res$x) >= 0 && all(diag(res$x) == 0))
  expect_true(all(vapply(res$model, .converged, logical(1L))))
  expect_true(.close(res$data[known], ival[known], 0))
  expect_true(.close(res$data[!known], res$x[!known], 0))
  expect_null(tmpinvi(b_row=B_ROW, b_col=B_COL)$sweeps)
  expect_warning(res <- do.call(tmpinvi, c(kw, list(ival=ival,
                                                    sweep_limit=1L))),
                 "sweep_limit")
  expect_identical(res$sweeps, 1L)
  expect_error(do.call(tmpinvi, c(kw, list(sweep_limit=0L))), "sweep_limit",
               class="tmpinvError")
  expect_error(tmpinvi(b_row=c(1, 2, 3), b_col=c(2, 2, 2), i=2, j=2,
                       reduced=c(4, 4)), "Grouped totals",
               class="tmpinvError")
})

test_that("a known diagonal cell and its soft zero row are both fitted", {
  ival       <- matrix(NA_real_, 2L, 2L)
  ival[1, 1] <- 3
  ref        <- matrix(c(1.2, 1.1, 1.1, 0.6), 2L, byrow=TRUE)
  for (kw in list(list(), list(reduced=c(3, 3)))) {
    out <- do.call(.reduced, c(list(ival=ival, b_row=c(2, 2), b_col=c(2, 2),
                                    zero_diagonal=TRUE), kw))
    expect_true(.close(out$res$x, ref, 1e-8))
    # the known value and the soft zero row are unmet, while the totals
    # agree: the check of the reduced model warns (pytmpinvi 5.1.0)
    expect_length(out$warn, length(kw))
    if (length(kw)) expect_match(out$warn, "unmet")
  }
})

test_that("repeated rows of M reach a one-block reduced model", {
  kw <- list(b_row=c(2, 2), b_col=c(2, 2), M=diag(4)[c(1, 1), ],
             b_val=c(3, 0))
  for (r in c(1L, 3L)) {
    full <- do.call(tmpinvi, c(kw, r=r))
    out  <- do.call(.reduced, c(kw, r=r, list(reduced=c(3, 3))))
    res  <- out$res
    expect_true(.close(res$x, full$x, 1e-8))
    expect_lt(abs(res$model[[1]]$rho - full$model$rho), 1e-10)
    # the repeated rows conflict, while the totals agree (pytmpinvi 5.1.0)
    expect_length(out$warn, 1L)
    expect_match(out$warn, "unmet")
  }
})

test_that("summary() of the full and of a block model", {
  res <- tmpinvi(b_row=B_ROW, b_col=B_COL, ibounds=c(0, NA))
  out <- summary(res)
  expect_s3_class(out, "summary.clsp")
  expect_identical(out, summary(res$model))
  expect_output(print(out), "Bounds (x)", fixed=TRUE)
  expect_output(print(res), "<TMPinvi: full model, 3 x 3 table>",
                fixed=TRUE)
  X   <- .table(18, 8, 8)
  res <- tmpinvi(b_row=rowSums(X), b_col=colSums(X), reduced=c(5, 5))
  expect_s3_class(summary(res, i=4), "summary.clsp")
  expect_s3_class(summary(res, i=1), "summary.clsp")
  expect_error(summary(res), "block index", class="tmpinviError")
  expect_error(summary(res, i=5), "i must be in", class="tmpinviError")
  expect_error(summary(res, i=0), "i must be in", class="tmpinviError")
  expect_error(summary(res, i=1.5), "i must be in", class="tmpinviError")
  # coerced or simpleError
  for (i in list(function() 0, new.env(), list(function() 0), quote(x),
                 TRUE, "1", list(1), 1+0i, factor(1), NA, Inf))
    expect_error(summary(res, i=i), "1..4", fixed=TRUE,
                 class="tmpinviError")
})

# 6. Options passed to tmpinv and CLSP, error cases
test_that("options are passed to tmpinv() and CLSP", {
  X    <- .table(19, 5, 5)
  ival <- .ival_na(X, 0.6, 20)
  kn   <- .known(ival)
  # inconsistent
  kw   <- list(b_row=rowSums(X), b_col=colSums(X) * 1.05)
  S    <- diag(c(1, 1, 1, 1, 1, -1, -1, -1, -1, -1))
  for (opts in list(list(zero_diagonal="exact"), list(zero_diagonal=TRUE),
                    list(final=FALSE), list(scale=TRUE), list(r=2L),
                    list(rcond=TRUE), list(alpha=0), list(alpha=0.5),
                    list(solver="CLARABEL"), list(tolerance=1e-10),
                    list(S=S), list(S=S, slack_sign=FALSE))) {
    res <- do.call(tmpinvi, c(list(ival=ival, ibounds=c(0, NA)), kw, opts))
    ref <- do.call(tmp, c(kn, list(bounds=c(0, NA)), kw, opts))
    expect_true(.close(res$x, ref$x, 1e-10))
    expect_identical(res$model$status, ref$model$status)
  }
  res  <- do.call(tmpinvi, c(list(ival=ival, ibounds=c(0, NA),
                                  zero_diagonal="exact"), kw))
  expect_true(all(diag(res$x) == 0))
  res  <- do.call(tmpinvi, c(list(ival=ival, ibounds=c(0, NA), final=FALSE),
                             kw))
  expect_identical(res$model$status$final, "skipped")
})

test_that("alpha is a single value in [0, 1]", {
  kw  <- list(b_row=B_ROW, b_col=B_COL, ibounds=c(0, NA))
  for (alpha in list(c(0, 1), list(0.5), 2, -0.1, NaN, NA_real_))
    expect_error(do.call(tmpinvi, c(kw, list(alpha=alpha))), "alpha",
                 class="clspError")
  res <- do.call(tmpinvi, c(kw, list(alpha=NULL)))
  expect_identical(res$model$alpha, 1)
  expect_true(.close(res$x, do.call(tmpinvi, c(kw, alpha=1))$x, 0))
  expect_identical(do.call(tmpinvi, c(kw, alpha=0.25))$model$alpha, 0.25)
})

test_that("error cases", {
  kw  <- list(b_row=B_ROW, b_col=B_COL)
  bad <- function(args, text, class="tmpinviError")
    expect_error(do.call(tmpinvi, args), text, fixed=TRUE, class=class)
  bad(c(kw, list(ival=c(1, 2))), "2D")
  bad(c(kw, list(ival=matrix("a", 3L, 3L))), "2D")
  bad(c(kw, list(ival=matrix(Inf, 3L, 3L))), "inf")
  bad(c(kw, list(ival=matrix(1, 3L, 4L))), "Dimensions")
  bad(list(ival=matrix(1, 2L, 2L), b_row=c(1, 1), b_col=c(2, 2), i=2, j=2),
      "Dimensions")
  bad(c(kw, list(ibounds=rep(list(c(0, NA)), 8L))), "length", "tmpinvError")
  bad(c(kw, list(ibounds=c(2, 1))), "low ≤ high", "tmpinvError")
  bad(c(kw, list(ibounds="x")), "pair", "tmpinvError")
  bad(c(kw, list(ibounds=function(v) rep(list(c(0, 1, 2)), 9L))), "pair",
      "tmpinvError")
  bad(c(kw, list(zero_diagonal="yes")), "zero_diagonal", "tmpinvError")
  bad(list(b_row=B_ROW), "Both", "tmpinvError")
  bad(list(matrix(1, 3L, 3L), b_row=B_ROW, b_col=B_COL), "named")
  err <- rtmpinvi:::.error("message", code=7)
  expect_s3_class(err, "tmpinviError")
  expect_identical(conditionMessage(err), "message [Code: 7]")
  expect_identical(err$code, 7)
})

test_that("i and j must be positive whole numbers", {
  ival <- matrix(NA_real_, 2L, 2L)
  for (v in list(1.9, 0, NA_real_)) {
    expect_error(tmpinvi(ival=ival, b_row=c(2, 2), b_col=c(2, 2), i=v),
                 "i must be a positive whole number", class="tmpinviError")
    expect_error(tmpinvi(ival=ival, b_row=c(2, 2), b_col=c(2, 2), j=v),
                 "j must be a positive whole number", class="tmpinviError")
  }
  expect_error(tmpinvi(b_row=c(2, 2), b_col=c(2, 2), i=1.9),
               "i must be a positive whole number", class="tmpinvError")
})

test_that("empty ibounds are rejected", {
  ival <- matrix(NA_real_, 2L, 2L)
  for (bd in list(list(), numeric(0), matrix(numeric(0), 0L, 2L))) {
    expect_error(tmpinvi(ival=ival, ibounds=bd, b_row=c(2, 2),
                         b_col=c(2, 2)),
                 "Bounds length 0", class="tmpinvError")
    expect_error(tmpinvi(ival=ival, ibounds=function(v) bd, b_row=c(2, 2),
                         b_col=c(2, 2)),
                 "Bounds length 0", class="tmpinvError")
  }
})

test_that("M holds only the identity rows of the observed cells", {
  # the full identity of size (m p) x (m p) is never built (800 MB for a
  # 100 x 100 table, 65 GB for 300 x 300)
  seen <- NULL
  local_mocked_bindings(tmpinv=function(...) {
    seen <<- list(...)
    stop("stop after capture")
  }, .package="rtmpinv")
  ival <- matrix(NA_real_, 300L, 300L)
  ival[8, 12]  <- 2
  ival[300, 1] <- 3
  expect_error(tmpinvi(ival=ival, b_row=rep(1, 300), b_col=rep(1, 300)),
               "stop after capture")
  M <- seen$M
  expect_identical(dim(M), c(2L, 90000L))
  # row-major
  expect_identical(which(M[1, ] != 0), 7L * 300L + 12L)
  expect_identical(which(M[2, ] != 0), 299L * 300L + 1L)
  expect_identical(sum(M), 2)
  expect_identical(seen$b_val, c(2, 3))
})

test_that("ival fit equals tmpinv with explicit selection rows", {
  X    <- matrix(c(.50, .25, .25, .25, 4.75, 5.0, .25, 5.0, 4.75), 3L,
                 byrow=TRUE)
  ival <- matrix(NA_real_, 3L, 3L)
  ival[1, 1] <- X[1, 1]
  ival[2, 3] <- X[2, 3]
  idx  <- !is.na(as.vector(t(ival)))
  ref  <- rtmpinv::tmpinv(b_row=rowSums(X), b_col=colSums(X),
                          M=diag(9)[idx, , drop=FALSE],
                          b_val=as.vector(t(ival))[idx])
  res  <- tmpinvi(ival=ival, b_row=rowSums(X), b_col=colSums(X))
  expect_identical(res$x, ref$x)
})

test_that("update must be TRUE or FALSE", {
  # update = "no" was FALSE for isTRUE() (pytmpinvi: truthy)
  expect_error(tmpinvi(ival=matrix(NA_real_, 2L, 2L), b_row=c(1, 3),
                       b_col=c(3, 1), update="no"),
               "update must be TRUE or FALSE", class="tmpinviError")
  # do.call() evaluated an unevaluated expression ("object not found"); a
  # function remains a valid ibounds
  expect_error(tmpinvi(b_row=c(1, 2), b_col=c(1, 2),
                       ibounds=quote(unknown_symbol)),
               "ibounds must be data, not an unevaluated expression",
               class="tmpinviError")
  fit <- tmpinvi(ival=matrix(NA_real_, 2L, 2L), b_row=c(1, 2),
                 b_col=c(1, 2), ibounds=function(v) c(0, Inf))
  expect_true(all(fit$x >= 0))
})

test_that("totals shape, factors, huge groups and zero_diagonal", {
  # through rtmpinv: 3-D totals gave an 8 x 2 table, factors became their
  # level codes, i = 1e300 signaled an invalid 'length.out' (with ival:
  # NA in as.integer()) and a data frame as zero_diagonal a coercion error
  expect_error(tmpinvi(b_row=array(0, c(2, 2, 2)), b_col=c(0, 0)),
               "b_row must be a vector", class="tmpinvError")
  expect_error(tmpinvi(b_row=factor(c("red", "blue")), b_col=c(1, 2)),
               "b_row must be numeric, not a factor", class="tmpinvError")
  expect_error(tmpinvi(b_row=c(1, 2), b_col=c(1, 2), i=1e300),
               "i and j are too large", class="tmpinvError")
  expect_error(tmpinvi(b_row=c(1, 2), b_col=c(1, 2),
                       zero_diagonal=data.frame(a=1:2)),
               "zero_diagonal must be TRUE, FALSE", class="tmpinvError")
  expect_error(tmpinvi(ival=matrix(NA_real_, 2L, 2L), b_row=c(1, 2),
                       b_col=c(1, 2), i=1e300),
               "Dimensions of ival and the table", class="tmpinviError")
})

test_that("the dimensions of ival are checked for totals of any shape", {
  # pytmpinvi 5.0.1: totals given as one-row or one-column arrays were
  # counted by their rows, so that a 1 x 4 ival passed the check for a
  # 2 x 2 table; length() counts the entries of such a matrix (no change
  # in R)
  ival <- matrix(c(NA, 0.5, NA, NA), 1L)
  for (tot in list(list(c(1, 2), c(1.5, 1.5)),
                   list(matrix(c(1, 2), 1L), matrix(c(1.5, 1.5), 1L)),
                   list(matrix(c(1, 2), 2L), matrix(c(1.5, 1.5), 2L)))) {
    expect_error(tmpinvi(ival=ival, b_row=tot[[1L]], b_col=tot[[2L]],
                         bounds=c(0, NA)),
                 "Dimensions of ival", class="tmpinviError")
    ok <- tmpinvi(ival=matrix(ival, 2L, byrow=TRUE), b_row=tot[[1L]],
                  b_col=tot[[2L]], bounds=c(0, NA))
    expect_true(.close(ok$x, matrix(c(0.5, 0.5, 1, 1), 2L, byrow=TRUE)))
  }
})

test_that("NULL tolerance, no slack columns and dates", {
  # through rtmpinv: tolerance = NULL gave an NA replacement mask, and
  # print() signaled "missing value where TRUE/FALSE needed"; an S with 0
  # columns warned in max(); dates were used as days since 1970 (found in
  # an external review)
  ref <- tmpinvi(b_row=c(1, 2), b_col=c(1, 2))
  for (kw in list(list(tolerance=NULL), list(S=matrix(numeric(), 4L, 0L)))) {
    fit <- expect_silent(do.call(tmpinvi, c(list(b_row=c(1, 2),
                                                 b_col=c(1, 2)), kw)))
    expect_identical(fit$x, ref$x)
    expect_false(anyNA(fit$replaced))
    expect_output(print(fit), "full model")
  }
  expect_error(tmpinvi(b_row=as.Date(c("2026-01-01", "2026-01-02")),
                       b_col=c(1, 2)),
               "b_row must be numeric, not a date or time",
               class="tmpinvError")
})

test_that("a failing conversion method signals a tmpinvError", {
  # through rtmpinv: an S3 as.double() method that fails signaled its own
  # simpleError in as.numeric() (found in an external review)
  as.double.broken_vector <- function(x, ...) stop("conversion failed")
  registerS3method("as.double", "broken_vector", as.double.broken_vector)
  expect_error(tmpinvi(b_row=structure(c(1, 2), class="broken_vector"),
                       b_col=c(1, 2)),
               "b_row must be a numeric vector", class="tmpinvError")
})

test_that("reduced checks and callbacks that cannot take their arguments", {
  # reduced = c(3.9, 3) was truncated to 3 through tmpinv(), and a callback
  # with too few formal arguments signaled R's "unused argument" error
  # inside tmpinvi() (found in an external review)
  kw <- list(b_row=c(1, 2), b_col=c(1, 2))
  expect_error(do.call(tmpinvi, c(kw, list(reduced=c(3.9, 3)))),
               "reduced must be a pair of whole numbers", class="tmpinvError")
  expect_error(do.call(tmpinvi, c(kw, list(reduced=c(3, 3),
                                           sweep_limit=function() 3))),
               "sweep_limit must be a positive whole number",
               class="tmpinvError")
  for (cb in list(list(list(preestimation=function() NULL),
                       "preestimation must accept one argument (ival)"),
                  list(list(ibounds=function() NULL),
                       "ibounds must accept one argument (ival)"),
                  list(list(postestimation=function() NULL),
                       "postestimation must accept one argument (model)"),
                  list(list(postestimation=function(m) NULL,
                            reduced=c(3, 3)),
                       "postestimation must accept two arguments (model, i)")))
    expect_error(do.call(tmpinvi, c(kw, cb[[1L]])), cb[[2L]],
                 class="tmpinviError", fixed=TRUE)
  # accepted, also with formals that are not used (lazy)
  for (cb in list(list(preestimation=sum),
                  list(preestimation=function(...) NULL),
                  list(preestimation=function(v, w) NULL),
                  list(ibounds=function(v, w) c(0, NA)),
                  list(postestimation=function(m, i) NULL, reduced=c(3, 3))))
    expect_true(all(is.finite(do.call(tmpinvi, c(kw, cb))$x)))
  expect_error(do.call(tmpinvi, c(kw, list(preestimation=function(v)
                 stop("user error")))), "user error")  # passed on
})

test_that("bounded Ridge works with the supported CVXR stack", {
  # CVXR 1.8.2 with S7 1.0.0 failed in CVXR::Variable() and every Step 2 fell
  # back to zhat; the projection on the active set is analytic
  m <- tmpinvi(b_row=c(1, 2), b_col=c(1, 2),
               bounds=list(c(0, .1), c(0, Inf), c(0, Inf), c(0, Inf)),
               alpha=1)
  expect_identical(m$model$status$final, "optimal")
  expect_equal(as.numeric(m$x), c(.1, .9, .9, 1.1), tolerance=1e-8)
})

# 7. Stopping rule and check of the reduced model (pytmpinvi 5.1.0, from an
#    external review of 5.0.1)
test_that("reduced model: the sweeps stop for cells of mixed scales", {
  # diag(1e8, 1, 1, 1), every diagonal cell known: the sweeps stopped (at
  # tolerance * max|x|) far from the fit on the unit diagonal, without a
  # warning
  X      <- diag(c(1e8, 1, 1, 1))
  ival   <- ifelse(diag(4L) > 0, X, NA_real_)
  sweeps <- integer(0L)
  for (ib in list(c(0, NA), c(0, 2e8))) {
    out <- .reduced(ival=ival, ibounds=ib, update=TRUE, b_row=rowSums(X),
                    b_col=colSums(X), reduced=c(3, 3))
    res <- out$res
    expect_true(all(abs(diag(res$x) - diag(X)) <= 1e-6 * diag(X)))
    expect_length(out$warn, 0L)
    expect_true(isTRUE(res$converged))
    expect_true(isTRUE(res$check$change <= 1 && res$check$residual <= 1))
    expect_true(.close(res$data, X, 1e-6))
    sweeps <- c(sweeps, res$sweeps)
  }
  res <- tmpinvi(ival=ival, b_row=rowSums(X), b_col=colSums(X))
  expect_null(res$converged)                           # full model
  expect_null(res$check)
  # the same sweeps in units of 1e-9 and 1e6; above 1.3e154, the squared
  # norm of the totals overflows (pytmpinv: one sweep, 25% off)
  for (u in c(1e-9, 1e6, 1e160)) {
    out <- .reduced(ival=ival * u, ibounds=c(0, NA), b_row=rowSums(X) * u,
                    b_col=colSums(X) * u, reduced=c(3, 3))
    expect_length(out$warn, 0L)
    expect_true(isTRUE(out$res$converged) && out$res$sweeps > 1L)
    expect_true(all(abs(diag(out$res$x) - diag(X) * u) <=
                    1e-6 * diag(X) * u))
    if (u != 1e160) expect_identical(out$res$sweeps, sweeps[1L])
  }
})

test_that("reduced model: a zero table and zero rows", {
  out <- .reduced(b_row=numeric(4L), b_col=numeric(4L), ibounds=c(0, NA),
                  reduced=c(3, 3))
  expect_identical(out$res$sweeps, 1L)
  expect_true(isTRUE(out$res$converged))
  expect_length(out$warn, 0L)
  expect_equal(out$res$check, list(change=0, residual=0), tolerance=0)
  expect_true(all(out$res$x == 0))
  # a zero row and column (cells >= 0): a false warning on 6 of 20
  # consistent tables (pytmpinv)
  set.seed(5004)
  mp  <- sample(7:9, 2L, replace=TRUE)
  X   <- matrix(runif(mp[1L] * mp[2L], 0, 10), mp[1L], mp[2L])
  X[1:3, 1:3] <- 0
  X[sample(4:mp[1L], 1L), ] <- 0
  X[, sample(4:mp[2L], 1L)] <- 0
  out <- .reduced(ival=.ival_na(X, 0.9, 5), b_row=rowSums(X),
                  b_col=colSums(X), ibounds=c(0, NA), reduced=c(4, 4))
  expect_length(out$warn, 0L)
  expect_true(isTRUE(out$res$converged))
  expect_lte(out$res$check$residual, 1)
  expect_lt(sum(out$res$x[rowSums(X) == 0, ]), 1e-11)
  expect_true(.close(rowSums(out$res$x), rowSums(X), 1e-8))
})

test_that("reduced model: the check policy and replaced cells", {
  # totals that disagree: no warning, settled (converged)
  set.seed(13011)
  mp    <- sample(6:9, 2L, replace=TRUE)
  X     <- matrix(runif(mp[1L] * mp[2L], 0, 10), mp[1L], mp[2L])
  ival  <- .ival_na(X, 0.85, 1)
  kw    <- list(ival=ival, b_row=rowSums(X), ibounds=c(0, NA),
                b_col=colSums(X) * (1 + 1e-3 * rnorm(mp[2L])))
  out   <- do.call(.reduced, c(kw, list(reduced=c(4, 4))))
  expect_length(out$warn, 0L)
  expect_true(isTRUE(out$res$converged))
  expect_gt(out$res$check$residual, 1)
  known <- !is.na(ival)
  fit   <- function(x) c(rowSums(x), colSums(x), x[known])
  expect_true(.close(fit(out$res$x), fit(do.call(tmpinvi, kw)$x), 1e-6))
  # a known value that conflicts with totals that agree: warned
  ival  <- matrix(NA_real_, 3L, 3L)
  ival[1, 1] <- 3
  out   <- .reduced(ival=ival, b_row=rep(2, 3L), b_col=rep(2, 3L),
                    ibounds=c(0, NA), reduced=c(3, 3))
  expect_true(isTRUE(out$res$converged))
  expect_length(out$warn, 1L)
  expect_match(out$warn, "unmet")
  expect_gt(out$res$check$residual, 1)
  # a block fit that did not converge in the last sweep: its cells are
  # replaced and the result is not converged (copied from tmpinv())
  X     <- .table(14, 8, 8)
  env   <- new.env()
  env$calls <- 0L
  local_mocked_bindings(.bvls=.step1_fails(function() {
                          env$calls <- env$calls + 1L
                          env$calls %% 4L == 2L
                        }), .package="rclsp")
  res   <- .reduced(ival=.ival_na(X, 0.8, 15), b_row=rowSums(X),
                    b_col=colSums(X), ibounds=c(0, NA), reduced=c(5, 5))$res
  expect_true(any(res$replaced))
  expect_false(res$converged)
  expect_true(is.nan(res$check$residual))
  expect_lte(res$check$change, 1)
})
