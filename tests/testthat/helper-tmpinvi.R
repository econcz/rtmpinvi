# Ancillary functions of the test suite (references computed with base R,
# rtmpinv's tmpinv() and rclsp's clsp() only, ported from
# tests/test_tmpinvi.py of pytmpinvi 5.1.0)
TOL     <- 1e-8                                        # numerical tolerance
X_AP    <- matrix(c(.50, .25,  .25,                    # known AP case
                    .25, 4.75, 5.0,
                    .25, 5.0,  4.75), 3L, byrow=TRUE)
B_ROW   <- rowSums(X_AP)                               # [1, 10, 10]
B_COL   <- colSums(X_AP)                               # [1, 10, 10]
X_AP_NN <- matrix(c(0.0, .50,  .50,                    # min-norm, x >= 0
                    .50, 4.75, 4.75,
                    .50, 4.75, 4.75), 3L, byrow=TRUE)

tmp <- rtmpinv::tmpinv                                 # the reference

.vec <- function(X) as.vector(t(X))                    # row-major vec

.table <- function(seed, m, p, empty=0.3) {            # random table
  set.seed(seed)
  X <- matrix(runif(m * p, 0, 3), m, p, byrow=TRUE)
  X[matrix(runif(m * p), m, p, byrow=TRUE) < empty] <- 0
  X
}

.ival_na <- function(X, share, seed) {                 # X with missing cells
  set.seed(seed)
  ival <- X
  ival[matrix(runif(length(X)), nrow(X), ncol(X)) < share] <- NA
  ival
}

.known <- function(ival) {                             # M, b_val (row-major)
  v   <- .vec(ival)
  idx <- which(!is.na(v))
  list(M=diag(length(v))[idx, , drop=FALSE], b_val=v[idx])
}

.model_rows <- function(model) {                       # model rows of A (on x)
  k <- model$C_idx[1]
  model$A[setdiff(seq_len(nrow(model$A)), seq_len(k)),
          seq_len(model$C_idx[2]), drop=FALSE]
}

.close <- function(a, b, tol=TOL) {                    # NA (NaN) compare equal
  a <- as.numeric(a)
  b <- as.numeric(b)
  length(a) == length(b) && identical(is.na(a), is.na(b)) &&
    isTRUE(all(abs(a - b)[!is.na(a)] <= tol))
}

.converged <- function(model)
  model$status$step1 %in% c("converged", "bvls fallback") &&
    !startsWith(as.character(model$status$final), "fallback")

BVLS <- get(".bvls", envir=asNamespace("rclsp"))       # the original .bvls()

.reduced <- function(...) {
  # tmpinvi(...) and the messages of its "Reduced model" warnings (all
  # warnings are muffled)
  msg <- character(0)
  res <- withCallingHandlers(tmpinvi(...), warning=function(w) {
    msg <<- c(msg, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(res=res, warn=msg[startsWith(msg, "Reduced model")])
}

.step1_fails <- function(fail) {
  # a wrapper of rclsp's internal .bvls() reporting non-convergence if fail()
  function(...) {
    out <- BVLS(...)
    if (fail()) out$status <- "not converged: test"
    out
  }
}
