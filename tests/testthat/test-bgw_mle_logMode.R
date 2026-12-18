# Tests for log mode (bgw 0.1.6): bgw_settings$mle_rho_type and the argument calcR_type.
# The model is a small simulated panel MNL, with the likelihood of each individual.

make_panel <- function(T, N = 30, K = 3, J = 3, seed = 11) {
  set.seed(seed)
  X <- lapply(1:J, function(j) matrix(rnorm(N*T*K), ncol = K))
  U <- sapply(X, function(x) x %*% c(0.5, -0.5, 0.3)) - log(-log(matrix(runif(N*T*J), ncol = J)))
  list(X = X, Y = U == apply(U, 1, max), id = rep(1:N, each = T))
}
logL <- function(b, D) {
  V <- sapply(D$X, function(x) x %*% b)
  as.numeric(rowsum(rowSums(D$Y*V) - log(rowSums(exp(V))), D$id))
}
score <- function(b, D) {
  eV <- sapply(D$X, function(x) exp(x %*% b))
  W  <- D$Y - eV/rowSums(eV)
  unname(rowsum(Reduce(`+`, lapply(seq_along(D$X), function(j) D$X[[j]]*W[, j])), D$id))
}
b0   <- c(b1 = 0, b2 = 0, b3 = 0)
LOG  <- list(silent = TRUE, mle_rho_type = "rho_logProb_mode")
PROB <- list(silent = TRUE)
D    <- make_panel(10)
fs   <- function(b) logL(b, D)
fR   <- function(b) exp(logL(b, D))
gs   <- function(b) score(b, D)
gR   <- function(b) score(b, D)*fR(b)
ref  <- bgw_mle(fR, b0, gs, PROB, "log_probability")

test_that("every valid combination of calcR_type, calcJ and its layout reaches the same optimum", {
  fits <- list(
    log_fd       = bgw_mle(fs, b0, NULL, LOG, calcR_type = "log_probability"),
    log_noType   = bgw_mle(fs, b0, gs, LOG, calcR_type = "log_probability"),
    log_nxp      = bgw_mle(fs, b0, gs, LOG, "log_probability", "log_probability"),
    log_pxn      = bgw_mle(fs, b0, function(b) t(gs(b)), LOG, "log_probability", "log_probability"),
    log_unnamed  = bgw_mle(fs, unname(b0), gs, LOG, "log_probability", "log_probability"))
  for (i in names(fits)) {
    m <- fits[[i]]
    expect_true(m$code %in% 3:6, info = i)
    expect_equal(m$maximum, ref$maximum, tolerance = 1e-8, info = i)
    expect_equal(unname(m$estimate), unname(ref$estimate), tolerance = 1e-4, info = i)
    expect_equal(unname(m$seBGW), unname(ref$seBGW), tolerance = 1e-3, info = i)
  }
  expect_equal(fits$log_nxp$estimate, fits$log_pxn$estimate, tolerance = 0)
  expect_equal(fits$log_nxp$estimate, fits$log_noType$estimate, tolerance = 0)
})

test_that("a square Jacobian (n = p) is read as n x p in log mode", {
  D3 <- make_panel(40, N = 3)
  s3 <- function(b) logL(b, D3)
  m  <- bgw_mle(s3, b0, function(b) score(b, D3), LOG, "log_probability", "log_probability")
  o  <- bgw_mle(function(b) exp(s3(b)), b0, function(b) score(b, D3), PROB, "log_probability")
  expect_equal(m$maximum, o$maximum, tolerance = 1e-6)
})

test_that("arguments that conflict or are missing are errors, before calcR is called", {
  never <- function(b) stop("calcR was called")
  expect_error(bgw_mle(never, b0, bgw_settings = LOG), "calcR must return log")
  expect_error(bgw_mle(never, b0, bgw_settings = PROB, calcR_type = "log_probability"), "requires")
  expect_error(bgw_mle(never, b0, calcR_type = "log_probability"), "requires")
  expect_error(bgw_mle(never, b0, bgw_settings = LOG, calcR_type = "probability"),
               "calcR must return log")
  expect_error(bgw_mle(never, b0, bgw_settings = NA, calcR_type = "log_probability"), "requires")
  for (bad in list("log", NA, 1, TRUE, NULL, c("rho_prob_mode", "rho_logProb_mode"))) {
    s <- list(silent = TRUE); s["mle_rho_type"] <- list(bad)
    expect_error(bgw_mle(never, b0, bgw_settings = s), "mle_rho_type")
  }
  expect_error(bgw_mle(never, b0, bgw_settings = LOG, calcR_type = "log"), "calcR_type must be")
  expect_error(bgw_mle(never, b0, bgw_settings = PROB, calcR_type = NA), "calcR_type must be")
})

test_that("derivatives of R_i are refused when calcR returns log(R_i), on every path", {
  for (s in list(list(), list(maxIterations = 0), list(userRequestModelObject = TRUE))) {
    expect_error(bgw_mle(fs, b0, gR, c(LOG, s), "probability", "log_probability"), "derivatives of")
  }
})

test_that("values returned by calcR are checked at the start", {
  for (bad in c(-0.1, 0)) {
    expect_error(bgw_mle(function(b) replace(fR(b), 2, bad), b0, bgw_settings = PROB,
                         calcR_type = "probability"), "<= 0")
  }
  # log-likelihoods passed as likelihoods
  expect_error(bgw_mle(fs, b0, bgw_settings = PROB, calcR_type = "probability"), "<= 0")
  for (bad in c(NA, NaN, Inf, -Inf)) {
    expect_error(bgw_mle(function(b) replace(fs(b), 2, bad), b0, bgw_settings = LOG,
                         calcR_type = "log_probability"), "Initial call")
  }
})

test_that("log-likelihoods that are all positive give a note at printLevel 3, and only then", {
  set.seed(2); y <- rnorm(200, 3, 0.01)
  ld <- function(b) dnorm(y, b[1], exp(b[2]), log = TRUE)
  ind <- rep(1:10, each = 20)
  sd10 <- function(b) as.numeric(rowsum(ld(b), ind))
  start <- c(mu = 3.001, ls = log(0.011))
  noted <- function(f, b, ...) {
    out <- capture.output(m <<- bgw_mle(f, b, calcR_type = "log_probability",
                                        bgw_settings = list(mle_rho_type = "rho_logProb_mode", ...)))
    any(grepl("all values returned by calcR", out))
  }
  m <- NULL
  expect_warning(expect_true(noted(sd10, start)), NA)   # printLevel = 3 is the default; no R warning
  expect_equal(m$estimate[["mu"]], mean(y), tolerance = 1e-5)
  for (l in 0:2) expect_false(noted(sd10, start, printLevel = l))
  expect_false(noted(sd10, start, silent = TRUE))
  expect_false(noted(fs, b0))                           # ordinary log-likelihoods
})

test_that("log mode estimates models that probability mode cannot", {
  D4 <- make_panel(450)                     # log(R_i) about -490: 1/R_i^2 overflows
  s4 <- function(b) logL(b, D4); g4 <- function(b) score(b, D4)
  expect_false(bgw_mle(function(b) exp(s4(b)), b0, g4, PROB, "log_probability")$code %in% 3:6)
  a <- bgw_mle(s4, b0, g4, LOG, "log_probability", "log_probability")
  expect_true(a$code %in% 3:6)
  expect_lt(max(abs(colSums(g4(a$estimate)))), 0.1)
  D9 <- make_panel(1000)                    # log(R_i) about -1100: R_i underflows to zero
  s9 <- function(b) logL(b, D9); g9 <- function(b) score(b, D9)
  expect_error(bgw_mle(function(b) exp(s9(b)), b0, g9, PROB), "<= 0")
  expect_true(bgw_mle(s9, b0, g9, LOG, calcR_type = "log_probability")$code %in% 3:6)
  expect_true(bgw_mle(s9, b0, NULL, LOG, calcR_type = "log_probability")$code %in% 3:6)
})

test_that("individual gradients and the model object at betaStart are right in log mode", {
  base <- bgw_mle(fR, b0, gs, c(PROB, maxIterations = 0), "log_probability")
  for (J in list(gs, NULL)) {
    L <- function(...) bgw_mle(fs, b0, J, c(LOG, list(...)), calcR_type = "log_probability")
    m <- L(userRequestIndLevelGradients = TRUE)
    expect_equal(unname(m$indLevelGradients), gs(m$estimate), tolerance = 1e-5)
    z <- L(maxIterations = 0)
    expect_equal(z$code, 20)
    expect_equal(z$finalLL, base$finalLL, tolerance = 1e-12)
    expect_equal(z$varcovBGW, base$varcovBGW, tolerance = 1e-5)
  }
})

test_that("a -Inf value is never used for individual gradients in log mode", {
  # The individual gradients are computed after the search. With finite differences, a step at
  # which calcR gives -Inf (R_i = 0) is replaced by a step in the other direction.
  L <- function(f, silent = TRUE) {
    s <- list(silent = silent, mle_rho_type = "rho_logProb_mode",
              maxIterations = 0, userRequestIndLevelGradients = TRUE)
    bgw_mle(f, b0, NULL, s, calcR_type = "log_probability")
  }
  up <- function(b) { r <- fs(b); if (b[[2]] > 0) r[1] <- -Inf; r }
  m  <- L(up)
  expect_true(all(is.finite(m$indLevelGradients)))
  expect_equal(unname(m$indLevelGradients), gs(b0), tolerance = 1e-5)
  # -Inf in both directions: that column is NA, the others are right, and there is a message
  both <- function(b) { r <- fs(b); if (b[[2]] != 0) r[1] <- -Inf; r }
  G <- L(both)$indLevelGradients
  expect_true(all(is.na(G[, 2])))
  expect_equal(unname(G[, -2]), gs(b0)[, -2], tolerance = 1e-5)
  expect_output(L(both, silent = FALSE), "could not be computed")
  # the same after an estimation: calcR gives -Inf just above the estimate of b2, once it is found
  fit  <- bgw_mle(fs, b0, NULL, LOG, calcR_type = "log_probability")
  top  <- fit$estimate[["b2"]]
  wall <- function(b) { r <- fs(b); if (b[[2]] > top) r[1] <- -Inf; r }
  m <- bgw_mle(wall, fit$estimate, NULL, c(LOG, userRequestIndLevelGradients = TRUE),
               calcR_type = "log_probability")
  expect_true(all(is.finite(m$indLevelGradients)))
  expect_equal(unname(m$indLevelGradients), gs(m$estimate), tolerance = 1e-5)
})

test_that("Hessian-based covariance agrees between the modes", {
  for (h in c("finiteDifferences", "fdFunction")) for (J in list(gs, NULL)) {
    p <- bgw_mle(fR, b0, J, c(PROB, vcHessianMethod = h), if (!is.null(J)) "log_probability")
    l <- bgw_mle(fs, b0, J, c(LOG, vcHessianMethod = h), if (!is.null(J)) "log_probability",
                 "log_probability")
    expect_equal(l$seBGW, p$seBGW, tolerance = 1e-2, info = h)
  }
})

test_that("failures of calcR and calcJ during the search are handled as in probability mode", {
  # calcR fails at the first trial step, or returns an unusable value there
  failOnce <- function(f, bad) { k <- 0; function(b) { k <<- k + 1; r <- f(b); if (k == 3) r[1] <- bad; r } }
  for (bad in c(NA, Inf, -Inf)) {
    m <- bgw_mle(failOnce(fs, bad), b0, gs, LOG, "log_probability", "log_probability")
    expect_equal(m$maximum, ref$maximum, tolerance = 1e-8)
  }
  # and during a finite-difference gradient
  for (bad in c(NA, -Inf)) {
    m <- bgw_mle(failOnce(fs, bad), b0, NULL, LOG, calcR_type = "log_probability")
    expect_equal(m$maximum, ref$maximum, tolerance = 1e-6)
  }
  # calcJ fails at the start, and at a later iterate
  m <- bgw_mle(fs, b0, function(b) gs(b)*NA, LOG, "log_probability", "log_probability")
  expect_gt(m$code, 62)
  expect_equal(m$finalLL, sum(fs(b0)))
  k <- 0
  J <- function(b) { k <<- k + 1; if (k > 3) gs(b)*NA else gs(b) }
  m <- bgw_mle(fs, b0, J, LOG, "log_probability", "log_probability")
  expect_equal(m$code, 65)
  expect_equal(m$finalLL, sum(fs(m$estimate)), tolerance = 1e-12)
})

test_that("probability mode notes extremely small likelihoods at betaStart", {
  D4 <- make_panel(450)
  r4 <- function(b) exp(logL(b, D4)); g4 <- function(b) score(b, D4)
  shown <- function(R, s, ...) capture.output(invisible(bgw_mle(R, b0, g4, s, ...)))
  Q3  <- list(printLevel = 3L)
  out <- paste(shown(r4, Q3), collapse = " ")
  expect_match(out, "30 of the 30 likelihoods")
  # starting values come before log mode
  expect_lt(regexpr("check the starting values", out), regexpr("log mode", out))
  # printLevel = 3 is the default; the note is not printed at lower levels or if silent
  expect_match(paste(shown(r4, NULL), collapse = " "), "extremely small")
  for (l in 0:2) expect_false(any(grepl("extremely small", shown(r4, list(printLevel = l)))))
  expect_length(shown(r4, PROB), 0)
  expect_length(shown(r4, c(PROB, Q3)), 0)
  expect_false(any(grepl("extremely small", shown(r4, list(printLevel = 3L, maxIterations = 0)))))
  expect_false(any(grepl("extremely small", capture.output(bgw_mle(fR, b0, gs, Q3)))))
  expect_false(any(grepl("extremely small", shown(function(b) logL(b, D4),
    c(Q3, mle_rho_type = "rho_logProb_mode"), calcR_type = "log_probability"))))
})
