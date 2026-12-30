## =====================================================================
##  Finite-sample simulation for the maximum likelihood estimator in the
##  r-largest GEV model (Section 5 of Park, Shin and Park, paper B).
##
##  Shape convention k = -gamma:  x = mu + sigma (1 - T^k)/k,
##  where T_1 < ... < T_r are the first r arrival times of a unit-rate
##  Poisson process (T_1 ~ Exp(1), spacings ~ Exp(1)).
##
##  For each (k0, n, r) we report, for k and for the 100-year return
##  level z_{0.01}:  bias, and  sqrt(n) * empirical SD / asymptotic SD,
##  where the asymptotic SD comes from rgev_information.R.
## =====================================================================

source("rgev_information.R")          # for zp(), asd_table()

## ---- data generation ----------------------------------------------------
rrgev <- function(n, r, theta) {
  mu <- theta[1]; sigma <- theta[2]; k <- theta[3]
  E <- matrix(rexp(n * r), n, r)
  Tm <- t(apply(E, 1, cumsum))        # n x r, arrival times (rows increasing)
  if (r == 1) Tm <- matrix(Tm, ncol = 1)
  if (k == 0) mu - sigma * log(Tm) else mu + sigma * (1 - Tm^k) / k
}                                     # columns: x^(1) > x^(2) > ... > x^(r)

## ---- negative log-likelihood (eq. (4) of the paper) ---------------------
##  l = -r log(sigma) - T_r + (1 - k) sum_j log T_j,   T_j = w_j^{1/k}.
nll_rgev <- function(theta, X, kmax = 0.95) {
  mu <- theta[1]; sigma <- theta[2]; k <- theta[3]
  if (sigma <= 0 || abs(k) >= kmax) return(Inf)
  z <- (X - mu) / sigma
  if (abs(k) < 1e-8) {
    logT <- -z
  } else {
    w <- 1 - k * z
    if (any(w <= 0)) return(Inf)       # outside the support
    logT <- log(w) / k
  }
  n <- nrow(X); r <- ncol(X)
  val <- n * r * log(sigma) + sum(exp(logT[, r])) - (1 - k) * sum(logT)
  if (!is.finite(val)) Inf else val
}

## ---- MLE: Nelder-Mead from four starting values ---------------------------
##  Starts: Gumbel moment estimates of (mu, sigma) from the block maxima,
##  combined with k in {-0.2, 0, 0.2, 0.4}; the best solution is kept.
##  A solution on the boundary |k| = 0.95 triggers two further starts,
##  k in {-0.6, -0.4}.
fit_rgev <- function(X) {
  x1 <- X[, 1]
  s0 <- max(sd(x1) * sqrt(6) / pi, 1e-3)
  m0 <- mean(x1) - 0.5772 * s0
  best <- NULL
  for (k0 in c(-0.2, 0, 0.2, 0.4)) {
    st <- c(m0, s0, k0)
    it <- 0
    while (!is.finite(nll_rgev(st, X)) && it < 30) { st[2] <- st[2] * 1.5; it <- it + 1 }
    if (!is.finite(nll_rgev(st, X))) next
    o1 <- optim(st, nll_rgev, X = X, method = "Nelder-Mead",
                control = list(maxit = 5000, reltol = 1e-12))
    o2 <- optim(o1$par, nll_rgev, X = X, method = "Nelder-Mead",
                control = list(maxit = 5000, reltol = 1e-14))
    if (is.null(best) || o2$value < best$value) best <- o2
  }
  ## If the solution lies on the boundary |k| = kmax, restart from
  ## additional heavy-tailed shapes and keep the best solution.
  if (!is.null(best) && abs(best$par[3]) > 0.949) {
    for (k0 in c(-0.6, -0.4)) {
      st <- c(m0, s0, k0)
      it <- 0
      while (!is.finite(nll_rgev(st, X)) && it < 30) { st[2] <- st[2] * 1.5; it <- it + 1 }
      if (!is.finite(nll_rgev(st, X))) next
      o1 <- optim(st, nll_rgev, X = X, method = "Nelder-Mead",
                  control = list(maxit = 5000, reltol = 1e-12))
      o2 <- optim(o1$par, nll_rgev, X = X, method = "Nelder-Mead",
                  control = list(maxit = 5000, reltol = 1e-14))
      if (o2$value < best$value) best <- o2
    }
  }
  if (is.null(best)) rep(NA_real_, 3) else best$par
}

## ---- one simulation setting -------------------------------------------------
sim_setting <- function(k0, n, r, R = 2000, seed = 1) {
  set.seed(seed)
  theta0 <- c(0, 1, k0)
  est <- t(replicate(R, fit_rgev(rrgev(n, r, theta0))))
  colnames(est) <- c("mu", "sigma", "k")
  est
}

## ---- summary for one setting -------------------------------------------------
summarize_setting <- function(est, k0, n, asd_k, asd_z, p = 0.01) {
  ok <- stats::complete.cases(est); est <- est[ok, , drop = FALSE]
  z  <- apply(est, 1, zp, p = p)
  z0 <- zp(c(0, 1, k0), p)
  data.frame(k0 = k0, n = n,
             bias_k  = mean(est[, "k"]) - k0,
             ratio_k = sqrt(n) * sd(est[, "k"]) / asd_k,
             bias_z  = mean(z) - z0,
             ratio_z = sqrt(n) * sd(z) / asd_z,
             failures = sum(!ok))
}

## ---- full study --------------------------------------------------------------
run_study <- function(kvals = c(-0.4, -0.3, -0.2, 0, 0.2, 0.4),
                      nvals = c(50, 200), rvals = c(1, 3, 5, 7), R = 2000) {
  asd <- asd_table(kvals, rvals)       # asymptotic SDs (a few minutes)
  out <- NULL
  for (k0 in kvals) for (r in rvals) for (n in nvals) {
    a <- asd[asd$k0 == k0 & asd$r == r, ]
    est <- sim_setting(k0, n, r, R, seed = 1000 * r + n + round(100 * k0))
    out <- rbind(out, cbind(r = r, summarize_setting(est, k0, n, a$asd_k, a$asd_z)))
    cat(sprintf("k0=%5.2f r=%d n=%3d done\n", k0, r, n))
  }
  out
}

## ---------------------------------------------------------------------
## Usage:
##   res <- run_study(R = 2000)        # several hours in plain R
##   print(res, digits = 3)
##
## Speed-up with several cores (Linux/macOS):
##   library(parallel)
##   est <- do.call(rbind, mclapply(1:2000, function(i)
##            fit_rgev(rrgev(200, 5, c(0, 1, -0.3))), mc.cores = 4))
##
## Note: random numbers differ from those used for the paper (generated
## in Python with the same algorithm), so individual entries will differ
## within Monte Carlo error (about 2-3% for the SD ratios).
## ---------------------------------------------------------------------
