## =====================================================================
##  Fisher information of the r-largest GEV (rGEV) model and the
##  efficient asymptotic standard deviations of the shape parameter and
##  of the 100-year return level.
##
##  Shape convention: k = -gamma (Prescott-Walden / Tawn), so that
##    T(x) = {1 - k (x - mu)/sigma}^{1/k},  F(x) = exp{-T(x)}.
##
##  I_r(theta0) is computed from the sequential decomposition
##    I_r = I_1 + sum_{s=2}^r E(c_s c_s^T)
##  (Park, Shin and Park, Proposition 3.2):
##    * I_1 by one-dimensional numerical integration against Exp(1),
##    * E(c_s c_s^T) by two-dimensional integration against the joint
##      law of the arrival times (T_{s-1}, T_s).
##  I_r does not depend on mu, and S I_r S with S = diag(sigma,sigma,1)
##  depends only on k, so we take mu = 0 and sigma = 1.
## =====================================================================

## D(t) = gradient of log T with respect to (mu, sigma, k), as a function
## of t = T(x)  (eq. (5) of the paper; limits at k = 0).
Dfun <- function(t, k, sigma = 1) {
  L <- log(t)
  if (abs(k) < 1e-12) {
    cbind(1 / sigma, -L / sigma, -L^2 / 2)
  } else {
    cbind(t^(-k) / sigma,
          (t^(-k) - 1) / (k * sigma),
          -L / k - (t^(-k) - 1) / k^2)
  }
}

## Score of the block-maximum (r = 1) GEV density, as a function of t = T_1.
score1 <- function(t, k, sigma = 1) {
  D <- Dfun(t, k, sigma)
  g <- (1 - k - t) * D
  g[, 2] <- g[, 2] - 1 / sigma
  g[, 3] <- g[, 3] - log(t)
  g                                     # length(t) x 3 matrix
}

## Conditional score c_s of X^(s) given X^(s-1), as a function of the
## arrival times t = T_{s-1} < u = T_s.
cond_score <- function(t, u, k, sigma = 1) {
  n <- max(length(t), length(u)); t <- rep_len(t, n); u <- rep_len(u, n)
  Du <- Dfun(u, k, sigma); Dt <- Dfun(t, k, sigma)
  g <- (1 - k - u) * Du + t * Dt
  g[, 2] <- g[, 2] - 1 / sigma
  g[, 3] <- g[, 3] - log(u)
  g
}

## I_1: integrate over t ~ Exp(1).  The substitution t = v^m on (0,1)
## removes the singularity t^{-2k} at 0 when k > 0.
info1 <- function(k) {
  m <- 2 / (1 - 2 * max(k, 0))
  I <- matrix(0, 3, 3)
  for (i in 1:3) for (j in i:3) {
    f0 <- function(v) { t <- v^m; g <- score1(t, k); g[, i] * g[, j] * exp(-t) * m * v^(m - 1) }
    f1 <- function(t) { g <- score1(t, k); g[, i] * g[, j] * exp(-t) }
    val <- integrate(f0, 0, 1, rel.tol = 1e-10, subdivisions = 1000L)$value +
           integrate(f1, 1, Inf, rel.tol = 1e-10, subdivisions = 1000L)$value
    I[i, j] <- I[j, i] <- val
  }
  I
}

## E(c_s c_s^T): (T_{s-1}, T_s - T_{s-1}) has density
##   t^{s-2} e^{-t} / Gamma(s-1)  x  e^{-e},  t > 0, e > 0.
cond_info <- function(s, k) {
  I <- matrix(0, 3, 3)
  for (i in 1:3) for (j in i:3) {
    inner <- function(t) sapply(t, function(tt) {
      f <- function(e) { g <- cond_score(tt, tt + e, k); g[, i] * g[, j] * exp(-e) }
      integrate(f, 0, Inf, rel.tol = 1e-9, subdivisions = 1000L)$value
    }) * t^(s - 2) * exp(-t) / gamma(s - 1)
    I[i, j] <- I[j, i] <- integrate(inner, 0, Inf, rel.tol = 1e-8,
                                    subdivisions = 1000L)$value
  }
  I
}

## I_r for r = 1, ..., rmax (returned as a list).
info_r_list <- function(k, rmax) {
  out <- vector("list", rmax)
  I <- info1(k); out[[1]] <- I
  if (rmax >= 2) for (s in 2:rmax) { I <- I + cond_info(s, k); out[[s]] <- I }
  out
}

## Return level z_p (the (1-p)-quantile of the block maximum) and its gradient.
yp <- function(p) -log(1 - p)
zp <- function(theta, p = 0.01) {
  mu <- theta[1]; sigma <- theta[2]; k <- theta[3]; y <- yp(p)
  if (abs(k) < 1e-10) mu - sigma * log(y) else mu + sigma * (1 - y^k) / k
}
grad_zp <- function(k, p = 0.01, sigma = 1) {
  y <- yp(p)
  if (abs(k) < 1e-12) return(c(1, -log(y), -sigma * log(y)^2 / 2))
  c(1, (1 - y^k) / k, -sigma * (1 - y^k) / k^2 - sigma * y^k * log(y) / k)
}

## Efficient asymptotic standard deviations
##   {psi' I_r^{-1} psi}^{1/2}   for psi = k and psi = z_{0.01}.
asd_table <- function(kvals, rvals = c(1, 2, 3, 5, 7), p = 0.01) {
  res <- NULL
  for (k in kvals) {
    Il <- info_r_list(k, max(rvals))
    for (r in rvals) {
      Ii <- solve(Il[[r]]); g <- grad_zp(k, p)
      res <- rbind(res, data.frame(k0 = k, r = r,
                                   asd_k = sqrt(Ii[3, 3]),
                                   asd_z = sqrt(drop(t(g) %*% Ii %*% g))))
    }
  }
  res
}

## ---------------------------------------------------------------------
## Example (takes a few minutes; values agree with Table 1 of the paper):
##   tab <- asd_table(kvals = c(-0.5, -0.4, -0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3, 0.4))
##   print(tab, digits = 4)
##
## Check of I_1 against the closed form of Prescott and Walden (1980):
##   I_mu,mu = (1 - k)^2 Gamma(1 - 2k)  (sigma = 1), e.g.
##   info1(0.2)[1, 1]; (1 - 0.2)^2 * gamma(1 - 0.4)      # both 0.9531
## ---------------------------------------------------------------------
