## =============================================================================
## pcg_core.R  --  Shared library for the PCG / KK Gibbs samplers for Bayesian
##                 quantile regression (asymmetric-Laplace working likelihood).
##
## Model (Kozumi & Kobayashi 2011; Khare & Hobert 2012; Reed & Yu 2009):
##   y_i | beta, sigma ~ AL(x_i' beta, sigma, p)
##   beta ~ N_k(b0, B0)  independent of  sigma ~ InvGamma(c0, d0)
## Latent-weight representation:
##   y_i | w_i, beta, sigma ~ N( x_i' beta + theta * w_i , 2 sigma w_i / (p(1-p)) )
##   w_i | sigma           ~ Exponential(mean = sigma),   theta = (1-2p)/(p(1-p))
## Full conditionals (derived in the paper, Section 3):
##   sigma | beta, y       ~ InvGamma(c0 + n, d0 + S(beta)),  S = sum rho_p(y - X beta)
##   1/w_i | beta, sigma,y ~ InverseGaussian(mean = 1/(p(1-p)|r_i|),
##                                           shape = 1/(2 sigma p (1-p)))
##   beta | sigma, w, y    ~ N_k(m, Sigma),
##        Sigma^{-1} = B0^{-1} + X' D X,  m = Sigma (B0^{-1} b0 + X' D (y - theta w)),
##        D = diag( p(1-p) / (2 sigma w_i) )
## PCG sampler : sigma | beta  ->  w | sigma, beta  ->  beta | sigma, w
## KK  sampler : w | beta, sigma -> sigma | beta, w -> beta | sigma, w
## =============================================================================

## ---- basic functions --------------------------------------------------------
rho_p <- function(u, p) u * (p - (u < 0))          # check loss rho_p(u)

make_ctx <- function(y, X, p, b0 = rep(0, ncol(X)), B0 = diag(100, ncol(X)),
                     c0 = 0.1, d0 = 0.1) {
  stopifnot(p > 0, p < 1, length(y) == nrow(X), c0 > 0, d0 > 0)
  B0inv <- solve(B0)
  list(y = y, X = X, p = p, n = nrow(X), k = ncol(X), b0 = b0, B0 = B0,
       B0inv = B0inv, B0inv_b0 = drop(B0inv %*% b0), c0 = c0, d0 = d0,
       theta = (1 - 2 * p) / (p * (1 - p)), cc = p * (1 - p) / 2)
}

## Inverse-Gaussian(mu, lambda) variates, Michael-Schucany-Haas (1976),
## in the numerically stable form  x1 = mu / (1 + A + sqrt(A^2 + 2A)),
## A = mu*nu^2/(2*lambda).  Vectorised in mu.
rinvgauss_msh <- function(n, mu, lambda) {
  nu <- rnorm(n); A <- mu * nu^2 / (2 * lambda)
  x1 <- mu / (1 + A + sqrt(A^2 + 2 * A))
  ifelse(runif(n) <= mu / (mu + x1), x1, mu^2 / x1)
}

## log of the (collapsed) marginal posterior  pi(beta | y)  up to a constant
log_post_beta <- function(beta, ctx) {
  r <- ctx$y - drop(ctx$X %*% beta); S <- sum(rho_p(r, ctx$p)); db <- beta - ctx$b0
  -(ctx$n + ctx$c0) * log(ctx$d0 + S) - 0.5 * sum(db * (ctx$B0inv %*% db))
}

## ---- conditional draws -----------------------------------------------------
draw_sigma_collapsed <- function(beta, ctx) {           # w integrated out (PCG)
  S <- sum(rho_p(ctx$y - drop(ctx$X %*% beta), ctx$p))
  1 / rgamma(1, shape = ctx$c0 + ctx$n, rate = ctx$d0 + S)
}
draw_w <- function(beta, sigma, ctx) {
  r  <- pmax(abs(ctx$y - drop(ctx$X %*% beta)), 1e-10)
  mu <- 1 / (ctx$p * (1 - ctx$p) * r)
  lam <- 1 / (2 * sigma * ctx$p * (1 - ctx$p))
  pmax(1 / rinvgauss_msh(ctx$n, mu, lam), 1e-10 * sigma)   # floor: numerical safety
}
draw_beta <- function(sigma, w, ctx) {
  dw   <- ctx$cc / (sigma * w)
  prec <- ctx$B0inv + crossprod(ctx$X, ctx$X * dw)
  prec <- (prec + t(prec)) / 2
  rhs  <- crossprod(ctx$X, dw * (ctx$y - ctx$theta * w)) + ctx$B0inv_b0
  R <- chol(prec)
  m <- backsolve(R, backsolve(R, rhs, transpose = TRUE))
  drop(m + backsolve(R, rnorm(ctx$k)))
}
draw_sigma_given_w <- function(beta, w, ctx) {          # KK sampler (w NOT integrated out)
  e <- ctx$y - drop(ctx$X %*% beta) - ctx$theta * w
  1 / rgamma(1, shape = ctx$c0 + 1.5 * ctx$n,
             rate = ctx$d0 + sum(w) + (ctx$p * (1 - ctx$p) / 4) * sum(e^2 / w))
}

## ---- one-step kernels ------------------------------------------------------
pcg_step <- function(beta, ctx) {                        # beta -> beta'
  s <- draw_sigma_collapsed(beta, ctx); w <- draw_w(beta, s, ctx)
  draw_beta(s, w, ctx)
}
kk_step <- function(beta, sigma, ctx) {                  # (beta, sigma) -> (beta', sigma')
  w <- draw_w(beta, sigma, ctx)
  s <- draw_sigma_given_w(beta, w, ctx)
  list(beta = draw_beta(s, w, ctx), sigma = s)
}
sigma_start <- function(beta, ctx)                       # start value for sigma in KK
  (ctx$d0 + sum(rho_p(ctx$y - drop(ctx$X %*% beta), ctx$p))) / (ctx$n + ctx$c0)

## ---- samplers --------------------------------------------------------------
pcg_sampler <- function(ctx, n_iter, beta0 = ctx$b0) {
  B <- matrix(NA_real_, n_iter, ctx$k); b <- beta0
  for (j in seq_len(n_iter)) { b <- pcg_step(b, ctx); B[j, ] <- b }
  B
}
kk_sampler <- function(ctx, n_iter, beta0 = ctx$b0, sigma0 = sigma_start(beta0, ctx)) {
  B <- matrix(NA_real_, n_iter, ctx$k); b <- beta0; s <- sigma0
  for (j in seq_len(n_iter)) { z <- kk_step(b, s, ctx); b <- z$beta; s <- z$sigma; B[j, ] <- b }
  B
}
## Random-walk Metropolis on the closed-form marginal posterior pi(beta|y):
## an independent check that the Gibbs samplers target the right distribution.
rwm_reference <- function(ctx, n_iter, init, prop_cov) {
  Rp <- chol(prop_cov); k <- ctx$k
  B <- matrix(NA_real_, n_iter, k); b <- init; lp <- log_post_beta(b, ctx); acc <- 0
  for (j in seq_len(n_iter)) {
    bp <- b + drop(crossprod(Rp, rnorm(k))); lpp <- log_post_beta(bp, ctx)
    if (log(runif(1)) < lpp - lp) { b <- bp; lp <- lpp; acc <- acc + 1 }
    B[j, ] <- b
  }
  attr(B, "accept") <- acc / n_iter; B
}

## ---- verification of the conditional laws ---------------------------------
## Compares E[w | r, sigma] from (i) the derived Inverse-Gaussian law for 1/w and
## (ii) direct numerical integration of the unnormalised density
## w^{-1/2} exp(-A/w - B w) obtained from the joint posterior.
verify_conditionals <- function(p = 0.3, sigma = 0.7, r = c(0.01, 0.5, 2, 5), nsim = 2e5) {
  A <- function(r) p * (1 - p) * r^2 / (4 * sigma); B <- 1 / (4 * sigma * p * (1 - p))
  out <- t(sapply(r, function(ri) {
    f  <- function(w) w^(-1/2) * exp(-A(ri) / w - B * w)
    Z  <- integrate(f, 0, Inf)$value
    m1 <- integrate(function(w) w * f(w), 0, Inf)$value / Z
    v  <- rinvgauss_msh(nsim, 1 / (p * (1 - p) * abs(ri)), 1 / (2 * sigma * p * (1 - p)))
    c(r = ri, E_w_numeric = m1, E_w_closed_form = p * (1 - p) * abs(ri) + 2 * sigma * p * (1 - p),
      E_w_IG_simulation = mean(1 / v))
  }))
  as.data.frame(out)
}
## Marginal check of the Kozumi-Kobayashi mixture: y = theta w + sqrt(2 sigma w/(p(1-p))) z
## must have the AL(0, sigma, p) law, whose cdf is explicit.
verify_AL_mixture <- function(p = 0.3, sigma = 1.5, nsim = 5e5) {
  theta <- (1 - 2 * p) / (p * (1 - p)); w <- rexp(nsim, rate = 1 / sigma)
  y <- theta * w + sqrt(2 * sigma * w / (p * (1 - p))) * rnorm(nsim)
  F_AL <- function(q) ifelse(q < 0, p * exp((1 - p) * q / sigma), 1 - (1 - p) * exp(-p * q / sigma))
  qs <- c(-3, -1, -0.2, 0, 0.5, 2, 5)
  data.frame(q = qs, empirical_cdf = sapply(qs, function(q) mean(y <= q)), AL_cdf = F_AL(qs))
}

## ---- diagnostics -----------------------------------------------------------
## Effective sample size, Geyer's initial monotone positive sequence estimator.
ess_ips <- function(x, max_lag = 2000) {
  n <- length(x); L <- min(n - 1, max_lag)
  ac <- acf(x, lag.max = L, plot = FALSE, type = "correlation")$acf[, 1, 1]
  if (length(ac) %% 2 == 1) ac <- c(ac, 0)
  G <- ac[seq(1, length(ac), 2)] + ac[seq(2, length(ac), 2)]
  m <- which(G < 0)[1]; if (!is.na(m)) G <- G[seq_len(m - 1)]
  if (length(G) > 1) for (i in 2:length(G)) G[i] <- min(G[i], G[i - 1])
  tau <- max(-1 + 2 * sum(G), 1); n / tau
}
## Split R-hat (Gelman-Rubin; Vehtari et al. 2021 without rank-normalisation).
split_rhat <- function(ch) {            # ch: N x C matrix (iterations x chains)
  N <- nrow(ch) %/% 2; ch <- cbind(ch[1:N, , drop = FALSE], ch[N + 1:N, , drop = FALSE])
  W <- mean(apply(ch, 2, var)); Bv <- N * var(colMeans(ch))
  sqrt(((N - 1) / N * W + Bv / N) / W)
}
## Kolmogorov-Smirnov distance between an ensemble a and a reference sample
## (a computable lower bound on the total-variation distance of 1-d marginals).
ks_stat <- function(a, ref) {
  Fr <- ecdf(ref); a <- sort(a); M <- length(a); Fa <- Fr(a)
  max(pmax(abs((1:M) / M - Fa), abs((0:(M - 1)) / M - Fa)))
}

## ---- experiments about uniform ergodicity ---------------------------------
## (a) Dispersed-start study: for each starting radius s, run M independent chains
##     of length J from beta0 = s * u (u uniform on the unit sphere, shared set of
##     directions) and return the KS distance (coordinate `coord`) to a reference
##     sample at every iteration j = 1..J.   Uniform ergodicity predicts that the
##     curves for all s lie below a common geometric envelope.
dispersed_study <- function(ctx, sampler = c("pcg", "kk"), radii, M, J, coord, ref) {
  sampler <- match.arg(sampler)
  ks <- matrix(NA_real_, length(radii), J, dimnames = list(paste0("radius=", radii), 1:J))
  dirs <- matrix(rnorm(M * ctx$k), M, ctx$k); dirs <- dirs / sqrt(rowSums(dirs^2))
  for (ri in seq_along(radii)) {
    draws <- matrix(NA_real_, M, J)
    for (m in 1:M) {
      b <- radii[ri] * dirs[m, ]
      if (sampler == "kk") s <- sigma_start(b, ctx)
      for (j in 1:J) {
        if (sampler == "pcg") b <- pcg_step(b, ctx) else { z <- kk_step(b, s, ctx); b <- z$beta; s <- z$sigma }
        draws[m, j] <- b[coord]
      }
    }
    ks[ri, ] <- apply(draws, 2, ks_stat, ref = ref)
  }
  ks
}
## (b) Behaviour "at infinity" (Lemma 2 of the paper): K(beta', .) -> N(b0, B0) as
##     |X beta'| -> infinity.  We start at beta' = r * 1/sqrt(k), draw M one-step
##     transitions and compare coordinate `coord` with its prior marginal.
one_step_vs_prior <- function(ctx, radii, M, coord) {
  u <- rep(1 / sqrt(ctx$k), ctx$k)
  do.call(rbind, lapply(radii, function(r) {
    d <- replicate(M, pcg_step(r * u, ctx)[coord])
    pr <- rnorm(M, ctx$b0[coord], sqrt(ctx$B0[coord, coord]))
    data.frame(radius = r, mean = mean(d), sd = sd(d),
               prior_mean = ctx$b0[coord], prior_sd = sqrt(ctx$B0[coord, coord]),
               KS_to_prior = ks_stat(d, pr))
  }))
}

## ---- small utilities --------------------------------------------------------
setup_example <- function(name) {                         # returns results directory
  a <- commandArgs(trailingOnly = FALSE); f <- sub("--file=", "", a[grep("--file=", a)])
  if (length(f)) setwd(dirname(normalizePath(f)))
  dir <- file.path("..", "results", name); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  normalizePath(dir)
}
save_plot <- function(dir, name, expr, width = 9, height = 5) {   # PDF (vector) + PNG
  pdf(file.path(dir, paste0(name, ".pdf")), width = width, height = height); eval(expr); dev.off()
  png(file.path(dir, paste0(name, ".png")), width = width, height = height, units = "in", res = 150)
  eval(expr); dev.off(); invisible(NULL)
}

## ---- empirical decay rate of the worst-case-over-starts envelope -----------------
## env_j = max over start radii of the KS distance at iteration j.  Uniform ergodicity
## predicts env_j <= C * kappa^j.  We regress log(env_j) on j over the iterations where
## env_j exceeds twice the Monte Carlo noise level `crit`, and report kappa-hat.
envelope_rate <- function(ks, crit) {
  env <- apply(ks, 2, max); j <- which(env > 2 * crit)
  if (length(j) < 3) return(c(kappa_hat = NA, n_points = length(j)))
  s <- coef(lm(log(env[j]) ~ j))[2]; c(kappa_hat = unname(exp(s)), n_points = length(j))
}
