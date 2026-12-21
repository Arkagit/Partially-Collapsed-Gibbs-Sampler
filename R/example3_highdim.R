## =============================================================================
## Example 3 -- "Large p, small n": n = 40 observations, k = 100 coefficients
##              (rank(X) = 40 < k, so X'X is singular).
## Why this example: the theorem of the paper needs NO rank condition on X (the
## proper Gaussian prior supplies the regularisation).  Khare & Hobert (2012,
## J. Multivariate Anal. 112:108-116) stress the same point for the KK chain.
## Design in the spirit of the sparse quantile-regression simulations of Li, Xi & Lin
## (2010, Bayesian Analysis 5:533-556):   y = 3 x1 + 1.5 x2 + 2 x5 + eps,
## eps ~ N(0,1),  x ~ N(0, Sigma),  Sigma_ij = 0.5^|i-j|,  first column = intercept.
## Exact check available in this regime: with B0 = tau^2 I, the posterior of the
## component of beta in null(X) equals its prior N(0, tau^2 I), because the likelihood
## does not depend on it; both samplers must reproduce this exactly.
## Run:  Rscript example3_highdim.R
## =============================================================================
source("pcg_core.R")
out <- setup_example("example3_highdim")
sink(file.path(out, "console_output.txt"), split = TRUE)
set.seed(20243); cat("Example 3: p > n --", format(Sys.time()), "\n\n")

n <- 40; k <- 100; tau2 <- 9
Sig_half <- chol(outer(1:(k - 1), 1:(k - 1), function(i, j) 0.5^abs(i - j)))
Z <- matrix(rnorm(n * (k - 1)), n, k - 1) %*% Sig_half
X <- cbind(Intercept = 1, Z); colnames(X)[-1] <- paste0("x", 1:(k - 1))
beta_true <- c(0, 3, 1.5, 0, 0, 2, rep(0, k - 6))
y <- drop(X %*% beta_true) + rnorm(n)
cat(sprintf("n = %d, k = %d, rank(X) = %d\n\n", n, k, qr(X)$rank))
b0 <- rep(0, k); B0 <- diag(tau2, k); c0 <- 2; d0 <- 1
sv <- svd(X, nu = 0, nv = k); Nnull <- sv$v[, (n + 1):k]          # orthonormal basis of null(X)

res <- list(); n_iter <- 10000; burn <- 1000
for (p in c(0.5, 0.9)) {
  ctx <- make_ctx(y, X, p, b0, B0, c0, d0)
  t1 <- system.time(Bp <- pcg_sampler(ctx, n_iter))[3]; t2 <- system.time(Bk <- kk_sampler(ctx, n_iter))[3]
  Bp <- Bp[-(1:burn), ]; Bk <- Bk[-(1:burn), ]
  essP <- apply(Bp, 2, ess_ips); essK <- apply(Bk, 2, ess_ips)
  nullP <- Bp %*% Nnull; nullK <- Bk %*% Nnull
  cat(sprintf("\np = %.1f   (PCG %.0fs, KK %.0fs)\n", p, t1, t2))
  cat(sprintf("  ESS over 100 coefficients (of %d draws): PCG min/median %.0f/%.0f ; KK min/median %.0f/%.0f\n",
              nrow(Bp), min(essP), median(essP), min(essK), median(essK)))
  cat(sprintf("  max |PCG mean - KK mean| over coefficients: %.3f  (posterior sd median %.2f)\n",
              max(abs(colMeans(Bp) - colMeans(Bk))), median(apply(Bp, 2, sd))))
  cat(sprintf("  Null-space check (exact prior sd = %.3f): PCG sd %.3f, KK sd %.3f; KS to N(0,tau2): PCG %.3f, KK %.3f\n",
              sqrt(tau2), sd(nullP), sd(nullK),
              ks_stat(as.vector(nullP[, 1:5]), rnorm(1e5, 0, sqrt(tau2))), ks_stat(as.vector(nullK[, 1:5]), rnorm(1e5, 0, sqrt(tau2)))))
  res[[as.character(p)]] <- list(pcg = Bp, kk = Bk, essP = essP, essK = essK)
}
tabA <- do.call(rbind, lapply(c("0.5", "0.9"), function(pp) {
  r <- res[[pp]]; data.frame(tau = as.numeric(pp), coef = colnames(X)[1:8], truth_beta_p0 = beta_true[1:8],
      PCG_mean = colMeans(r$pcg)[1:8], KK_mean = colMeans(r$kk)[1:8], PCG_sd = apply(r$pcg, 2, sd)[1:8],
      ESS_PCG = r$essP[1:8], ESS_KK = r$essK[1:8], row.names = NULL) }))
cat("\n--- First eight coefficients (truth is for the median; for p=0.9 only the intercept shifts) ---\n")
print(format(tabA, digits = 3), row.names = FALSE); write.csv(tabA, file.path(out, "coef_table.csv"), row.names = FALSE)

## ---- dispersed starts, R-hat without burn-in ---------------------------------
ctx5 <- make_ctx(y, X, 0.5, b0, B0, c0, d0)
rad4 <- c(0, 1e2, 1e4, 1e6); Nch <- 2000
chP <- chK <- array(NA_real_, c(Nch, 4, k))
for (c in 1:4) { u <- rnorm(k); u <- u / sqrt(sum(u^2))
  chP[, c, ] <- pcg_sampler(ctx5, Nch, rad4[c] * u); chK[, c, ] <- kk_sampler(ctx5, Nch, rad4[c] * u) }
rP <- apply(chP, 3, split_rhat); rK <- apply(chK, 3, split_rhat)
cat(sprintf("\nSplit R-hat over all 100 coefficients, 4 chains started at radii {0,1e2,1e4,1e6}, NO burn-in:\n  PCG: median %.4f, max %.4f   |   KK: median %.4f, max %.4f\n",
            median(rP), max(rP), median(rK), max(rK)))
write.csv(data.frame(coef = colnames(X), Rhat_PCG = rP, Rhat_KK = rK), file.path(out, "rhat_noburnin.csv"), row.names = FALSE)

## ---- KS distance to stationarity ---------------------------------------------
ref <- res[["0.5"]]$pcg[, 2]                                   # coefficient of x1
M <- 300; J <- 40; rad <- c(0, 1e2, 1e4); crit <- 1.36 * sqrt((M + length(ref)) / (M * length(ref)))
ksP <- dispersed_study(ctx5, "pcg", rad, M, J, 2, ref); ksK <- dispersed_study(ctx5, "kk", rad, M, J, 2, ref)
cat(sprintf("\n--- KS distance, coefficient of x1, p=0.5, M=%d chains, noise level %.3f ---\nPCG (iterations 1,5,10,20,30,40):\n", M, crit))
print(round(ksP[, c(1, 5, 10, 20, 30, 40)], 3)); cat("KK:\n"); print(round(ksK[, c(1, 5, 10, 20, 30, 40)], 3))
cat("Envelope decay factor per iteration (max over radii):  PCG", round(envelope_rate(ksP, crit)[1], 3),
    "  KK", round(envelope_rate(ksK, crit)[1], 3), "\n")
write.csv(ksP, file.path(out, "ks_pcg.csv")); write.csv(ksK, file.path(out, "ks_kk.csv"))

## ---- plots ----------------------------------------------------------------
cols <- c("#1b9e77", "#d95f02", "#7570b3")
save_plot(out, "fig_agreement", quote({
  par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
  r <- res[["0.5"]]; mP <- colMeans(r$pcg); mK <- colMeans(r$kk)
  plot(mK, mP, pch = 16, cex = .6, xlab = "KK posterior mean", ylab = "PCG posterior mean", main = "p = 0.5: 100 coefficients"); abline(0, 1, lty = 3)
  plot(beta_true, mP, pch = 16, cex = .6, col = cols[1], xlab = "true coefficient (median)", ylab = "PCG posterior mean", main = "Shrunken recovery"); abline(0, 1, lty = 3)
  hist(res[["0.5"]]$pcg %*% Nnull[, 1], breaks = 40, freq = FALSE, col = "grey85", border = "white", main = "Null-space coordinate", xlab = "n1' beta")
  curve(dnorm(x, 0, sqrt(tau2)), add = TRUE, lwd = 2, col = cols[2]); legend("topright", "exact N(0, tau^2)", lwd = 2, col = cols[2], bty = "n", cex = .8)
}), 10, 3.5)
save_plot(out, "fig_ks_decay", quote({
  par(mfrow = c(1, 2), mar = c(4, 4, 2, 1)); rc <- c("black", "#1b9e77", "#d95f02")
  for (nm in c("PCG", "KK")) { K <- if (nm == "PCG") ksP else ksK
    matplot(1:J, t(K), type = "b", pch = 16, lty = 1, col = rc, log = "y", ylim = c(0.02, 1), xlab = "iteration j",
            ylab = "KS distance to stationarity", main = nm); abline(h = crit, lty = 3)
    legend("topright", paste0("r0 = ", rad), col = rc, lty = 1, pch = 16, bty = "n", cex = .8) }   # legend on both panels
}), 9, 3.8)
save_plot(out, "fig_ess", quote({
  par(mar = c(4, 4, 1, 1)); r <- res[["0.5"]]
  plot(r$essK, r$essP, pch = 16, cex = .6, xlab = "ESS, KK", ylab = "ESS, PCG", log = "xy"); abline(0, 1, lty = 3)
}), 4.5, 4)
cat("\nAll outputs written to", out, "\n"); sink()
