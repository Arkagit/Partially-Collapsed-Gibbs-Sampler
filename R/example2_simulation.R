## =============================================================================
## Example 2 -- Heteroscedastic heavy-tailed simulation with KNOWN quantile
##              coefficients (k = 3, n = 200).
## Design (in the spirit of the simulation studies of Yu & Moyeed 2001, Stat. Probab.
## Lett. 54:437-447 and Kozumi & Kobayashi 2011, J. Stat. Comput. Simul. 81:1565-1578):
##     y_i = 1 + 2 x1_i + 0.5 x2_i + (1 + 1.5 x1_i) * eps_i,  eps_i ~ t_3,
##     x1 ~ U(0,1), x2 ~ N(0,1)
##   =>  Q_p(y|x) = beta0(p) + beta1(p) x1 + beta2(p) x2,
##       beta0(p) = 1 + qt(p,3),  beta1(p) = 2 + 1.5 qt(p,3),  beta2(p) = 0.5.
## The asymmetric-Laplace likelihood is a *misspecified working model* here; the
## posterior still concentrates near the true quantile (Sriram, Ramamoorthi &
## Ghosh 2013, Bayesian Analysis 8:479-504).  The ergodicity theorem does not depend
## on the working likelihood being correct.
## Study blocks: (A) accuracy vs truth and vs RWM, (B) efficiency over p in
## [0.05, 0.95], (C) replication: no-burn-in R-hat from dispersed starts over 50
## independent data sets, (D) KS decay at an extreme quantile (p = 0.95).
## Run:  Rscript example2_simulation.R
## =============================================================================
suppressMessages(library(quantreg))
source("pcg_core.R")
out <- setup_example("example2_simulation")
sink(file.path(out, "console_output.txt"), split = TRUE)
set.seed(20242); cat("Example 2: simulation --", format(Sys.time()), "\n\n")

gen_data <- function(n) {
  x1 <- runif(n); x2 <- rnorm(n)
  y <- 1 + 2 * x1 + 0.5 * x2 + (1 + 1.5 * x1) * rt(n, 3)
  list(y = y, X = cbind(Intercept = 1, x1 = x1, x2 = x2))
}
true_beta <- function(p) c(1 + qt(p, 3), 2 + 1.5 * qt(p, 3), 0.5)
b0 <- rep(0, 3); B0 <- diag(100, 3); c0 <- 2; d0 <- 1
D <- gen_data(200)

## ---- (A) accuracy -----------------------------------------------------------
cat("--- (A) Posterior means vs truth and vs RWM on closed-form posterior ---\n")
tabA <- list(); n_iter <- 20000; burn <- 1000
for (p in c(0.1, 0.5, 0.9)) {
  ctx <- make_ctx(D$y, D$X, p, b0, B0, c0, d0)
  Bp <- pcg_sampler(ctx, n_iter)[-(1:burn), ]; Bk <- kk_sampler(ctx, n_iter)[-(1:burn), ]
  rq_hat <- coef(rq(D$y ~ D$X[, -1], tau = p))
  Br <- rwm_reference(ctx, 3e5, rq_hat, cov(Bp) * 2.38^2 / 3)[-(1:30000), ]
  for (j in 1:3) tabA[[length(tabA) + 1]] <- data.frame(tau = p, coef = colnames(D$X)[j],
    truth = true_beta(p)[j], rq = unname(rq_hat[j]), PCG_mean = mean(Bp[, j]), PCG_sd = sd(Bp[, j]),
    KK_mean = mean(Bk[, j]), RWM_mean = mean(Br[, j]),
    PCG_minus_RWM_in_MCSE = (mean(Bp[, j]) - mean(Br[, j])) /
      sqrt(var(Bp[, j]) / ess_ips(Bp[, j]) + var(Br[, j]) / ess_ips(Br[, j])), row.names = NULL)
}
tabA <- do.call(rbind, tabA); print(format(tabA, digits = 3), row.names = FALSE)
write.csv(tabA, file.path(out, "accuracy_table.csv"), row.names = FALSE)

## ---- (B) efficiency across quantile levels -----------------------------------
cat("\n--- (B) Efficiency across p: min-ESS per 1000 iterations, lag-1 autocorrelation ---\n")
ps <- c(0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95); tabB <- list(); nB <- 10000
for (p in ps) {
  ctx <- make_ctx(D$y, D$X, p, b0, B0, c0, d0)
  Bp <- pcg_sampler(ctx, nB)[-(1:500), ]; Bk <- kk_sampler(ctx, nB)[-(1:500), ]
  e <- function(B) apply(B, 2, ess_ips); l1 <- function(B) max(apply(B, 2, function(z) acf(z, plot = FALSE)$acf[2]))
  tabB[[length(tabB) + 1]] <- data.frame(tau = p,
    minESS_per1000_PCG = 1000 * min(e(Bp)) / nrow(Bp), minESS_per1000_KK = 1000 * min(e(Bk)) / nrow(Bk),
    maxLag1_PCG = l1(Bp), maxLag1_KK = l1(Bk))
}
tabB <- do.call(rbind, tabB); print(format(tabB, digits = 3), row.names = FALSE)
write.csv(tabB, file.path(out, "efficiency_vs_p.csv"), row.names = FALSE)

## ---- (C) replication over data sets -----------------------------------------
cat("\n--- (C) 50 replicated data sets, p = 0.5, 4 chains from radii {0,1e2,1e4,1e6}, 1000 iterations, NO burn-in ---\n")
R <- 50; radii <- c(0, 1e2, 1e4, 1e6); rh <- matrix(NA_real_, R, 2, dimnames = list(NULL, c("PCG", "KK")))
for (r in 1:R) {
  Dr <- gen_data(200); ctx <- make_ctx(Dr$y, Dr$X, 0.5, b0, B0, c0, d0)
  ch <- lapply(c("pcg", "kk"), function(s) sapply(radii, function(rad) {
    u <- rnorm(3); u <- u / sqrt(sum(u^2)); b <- rad * u
    if (s == "pcg") pcg_sampler(ctx, 1000, b) else kk_sampler(ctx, 1000, b)
  }, simplify = "array"))                                 # 1000 x 3 x 4
  rh[r, ] <- sapply(ch, function(a) max(sapply(1:3, function(j) split_rhat(a[, j, ]))))
}
cat("Summary of max-over-coefficients split R-hat:\n"); print(apply(rh, 2, summary), digits = 4)
cat(sprintf("Fraction of data sets with R-hat < 1.01 :  PCG %.2f   KK %.2f\n", mean(rh[, 1] < 1.01), mean(rh[, 2] < 1.01)))
write.csv(rh, file.path(out, "rhat_replications.csv"), row.names = FALSE)

## ---- (D) KS decay at an extreme quantile ------------------------------------
cat("\n--- (D) KS decay at p = 0.95 (coefficient beta1), start radii 0,1e2,1e4 ---\n")
ctx95 <- make_ctx(D$y, D$X, 0.95, b0, B0, c0, d0)
ref <- pcg_sampler(ctx95, 30000)[-(1:1000), 2]
Mc <- 800; Jc <- 40; rad <- c(0, 1e2, 1e4)
crit <- 1.36 * sqrt((Mc + length(ref)) / (Mc * length(ref)))
ksP <- dispersed_study(ctx95, "pcg", rad, Mc, Jc, 2, ref); ksK <- dispersed_study(ctx95, "kk", rad, Mc, Jc, 2, ref)
cat(sprintf("5%% KS noise level = %.3f\nPCG (iterations 1,5,10,20,30,40):\n", crit)); print(round(ksP[, c(1, 5, 10, 20, 30, 40)], 3))
cat("KK:\n"); print(round(ksK[, c(1, 5, 10, 20, 30, 40)], 3))
cat("Envelope decay factor per iteration (max over radii):  PCG", round(envelope_rate(ksP, crit)[1], 3),
    "  KK", round(envelope_rate(ksK, crit)[1], 3), "\n")
write.csv(ksP, file.path(out, "ks_p095_pcg.csv")); write.csv(ksK, file.path(out, "ks_p095_kk.csv"))

## ---- plots ----------------------------------------------------------------
cols <- c("#1b9e77", "#d95f02", "#7570b3")
save_plot(out, "fig_accuracy", quote({
  par(mfrow = c(1, 3), mar = c(4, 4, 2, 1)); pp <- c(0.1, 0.5, 0.9)
  for (j in 1:3) { sub <- tabA[tabA$coef == colnames(D$X)[j], ]
    plot(sub$truth, sub$PCG_mean, pch = 16, col = cols[1], xlab = "true beta(p)", ylab = "estimate",
         main = colnames(D$X)[j], xlim = range(sub$truth, sub$PCG_mean) + c(-.3, .3), ylim = range(sub$truth, sub$PCG_mean, sub$rq) + c(-.3, .3))
    points(sub$truth, sub$rq, pch = 4, col = cols[2], lwd = 2); abline(0, 1, lty = 3)
    arrows(sub$truth, sub$PCG_mean - 1.96 * sub$PCG_sd, sub$truth, sub$PCG_mean + 1.96 * sub$PCG_sd, angle = 90, code = 3, length = .04, col = cols[1])
    if (j == 1) legend("topleft", c("PCG mean +/- 1.96 sd", "rq"), pch = c(16, 4), col = cols[1:2], bty = "n", cex = .8) }
}), 10, 3.4)
save_plot(out, "fig_efficiency", quote({
  par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
  matplot(tabB$tau, tabB[, 2:3], type = "b", pch = 16, lty = 1, col = cols[1:2], xlab = "quantile level p",
          ylab = "min ESS per 1000 iterations", main = "Efficiency"); legend("bottom", c("PCG", "KK"), col = cols[1:2], lty = 1, pch = 16, bty = "n")
  matplot(tabB$tau, tabB[, 4:5], type = "b", pch = 16, lty = 1, col = cols[1:2], xlab = "quantile level p",
          ylab = "max lag-1 autocorrelation", main = "Autocorrelation")
}), 9, 3.6)
save_plot(out, "fig_rhat_replications", quote({
  par(mar = c(4, 4, 1, 1)); boxplot(rh, ylab = "max split R-hat (no burn-in)", col = c(cols[1], cols[2]), outline = TRUE)
  abline(h = 1.01, lty = 3)
}), 4.5, 4)
save_plot(out, "fig_ks_p095", quote({
  par(mfrow = c(1, 2), mar = c(4, 4, 2, 1)); rc <- c("black", "#1b9e77", "#d95f02")
  for (nm in c("PCG", "KK")) { K <- if (nm == "PCG") ksP else ksK
    matplot(1:Jc, t(K), type = "b", pch = 16, lty = 1, col = rc, log = "y", ylim = c(0.01, 1), xlab = "iteration j",
            ylab = "KS distance to stationarity", main = nm); abline(h = crit, lty = 3)
    legend("bottomleft", paste0("r0 = ", rad), col = rc, lty = 1, pch = 16, bty = "n", cex = .8) }   # legend on both panels; bottom-left is clear of the curves
}), 9, 3.8)
cat("\nAll outputs written to", out, "\n"); sink()
