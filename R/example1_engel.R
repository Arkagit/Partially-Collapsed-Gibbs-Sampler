## =============================================================================
## Example 1 -- Engel food-expenditure data (real data, k = 2, n = 235)
## Source: Engel (1857); Koenker & Bassett (1982, Econometrica 50:43-61);
##         Koenker (2005, Quantile Regression, CUP).  Data: engel in R pkg 'quantreg'
##         (235 Belgian working-class households: annual income, food expenditure).
## Purpose: (i) PCG samples the right posterior (checked against an independent
##          random-walk Metropolis run on the closed-form marginal posterior),
##          (ii) empirical counterparts of uniform ergodicity:
##              - split-Rhat ~ 1 with NO burn-in from chains started 10^5 away,
##              - KS distance to stationarity is flat across starting radii,
##              - K(beta',.) approaches the prior N(b0,B0) as |beta'| grows.
## Run:  Rscript example1_engel.R      (from the R/ directory)
## =============================================================================
suppressMessages(library(quantreg))
source("pcg_core.R")
out <- setup_example("example1_engel")
sink(file.path(out, "console_output.txt"), split = TRUE)
set.seed(20241)
cat("Example 1: Engel data  --", format(Sys.time()), "\n\n")

## ---- data & prior -----------------------------------------------------------
data(engel)
y <- engel$foodexp / 1000; x <- engel$income / 1000        # thousands of Belgian francs
X <- cbind(Intercept = 1, income = x)
b0 <- c(0, 0); B0 <- diag(100, 2); c0 <- 2; d0 <- 0.1
taus <- c(0.1, 0.5, 0.9); n_iter <- 20000; burn <- 500

cat("--- Verification of the conditional laws used by the samplers ---\n")
print(verify_conditionals()); print(verify_AL_mixture())

## ---- (i) posterior summaries and cross-validation of the target -------------
summ <- list(); fits <- list()
for (p in taus) {
  ctx <- make_ctx(y, X, p, b0, B0, c0, d0)
  t_pcg <- system.time(Bp <- pcg_sampler(ctx, n_iter))[3]
  t_kk  <- system.time(Bk <- kk_sampler(ctx, n_iter))[3]
  rq_hat <- coef(rq(y ~ x, tau = p))
  pc <- cov(Bp[-(1:burn), ]) * 2.38^2 / 2
  Br <- rwm_reference(ctx, 2e5, rq_hat, pc)
  cat(sprintf("\np = %.1f : PCG %.1fs, KK %.1fs, RWM acceptance %.2f\n", p, t_pcg, t_kk, attr(Br, "accept")))
  Bp <- Bp[-(1:burn), ]; Bk <- Bk[-(1:burn), ]; Br <- Br[-(1:20000), ]
  for (j in 1:2) summ[[length(summ) + 1]] <- data.frame(
    tau = p, coef = colnames(X)[j], rq = unname(rq_hat[j]),
    PCG_mean = mean(Bp[, j]), PCG_sd = sd(Bp[, j]),
    PCG_q025 = quantile(Bp[, j], .025), PCG_q975 = quantile(Bp[, j], .975),
    KK_mean = mean(Bk[, j]), RWM_mean = mean(Br[, j]),
    ESS_PCG = ess_ips(Bp[, j]), ESS_KK = ess_ips(Bk[, j]), ESS_RWM = ess_ips(Br[, j]),
    lag1_PCG = acf(Bp[, j], plot = FALSE)$acf[2], lag1_KK = acf(Bk[, j], plot = FALSE)$acf[2],
    row.names = NULL)
  fits[[as.character(p)]] <- list(pcg = Bp, kk = Bk, rwm = Br, rq = rq_hat)
}
summ <- do.call(rbind, summ); rownames(summ) <- NULL
write.csv(summ, file.path(out, "posterior_summary.csv"), row.names = FALSE)
cat("\n--- Posterior summaries (income in 1000 BF, food in 1000 BF) ---\n")
print(format(summ, digits = 3), row.names = FALSE)

## ---- (ii-a) no-burn-in split R-hat from dispersed starts --------------------
ctx5 <- make_ctx(y, X, 0.5, b0, B0, c0, d0)
radii_rhat <- c(0, 1e1, 1e3, 1e5); Nch <- 2000
chs_pcg <- chs_kk <- array(NA_real_, c(Nch, 4, 2))
dirs <- c(1, -1) / sqrt(2)
for (c in 1:4) {
  b <- radii_rhat[c] * dirs
  chs_pcg[, c, ] <- pcg_sampler(ctx5, Nch, b)
  chs_kk[, c, ]  <- kk_sampler(ctx5, Nch, b)
}
rhat_tab <- data.frame(coef = colnames(X),
   Rhat_PCG_noburnin = c(split_rhat(chs_pcg[, , 1]), split_rhat(chs_pcg[, , 2])),
   Rhat_KK_noburnin  = c(split_rhat(chs_kk[, , 1]),  split_rhat(chs_kk[, , 2])))
cat("\n--- Split R-hat, 4 chains started at radii {0,1e1,1e3,1e5}, NO burn-in (p=0.5) ---\n")
print(rhat_tab, digits = 4); write.csv(rhat_tab, file.path(out, "rhat_noburnin.csv"), row.names = FALSE)

## ---- (ii-b) KS distance to stationarity versus iteration and start radius ---
radii <- c(0, 1e1, 1e2, 1e3, 1e5); M <- 1000; J <- 30
ref <- fits[["0.5"]]$pcg[, 2]                              # reference: slope draws (p=0.5)
crit <- 1.36 * sqrt((M + length(ref)) / (M * length(ref))) # 5% KS noise level
ks_pcg <- dispersed_study(ctx5, "pcg", radii, M, J, coord = 2, ref = ref)
ks_kk  <- dispersed_study(ctx5, "kk",  radii, M, J, coord = 2, ref = ref)
cat(sprintf("\n--- KS distance of slope coordinate, M=%d chains, 5%% noise level = %.3f ---\n", M, crit))
cat("PCG:\n"); print(round(ks_pcg, 3)); cat("KK:\n"); print(round(ks_kk, 3))
cat("Envelope decay factor per iteration (max over radii):  PCG", round(envelope_rate(ks_pcg, crit)[1], 3),
    "  KK", round(envelope_rate(ks_kk, crit)[1], 3), "\n")
write.csv(ks_pcg, file.path(out, "ks_dispersed_pcg.csv")); write.csv(ks_kk, file.path(out, "ks_dispersed_kk.csv"))

## ---- (ii-c) one-step kernel at large radius approaches the prior ------------
os <- one_step_vs_prior(ctx5, 10^(0:6), M = 4000, coord = 1)
cat("\n--- One-step law of the intercept started at radius r vs prior N(b0,B0) ---\n"); print(os, digits = 3)
write.csv(os, file.path(out, "one_step_vs_prior.csv"), row.names = FALSE)

## ---- plots ----------------------------------------------------------------
cols <- c("#1b9e77", "#d95f02", "#7570b3")
save_plot(out, "fig_fit", quote({
  par(mar = c(4, 4, 1, 1))
  plot(engel$income, engel$foodexp, pch = 16, cex = .5, col = "grey55", xlab = "Household income (BF)",
       ylab = "Food expenditure (BF)")
  xs <- seq(min(x), max(x), length.out = 100)
  for (i in seq_along(taus)) { f <- fits[[as.character(taus[i])]]
    lines(xs * 1000, 1000 * (colMeans(f$pcg)[1] + colMeans(f$pcg)[2] * xs), col = cols[i], lwd = 2)
    lines(xs * 1000, 1000 * (f$rq[1] + f$rq[2] * xs), col = cols[i], lty = 2, lwd = 1.5) }
  legend("topleft", c(paste0("p = ", taus), "PCG posterior mean", "rq (frequentist)"),
         col = c(cols, 1, 1), lty = c(1, 1, 1, 1, 2), lwd = 2, bty = "n", cex = .8)
}), 6.5, 4.5)
save_plot(out, "fig_density_check", quote({
  par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
  for (i in 1:3) { f <- fits[[as.character(taus[i])]]
    plot(density(f$rwm[, 2], adjust = 1.2), lwd = 3, col = "grey70", main = paste("p =", taus[i]),
         xlab = "income slope")
    lines(density(f$pcg[, 2], adjust = 1.2), col = cols[1], lwd = 2, lty = 2)
    lines(density(f$kk[, 2], adjust = 1.2), col = cols[2], lwd = 2, lty = 3)
    if (i == 1) legend("topright", c("RWM (exact target)", "PCG", "KK"), lwd = c(3, 2, 2),
                       col = c("grey70", cols[1:2]), lty = 1:3, bty = "n", cex = .8) }
}), 10, 3.3)
save_plot(out, "fig_trace_acf", quote({
  par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
  tp <- chs_pcg[1:60, 4, 2]; tk <- chs_kk[1:60, 4, 2]
  plot(tk, type = "b", pch = 16, cex = .5, col = cols[2], xlab = "iteration", ylab = "income slope",
       main = "Start at radius 1e5", ylim = range(c(tp, tk)))
  lines(tp, type = "b", pch = 16, cex = .5, col = cols[1]); legend("topright", c("PCG", "KK"), col = cols[1:2], lty = 1, bty = "n")
  fa <- acf(fits[["0.5"]]$pcg[, 2], 30, plot = FALSE)$acf; fk <- acf(fits[["0.5"]]$kk[, 2], 30, plot = FALSE)$acf
  plot(0:30, fa, type = "h", lwd = 3, col = cols[1], xlab = "lag", ylab = "ACF", main = "Slope, p=0.5")
  lines(0:30 + .25, fk, type = "h", lwd = 3, col = cols[2])
  fa <- acf(fits[["0.9"]]$pcg[, 2], 30, plot = FALSE)$acf; fk <- acf(fits[["0.9"]]$kk[, 2], 30, plot = FALSE)$acf
  plot(0:30, fa, type = "h", lwd = 3, col = cols[1], xlab = "lag", ylab = "ACF", main = "Slope, p=0.9")
  lines(0:30 + .25, fk, type = "h", lwd = 3, col = cols[2])
}), 10, 3.3)
save_plot(out, "fig_ks_decay", quote({
  par(mfrow = c(1, 2), mar = c(4, 4, 2, 1)); rc <- c("black", "#1b9e77", "#7570b3", "#d95f02", "#e7298a")
  for (nm in c("PCG", "KK")) { K <- if (nm == "PCG") ks_pcg else ks_kk
    matplot(1:J, t(K), type = "b", pch = 16, lty = 1, log = "y", col = rc, ylim = c(0.01, 1),
            xlab = "iteration j", ylab = "KS distance to stationarity", main = nm)
    abline(h = crit, lty = 3); if (nm == "PCG") legend("topright", paste0("r0 = ", c(0, 1e1, 1e2, 1e3, 1e5)),
                                                      col = rc, lty = 1, pch = 16, bty = "n", cex = .8) }
}), 9, 3.8)
save_plot(out, "fig_one_step_prior", quote({
  par(mar = c(4, 4, 1, 1))
  plot(os$radius, os$KS_to_prior, log = "xy", type = "b", pch = 16, xlab = "starting radius |beta'|",
       ylab = "KS( one-step law , prior )"); abline(h = 1.36 * sqrt(2 / 4000), lty = 3)
}), 5, 3.8)
cat("\nAll outputs written to", out, "\n"); sink()
