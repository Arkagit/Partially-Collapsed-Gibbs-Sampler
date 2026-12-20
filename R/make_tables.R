## Builds the LaTeX table fragments (paper/tables/*.tex) from the CSV outputs of the examples,
## and copies the figures into paper/figures.  Run after run_all.R.
a <- commandArgs(trailingOnly = FALSE); f <- sub("--file=", "", a[grep("--file=", a)])
if (length(f)) setwd(dirname(normalizePath(f)))
res <- "../results"; tab <- "../paper/tables"; fig <- "../paper/figures"
dir.create(tab, FALSE, TRUE); dir.create(fig, FALSE, TRUE)
f3 <- function(x, d = 3) formatC(x, format = "f", digits = d)
wr <- function(name, header, rows, align) {
  tex <- c(sprintf("\\begin{tabular}{%s}", align), "\\toprule", header, "\\midrule", rows, "\\bottomrule", "\\end{tabular}")
  writeLines(tex, file.path(tab, name))
}
## Table 1: Engel
s <- read.csv(file.path(res, "example1_engel/posterior_summary.csv"))
rows <- sprintf("%.1f & %s & %s & %s (%s) & %s & %s & %s & %s & %s \\\\", s$tau,
  ifelse(s$coef == "Intercept", "$\\beta_0$", "$\\beta_1$"), f3(s$rq), f3(s$PCG_mean), f3(s$PCG_sd),
  f3(s$KK_mean), f3(s$RWM_mean), f3(s$lag1_PCG, 2), f3(s$ESS_PCG, 0), f3(s$ESS_KK, 0))
wr("tab_engel.tex", "$p$ & coef. & rq & PCG mean (sd) & KK mean & RWM mean & lag-1 (PCG) & ESS PCG & ESS KK \\\\", rows, "ccccccccc")
## Table 2: KS decay (Engel) at selected iterations
kp <- read.csv(file.path(res, "example1_engel/ks_dispersed_pcg.csv"), row.names = 1); kk <- read.csv(file.path(res, "example1_engel/ks_dispersed_kk.csv"), row.names = 1)
js <- c(5, 10, 15, 20, 30); rr <- c("0", "10", "100", "1000", "100000")
rows <- unlist(lapply(seq_along(rr), function(i) sprintf("$10^{%s}$ & %s & %s \\\\", ifelse(rr[i] == "0", "-\\infty", log10(as.numeric(rr[i]))),
  paste(f3(unlist(kp[i, js]), 2), collapse = " & "), paste(f3(unlist(kk[i, js]), 2), collapse = " & "))))
rows[1] <- sub("\\$10\\^\\{-\\\\infty\\}\\$", "$0$", rows[1])
rows <- sub("& ([0-9.]+) & ([0-9.]+) & ([0-9.]+) & ([0-9.]+) & ([0-9.]+) & ", "& \\1 & \\2 & \\3 & \\4 & \\5 & \\\\vline\\\\ ", rows)
wr("tab_ks_engel.tex", c("& \\multicolumn{5}{c}{PCG} & \\multicolumn{5}{c}{KK} \\\\ \\cmidrule(lr){2-6}\\cmidrule(lr){7-11}",
    paste("$\\|\\beta_0\\|$ &", paste0("$j{=}", js, "$", collapse = " & "), "&", paste0("$j{=}", js, "$", collapse = " & "), "\\\\")),
    gsub("\\\\vline\\\\ ", "", rows), "lcccccccccc")
## Table 3: simulation accuracy
s <- read.csv(file.path(res, "example2_simulation/accuracy_table.csv"))
rows <- sprintf("%.1f & %s & %s & %s & %s (%s) & %s & %s \\\\", s$tau, c("$\\beta_0$", "$\\beta_1$", "$\\beta_2$")[match(s$coef, c("Intercept", "x1", "x2"))],
  f3(s$truth, 2), f3(s$rq, 2), f3(s$PCG_mean, 2), f3(s$PCG_sd, 2), f3(s$RWM_mean, 2), f3(s$PCG_minus_RWM_in_MCSE, 2))
wr("tab_sim_accuracy.tex", "$p$ & coef. & truth & rq & PCG mean (sd) & RWM mean & $z$ (PCG$-$RWM) \\\\", rows, "ccccccc")
## Table 4: efficiency vs p
s <- read.csv(file.path(res, "example2_simulation/efficiency_vs_p.csv"))
rows <- sprintf("%.2f & %s & %s & %s & %s \\\\", s$tau, f3(s$minESS_per1000_PCG, 0), f3(s$minESS_per1000_KK, 0), f3(s$maxLag1_PCG, 2), f3(s$maxLag1_KK, 2))
wr("tab_sim_eff.tex", "$p$ & min-ESS/1000 PCG & min-ESS/1000 KK & max lag-1 PCG & max lag-1 KK \\\\", rows, "ccccc")
## copy figures
for (e in c("example1_engel", "example2_simulation", "example3_highdim"))
  for (g in list.files(file.path(res, e), pattern = "^fig_.*pdf$")) file.copy(file.path(res, e, g), file.path(fig, paste0(sub("example", "ex", substr(e, 1, 8)), "_", g)), overwrite = TRUE)
cat("tables and figures written\n")
