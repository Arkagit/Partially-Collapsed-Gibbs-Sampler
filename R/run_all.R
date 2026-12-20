## Runs the three examples in sequence (about 5 minutes in total on a laptop).
## Requires R >= 4.0 and the package 'quantreg' (examples 1 and 2 only).
## Usage:  cd R;  Rscript run_all.R
a <- commandArgs(trailingOnly = FALSE); f <- sub("--file=", "", a[grep("--file=", a)])
if (length(f)) setwd(dirname(normalizePath(f)))
for (s in c("example1_engel.R", "example2_simulation.R", "example3_highdim.R")) {
  cat("\n######## Running", s, "########\n"); system2("Rscript", s)
}
