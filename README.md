# PCG sampler for Bayesian quantile regression: uniform ergodicity
- `paper/main.tex` (+ `main.pdf`): TMLR-style article (official `tmlr.sty`/`tmlr.bst` included), `references.bib`.
- `R/pcg_core.R`: samplers (PCG, KK), RWM reference, diagnostics. `R/example{1,2,3}_*.R`: one script per example.
- `R/run_all.R` (~5 min), then `R/make_tables.R` regenerates `paper/tables` and `paper/figures` from `results/`.
- Requires R >= 4.0 and package `quantreg` (examples 1-2). Compile paper: `cd paper; latexmk -pdf main.tex`.
