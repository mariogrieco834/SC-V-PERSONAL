# Cross-validation for smoothing splines with temporally dependent errors

MATH 517 Statistical Computation and Visualisation, EPFL, Project 3.
Matteo Barbone, Niccolò Delussu, Mario Grieco.

With serially correlated errors, standard cross-validation chooses a smoothing parameter that is far too small. This repository contains the simulation study that compares three remedies on the same data sets:

- **Block CV**: contiguous folds of `b` points, `b` in {10, 20, 40, 80, 100};
- **Buffered CV**: 10 blocks of 40 points, with `h` more points removed on each side of the predicted block, `h` in {0, 2, 6, 12, 24, 40};
- **Neighbourhood CV (NCV)** (Wood, 2024): each point is predicted from a fit that omits it and its `h` neighbours on each side, `h` in {1, 2, 6, 12, 24, 40}, plus **NCV-auto**, which chooses `h` from the residuals.

GCV is the benchmark, LOOCV and random 10-fold CV are further baselines, and the oracle smoothing parameter (minimum integrated squared error) is the reference.

## Requirements

- R ≥ 4.3 with the packages `mgcv`, `ggplot2` and `ggrepel` (`parallel` ships with R):
  ```r
  install.packages(c("mgcv", "ggplot2", "ggrepel"))
  ```
- A graphics device with Cairo support, used for the PDF figures (`capabilities("cairo")` must be `TRUE`; it is on the standard Windows, macOS and Linux builds).

The reported results were obtained with R 4.3.3 and `mgcv` 1.9-1. The fields of `mgcv`'s `nei` argument changed name between versions; the script detects the right names at start-up and stops if `mgcv` does not reproduce the exact NCV criterion, so it also runs on newer versions.

## How to run

From the repository root:

```bash
Rscript cv_dependent_study.R
```

or, in RStudio, set the working directory to the repository root and source the file. The parts of the study are switched on and off with the `RUN_*` flags at the end of the script (section 12):

| Flag | What it does | Time on 2 cores |
|---|---|---|
| `RUN_CHECKS` | Sanity checks (marginal variance and autocorrelation of the errors, data fingerprint, linear-smoother identity, equivalences between schemes, agreement with the exact criterion) | < 1 min |
| `RUN_MAIN` | Monte Carlo study: 9 error processes × 2 functions × 200 replicates, every method on the same data | about 2.5 h |
| `RUN_EXACT` | Exact criteria on a grid of λ: expected criteria (no Monte Carlo) and global minima for every simulated data set | about 15 min |
| `RUN_TIMING` | Computing time against n | a few minutes |
| `RUN_REPORT` | Summary CSV files, LaTeX tables and figures | a few minutes |

Every part saves its output and is skipped if the output already exists, so the run can be interrupted and restarted. Delete `results/` after changing the code. The number of cores is set in `CFG$n_cores` (default: all but one).

## Outputs

- `results/sim/`: one `.rds` file per function and error process (one row per replicate and method).
- `results/raw_main.csv`, `summary_main.csv`, `best_of_family.csv`: results per replicate, per setting and best member of each family.
- `results/theory_offsets.csv`, `local_minima.csv`, `local_minima_summary.csv`, `timing.csv`: exact computations and timing.
- `results/tables/*.tex`: tables included by the LaTeX report.
- `figs/*.pdf` and `figs/*.png`: figures of the report.

Outputs are not tracked by Git (see `.gitignore`); `results/exact.rds` alone is about 125 MB.

## Design in brief

- Model `y_i = m(x_i) + e_i`, `x_i = (i - 1) / (n - 1)`, `n = 400`; penalised cubic regression spline `s(x, k = 40, bs = "cr")`.
- Functions: `m1(x) = 2.5 sin(4πx) exp(-2x)`, `m2(x) = sin(2πx) + 1.5 exp(-100 (x - 0.6)^2)`.
- Errors: i.i.d.; AR(1) with φ in {0.3, 0.6, 0.85, -0.5}; MA(1) with θ = 0.8; MA(6) with θ = (0.8, 0.65, 0.5, 0.35, 0.2, 0.1); AR(2) with φ = (0.5, 0.3); ARMA(1,1) with φ = 0.6, θ = 0.4. The marginal standard deviation is 0.6 in every case.
- Replicate `b` uses seed `b`, and the same innovations are shared by all processes, functions and methods, so all comparisons are paired.
- Performance: integrated squared error relative to the oracle and to GCV, log10 ratio of the selected λ to the oracle λ, effective degrees of freedom, pointwise coverage of nominal 95% intervals and computing time.

## References

- Arlot, S. and Celisse, A. (2010). A survey of cross-validation procedures for model selection. *Statistics Surveys*, 4, 40–79.
- Chu, C.-K. and Marron, J. S. (1991). Comparison of two bandwidth selectors with dependent errors. *The Annals of Statistics*, 19(4), 1906–1918.
- Roberts, D. R. et al. (2017). Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*, 40(8), 913–929.
- Wood, S. N. (2024). On neighbourhood cross validation. arXiv:2404.16490.
