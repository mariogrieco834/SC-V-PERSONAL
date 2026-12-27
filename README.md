# Cross-validation for smoothing splines with temporally dependent errors

MATH 517 Statistical Computation and Visualisation, EPFL, Project 3.
Matteo Barbone, Niccolò Delussu, Mario Grieco.

With serially correlated errors, standard cross-validation chooses a smoothing parameter that is far too small. This repository contains the simulation study that compares three remedies on the same data sets:

- **Block CV**: contiguous folds of `b` points, `b` in {10, 20, 40, 80, 100};
- **Buffered CV**: 10 blocks of 40 points, with `h` more points removed on each side of the predicted block, `h` in {2, 6, 12, 24, 40} (`h = 0` is Block CV with `b = 40`);
- **Neighbourhood CV (NCV)** (Wood, 2024): each point is predicted from a fit that omits it and its `h` neighbours on each side, `h` in {1, 2, 6, 12, 24, 40}, plus **NCV-auto**, which chooses `h` from the residuals.

GCV is the benchmark, LOOCV is a further baseline, and the oracle smoothing parameter (minimum integrated squared error) is the reference.

## Repository structure

| Path | Content |
|---|---|
| `scripts/main.R` | Data generation, cross-validation schemes, Monte Carlo study, summaries; entry point |
| `scripts/local_minima.R` | Post-processing: selections far from the global minimum of the criterion, boundary effect in NCV |
| `R/config.R` | Simulation settings, error processes, target functions, method names |
| `R/figures.R` | Figures of the report |
| `R/tables.R` | LaTeX tables of the report |
| `results/` | Summary CSV files and LaTeX tables |
| `figs/` | Figures (PDF and PNG) |

## Requirements

- R ≥ 4.3 with the packages `mgcv` and `ggplot2` (`parallel` ships with R):
  ```r
  install.packages(c("mgcv", "ggplot2"))
  ```
- A graphics device with Cairo support, used for the PDF figures (`capabilities("cairo")` must be `TRUE`).

The reported results were obtained with R 4.3.2 and `mgcv` 1.9-0.

**Note on `mgcv` versions.** The fields of the `nei` argument are called `k, m, i, mi` up to `mgcv` 1.9-1 and `a, ma, d, md` in later versions. With the wrong names `gam()` gives no error: it ignores the neighbourhoods and falls back to LOOCV. `fit_gam()` therefore passes both sets of names. As a quick check, the NCV and Block rows of `summary_main.csv` must differ from the LOOCV rows.

## How to run

From the repository root:

```bash
Rscript scripts/main.R
```

Use `Rscript` rather than `source()`: the study only starts when the script is run directly. Two flags at the end of `scripts/main.R` select what is run:

| Flag | What it does | Time |
|---|---|---|
| `RUN_MAIN` | Monte Carlo study: 9 error processes × 2 functions × 200 replicates, 19 methods on the same data | about 35 min on 15 cores |
| `RUN_REPORT` | Summary CSV files, LaTeX tables and figures, from the files in `results/sim/` | much shorter |

`RUN_MAIN` saves one file per function and error process in `results/sim/` and skips those that already exist, so an interrupted run can be restarted. With all 18 files in place, the command only rebuilds summaries, tables and figures. Delete `results/sim/` after changing the simulation code. The number of cores is set in `CFG$n_cores` (default: all but one).

The table on local minima and the boundary diagnosis are produced from `results/raw_main.csv` with `Rscript scripts/local_minima.R` (about 10 min on one core).

## Outputs

| File | Content | In Git |
|---|---|---|
| `results/sim/main_<function>_<process>.rds` | One row per replicate and method (18 files) | no |
| `results/raw_main.csv` | The same rows in a single file (68,400 rows) | no |
| `results/summary_main.csv` | Averages per function, error process and method | yes |
| `results/best_of_family.csv` | Best Block, Buffered and NCV member per setting (lowest mean ISE / oracle ISE) | yes |
| `results/local_minima.csv` | Percentage of non-global selections and mean ISE with mgcv and global minima, by function and method | yes |
| `results/local_minima_raw.csv` | The same information for each data set and method | no |
| `results/boundary_effect.csv` | Contribution of the boundary points to the NCV criterion | yes |
| `results/tables/*.tex` | LaTeX tables | yes |
| `figs/*.pdf`, `figs/*.png` | Figures | yes |

Rebuilding the figures requires `results/sim/`, which is excluded by `.gitignore`: copy it from a machine where the study was run, or run the study again.

| Figure | Content |
|---|---|
| `fig02_example` | Fitted curves on a typical replicate, GCV against NCV |
| `fig03_lambda` | Selected λ relative to the oracle λ |
| `fig06_tradeoff` | ISE relative to the oracle against the number of omitted points |
| `fig08_lambda_gap` | Selected λ relative to the oracle against the number of omitted points |
| `fig09_criteria` | Exact criteria on a single replicate (m1, AR(1) with φ = 0.85, replicate 12), with a local minimum |
| `fig10_coverage` | Pointwise coverage of 95% intervals |
| `fig12_ise_oracle` | ISE relative to the oracle, best member of each family |

## Design in brief

- Model `y_i = m(x_i) + e_i`, `x_i = (i - 1) / (n - 1)`, `n = 400`; penalised cubic regression spline `s(x, k = 40, bs = "cr")`.
- Functions: `m1(x) = 2.5 sin(4πx) exp(-2x)`, `m2(x) = sin(2πx) + 1.5 exp(-100 (x - 0.6)^2)`.
- Errors: i.i.d.; AR(1) with φ in {0.3, 0.6, 0.85, -0.5}; MA(1) with θ = 0.8; MA(6) with θ = (0.8, 0.65, 0.5, 0.35, 0.2, 0.1); AR(2) with φ = (0.5, 0.3); ARMA(1,1) with φ = 0.6, θ = 0.4. The marginal standard deviation is 0.6 in every case.
- Replicate `b` uses seed `b`, and the same innovations are shared by all processes, functions and methods, so all comparisons are paired.
- Performance: integrated squared error relative to the oracle and to GCV, log10 ratio of the selected λ to the oracle λ, effective degrees of freedom and pointwise coverage of nominal 95% intervals.

## References

- Arlot, S. and Celisse, A. (2010). A survey of cross-validation procedures for model selection. *Statistics Surveys*, 4, 40–79.
- Chu, C.-K. and Marron, J. S. (1991). Comparison of two bandwidth selectors with dependent errors. *The Annals of Statistics*, 19(4), 1906–1918.
- Roberts, D. R. et al. (2017). Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*, 40(8), 913–929.
- Wood, S. N. (2024). On neighbourhood cross validation. arXiv:2404.16490.
