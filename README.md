# Cross-validation for smoothing splines with dependent errors

MATH 517 Statistical Computation and Visualisation, EPFL, Project 3.
Matteo Barbone, Niccolò Delussu, Mario Grieco.

When the errors are positively correlated, standard cross-validation chooses a smoothing parameter that is too small. We compare by simulation three alternatives:

- Block CV: `b` consecutive points are left out together, `b` = 10, 20, 40, 80, 100.
- Buffered CV: 10 blocks of 40 points, and `h` more points are left out on each side, `h` = 2, 6, 12, 24, 40. With `h = 0` it is block CV with `b = 40`.
- Neighbourhood CV (NCV, Wood 2024): each point is predicted without its `h` neighbours on each side, `h` = 1, 2, 6, 12, 24, 40. The code also runs NCV-auto, where `h` is chosen from the residuals.

We also run GCV (our benchmark) and LOOCV. The reference is the oracle lambda, which minimises the ISE.

## Files

- `scripts/main.R`: simulation, summaries, tables and figures
- `scripts/local_minima.R`: local minima of the CV criteria and boundary effect in NCV
- `R/config.R`: parameters, error processes and true functions
- `R/figures.R`, `R/tables.R`: figures and LaTeX tables
- `results/`, `figs/`: output

## How to run

You need R (at least 4.3) with `mgcv` and `ggplot2`. We used R 4.3.2 and mgcv 1.9-0. From the main folder:

```bash
Rscript scripts/main.R
Rscript scripts/local_minima.R
```

The first script takes about 35 minutes on 15 cores, the second about 10 minutes. `main.R` has to be run with `Rscript`, because with `source()` it only loads the functions.

The simulation saves one file for each function and error process in `results/sim/` and skips the ones already there. So if these files exist, `main.R` only makes the tables and figures again. If you change the simulation, delete `results/sim/` first.

Be careful with the version of `mgcv`: the names inside the `nei` argument changed after 1.9-1. With the wrong names `gam()` gives no error and just does LOOCV. In `fit_gam()` we pass both sets of names.

## Simulation

- Model: `y_i = m(x_i) + e_i` with `n = 400` equally spaced points in [0, 1], fitted with `s(x, k = 40, bs = "cr")`.
- Functions: `m1(x) = 2.5 sin(4πx) exp(-2x)` and `m2(x) = sin(2πx) + 1.5 exp(-100 (x - 0.6)^2)`.
- Errors: i.i.d., AR(1) with φ = 0.3, 0.6, 0.85, -0.5, MA(1), MA(6), AR(2) and ARMA(1,1). The coefficients are in `R/config.R`. The standard deviation is always 0.6.
- 200 replicates. Replicate `b` uses seed `b`, so all the methods are compared on the same data.

## Results

- `raw_main.csv`: one row for each replicate and method (not in Git)
- `summary_main.csv`: means for each function, error process and method
- `best_of_family.csv`: best block, buffered and NCV in each setting
- `local_minima.csv`, `boundary_effect.csv`: output of `local_minima.R`
- `tables/`: LaTeX tables

| Figure | Content |
|---|---|
| `fig02_example` | GCV and NCV fits on three data sets |
| `fig03_lambda` | selected lambda / oracle lambda |
| `fig06_tradeoff` | ISE against the number of omitted points |
| `fig08_lambda_gap` | selected lambda against the number of omitted points |
| `fig09_criteria` | CV criteria on one data set, with a local minimum |
| `fig10_coverage` | coverage of the 95% intervals with two covariance estimators |
| `fig12_ise_oracle` | ISE / oracle ISE for the best of each family |

## References

- Arlot, S. and Celisse, A. (2010). A survey of cross-validation procedures for model selection. *Statistics Surveys*, 4, 40–79.
- Chu, C.-K. and Marron, J. S. (1991). Comparison of two bandwidth selectors with dependent errors. *The Annals of Statistics*, 19(4), 1906–1918.
- Roberts, D. R. et al. (2017). Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*, 40(8), 913–929.
- Wood, S. N. (2024). On neighbourhood cross validation. arXiv:2404.16490.
