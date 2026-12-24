## =============================================================================
## scripts/main.R
## MATH 517, Project 3: cross-validation for smoothing splines with temporally
## dependent errors. Joint study of Block CV, Buffered CV and Neighbourhood CV.
## Authors: Matteo Barbone, Niccolo Delussu, Mario Grieco
##
## Run from the project root:
##   Rscript scripts/main.R
## =============================================================================

library(mgcv)
library(parallel)

source("R/config.R")
source("R/figures.R")
source("R/tables.R")

## ---- 1. Data generation -----------------------------------------------------

## Rescaling factor so that Var(eps_t) = sigma_eps^2 for every ARMA scenario
sigma_eta <- function(ar, ma, sigma_eps) {
  if (length(ar) + length(ma) == 0) return(sigma_eps)
  psi <- ARMAtoMA(ar = ar, ma = ma, lag.max = 1000)
  sigma_eps / sqrt(1 + sum(psi^2))
}

## Construction of ARMA errors from white noise z
arma_filter <- function(z, ar, ma) {
  p <- length(ar); q <- length(ma)
  u <- z
  if (q > 0) {
    u[1:q] <- 0
    for (t in (q + 1):length(z)) u[t] <- z[t] + sum(ma * z[(t - 1):(t - q)])
  }
  if (p == 0) return(u)
  e <- numeric(length(z))
  for (t in seq_along(z)) {
    k <- min(p, t - 1)
    e[t] <- u[t] + if (k > 0) sum(ar[1:k] * e[(t - 1):(t - k)]) else 0
  }
  e
}

## Error generation with marginal sd correction and burn-in removal
gen_errors <- function(n, scen_id, z, sigma_eps = CFG$sigma_eps, burn = CFG$burn) {
  sc <- SCEN[[scen_id]]
  e  <- arma_filter(z, sc$ar, sc$ma) * sigma_eta(sc$ar, sc$ma, sigma_eps)
  e[(burn + 1):(burn + n)]
}

## Data generation (common random numbers across scenarios/functions for each b)
gen_data <- function(fun_id, scen_id, b, n = CFG$n) {
  set.seed(b)
  z <- rnorm(n + CFG$burn)
  x <- seq(0, 1, length.out = n)
  f <- FUNS[[fun_id]](x)
  data.frame(x = x, f = f, y = f + gen_errors(n, scen_id, z))
}

## ---- 2. Cross-validation schemes as neighbourhood structures ----------------

## Point-wise NCV: predict i from a fit without {i-h, ..., i+h}
## Directly from the mgcv NCV documentation (nei.cor)
nei_ncv <- function(n, h) {
  if (h == 0) return(NULL)
  nei <- list(md = 1:n, d = 1:n)
  nei$ma <- cumsum(c((h + 1):(2 * h + 1), rep(2 * h + 1, n - 2 * h - 2), (2 * h + 1):(h + 1)))
  a0 <- rep(0, 0)
  for (i in 1:h) a0 <- c(a0, 1:(h + i))
  a1 <- n - a0[length(a0):1] + 1
  nei$a <- c(a0, 1:(2 * h + 1) + rep(0:(n - 2 * h - 1), each = 2 * h + 1), a1)
  nei
}

## Contiguous blocks: predict block k from a fit without the block and h points on each side.
## h = 0 is Block CV with K folds; K = 10 and h > 0 is Buffered CV.
## Same implementation as make_nei_kfold in NCV documentation
nei_block <- function(n, K, h = 0) {
  folds <- cut(1:n, breaks = K, labels = FALSE)
  d_list <- vector("list", K)
  a_list <- vector("list", K)
  for (k in 1:K) {
    val_idx <- which(folds == k)
    drop_idx <- max(1, min(val_idx) - h):min(n, max(val_idx) + h)
    d_list[[k]] <- val_idx
    a_list[[k]] <- drop_idx
  }
  list(
    d  = unlist(d_list),
    md = cumsum(lengths(d_list)),
    a  = unlist(a_list),
    ma = cumsum(lengths(a_list))
  )
}

## Method table: name, family, parameter, mgcv method, neighbourhood structure
method_specs <- function(n) {
  sp <- list()
  add <- function(name, family, par, method, nei) {
    sp[[name]] <<- list(family = family, par = par, method = method, nei = nei)
  }
  add("GCV",   "GCV",   NA, "GCV.Cp", NULL)
  add("LOOCV", "LOOCV", 0,  "NCV",    NULL)
  for (K in CFG$block_K) add(paste0("BLK_K", K), "Block",    n / K, "NCV", nei_block(n, K, 0))
  for (h in CFG$buf_h)   add(paste0("BUF_h", h), "Buffered", h,     "NCV", nei_block(n, CFG$buf_K, h))
  for (h in CFG$ncv_h)   add(paste0("NCV_h", h), "NCV",      h,     "NCV", nei_ncv(n, h))
  sp
}

## ---- 3. Fitting, linear smoother and exact CV criterion ---------------------

fit_gam <- function(dat, method, nei = NULL, sp = NULL) {
  # mgcv <= 1.9-1 usa k, m, i, mi; le versioni successive a, ma, d, md
  if (!is.null(nei))
    nei <- c(nei, list(k = nei$a, m = nei$ma, i = nei$d, mi = nei$md))
  gam(y ~ s(x, k = CFG$k_basis, bs = "cr"), data = dat,
      method = method, sp = sp, nei = nei,
      control = gam.control(ncv.threads = 1))
}

get_matrices <- function(mod) {
  X <- predict(mod, type = "lpmatrix")
  S <- matrix(0, ncol(X), ncol(X))
  S[-1, -1] <- mod$smooth[[1]]$S[[1]]
  list(X = X, S = S, XtX = t(X) %*% X)
}

fhat_lambda <- function(P, y, lambda) {
  A <- P$XtX + lambda * P$S
  b <- t(P$X) %*% y
  beta <- solve(A, b)
  as.numeric(P$X %*% beta)
}

hat_matrix <- function(P, lambda) {
  A <- P$XtX + lambda * P$S
  P$X %*% solve(A, t(P$X))
}

se_standard <- function(P, y, lambda) {
  A_inv <- solve(P$XtX + lambda * P$S)
  fhat <- fhat_lambda(P, y, lambda)

  edf <- sum(diag(A_inv %*% P$XtX))
  sigma2 <- sum((y - fhat)^2) / (length(y) - edf)

  V <- sigma2 * A_inv
  se <- sqrt(diag(P$X %*% V %*% t(P$X)))
  list(fit = fhat, se = se, edf = edf)
}

oracle <- function(P, dat, rho_ref) {
  ise <- function(rho) {
    fhat <- fhat_lambda(P, dat$y, exp(rho))
    mean((fhat - dat$f)^2)
  }

  grid <- seq(rho_ref - 12, rho_ref + 12, by = 0.25)
  values <- sapply(grid, ise)
  best <- which.min(values)
  opt <- optimize(ise, c(grid[best] - 0.25, grid[best] + 0.25))

  list(lambda = exp(opt$minimum), ise = opt$objective)
}

## NCV-auto rule:
## Fit an AR(p) model (p <= 10 by AIC) to the pilot NCV residuals, compute its
## theoretical ACF, and pick the last lag before |ACF| drops below thr.
choose_h <- function(res, thr = CFG$auto_thr, hmax = CFG$auto_max) {
  fit <- ar(res, order.max = 10)
  if (fit$order == 0) return(0)

  rho <- ARMAacf(ar = fit$ar, lag.max = hmax + 1)[-1]
  for (h in 0:hmax) {
    if (abs(rho[h + 1]) < thr) return(h)
  }
  hmax
}

## Exact CV criteria without refitting (used by fig_criteria in R/figures.R)
G_matrix <- function(H, nei) {
  n <- nrow(H); IH <- diag(n) - H
  if (is.null(nei)) return(IH / (1 - diag(H)))
  sa <- c(1, head(nei$ma, -1) + 1); sd_ <- c(1, head(nei$md, -1) + 1)
  G <- matrix(0, length(nei$d), n); row <- 0
  for (k in seq_along(nei$ma)) {
    a <- nei$a[sa[k]:nei$ma[k]]; d <- nei$d[sd_[k]:nei$md[k]]
    Minv <- solve(IH[a, a, drop = FALSE])
    G[row + seq_along(d), ] <- Minv[match(d, a), , drop = FALSE] %*% IH[a, , drop = FALSE]
    row <- row + length(d)
  }
  G[order(nei$d), , drop = FALSE]
}

crit_exact <- function(P, y, nei, rho) {
  vapply(rho, function(r) {
    e <- G_matrix(hat_matrix(P, exp(r)), nei) %*% y
    mean(e^2)
  }, 0)
}

## ---- 4. Monte Carlo simulation ----------------------------------------------

one_rep <- function(fun_id, scen_id, b) {
  dat <- gen_data(fun_id, scen_id, b)
  n <- nrow(dat)
  specs <- method_specs(n)

  mods <- list()
  for (nm in names(specs)) {
    mods[[nm]] <- fit_gam(dat, specs[[nm]]$method, specs[[nm]]$nei)
  }

  # NCV-auto: two-step data-driven selection of h
  # Step 1: get in-sample residuals from pilot NCV fit (h = 12)
  # Step 2: estimate correlation range h_auto via AR(p) and refit NCV
  pilot <- mods[[paste0("NCV_h", CFG$auto_pilot)]]
  h_auto <- choose_h(dat$y - as.numeric(predict(pilot)))
  mods$NCV_auto <- fit_gam(dat, "NCV", nei_ncv(n, h_auto))
  specs$NCV_auto <- list(family = "NCV-auto", par = h_auto)

  P <- get_matrices(mods$GCV)
  orc <- oracle(P, dat, log(mods$GCV$sp[[1]]))

  coverage <- function(fhat, se) mean(abs(dat$f - fhat) <= 1.96 * se)

  res <- NULL
  for (nm in names(mods)) {
    mod <- mods[[nm]]
    lambda <- mod$sp[[1]]
    pred <- predict(mod, se.fit = TRUE)
    fhat <- as.numeric(pred$fit)

    se_own <- pred$se.fit
    se_std <- se_standard(P, dat$y, lambda)$se
    refit <- fit_gam(dat, "NCV", nei_ncv(n, CFG$se_h), sp = lambda)
    se_wood <- predict(refit, se.fit = TRUE)$se.fit

    res <- rbind(res, data.frame(
      fun = fun_id, scen = scen_id, rep = b, method = nm,
      family = specs[[nm]]$family, par = specs[[nm]]$par,
      lambda = lambda, edf = sum(mod$edf), ise = mean((fhat - dat$f)^2),
      cov_own = coverage(fhat, se_own),
      cov_std = coverage(fhat, se_std),
      cov_wood = coverage(fhat, se_wood),
      se_own = mean(se_own), se_std = mean(se_std), se_wood = mean(se_wood),
      lambda_or = orc$lambda, ise_or = orc$ise))
  }
  res
}

EXPORTS <- c("CFG", "SCEN", "FUNS", "sigma_eta", "arma_filter", "gen_errors", "gen_data",
             "nei_ncv", "nei_block", "method_specs", "fit_gam", "get_matrices",
             "fhat_lambda", "se_standard", "oracle", "choose_h", "one_rep")

run_study <- function(B = CFG$B, tag = "main", funs = names(FUNS), scens = names(SCEN)) {
  sim_dir <- file.path(CFG$out_dir, "sim")
  dir.create(sim_dir, recursive = TRUE, showWarnings = FALSE)

  cl <- makeCluster(CFG$n_cores)
  on.exit(stopCluster(cl))
  clusterEvalQ(cl, {
    Sys.setenv(OPENBLAS_NUM_THREADS = "1")
    library(mgcv)
  })
  clusterExport(cl, EXPORTS)

  for (fn in funs) {
    for (sc in scens) {
      out_file <- file.path(sim_dir, paste0(tag, "_", fn, "_", sc, ".rds"))
      if (file.exists(out_file)) next

      res <- parLapplyLB(cl, 1:B, one_rep, fun_id = fn, scen_id = sc)
      saveRDS(do.call(rbind, res), out_file)
      message(fn, "/", sc, " done")
    }
  }
  load_results(tag)
}

load_results <- function(tag = "main") {
  files <- list.files(file.path(CFG$out_dir, "sim"),
                      pattern = paste0("^", tag, "_.*\\.rds$"), full.names = TRUE)
  res <- do.call(rbind, lapply(files, readRDS))
  res <- res[res$method %in% METHOD_LEVELS, ]
  res$ise_ratio <- res$ise / res$ise_or
  res$dlog10 <- log10(res$lambda / res$lambda_or)
  res$method <- factor(res$method, levels = METHOD_LEVELS)
  res$scen <- factor(res$scen, levels = names(SCEN))
  res
}

## ---- 5. Summaries -----------------------------------------------------------

mcse <- function(v) sd(v) / sqrt(length(v))

## Paired percent change in ISE relative to GCV (arithmetic mean of paired % change
## and also paired log-ratio geometric % change for reference)
pct_change_vs_gcv <- function(ise_m, ise_g) {
  ratio <- mean(ise_m) / mean(ise_g)
  se_log <- sd(ise_m / mean(ise_m) - ise_g / mean(ise_g)) / sqrt(length(ise_m))
  c(
    chg = 100 * (ratio - 1),
    lo  = 100 * (ratio * exp(-1.96 * se_log) - 1),
    hi  = 100 * (ratio * exp( 1.96 * se_log) - 1),
    win = 100 * mean(ise_m < ise_g)
  )
}

summarise_results <- function(res) {
  out <- NULL
  for (fn in names(FUNS)) {
    for (sc in names(SCEN)) {
      d_all <- res[res$fun == fn & res$scen == sc, ]
      gcv <- d_all[d_all$method == "GCV", ]

      for (m in METHOD_LEVELS) {
        d <- d_all[d_all$method == m, ]
        if (nrow(d) == 0) next

        ise_gcv <- gcv$ise[match(d$rep, gcv$rep)]
        change <- pct_change_vs_gcv(d$ise, ise_gcv)

        auto <- m == "NCV_auto"
        par <- if (auto) NA else d$par[1]
        h_auto <- if (auto) median(d$par) else NA

        info <- data.frame(fun = fn, scen = sc, method = m, family = d$family[1],
                           par = par, R = nrow(d))
        ise <- data.frame(
          ratio_or_mean = mean(d$ise_ratio),
          ratio_or_mcse = mcse(d$ise_ratio),
          ratio_or_med  = median(d$ise_ratio),
          ratio_or_q25  = unname(quantile(d$ise_ratio, 0.25)),
          ratio_or_q75  = unname(quantile(d$ise_ratio, 0.75)),
          ratio_or_gm   = exp(mean(log(d$ise_ratio))),
          ise_mean      = mean(d$ise),
          ise_mcse      = mcse(d$ise),
          chg           = change[["chg"]],
          lo            = change[["lo"]],
          hi            = change[["hi"]],
          win           = change[["win"]]
        )
        lambda <- data.frame(
          dlog10      = mean(d$dlog10),
          dlog10_mcse = mcse(d$dlog10),
          dlog10_sd   = sd(d$dlog10),
          dlog10_med  = median(d$dlog10),
          dlog10_q25  = unname(quantile(d$dlog10, 0.25)),
          dlog10_q75  = unname(quantile(d$dlog10, 0.75)),
          edf         = mean(d$edf)
        )
        cover <- data.frame(
          cov_own  = mean(d$cov_own),
          cov_std  = mean(d$cov_std),
          cov_wood = mean(d$cov_wood),
          cov_mcse = max(mcse(d$cov_own), mcse(d$cov_wood)),
          se_own   = mean(d$se_own),
          se_std   = mean(d$se_std),
          se_wood  = mean(d$se_wood)
        )

        out <- rbind(out, cbind(info, ise, lambda, cover,
                                rmse = sqrt(mean(d$ise)), h_auto_med = h_auto))
      }
    }
  }
  out
}

## Best member of each family, ranked by arithmetic mean of ISE / ISE_oracle
best_of_family <- function(summ) {
  out <- NULL
  for (fn in names(FUNS)) {
    for (sc in names(SCEN)) {
      for (fam in c("Block", "Buffered", "NCV")) {
        d <- summ[summ$fun == fn & summ$scen == sc & summ$family == fam, ]
        out <- rbind(out, d[which.min(d$ratio_or_mean), ])
      }
    }
  }
  out
}

## ---- 6. Execution -----------------------------------------------------------

RUN_MAIN   <- TRUE      # ~40 min on 7 cores (B = 200, 9 scenarios x 2 functions)
RUN_REPORT <- TRUE      # summaries, CSVs, LaTeX tables and figures

if (sys.nframe() == 0L) {
  cat(sprintf("R %s, mgcv %s, cores: %d\n", getRversion(), packageVersion("mgcv"), CFG$n_cores))
  dir.create(CFG$out_dir, showWarnings = FALSE)

  if (RUN_MAIN) run_study(B = CFG$B, tag = "main")

  if (RUN_REPORT) {
    library(ggplot2)
    res  <- load_results("main")
    summ <- summarise_results(res)
    best <- best_of_family(summ)

    write.csv(res,  file.path(CFG$out_dir, "raw_main.csv"), row.names = FALSE)
    write.csv(summ, file.path(CFG$out_dir, "summary_main.csv"), row.names = FALSE)
    write.csv(best, file.path(CFG$out_dir, "best_of_family.csv"), row.names = FALSE)

    make_tables(summ, best)
    save_all_figures(res, summ, best)
  }
}
