# MATH 517, Project 3: cross-validation for smoothing splines with dependent errors
# Matteo Barbone, Niccolo Delussu, Mario Grieco
# Run from the project root: Rscript scripts/main.R

library(mgcv)
library(parallel)

source("R/config.R")
source("R/figures.R")
source("R/tables.R")

# sd of the innovations such that the errors have sd 0.6
sigma_eta <- function(ar, ma) {
  if (length(ar) + length(ma) == 0) return(CFG$sigma_eps)
  psi <- ARMAtoMA(ar = ar, ma = ma, lag.max = 1000)
  CFG$sigma_eps / sqrt(1 + sum(psi^2))
}

# ARMA process from the white noise z
arma_filter <- function(z, ar, ma) {
  p <- length(ar)
  q <- length(ma)
  N <- length(z)

  # MA part
  u <- z
  if (q > 0) {
    u[1:q] <- 0
    for (t in (q + 1):N) u[t] <- z[t] + sum(ma * z[(t - 1):(t - q)])
  }
  if (p == 0) return(u)

  # AR part
  e <- u
  for (t in 2:N) {
    k <- min(p, t - 1)
    e[t] <- u[t] + sum(ar[1:k] * e[(t - 1):(t - k)])
  }
  e
}

# Replicate b always uses seed b, so all scenarios share the same noise
gen_data <- function(fn, sc, b) {
  n <- CFG$n
  ar <- SCEN[[sc]]$ar
  ma <- SCEN[[sc]]$ma
  set.seed(b)
  z <- rnorm(n + CFG$burn)
  e <- arma_filter(z, ar, ma) * sigma_eta(ar, ma)
  x <- seq(0, 1, length.out = n)
  f <- FUNS[[fn]](x)
  data.frame(x = x, f = f, y = f + e[-(1:CFG$burn)])
}

# NCV: point i is predicted without the points from i-h to i+h
# (from the example in the mgcv help page of NCV)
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

# Block CV with K blocks. With h > 0 also h points on each side of the block
# are left out (buffered CV)
nei_block <- function(n, K, h = 0) {
  b <- n / K
  a <- ma <- c()
  for (k in 1:K) {
    first <- (k - 1) * b + 1
    last <- k * b
    a <- c(a, max(1, first - h):min(n, last + h))
    ma <- c(ma, length(a))
  }
  list(d = 1:n, md = (1:K) * b, a = a, ma = ma)
}

# List of all the methods
method_specs <- function(n) {
  sp <- list()
  sp$GCV <- list(family = "GCV", par = NA, method = "GCV.Cp", nei = NULL)
  sp$LOOCV <- list(family = "LOOCV", par = 0, method = "NCV", nei = NULL)
  for (K in CFG$block_K) {
    sp[[paste0("BLK_K", K)]] <- list(family = "Block", par = n / K, method = "NCV",
                                     nei = nei_block(n, K))
  }
  for (h in CFG$buf_h) {
    sp[[paste0("BUF_h", h)]] <- list(family = "Buffered", par = h, method = "NCV",
                                     nei = nei_block(n, CFG$buf_K, h))
  }
  for (h in CFG$ncv_h) {
    sp[[paste0("NCV_h", h)]] <- list(family = "NCV", par = h, method = "NCV",
                                     nei = nei_ncv(n, h))
  }
  sp
}

fit_gam <- function(dat, method, nei = NULL, sp = NULL) {
  # the names in nei changed after mgcv 1.9-1 (k, m, i, mi became a, ma, d, md), so we pass both.
  # With the wrong names gam gives no error and just does LOOCV
  if (!is.null(nei)) {
    nei <- c(nei, list(k = nei$a, m = nei$ma, i = nei$d, mi = nei$md))
  }
  gam(y ~ s(x, k = CFG$k_basis, bs = "cr"), data = dat,
      method = method, sp = sp, nei = nei,
      control = gam.control(ncv.threads = 1))
}

# Matrices of the penalised regression: X, S (penalty) and X'X
get_matrices <- function(mod) {
  X <- predict(mod, type = "lpmatrix")
  S <- matrix(0, ncol(X), ncol(X))
  S[-1, -1] <- mod$smooth[[1]]$S[[1]]    # the intercept is not penalised
  list(X = X, S = S, XtX = t(X) %*% X)
}

fhat_lambda <- function(P, y, lambda) {
  beta <- solve(P$XtX + lambda * P$S, t(P$X) %*% y)
  as.numeric(P$X %*% beta)
}

hat_matrix <- function(P, lambda) {
  P$X %*% solve(P$XtX + lambda * P$S, t(P$X))
}

# Standard errors assuming independent errors
se_standard <- function(P, y, lambda) {
  A_inv <- solve(P$XtX + lambda * P$S)
  fhat <- fhat_lambda(P, y, lambda)
  edf <- sum(diag(A_inv %*% P$XtX))
  sigma2 <- sum((y - fhat)^2) / (length(y) - edf)
  sqrt(diag(P$X %*% (sigma2 * A_inv) %*% t(P$X)))
}

# lambda with the smallest ISE: grid search, then optimize
oracle <- function(P, dat, rho_ref) {
  ise <- function(rho) mean((fhat_lambda(P, dat$y, exp(rho)) - dat$f)^2)
  grid <- seq(rho_ref - 12, rho_ref + 12, by = 0.25)
  best <- grid[which.min(sapply(grid, ise))]
  opt <- optimize(ise, c(best - 0.25, best + 0.25))
  list(lambda = exp(opt$minimum), ise = opt$objective)
}

# NCV-auto: fit an AR model to the residuals and take the last lag before
# its ACF goes below the threshold
choose_h <- function(res) {
  fit <- ar(res, order.max = 10)
  if (fit$order == 0) return(0)
  rho <- ARMAacf(ar = fit$ar, lag.max = CFG$auto_max + 1)[-1]
  small <- which(abs(rho) < CFG$auto_thr)
  if (length(small) == 0) return(CFG$auto_max)
  min(small) - 1
}

# CV residuals are G %*% y, so the criterion can be computed without refitting
G_matrix <- function(H, nei) {
  n <- nrow(H)
  R <- diag(n) - H
  if (is.null(nei)) return(R / (1 - diag(H)))    # LOOCV

  # block k: predicts the points d and leaves out the points a
  first_a <- c(1, head(nei$ma, -1) + 1)
  first_d <- c(1, head(nei$md, -1) + 1)
  G <- matrix(0, n, n)
  for (k in 1:length(nei$ma)) {
    a <- nei$a[first_a[k]:nei$ma[k]]
    d <- nei$d[first_d[k]:nei$md[k]]
    R_inv <- solve(R[a, a, drop = FALSE])
    G[d, ] <- R_inv[match(d, a), , drop = FALSE] %*% R[a, , drop = FALSE]
  }
  G
}

crit_exact <- function(P, y, nei, rho) {
  sapply(rho, function(r) mean((G_matrix(hat_matrix(P, exp(r)), nei) %*% y)^2))
}

# One data set, all the methods
one_rep <- function(fn, sc, b) {
  dat <- gen_data(fn, sc, b)
  n <- CFG$n
  specs <- method_specs(n)

  mods <- list()
  for (m in names(specs)) {
    mods[[m]] <- fit_gam(dat, specs[[m]]$method, specs[[m]]$nei)
  }

  # NCV-auto, h from the residuals of the fit with h = 12
  pilot <- mods[[paste0("NCV_h", CFG$auto_pilot)]]
  h_auto <- choose_h(dat$y - as.numeric(predict(pilot)))
  mods$NCV_auto <- fit_gam(dat, "NCV", nei_ncv(n, h_auto))
  specs$NCV_auto <- list(family = "NCV-auto", par = h_auto)

  P <- get_matrices(mods$GCV)
  orc <- oracle(P, dat, log(mods$GCV$sp[[1]]))

  res <- NULL
  for (m in names(mods)) {
    lambda <- mods[[m]]$sp[[1]]
    pred <- predict(mods[[m]], se.fit = TRUE)
    err <- abs(as.numeric(pred$fit) - dat$f)

    # three standard errors: the ones of mgcv, independent errors, and the
    # covariance of Wood (2024) with h = 24 (same lambda)
    se_own <- pred$se.fit
    se_std <- se_standard(P, dat$y, lambda)
    refit <- fit_gam(dat, "NCV", nei_ncv(n, CFG$se_h), sp = lambda)
    se_wood <- predict(refit, se.fit = TRUE)$se.fit

    res <- rbind(res, data.frame(
      fun = fn, scen = sc, rep = b, method = m,
      family = specs[[m]]$family, par = specs[[m]]$par,
      lambda = lambda, edf = sum(mods[[m]]$edf), ise = mean(err^2),
      cov_own = mean(err <= 1.96 * se_own),
      cov_std = mean(err <= 1.96 * se_std),
      cov_wood = mean(err <= 1.96 * se_wood),
      se_own = mean(se_own), se_std = mean(se_std), se_wood = mean(se_wood),
      lambda_or = orc$lambda, ise_or = orc$ise))
  }
  res
}

# Runs all the scenarios in parallel, one file for each function and error process
run_study <- function() {
  sim_dir <- file.path(CFG$out_dir, "sim")
  dir.create(sim_dir, recursive = TRUE, showWarnings = FALSE)

  cl <- makeCluster(CFG$n_cores)
  clusterEvalQ(cl, library(mgcv))
  clusterExport(cl, c("CFG", "SCEN", "FUNS", "sigma_eta", "arma_filter", "gen_data",
                      "nei_ncv", "nei_block", "method_specs", "fit_gam", "get_matrices",
                      "fhat_lambda", "se_standard", "oracle", "choose_h", "one_rep"))

  for (fn in names(FUNS)) {
    for (sc in names(SCEN)) {
      out_file <- file.path(sim_dir, paste0("main_", fn, "_", sc, ".rds"))
      if (file.exists(out_file)) next    # already done
      res <- parLapplyLB(cl, 1:CFG$B, one_rep, fn = fn, sc = sc)
      saveRDS(do.call(rbind, res), out_file)
      cat(fn, sc, "done\n")
    }
  }
  stopCluster(cl)
}

load_results <- function() {
  files <- list.files(file.path(CFG$out_dir, "sim"), pattern = "^main_", full.names = TRUE)
  res <- do.call(rbind, lapply(files, readRDS))
  res <- res[res$method %in% METHOD_LEVELS, ]
  res$ise_ratio <- res$ise / res$ise_or
  res$dlog10 <- log10(res$lambda / res$lambda_or)
  res$method <- factor(res$method, levels = METHOD_LEVELS)
  res$scen <- factor(res$scen, levels = names(SCEN))
  res
}

mcse <- function(v) sd(v) / sqrt(length(v))

# Change in mean ISE with respect to GCV (%), with 95% interval (delta method on the log ratio,
# paired data), and percentage of replicates where the method beats GCV
pct_change_vs_gcv <- function(ise_m, ise_g) {
  ratio <- mean(ise_m) / mean(ise_g)
  se_log <- sd(ise_m / mean(ise_m) - ise_g / mean(ise_g)) / sqrt(length(ise_m))
  c(chg = 100 * (ratio - 1),
    lo = 100 * (ratio * exp(-1.96 * se_log) - 1),
    hi = 100 * (ratio * exp(1.96 * se_log) - 1),
    win = 100 * mean(ise_m < ise_g))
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
        change <- pct_change_vs_gcv(d$ise, gcv$ise[match(d$rep, gcv$rep)])
        q_ratio <- unname(quantile(d$ise_ratio, c(0.25, 0.5, 0.75)))
        q_lambda <- unname(quantile(d$dlog10, c(0.25, 0.5, 0.75)))
        auto <- m == "NCV_auto"    # here h changes with the replicate

        out <- rbind(out, data.frame(
          fun = fn, scen = sc, method = m, family = d$family[1],
          par = if (auto) NA else d$par[1], R = nrow(d),
          # ISE
          ratio_or_mean = mean(d$ise_ratio), ratio_or_mcse = mcse(d$ise_ratio),
          ratio_or_med = q_ratio[2], ratio_or_q25 = q_ratio[1], ratio_or_q75 = q_ratio[3],
          ratio_or_gm = exp(mean(log(d$ise_ratio))),
          ise_mean = mean(d$ise), ise_mcse = mcse(d$ise),
          chg = change[["chg"]], lo = change[["lo"]], hi = change[["hi"]], win = change[["win"]],
          # lambda
          dlog10 = mean(d$dlog10), dlog10_mcse = mcse(d$dlog10), dlog10_sd = sd(d$dlog10),
          dlog10_med = q_lambda[2], dlog10_q25 = q_lambda[1], dlog10_q75 = q_lambda[3],
          edf = mean(d$edf),
          # coverage and standard errors
          cov_own = mean(d$cov_own), cov_std = mean(d$cov_std), cov_wood = mean(d$cov_wood),
          cov_mcse = max(mcse(d$cov_own), mcse(d$cov_wood)),
          se_own = mean(d$se_own), se_std = mean(d$se_std), se_wood = mean(d$se_wood),
          rmse = sqrt(mean(d$ise)), h_auto_med = if (auto) median(d$par) else NA))
      }
    }
  }
  out
}

# Best parameter for each family (lowest mean ISE / oracle ISE)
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

RUN_MAIN   <- TRUE    # simulation, about 40 min on 7 cores
RUN_REPORT <- TRUE    # csv files, tables and figures

# only when run with Rscript, not with source()
if (sys.nframe() == 0) {
  cat(sprintf("R %s, mgcv %s, cores: %d\n", getRversion(), packageVersion("mgcv"), CFG$n_cores))
  dir.create(CFG$out_dir, showWarnings = FALSE)

  if (RUN_MAIN) run_study()

  if (RUN_REPORT) {
    res <- load_results()
    summ <- summarise_results(res)
    best <- best_of_family(summ)

    write.csv(res,  file.path(CFG$out_dir, "raw_main.csv"), row.names = FALSE)
    write.csv(summ, file.path(CFG$out_dir, "summary_main.csv"), row.names = FALSE)
    write.csv(best, file.path(CFG$out_dir, "best_of_family.csv"), row.names = FALSE)

    make_tables(summ, best)
    save_all_figures(res, summ, best)
  }
}
