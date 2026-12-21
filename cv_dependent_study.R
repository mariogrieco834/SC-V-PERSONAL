## =============================================================================
## cv_dependent_study.R
## MATH 517, Project 3: cross-validation for smoothing splines with temporally
## dependent errors. Joint study of Block CV, Buffered CV and Neighbourhood CV.
## Authors: Matteo Barbone, Niccolo Delussu, Mario Grieco
##
## One script for the whole study. Run from the project root:
##   Rscript cv_dependent_study.R
## Switch the parts on and off with the RUN_* flags in section 12.
## Every part saves its output in results/ and is skipped if the output exists,
## so the study can be interrupted and restarted. Delete results/ after changing
## the code.
##
## Software used for the reported results: R 4.3.3, mgcv 1.9-1.
## =============================================================================

suppressPackageStartupMessages({
  library(mgcv)
  library(parallel)
})

## ---- 0. Configuration --------------------------------------------------------
CFG <- list(
  n         = 400,
  B         = 200,
  k_basis   = 40,
  sigma_eps = 0.6,                         # marginal sd of the errors, same in all scenarios
  burn      = 500,                         # burn-in of the ARMA recursion
  block_K   = c(40, 20, 10, 5, 4),         # Block CV: number of contiguous folds (block size n/K)
  buf_K     = 10,                          # Buffered CV: 10 blocks of 40 points ...
  buf_h     = c(0, 2, 6, 12, 24, 40),      # ... plus h removed points on each side
  ncv_h     = c(1, 2, 6, 12, 24, 40),      # NCV: predict i, remove {i-h, ..., i+h}
  auto_pilot = 12,                         # NCV-auto: pilot neighbourhood
  auto_thr  = 0.05,                        # NCV-auto: h = last lag with |acf| >= thr
  auto_max  = 40,
  se_h      = 24,                          # neighbourhood of the dependence-aware covariance
  out_dir   = "results",
  fig_dir   = "figs",
  n_cores   = max(1, parallel::detectCores() - 1)
)

## Error processes: ARMA(ar, ma), marginal sd sigma_eps
SCEN <- list(
  iid    = list(label = "i.i.d.",          ar = numeric(0),   ma = numeric(0)),
  ar03   = list(label = "AR(1), 0.3",      ar = 0.3,          ma = numeric(0)),
  ar06   = list(label = "AR(1), 0.6",      ar = 0.6,          ma = numeric(0)),
  ar085  = list(label = "AR(1), 0.85",     ar = 0.85,         ma = numeric(0)),
  arm05  = list(label = "AR(1), -0.5",     ar = -0.5,         ma = numeric(0)),
  ma1    = list(label = "MA(1)",           ar = numeric(0),   ma = 0.8),
  ma6    = list(label = "MA(6)",           ar = numeric(0),   ma = c(0.8, 0.65, 0.5, 0.35, 0.2, 0.1)),
  ar2    = list(label = "AR(2)",           ar = c(0.5, 0.3),  ma = numeric(0)),
  arma11 = list(label = "ARMA(1,1)",       ar = 0.6,          ma = 0.4)
)

FUNS <- list(
  m1 = function(x) 2.5 * sin(4 * pi * x) * exp(-2 * x),
  m2 = function(x) sin(2 * pi * x) + 1.5 * exp(-100 * (x - 0.6)^2)
)

## ---- 1. Data generation ---------------------------------------------------------
## Innovation sd such that Var(eps_t) = sigma_eps^2 (general ARMA formula)
sigma_eta <- function(ar, ma, sigma_eps) {
  if (length(ar) + length(ma) == 0) return(sigma_eps)
  psi <- ARMAtoMA(ar = ar, ma = ma, lag.max = 1000)
  sigma_eps / sqrt(1 + sum(psi^2))
}

## eps_t = sum_j phi_j eps_{t-j} + z_t + sum_j theta_j z_{t-j}   (arima.sim convention)
arma_filter <- function(z, ar, ma) {
  e <- z
  if (length(ma)) e <- stats::filter(e, c(1, ma), method = "convolution", sides = 1)
  e[is.na(e)] <- 0                          # first q values only, removed by the burn-in
  if (length(ar)) e <- stats::filter(e, ar, method = "recursive")
  as.numeric(e)
}

gen_errors <- function(n, scen_id, z, sigma_eps = CFG$sigma_eps, burn = CFG$burn) {
  sc <- SCEN[[scen_id]]
  e  <- arma_filter(z, sc$ar, sc$ma) * sigma_eta(sc$ar, sc$ma, sigma_eps)
  e[(burn + 1):(burn + n)]
}

## Seed = replicate b: the same innovations z for every process, function and method
## (common random numbers), so all comparisons are paired.
gen_data <- function(fun_id, scen_id, b, n = CFG$n) {
  set.seed(b)
  z <- rnorm(n + CFG$burn)
  x <- (seq_len(n) - 1) / (n - 1)
  f <- FUNS[[fun_id]](x)
  data.frame(x = x, f = f, y = f + gen_errors(n, scen_id, z))
}

## Theoretical autocorrelation of each process (lag 0..L)
acf_theory <- function(scen_id, L) {
  sc <- SCEN[[scen_id]]
  if (length(sc$ar) + length(sc$ma) == 0) return(c(1, rep(0, L)))
  as.numeric(ARMAacf(sc$ar, sc$ma, lag.max = L))[1:(L + 1)]
}

## ---- 2. Cross-validation schemes as neighbourhood structures ----------------------
## Every scheme is a list of pairs (d_k, a_k): the points d_k are predicted from a fit
## that omits the set a_k (d_k is a subset of a_k). mgcv minimises
##   V = (1/n) sum_k sum_{i in d_k} (y_i - m_hat^{-a_k}(x_i))^2   with method = "NCV".
## Fields: d (predicted), md (end of each d_k), a (omitted), ma (end of each a_k).
nei_from_lists <- function(d_list, a_list)
  list(d = unlist(d_list, use.names = FALSE), md = cumsum(lengths(d_list)),
       a = unlist(a_list, use.names = FALSE), ma = cumsum(lengths(a_list)))

## Point-wise NCV: predict i from a fit without {i-h, ..., i+h} (truncated at the ends)
nei_ncv <- function(n, h) {
  if (h == 0) return(NULL)                  # NULL = leave-one-out in mgcv
  nei_from_lists(as.list(seq_len(n)), lapply(seq_len(n), function(i) max(1, i - h):min(n, i + h)))
}

## Contiguous blocks: predict block k from a fit without the block and h points on each side.
## h = 0 is Block CV with K folds; K = 10 and h > 0 is Buffered CV.
nei_block <- function(n, K, h = 0) {
  folds  <- cut(seq_len(n), breaks = K, labels = FALSE)
  d_list <- split(seq_len(n), folds)
  a_list <- lapply(d_list, function(v) max(1, min(v) - h):min(n, max(v) + h))
  nei_from_lists(d_list, a_list)
}

## Random 10-fold CV (folds drawn independently of the replicate's data seed)
nei_random <- function(n, K, b) {
  set.seed(1e6 + b)
  fold   <- sample(rep_len(seq_len(K), n))
  d_list <- lapply(seq_len(K), function(k) sort(which(fold == k)))
  nei_from_lists(d_list, d_list)
}

nei_loo <- function(n) nei_from_lists(as.list(seq_len(n)), as.list(seq_len(n)))

## The fields of nei are named a/ma/d/md or k/m/i/mi depending on the mgcv version.
## With the wrong names gam() gives NO error: it ignores nei and performs LOOCV.
## detect_nei_format() (section 6) finds the right names by checking that mgcv
## reproduces the exact NCV criterion.
NEI_FMT <- "new"
as_mgcv_nei <- function(nei, fmt = NEI_FMT) {
  if (is.null(nei)) return(NULL)
  if (fmt == "new") nei[c("a", "ma", "d", "md")]
  else list(k = nei$a, m = nei$ma, i = nei$d, mi = nei$md)
}

## Method table: name, family, parameter, mgcv method, neighbourhood builder
method_specs <- function(n, b) {
  sp <- list()
  add <- function(name, family, par, method, nei) sp[[name]] <<- list(family = family, par = par, method = method, nei = nei)
  add("GCV",    "GCV",    NA, "GCV.Cp", NULL)
  add("LOOCV",  "LOOCV",  0,  "NCV",    NULL)
  add("RAND10", "Random 10-fold", 10, "NCV", nei_random(n, 10, b))
  for (K in CFG$block_K) add(paste0("BLK_K", K), "Block", n / K, "NCV", nei_block(n, K, 0))
  for (h in CFG$buf_h)   add(paste0("BUF_h", h), "Buffered", h, "NCV", nei_block(n, CFG$buf_K, h))
  for (h in CFG$ncv_h)   add(paste0("NCV_h", h), "NCV", h, "NCV", nei_ncv(n, h))
  sp
}
## Block CV with K = 10 and Buffered CV with h = 0 are the same criterion: fitted once.
SAME_AS <- c(BUF_h0 = "BLK_K10")

METHOD_LEVELS <- c("GCV", "LOOCV", "RAND10", paste0("BLK_K", CFG$block_K),
                   paste0("BUF_h", CFG$buf_h), paste0("NCV_h", CFG$ncv_h), "NCV_auto")

## ---- 3. Fitting and the linear smoother ------------------------------------------
fit_gam <- function(dat, method, nei = NULL, sp = NULL) {
  t0  <- proc.time()[["elapsed"]]
  mod <- gam(y ~ s(x, k = CFG$k_basis, bs = "cr"), data = dat, method = method, sp = sp,
             nei = as_mgcv_nei(nei), control = gam.control(ncv.threads = 1))
  attr(mod, "time") <- proc.time()[["elapsed"]] - t0
  mod
}

## m_hat(lambda) = H_lambda y with H_lambda = X (X'X + lambda S)^{-1} X'.
## X and S depend only on x, so they are the same for every data set.
smoother_parts <- function(mod) {
  X  <- predict(mod, type = "lpmatrix")
  sm <- mod$smooth[[1]]
  S  <- matrix(0, ncol(X), ncol(X))
  S[sm$first.para:sm$last.para, sm$first.para:sm$last.para] <- sm$S[[1]]
  list(X = X, S = S, XtX = crossprod(X))
}
hat_matrix  <- function(P, lambda) P$X %*% solve(P$XtX + lambda * P$S, t(P$X))
fhat_lambda <- function(P, y, lambda) drop(P$X %*% solve(P$XtX + lambda * P$S, crossprod(P$X, y)))

## Standard (Bayesian, independent-error) pointwise standard errors at lambda
se_standard <- function(P, y, lambda) {
  A   <- solve(P$XtX + lambda * P$S)
  fit <- drop(P$X %*% A %*% crossprod(P$X, y))
  edf <- sum(diag(A %*% P$XtX))
  sig2 <- sum((y - fit)^2) / (CFG$n - edf)
  list(fit = fit, se = sqrt(sig2 * rowSums((P$X %*% A) * P$X)), edf = edf)
}

## Oracle lambda = argmin ISE(lambda): wide grid, then local refinement
oracle <- function(P, dat, rho_ref) {
  ise  <- function(rho) mean((fhat_lambda(P, dat$y, exp(rho)) - dat$f)^2)
  grid <- seq(rho_ref - 12, rho_ref + 12, length.out = 97)
  v    <- vapply(grid, ise, 0)
  j    <- which.min(v)
  o    <- optimize(ise, c(grid[max(1, j - 1)], grid[min(length(grid), j + 1)]))
  list(lambda = exp(o$minimum), ise = o$objective, at_edge = j %in% c(1, length(grid)))
}

## NCV-auto: h estimated from the residuals of a pilot NCV fit. An AR(p) model (order
## by AIC) is fitted to the residuals; h is the last lag before its autocorrelation
## first drops below auto_thr in absolute value. The rule was fixed on 24 calibration
## replicates (seeds 1001-1024, not used in the main study); pilots with h = 24 or 40,
## or a second iteration, gave the same h within one or two lags.
choose_h <- function(res, thr = CFG$auto_thr, hmax = CFG$auto_max) {
  a <- ar(res - mean(res), aic = TRUE, order.max = 10, method = "yule-walker")
  if (a$order == 0) return(0)
  r <- ARMAacf(ar = a$ar, lag.max = hmax + 1)[-1]
  k <- which(abs(r) < thr)
  if (!length(k)) return(hmax)
  min(k[1] - 1, hmax)
}

## ---- 4. One replicate: every method on the same data set -----------------------------
one_rep <- function(fun_id, scen_id, b) {
  dat <- gen_data(fun_id, scen_id, b); n <- nrow(dat)
  specs <- method_specs(n, b)
  mods  <- list()
  for (nm in names(specs)) {
    if (nm %in% names(SAME_AS)) { mods[[nm]] <- mods[[SAME_AS[[nm]]]]; next }
    mods[[nm]] <- fit_gam(dat, specs[[nm]]$method, specs[[nm]]$nei)
  }
  ## NCV-auto: pilot = NCV with h = auto_pilot, already fitted
  pil <- mods[[paste0("NCV_h", CFG$auto_pilot)]]
  h_auto <- choose_h(dat$y - fitted(pil))
  t0 <- proc.time()[["elapsed"]]
  mods$NCV_auto <- fit_gam(dat, "NCV", nei_ncv(n, h_auto))
  attr(mods$NCV_auto, "time") <- attr(pil, "time") + proc.time()[["elapsed"]] - t0
  specs$NCV_auto <- list(family = "NCV-auto", par = h_auto)

  P   <- smoother_parts(mods$GCV)
  orc <- oracle(P, dat, log(mods$GCV$sp[[1]]))
  nei_se <- as_mgcv_nei(nei_ncv(n, CFG$se_h))

  do.call(rbind, lapply(names(mods), function(nm) {
    m   <- mods[[nm]]; lam <- m$sp[[1]]
    own <- predict(m, se.fit = TRUE)                 # mgcv's own standard errors
    std <- se_standard(P, dat$y, lam)                # independent-error standard errors
    wd  <- predict(gam(y ~ s(x, k = CFG$k_basis, bs = "cr"), data = dat, method = "NCV", sp = lam,
                       nei = nei_se, control = gam.control(ncv.threads = 1)), se.fit = TRUE)
    fh  <- as.numeric(own$fit)
    cov <- function(se) mean(abs(dat$f - fh) <= 1.96 * se)
    data.frame(fun = fun_id, scen = scen_id, rep = b, method = nm,
               family = specs[[nm]]$family, par = specs[[nm]]$par,
               lambda = lam, edf = sum(m$edf),
               ise = mean((fh - dat$f)^2),
               cov_own = cov(own$se.fit), cov_std = cov(std$se), cov_wood = cov(wd$se.fit),
               se_own = mean(own$se.fit), se_std = mean(std$se), se_wood = mean(wd$se.fit),
               time = attr(m, "time"),
               lambda_or = orc$lambda, ise_or = orc$ise, or_edge = orc$at_edge,
               stringsAsFactors = FALSE)
  }))
}

safe_rep <- function(b, fn, sc) {
  tryCatch(one_rep(fn, sc, b), error = function(e) {
    message(sprintf("ERROR %s/%s/rep %d: %s", fn, sc, b, conditionMessage(e))); NULL
  })
}

## ---- 5. Monte Carlo engine (parallel, also works on Windows) ---------------------------
EXPORTS <- c("CFG", "SCEN", "FUNS", "sigma_eta", "arma_filter", "gen_errors", "gen_data",
             "nei_from_lists", "nei_ncv", "nei_block", "nei_random", "NEI_FMT", "as_mgcv_nei",
             "method_specs", "SAME_AS", "fit_gam", "smoother_parts", "fhat_lambda", "se_standard",
             "oracle", "choose_h", "one_rep", "safe_rep")

run_study <- function(B = CFG$B, tag = "main", funs = names(FUNS), scens = names(SCEN)) {
  dir <- file.path(CFG$out_dir, "sim"); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  todo <- expand.grid(sc = scens, fn = funs, stringsAsFactors = FALSE)
  todo <- todo[!file.exists(file.path(dir, sprintf("%s_%s_%s.rds", tag, todo$fn, todo$sc))), ]
  if (!nrow(todo)) return(invisible(load_results(tag)))
  cl <- makeCluster(CFG$n_cores)
  on.exit(stopCluster(cl), add = TRUE)
  clusterEvalQ(cl, { Sys.setenv(OPENBLAS_NUM_THREADS = "1"); suppressPackageStartupMessages(library(mgcv)) })
  clusterExport(cl, EXPORTS, envir = globalenv())
  for (j in seq_len(nrow(todo))) {
    fn <- todo$fn[j]; sc <- todo$sc[j]
    t0  <- Sys.time()
    res <- parLapplyLB(cl, seq_len(B), safe_rep, fn = fn, sc = sc)
    n_fail <- sum(vapply(res, is.null, TRUE))
    if (n_fail > 0) warning(sprintf("%s/%s: %d failed replicates", fn, sc, n_fail), immediate. = TRUE)
    saveRDS(do.call(rbind, res), file.path(dir, sprintf("%s_%s_%s.rds", tag, fn, sc)))
    message(sprintf("%s / %-6s : %d replicates in %.0f s", fn, sc, B,
                    as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  invisible(load_results(tag))
}

load_results <- function(tag = "main") {
  files <- list.files(file.path(CFG$out_dir, "sim"), pattern = sprintf("^%s_.*\\.rds$", tag), full.names = TRUE)
  res <- do.call(rbind, lapply(files, readRDS))
  res$ise_ratio <- res$ise / res$ise_or
  res$dlog10    <- log10(res$lambda / res$lambda_or)
  res$method    <- factor(res$method, levels = METHOD_LEVELS)
  res$scen      <- factor(res$scen, levels = names(SCEN))
  res
}

## ---- 6. Checks --------------------------------------------------------------------------
## Exact CV criteria without refitting. For an omitted set a with predicted subset d,
## the prediction errors are e_a = (I - H_aa)^{-1} (y - H y)_a, so the vector of all
## prediction errors is G y for an n x n matrix G that depends only on lambda.
G_matrix <- function(H, nei) {
  n <- nrow(H); IH <- diag(n) - H
  if (is.null(nei)) return(IH / (1 - diag(H)))       # leave-one-out
  sa <- c(1, head(nei$ma, -1) + 1); sd_ <- c(1, head(nei$md, -1) + 1)
  G <- matrix(0, length(nei$d), n); row <- 0
  for (k in seq_along(nei$ma)) {
    a <- nei$a[sa[k]:nei$ma[k]]; d <- nei$d[sd_[k]:nei$md[k]]
    Minv <- solve(IH[a, a, drop = FALSE])
    G[row + seq_along(d), ] <- Minv[match(d, a), , drop = FALSE] %*% IH[a, , drop = FALSE]
    row <- row + length(d)
  }
  ## rows in the order of the predicted points 1..n
  G[order(nei$d), , drop = FALSE]
}

crit_exact <- function(P, y, nei, rho) vapply(rho, function(r) {
  e <- G_matrix(hat_matrix(P, exp(r)), nei) %*% y; mean(e^2) }, 0)

detect_nei_format <- function() {
  dat <- gen_data("m1", "ar085", 1); nei <- nei_ncv(nrow(dat), 2)
  P   <- smoother_parts(fit_gam(dat, "GCV.Cp"))
  rho <- seq(-2, 8, by = 0.1)
  target <- rho[which.min(crit_exact(P, dat$y, nei, rho))]
  for (fmt in c("new", "old")) {
    sp <- tryCatch(gam(y ~ s(x, k = CFG$k_basis, bs = "cr"), data = dat, method = "NCV",
                       nei = as_mgcv_nei(nei, fmt))$sp[[1]], error = function(e) NA_real_)
    if (is.finite(sp) && abs(log(sp) - target) < 0.15) return(fmt)
  }
  stop("mgcv does not reproduce the exact NCV criterion: check the nei fields in ?NCV")
}

sanity_checks <- function() {
  ok <- function(x) if (isTRUE(x)) "OK" else "FAILED"
  cat("\n[1] Marginal sd and autocorrelation (series of length 1e5)\n")
  set.seed(123); z <- rnorm(1e5 + CFG$burn)
  for (sc in names(SCEN)) {
    e   <- gen_errors(1e5, sc, z); th <- acf_theory(sc, 3)[1:4]
    emp <- acf(e, lag.max = 3, plot = FALSE)$acf[, 1, 1]
    cat(sprintf("  %-7s sd = %.3f | rho(1..3) emp %s  theory %s -> %s\n", sc, sd(e),
                paste(sprintf("%5.2f", emp[2:4]), collapse = " "), paste(sprintf("%5.2f", th[2:4]), collapse = " "),
                ok(abs(sd(e) - CFG$sigma_eps) < 0.02 && all(abs(emp - th) < 0.03))))
  }
  cat("\n[2] Data fingerprint: sum(y), m1, replicate 1 (same as the Buffered and NCV studies)\n")
  ref <- c(iid = 52.908512, ar03 = 47.871113, ar06 = 39.346623, ar085 = 19.893418,
           arm05 = 59.256600, ma1 = 47.089965, ma6 = 35.513863)
  for (sc in names(ref)) cat(sprintf("  %-7s %.6f -> %s\n", sc, sum(gen_data("m1", sc, 1)$y),
                                     ok(abs(sum(gen_data("m1", sc, 1)$y) - ref[[sc]]) < 1e-4)))

  dat <- gen_data("m1", "ar085", 1); n <- nrow(dat)
  m   <- fit_gam(dat, "GCV.Cp"); P <- smoother_parts(m)
  cat("\n[3] Linear smoother reproduces gam\n")
  cat(sprintf("  max |H y - fitted| = %.1e -> %s\n", max(abs(fhat_lambda(P, dat$y, m$sp[[1]]) - fitted(m))),
              ok(max(abs(fhat_lambda(P, dat$y, m$sp[[1]]) - fitted(m))) < 1e-6)))
  cat("\n[4] Baselines on m1, AR(0.85), replicate 1 (expected GCV 1.6890, LOOCV 1.6535)\n")
  s_loo <- fit_gam(dat, "NCV")$sp[[1]]
  cat(sprintf("  GCV %.4f, LOOCV %.4f -> %s\n", m$sp[[1]], s_loo,
              ok(abs(m$sp[[1]] - 1.6890) < 1e-3 && abs(s_loo - 1.6535) < 1e-3)))
  cat("\n[5] Equivalences: explicit leave-one-out = default NCV; Buffered h=0 = Block K=10\n")
  s1 <- fit_gam(dat, "NCV", nei_loo(n))$sp[[1]]
  b1 <- fit_gam(dat, "NCV", nei_block(n, 10, 0))$sp[[1]]
  cat(sprintf("  LOO %.4f vs %.4f -> %s;  block neighbourhood differs from LOO -> %s\n", s1, s_loo,
              ok(abs(log(s1 / s_loo)) < 1e-3), ok(abs(log(b1 / s_loo)) > 0.05)))
  cat("\n[6] mgcv's lambda is a local minimum of the exact criterion\n")
  rho <- seq(-4, 14, by = 0.1)
  for (nm in c("BLK_K10", "BUF_h6", "NCV_h6", "NCV_h24")) {
    sp  <- method_specs(n, 1)[[nm]]
    v   <- crit_exact(P, dat$y, sp$nei, rho)
    s   <- log(fit_gam(dat, "NCV", sp$nei)$sp[[1]])
    loc <- rho[which(diff(sign(diff(v))) == 2) + 1]
    cat(sprintf("  %-8s log sp mgcv = %5.2f | local minima %s -> %s\n", nm, s,
                paste(sprintf("%.2f", loc), collapse = ", "), ok(any(abs(loc - s) < 0.15))))
  }
  cat("\n[7] Standard errors: own = standard for a block scheme (mgcv uses the independent-error covariance)\n")
  mb  <- fit_gam(dat, "NCV", nei_block(n, 10, 0))
  st  <- se_standard(P, dat$y, mb$sp[[1]])
  cat(sprintf("  max rel diff = %.1e -> %s\n", max(abs(predict(mb, se.fit = TRUE)$se.fit / st$se - 1)),
              ok(max(abs(predict(mb, se.fit = TRUE)$se.fit / st$se - 1)) < 1e-3)))
  invisible(TRUE)
}

## ---- 7. Exact computations on a grid of lambda (no Monte Carlo noise) ------------------
## Every criterion except GCV is V(lambda) = |G_lambda y|^2 / n. Because X and S are the
## same for all data sets, G_lambda is computed once per lambda and applied to all
## 3600 data sets at once. This gives
##   (a) the expected criterion E V = (|G m|^2 + tr(G Sigma G')) / n for each process and
##       function, and the expected ISE (MASE) = (|m - H m|^2 + tr(H Sigma H)) / n;
##   (b) the exact criterion curve of every simulated data set, to check whether mgcv
##       found the global minimum.
EXACT_METHODS <- c("LOOCV", paste0("BLK_K", CFG$block_K), paste0("BUF_h", CFG$buf_h[-1]),
                   paste0("NCV_h", CFG$ncv_h))

exact_nei <- function(n) {
  sp <- method_specs(n, 1)
  lapply(setNames(EXACT_METHODS, EXACT_METHODS), function(nm) sp[[nm]]$nei)
}

## Points that are NOT affected by the boundary: the two outer blocks for block schemes,
## the first and last h points for the point-wise scheme
interior_points <- function(nm, n) {
  sp <- method_specs(n, 1)[[nm]]
  if (sp$family == "NCV") return((sp$par + 1):(n - sp$par))
  if (sp$family %in% c("Block", "Buffered")) {
    K <- if (sp$family == "Block") n / sp$par else CFG$buf_K
    fold <- cut(seq_len(n), breaks = K, labels = FALSE)
    return(which(fold > 1 & fold < K))
  }
  seq_len(n)
}

all_data_matrix <- function() {
  key <- expand.grid(rep = seq_len(CFG$B), scen = names(SCEN), fun = names(FUNS), stringsAsFactors = FALSE)
  D <- lapply(seq_len(nrow(key)), function(j) gen_data(key$fun[j], key$scen[j], key$rep[j]))
  list(key = key, Y = t(sapply(D, `[[`, "y")), F = t(sapply(D, `[[`, "f")))
}

run_exact <- function(rho = seq(-6, 18, by = 0.1)) {
  file <- file.path(CFG$out_dir, "exact.rds")
  if (file.exists(file)) return(invisible(readRDS(file)))
  n  <- CFG$n
  d1 <- gen_data("m1", "iid", 1)
  P  <- smoother_parts(fit_gam(d1, "GCV.Cp")); x <- d1$x
  M  <- sapply(FUNS, function(f) f(x))
  Sig <- lapply(names(SCEN), function(sc) CFG$sigma_eps^2 * toeplitz(acf_theory(sc, n - 1)))
  names(Sig) <- names(SCEN)
  neis <- exact_nei(n); ints <- lapply(setNames(names(neis), names(neis)), interior_points, n = n)
  AD <- all_data_matrix()
  nm_all <- c("GCV", names(neis))
  Vgrid <- array(NA_real_, c(length(rho), length(nm_all), nrow(AD$Y)), dimnames = list(NULL, nm_all, NULL))
  ISEgrid <- matrix(NA_real_, length(rho), nrow(AD$Y))
  theo <- list()
  for (r in seq_along(rho)) {
    H  <- hat_matrix(P, exp(rho[r])); IH <- diag(n) - H; trH <- sum(diag(H))
    Fh <- AD$Y %*% H                                   # H is symmetric
    ISEgrid[r, ] <- rowMeans((Fh - AD$F)^2)
    R  <- AD$Y - Fh
    Vgrid[r, "GCV", ] <- n * rowSums(R^2) / (n - trH)^2
    for (sc in names(SCEN)) for (fn in names(FUNS)) {
      bm <- M[, fn] - H %*% M[, fn]
      theo[[length(theo) + 1]] <- data.frame(rho = rho[r], scen = sc, fun = fn, method = "MASE",
        crit = (sum(bm^2) + sum((H %*% Sig[[sc]]) * H)) / n, crit_int = NA, bias_edge = NA)
      rm <- IH %*% M[, fn]
      theo[[length(theo) + 1]] <- data.frame(rho = rho[r], scen = sc, fun = fn, method = "GCV",
        crit = n * (sum(rm^2) + sum((IH %*% Sig[[sc]]) * IH)) / (n - trH)^2, crit_int = NA, bias_edge = NA)
    }
    for (nm in names(neis)) {
      G <- G_matrix(H, neis[[nm]])
      E <- AD$Y %*% t(G)
      Vgrid[r, nm, ] <- rowMeans(E^2)
      it <- ints[[nm]]
      for (sc in names(SCEN)) {
        vpt <- rowSums((G %*% Sig[[sc]]) * G)          # variance part, per predicted point
        for (fn in names(FUNS)) {
          b2 <- drop(G %*% M[, fn])^2                  # squared bias part, per point
          theo[[length(theo) + 1]] <- data.frame(rho = rho[r], scen = sc, fun = fn, method = nm,
            crit = mean(b2 + vpt), crit_int = mean(b2[it] + vpt[it]),
            bias_edge = if (length(it) < n) sum(b2[-it]) / sum(b2) else 0)
        }
      }
    }
    if (r %% 20 == 0) message(sprintf("exact grid: %d / %d", r, length(rho)))
  }
  out <- list(rho = rho, key = AD$key, Vgrid = Vgrid, ISEgrid = ISEgrid, theory = do.call(rbind, theo))
  saveRDS(out, file)
  invisible(out)
}

## Argmin of a curve on the grid, refined by a parabola through the three nearest points
grid_argmin <- function(rho, v) {
  j <- which.min(v); q <- rho[j]
  if (j > 1 && j < length(v)) {
    y <- v[(j - 1):(j + 1)]; den <- y[1] - 2 * y[2] + y[3]
    if (den > 0) q <- q + (rho[2] - rho[1]) / 2 * (y[1] - y[3]) / den
  }
  q
}

## (a) Expected-criterion minimisers relative to the MASE minimiser, in log10 units
theory_offsets <- function(ex) {
  th <- ex$theory
  do.call(rbind, lapply(split(th, list(th$scen, th$fun), drop = TRUE), function(d) {
    rm <- grid_argmin(d$rho[d$method == "MASE"], d$crit[d$method == "MASE"])
    do.call(rbind, lapply(setdiff(unique(d$method), "MASE"), function(m) {
      q <- d[d$method == m, ]
      j <- which.min(abs(q$rho - grid_argmin(q$rho, q$crit)))
      data.frame(scen = d$scen[1], fun = d$fun[1], method = m,
                 d_all = (grid_argmin(q$rho, q$crit) - rm) / log(10),
                 d_int = if (all(is.na(q$crit_int))) NA else (grid_argmin(q$rho, q$crit_int) - rm) / log(10),
                 bias_edge = q$bias_edge[j])
    }))
  }))
}

## (b) Did mgcv stop at the global minimum? Compare mgcv's lambda with the grid minimum
## (curve interpolated at mgcv's lambda; a local minimum = grid minimum lower by > 1%
## and more than 0.5 away in log lambda). ise_global = ISE at the global minimum.
local_minima <- function(ex, res) {
  idx <- match(paste(res$fun, res$scen, res$rep), paste(ex$key$fun, ex$key$scen, ex$key$rep))
  keep <- which(as.character(res$method) %in% dimnames(ex$Vgrid)[[2]])
  out <- lapply(keep, function(i) {
    v  <- ex$Vgrid[, as.character(res$method[i]), idx[i]]
    rl <- log(res$lambda[i])
    vi <- if (rl <= min(ex$rho)) v[1] else if (rl >= max(ex$rho)) v[length(v)] else splinefun(ex$rho, v)(rl)
    j  <- which.min(v)
    loc <- (v[j] < vi * (1 - 0.01)) && abs(ex$rho[j] - rl) > 0.5
    data.frame(fun = res$fun[i], scen = as.character(res$scen[i]), rep = res$rep[i],
               method = as.character(res$method[i]), local = loc,
               d_global = (rl - ex$rho[j]) / log(10), ise = res$ise[i],
               ise_global = if (loc) ex$ISEgrid[j, idx[i]] else res$ise[i],
               global_at_edge = j %in% c(1, length(v)))
  })
  do.call(rbind, out)
}

## ---- 8. Computing time ---------------------------------------------------------------------
run_timing <- function(ns = c(150, 400, 1000, 2000), reps = 5) {
  file <- file.path(CFG$out_dir, "timing.csv")
  if (file.exists(file)) return(invisible(read.csv(file)))
  med <- function(f) median(replicate(reps, system.time(f())[["elapsed"]]))
  o <- do.call(rbind, lapply(ns, function(n) {
    d <- gen_data("m1", "ar06", 1, n = n); m6 <- fit_gam(d, "NCV", nei_ncv(n, 6))
    naive <- if (n <= 1000) system.time(for (i in 1:n) {
      z <- max(1, i - 6):min(n, i + 6)
      g <- gam(y ~ s(x, k = CFG$k_basis, bs = "cr"), data = d[-z, ], sp = m6$sp)
      predict(g, d[i, ])
    })[["elapsed"]] else NA
    data.frame(n = n,
               GCV = med(function() fit_gam(d, "GCV.Cp")),
               LOOCV = med(function() fit_gam(d, "NCV")),
               Block_K10 = med(function() fit_gam(d, "NCV", nei_block(n, 10, 0))),
               Buffered_h6 = med(function() fit_gam(d, "NCV", nei_block(n, 10, 6))),
               NCV_h6 = med(function() fit_gam(d, "NCV", nei_ncv(n, 6))),
               NCV_h24 = med(function() fit_gam(d, "NCV", nei_ncv(n, 24))),
               naive_refit_one_lambda = naive)
  }))
  write.csv(o, file, row.names = FALSE)
  invisible(o)
}

## ---- 9. Summaries -------------------------------------------------------------------------
mcse <- function(v) sd(v) / sqrt(length(v))
gm_change <- function(r) {                         # r = paired ISE ratios
  D <- log(r); s <- sd(D) / sqrt(length(D))
  c(chg = 100 * (exp(mean(D)) - 1), lo = 100 * (exp(mean(D) - 1.96 * s) - 1),
    hi = 100 * (exp(mean(D) + 1.96 * s) - 1), win = 100 * mean(D < 0))
}

summarise_results <- function(res) {
  res <- res[order(res$fun, res$scen, res$method, res$rep), ]
  grp <- split(res, list(res$fun, res$scen, res$method), drop = TRUE)
  out <- do.call(rbind, lapply(grp, function(d) {
    g <- res[res$fun == d$fun[1] & res$scen == d$scen[1] & res$method == "GCV", ]
    g <- g[match(d$rep, g$rep), ]
    data.frame(fun = d$fun[1], scen = as.character(d$scen[1]), method = as.character(d$method[1]),
               family = d$family[1], par = if (d$family[1] == "NCV-auto") NA else d$par[1], R = nrow(d),
               ratio_or_med = median(d$ise_ratio), ratio_or_gm = exp(mean(log(d$ise_ratio))),
               ise_mean = mean(d$ise), ise_mcse = mcse(d$ise),
               t(gm_change(d$ise / g$ise)),
               dlog10 = mean(d$dlog10), dlog10_mcse = mcse(d$dlog10), dlog10_sd = sd(d$dlog10),
               edf = mean(d$edf), cov_own = mean(d$cov_own), cov_std = mean(d$cov_std),
               cov_wood = mean(d$cov_wood), cov_mcse = max(mcse(d$cov_own), mcse(d$cov_wood)),
               se_own = mean(d$se_own), se_std = mean(d$se_std), se_wood = mean(d$se_wood),
               rmse = sqrt(mean(d$ise)), time = median(d$time),
               h_auto_med = if (d$family[1] == "NCV-auto") median(d$par) else NA)
  }))
  rownames(out) <- NULL
  out[order(out$fun, match(out$scen, names(SCEN)), match(out$method, METHOD_LEVELS)), ]
}

## Best member of each family per (function, process), chosen with the oracle:
## smallest geometric mean of ISE / ISE_oracle
best_of_family <- function(summ) {
  s <- summ[summ$family %in% c("Block", "Buffered", "NCV"), ]
  b <- do.call(rbind, lapply(split(s, list(s$fun, s$scen, s$family), drop = TRUE),
                             function(d) d[which.min(d$ratio_or_gm), ]))
  b[order(b$fun, match(b$scen, names(SCEN)), b$family), ]
}

## Long-run variance factor tau = sum_k rho(k) (1 for i.i.d.): a single summary of
## strength x range of the dependence
tau_scen <- function(sc) { r <- acf_theory(sc, 2000); 1 + 2 * sum(r[-1]) }

## ---- 10. Figures ----------------------------------------------------------------------------
## Colours follow the method family, never its rank (validated categorical palette).
FAM_COL <- c("GCV" = "#3d3d3a", "LOOCV" = "#8a8983", "Random 10-fold" = "#ee7fac",
             "Block" = "#257de0", "Buffered" = "#f47230", "NCV" = "#00b894", "NCV-auto" = "#6a4ce2")
INK <- "#191919"; MUTED <- "#666666"

theme_rep <- function(base = 9) {
  ggplot2::theme_minimal(base_size = base) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "#e8e7e3", linewidth = 0.3),
                   strip.text = ggplot2::element_text(face = "bold", hjust = 0, colour = INK),
                   axis.text = ggplot2::element_text(colour = INK),
                   legend.position = "top", legend.justification = "left",
                   plot.margin = ggplot2::margin(2, 4, 2, 2))
}
save_fig <- function(name, p, w = 6.3, h = 3.5) {
  dir.create(CFG$fig_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(CFG$fig_dir, paste0(name, ".pdf")), p, width = w, height = h, device = grDevices::cairo_pdf)
  ggplot2::ggsave(file.path(CFG$fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white")
}

## Processes ordered by the long-run variance factor tau (overall amount of dependence)
scen_order <- function() names(sort(sapply(names(SCEN), tau_scen)))
scen_lab <- function(s, with_tau = FALSE) {
  o <- scen_order(); l <- sapply(SCEN, `[[`, "label")[o]
  if (with_tau) l <- sprintf("%s (\u03c4 = %.1f)", l, sapply(o, tau_scen))
  factor(l[match(s, o)], levels = l)
}
fun_lab <- function(f) factor(c(m1 = "m1 (smooth)", m2 = "m2 (local peak)")[f], levels = c("m1 (smooth)", "m2 (local peak)"))
method_lab <- function(m) {
  m <- as.character(m)
  out <- m
  out[m == "RAND10"] <- "Random 10-fold"
  i <- startsWith(m, "BLK_K"); out[i] <- paste0("Block b = ", CFG$n / as.numeric(sub("BLK_K", "", m[i])))
  i <- startsWith(m, "BUF_h"); out[i] <- paste0("Buffered h = ", sub("BUF_h", "", m[i]))
  i <- startsWith(m, "NCV_h"); out[i] <- paste0("NCV h = ", sub("NCV_h", "", m[i]))
  out[m == "NCV_auto"] <- "NCV-auto"
  out
}

## Fig. 1: theoretical autocorrelation of the nine error processes
fig_acf <- function() {
  library(ggplot2)
  d <- do.call(rbind, lapply(names(SCEN), function(s) data.frame(scen = s, lag = 1:30, r = acf_theory(s, 30)[-1])))
  d$S <- scen_lab(d$scen, TRUE)
  ggplot(d, aes(lag, r)) + geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.3) +
    geom_col(width = 0.6, fill = "#257de0") + facet_wrap(~ S, ncol = 3) +
    scale_y_continuous(limits = c(-0.55, 0.9), breaks = c(-0.5, 0, 0.5)) +
    labs(x = "Lag", y = "Autocorrelation") + theme_rep()
}

## Fig. 2: one typical data set per process, GCV against the best NCV radius
fig_example <- function(res, best, scens = c("iid", "ar06", "ar085"), fn = "m1") {
  library(ggplot2)
  B <- do.call(rbind, lapply(scens, function(sc) {
    hb <- best$method[best$fun == fn & best$scen == sc & best$family == "NCV"]
    a <- res[res$fun == fn & res$scen == sc & res$method == "GCV", ]; a <- a[order(a$rep), ]
    z <- function(v) abs(v - median(v)) / mad(v)
    j <- a$rep[which.min(z(log(a$ise_ratio)) + z(a$cov_own))]
    d <- gen_data(fn, sc, j); sp <- method_specs(nrow(d), j)
    rbind(data.frame(scen = sc, x = d$x, y = d$y, f = d$f, fit = fitted(fit_gam(d, "GCV.Cp")), M = "GCV"),
          data.frame(scen = sc, x = d$x, y = d$y, f = d$f, fit = fitted(fit_gam(d, "NCV", sp[[hb]]$nei)),
                     M = paste0("NCV (", method_lab(hb), ")")))
  }))
  B$S <- scen_lab(B$scen)
  pts <- B[!duplicated(B[, c("scen", "x")]), ]
  ggplot(B, aes(x)) + geom_point(data = pts, aes(y = y), colour = "#bdbcb6", size = 0.35) +
    geom_line(aes(y = f), colour = INK, linetype = "22", linewidth = 0.5) +
    geom_line(aes(y = fit, colour = "GCV"), data = B[B$M == "GCV", ], linewidth = 0.6) +
    geom_line(aes(y = fit, colour = "NCV, best h"), data = B[B$M != "GCV", ], linewidth = 0.6) +
    scale_colour_manual(values = c("GCV" = "#3d3d3a", "NCV, best h" = "#00b894"), name = NULL) +
    facet_wrap(~ S) + labs(x = "x", y = "y") + theme_rep()
}

## Fig. 3: exact criteria on one data set (rescaled to [0, 1]) against the ISE
fig_criteria <- function(fn = "m1", sc = "ar085", b = 1) {
  library(ggplot2)
  d <- gen_data(fn, sc, b); n <- nrow(d); P <- smoother_parts(fit_gam(d, "GCV.Cp"))
  rho <- seq(-2.3, 16, by = 0.1); sp <- method_specs(n, b)
  ise <- vapply(rho, function(r) mean((fhat_lambda(P, d$y, exp(r)) - d$f)^2), 0)
  gcv <- vapply(rho, function(r) { H <- hat_matrix(P, exp(r)); n * sum((d$y - H %*% d$y)^2) / (n - sum(diag(H)))^2 }, 0)
  cur <- list("ISE (truth)" = ise, "GCV" = gcv,
              "Block b = 40" = crit_exact(P, d$y, sp$BLK_K10$nei, rho),
              "Buffered h = 6" = crit_exact(P, d$y, sp$BUF_h6$nei, rho),
              "NCV h = 6" = crit_exact(P, d$y, sp$NCV_h6$nei, rho),
              "NCV h = 24" = crit_exact(P, d$y, sp$NCV_h24$nei, rho))
  df <- do.call(rbind, lapply(names(cur), function(nm) { v <- cur[[nm]]
    v <- log(v); data.frame(curve = nm, l = rho / log(10), v = (v - min(v)) / (max(v) - min(v))) }))
  df$curve <- factor(df$curve, levels = names(cur))
  mins <- do.call(rbind, lapply(split(df, df$curve), function(q) q[which.min(q$v), ]))
  cols <- c("ISE (truth)" = INK, "GCV" = "#8a8983", "Block b = 40" = "#257de0", "Buffered h = 6" = "#f47230",
            "NCV h = 6" = "#00b894", "NCV h = 24" = "#008a17")
  ggplot(df, aes(l, v, colour = curve)) + geom_line(linewidth = 0.6) +
    geom_point(data = mins, shape = 4, size = 2.5, stroke = 1) +
    scale_colour_manual(values = cols, name = NULL) +
    labs(x = expression(log[10]~lambda), y = "log criterion, rescaled to [0, 1]") +
    theme_rep() + guides(colour = guide_legend(nrow = 1))
}

## Rows of res for GCV, Random 10-fold, the best member of each family and NCV-auto
pick_rows <- function(res, best, extra = c("GCV", "RAND10", "NCV_auto")) {
  key <- paste(best$fun, best$scen, best$method)
  r <- res[as.character(res$method) %in% extra | paste(res$fun, res$scen, res$method) %in% key, ]
  r$M <- ifelse(r$family %in% c("Block", "Buffered", "NCV"), paste0(r$family, " (best)"), r$family)
  r$M <- factor(r$M, levels = c("GCV", "LOOCV", "Random 10-fold", "Block (best)", "Buffered (best)", "NCV (best)", "NCV-auto"))
  r
}
MCOL <- c("GCV" = "#3d3d3a", "LOOCV" = "#8a8983", "Random 10-fold" = "#ee7fac", "Block (best)" = "#257de0",
          "Buffered (best)" = "#f47230", "NCV (best)" = "#00b894", "NCV-auto" = "#6a4ce2")

## Fig. 4: selected lambda relative to the oracle
fig_lambda <- function(res, best) {
  library(ggplot2)
  r <- pick_rows(res, best, c("GCV", "LOOCV", "RAND10")); r$S <- scen_lab(as.character(r$scen)); r$F <- fun_lab(r$fun)
  ggplot(r, aes(S, dlog10, fill = M)) + geom_hline(yintercept = 0, colour = INK, linewidth = 0.4) +
    geom_boxplot(outlier.size = 0.25, linewidth = 0.25, width = 0.8, position = position_dodge(0.85)) +
    scale_fill_manual(values = MCOL, name = NULL) + coord_cartesian(ylim = c(-6, 4)) +
    facet_wrap(~ F, ncol = 1) +
    labs(x = NULL, y = expression(log[10](hat(lambda) / lambda[oracle]))) +
    theme_rep() + theme(axis.text.x = element_text(angle = 25, hjust = 1)) + guides(fill = guide_legend(nrow = 1))
}

## Fig. 5: paired change in ISE relative to GCV, every method and process
fig_heatmap <- function(summ) {
  library(ggplot2)
  s <- summ[summ$method != "GCV", ]
  s$S <- scen_lab(s$scen); s$F <- fun_lab(s$fun)
  lv <- method_lab(setdiff(METHOD_LEVELS, "GCV")); s$M <- factor(method_lab(s$method), levels = rev(lv))
  s$best <- ave(s$chg, s$fun, s$scen, FUN = min) == s$chg
  ggplot(s, aes(S, M, fill = pmax(pmin(chg, 100), -100))) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_tile(data = s[s$best, ], fill = NA, colour = INK, linewidth = 0.6) +
    geom_text(aes(label = sprintf("%+.0f", chg), colour = abs(chg) > 55), size = 2.1) +
    scale_colour_manual(values = c(`FALSE` = INK, `TRUE` = "white"), guide = "none") +
    scale_fill_gradient2(low = "#1c5cab", mid = "#f0efec", high = "#c0392b", midpoint = 0, guide = "none") +
    facet_wrap(~ F, nrow = 1) + labs(x = NULL, y = NULL) +
    theme_rep(8) + theme(panel.grid.major = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1))
}

## Fig. 6: ISE relative to the oracle
fig_best <- function(res, best) {
  library(ggplot2)
  r <- pick_rows(res, best); r$S <- scen_lab(as.character(r$scen)); r$F <- fun_lab(r$fun)
  ggplot(r, aes(S, ise_ratio, fill = M)) + geom_hline(yintercept = 1, colour = INK, linewidth = 0.4) +
    geom_boxplot(outlier.size = 0.2, linewidth = 0.25, width = 0.8, position = position_dodge(0.85)) +
    scale_y_log10(breaks = c(1, 2, 5, 10, 20)) + coord_cartesian(ylim = c(1, 25)) +
    scale_fill_manual(values = MCOL, name = NULL) + facet_wrap(~ F, ncol = 1) +
    labs(x = NULL, y = "ISE / ISE of the oracle (log scale)") +
    theme_rep() + theme(axis.text.x = element_text(angle = 25, hjust = 1)) + guides(fill = guide_legend(nrow = 1))
}

## Fig. 7: trade-off in the size of the omitted set
gap_size <- function(family, par) ifelse(family == "Block", par, ifelse(family == "Buffered", CFG$n / CFG$buf_K + 2 * par, 2 * par + 1))
fig_tradeoff <- function(summ) {
  library(ggplot2)
  s <- summ[summ$family %in% c("Block", "Buffered", "NCV"), ]
  s$gap <- gap_size(s$family, s$par); s$S <- scen_lab(s$scen); s$F <- fun_lab(s$fun)
  g <- summ[summ$method == "GCV", ]; g$S <- scen_lab(g$scen); g$F <- fun_lab(g$fun)
  ggplot(s, aes(gap, ratio_or_gm, colour = family)) +
    geom_hline(data = g, aes(yintercept = ratio_or_gm), colour = "#8a8983", linetype = "22", linewidth = 0.4) +
    geom_hline(yintercept = 1, colour = INK, linewidth = 0.3) +
    geom_line(linewidth = 0.6) + geom_point(size = 1.2) +
    scale_x_log10(breaks = c(3, 10, 30, 100)) + scale_y_log10() +
    scale_colour_manual(values = FAM_COL[c("Block", "Buffered", "NCV")], name = NULL) +
    facet_grid(F ~ S, scales = "free_y", labeller = labeller(S = label_wrap_gen(10))) +
    labs(x = "Points omitted from each fit (log scale)", y = "ISE / ISE of the oracle (geometric mean)") +
    theme_rep(8)
}

## Fig. 8: accuracy against the amount of dependence tau
fig_strength <- function(summ, best) {
  library(ggplot2)
  a <- summ[summ$method %in% c("GCV", "NCV_auto"), ]; a$M <- ifelse(a$method == "GCV", "GCV", "NCV-auto")
  b <- best; b$M <- paste0(b$family, " (best)")
  d <- rbind(a[, c("fun", "scen", "M", "ratio_or_gm")], b[, c("fun", "scen", "M", "ratio_or_gm")])
  d$tau <- sapply(d$scen, tau_scen); d$F <- fun_lab(d$fun)
  d$M <- factor(d$M, levels = names(MCOL)); d <- d[order(d$tau), ]
  lab <- d[d$M == "GCV", ]; lab$L <- sapply(SCEN, `[[`, "label")[lab$scen]
  ggplot(d, aes(tau, ratio_or_gm, colour = M)) + geom_hline(yintercept = 1, colour = INK, linewidth = 0.3) +
    geom_line(linewidth = 0.5) + geom_point(size = 1.6) +
    ggrepel::geom_text_repel(data = lab, aes(label = L), colour = MUTED, size = 2, min.segment.length = 0.2,
                             segment.size = 0.2, nudge_y = 0.08, seed = 1) +
    scale_x_log10(breaks = c(0.33, 1, 2, 4, 8, 12)) + scale_y_log10() +
    scale_colour_manual(values = MCOL, name = NULL) + facet_wrap(~ F) +
    labs(x = "Long-run variance factor \u03c4 = \u03a3 \u03c1(k) over all lags (log scale)",
         y = "ISE / ISE of the oracle (geometric mean)") +
    theme_rep() + guides(colour = guide_legend(nrow = 1))
}

## Fig. 9: exact (expected) criterion: offset of its minimiser from the MASE minimiser
fig_theory <- function(off, summ, scens = c("iid", "ar06", "ar085", "ma6")) {
  library(ggplot2)
  sp <- method_specs(CFG$n, 1)
  off <- off[off$method != "GCV" & off$scen %in% scens, ]
  off$family <- sapply(sp[off$method], `[[`, "family"); off$par <- sapply(sp[off$method], `[[`, "par")
  off <- off[off$family != "LOOCV", ]
  off$gap <- gap_size(off$family, off$par)
  L <- rbind(data.frame(off[, c("fun", "scen", "family", "gap")], d = off$d_all, V = "all points"),
             data.frame(off[, c("fun", "scen", "family", "gap")], d = off$d_int, V = "interior points only"))
  mc <- summ[summ$family %in% c("Block", "Buffered", "NCV") & summ$scen %in% scens, ]
  mc$gap <- gap_size(mc$family, mc$par)
  for (z in c("L", "mc")) { q <- get(z); q$S <- scen_lab(q$scen); q$F <- fun_lab(q$fun); assign(z, q) }
  ggplot(L, aes(gap, d, colour = family)) + geom_hline(yintercept = 0, colour = INK, linewidth = 0.3) +
    geom_line(aes(linetype = V), linewidth = 0.55) +
    geom_point(data = mc, aes(y = dlog10), size = 1.1, shape = 1) +
    scale_linetype_manual(values = c("all points" = "solid", "interior points only" = "22"), name = NULL) +
    scale_colour_manual(values = FAM_COL[c("Block", "Buffered", "NCV")], name = NULL) +
    scale_x_log10(breaks = c(3, 10, 30, 100)) + facet_grid(F ~ S) +
    labs(x = "Points omitted from each fit (log scale)",
         y = expression(log[10]~"offset of the selected" ~ lambda)) +
    theme_rep(8)
}

## Fig. 10: pointwise coverage of nominal 95% intervals
fig_coverage <- function(summ, best) {
  library(ggplot2)
  a <- summ[summ$method %in% c("GCV", "NCV_auto"), ]; a$M <- ifelse(a$method == "GCV", "GCV", "NCV-auto")
  b <- best; b$M <- paste0(b$family, " (best)")
  d <- rbind(a[, c("fun", "scen", "M", "cov_own", "cov_wood")], b[, c("fun", "scen", "M", "cov_own", "cov_wood")])
  L <- rbind(data.frame(d[, 1:3], cov = d$cov_own, V = "Standard errors returned by mgcv"),
             data.frame(d[, 1:3], cov = d$cov_wood, V = sprintf("Neighbourhood covariance, h = %d, same lambda", CFG$se_h)))
  L$S <- scen_lab(L$scen); L$F <- fun_lab(L$fun); L$M <- factor(L$M, levels = names(MCOL)); L$V <- factor(L$V, levels = unique(L$V))
  ggplot(L, aes(cov, S, colour = M)) + geom_vline(xintercept = 0.95, linetype = "22", colour = INK) +
    geom_point(size = 1.6, position = position_dodge(width = 0.6)) +
    scale_colour_manual(values = MCOL, name = NULL) + scale_x_continuous(limits = c(0.25, 1)) +
    facet_grid(F ~ V) + labs(x = "Mean pointwise coverage (nominal 0.95)", y = NULL) +
    theme_rep() + guides(colour = guide_legend(nrow = 1))
}

## Fig. 11: NCV-auto, selected h against the best fixed h
fig_auto <- function(res, best) {
  library(ggplot2)
  a <- res[res$method == "NCV_auto", ]; a$S <- scen_lab(as.character(a$scen)); a$F <- fun_lab(a$fun)
  b <- best[best$family == "NCV", ]; b$S <- scen_lab(b$scen); b$F <- fun_lab(b$fun)
  ggplot(a, aes(S, par)) + geom_boxplot(fill = "#c9bff5", colour = "#6a4ce2", outlier.size = 0.3, linewidth = 0.3, width = 0.6) +
    geom_point(data = b, aes(y = par), shape = 18, size = 2.8, colour = "#00b894") +
    facet_wrap(~ F) + labs(x = NULL, y = "Neighbourhood radius h") +
    theme_rep() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

## Fig. 12: computing time against n
fig_time <- function(tm) {
  library(ggplot2)
  L <- do.call(rbind, lapply(names(tm)[-1], function(m) data.frame(n = tm$n, t = tm[[m]], M = m)))
  L <- L[is.finite(L$t), ]
  lab <- c(GCV = "GCV", LOOCV = "LOOCV", Block_K10 = "Block b = 40", Buffered_h6 = "Buffered h = 6",
           NCV_h6 = "NCV h = 6", NCV_h24 = "NCV h = 24", naive_refit_one_lambda = "NCV h = 6 by refitting (one lambda)")
  col <- c("#3d3d3a", "#8a8983", "#257de0", "#f47230", "#00b894", "#008a17", "#ec4647")
  L$M <- factor(lab[L$M], levels = lab)
  ggplot(L, aes(n, t, colour = M)) + geom_line(linewidth = 0.6) + geom_point(size = 1.4) +
    scale_x_log10(breaks = unique(tm$n)) + scale_y_log10() +
    scale_colour_manual(values = setNames(col, lab), name = NULL) +
    labs(x = "n (log scale)", y = "Seconds (log scale)") + theme_rep() + theme(legend.position = "right")
}

## ---- 11. LaTeX tables -------------------------------------------------------------------------
fmt_ci <- function(c, lo, hi) { z <- function(v) { v <- round(v); v[v == 0] <- 0; v }
  sprintf("$%+.0f$ {\\scriptsize[%+.0f, %+.0f]}", z(c), z(lo), z(hi)) }
write_tex <- function(lines, name) {
  dir.create(file.path(CFG$out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
  writeLines(gsub("\\+", "{+}", lines, fixed = FALSE), file.path(CFG$out_dir, "tables", paste0(name, ".tex")))
}

make_tables <- function(summ, best, lm) {
  o <- scen_order()
  ## Table: processes
  rows <- sapply(o, function(s) { r <- acf_theory(s, 10)
    sprintf("%s & %s & %s & %.2f & %.2f & %.2f & %.2f \\\\", SCEN[[s]]$label,
            if (length(SCEN[[s]]$ar)) paste(SCEN[[s]]$ar, collapse = ", ") else "--",
            if (length(SCEN[[s]]$ma)) paste(SCEN[[s]]$ma, collapse = ", ") else "--",
            r[2], r[3], r[11], tau_scen(s)) })
  write_tex(rows, "tab_processes")
  ## Table: best of each family vs GCV (dagger: more than 25% of the fits stopped at a
  ## local, not global, minimum of the criterion)
  locpct <- tapply(lm$local, paste(lm$fun, lm$scen, lm$method), mean)
  rows <- unlist(lapply(c("m1", "m2"), function(fn) c(sprintf("\\multicolumn{6}{l}{\\textit{%s}} \\\\", if (fn == "m1") "$m_1$" else "$m_2$"),
    sapply(o, function(s) {
      g <- function(fam) best[best$fun == fn & best$scen == s & best$family == fam, ]
      au <- summ[summ$fun == fn & summ$scen == s & summ$method == "NCV_auto", ]
      gc <- summ[summ$fun == fn & summ$scen == s & summ$method == "GCV", ]
      cell <- function(q, show_par = TRUE) {
        lp <- locpct[paste(fn, s, q$method)]
        paste0(fmt_ci(q$chg, q$lo, q$hi), if (show_par) sprintf(" (%g)", q$par) else "",
               if (show_par && isTRUE(lp > 0.25)) "$^\\dagger$" else "") }
      sprintf("%s & %.2f & %s & %s & %s & %s \\\\", SCEN[[s]]$label, gc$ratio_or_gm,
              cell(g("Block")), cell(g("Buffered")), cell(g("NCV")), cell(au, FALSE))
    }))))
  write_tex(rows, "tab_best")
  ## Table: local minima
  lm$family <- sapply(method_specs(CFG$n, 1)[lm$method], `[[`, "family")
  lm$family[lm$method == "GCV"] <- "GCV"
  agg <- do.call(rbind, lapply(split(lm, list(lm$fun, lm$method), drop = TRUE), function(d) {
    by_s <- tapply(d$local, d$scen, mean)
    data.frame(fun = d$fun[1], method = d$method[1], pct = 100 * mean(d$local), worst = 100 * max(by_s),
               worst_s = names(by_s)[which.max(by_s)],
               ise_chg = 100 * max(abs(tapply(log(d$ise_global / d$ise), d$scen, function(v) exp(mean(v)) - 1))),
               toosmall = 100 * mean(d$d_global[d$local] < 0))
  }))
  agg <- agg[order(match(agg$method, METHOD_LEVELS), agg$fun), ]
  w <- reshape(agg[, c("fun", "method", "pct", "worst", "ise_chg")], idvar = "method", timevar = "fun", direction = "wide")
  rows <- sprintf("%s & %.1f & %.0f & %.0f & %.1f & %.0f & %.0f \\\\", method_lab(w$method),
                  w$pct.m1, w$worst.m1, w$ise_chg.m1, w$pct.m2, w$worst.m2, w$ise_chg.m2)
  write_tex(rows, "tab_minima")
  write.csv(agg, file.path(CFG$out_dir, "local_minima_summary.csv"), row.names = FALSE)
  ## Appendix: geometric-mean ISE / oracle, every method
  for (fn in c("m1", "m2")) {
    s <- summ[summ$fun == fn, ]
    rows <- sapply(METHOD_LEVELS, function(m) paste0(method_lab(m), " & ",
      paste(sprintf("%.2f", s$ratio_or_gm[match(paste(o, m), paste(s$scen, s$method))]), collapse = " & "), " \\\\"))
    write_tex(rows, paste0("tab_all_", fn))
  }
  invisible(TRUE)
}

## ---- 12. Execution ------------------------------------------------------------------------------
RUN_CHECKS  <- TRUE
RUN_MAIN    <- TRUE     # about 2 hours on 2 cores (B = 200, 9 processes x 2 functions)
RUN_EXACT   <- TRUE     # exact criteria on a grid: about 15 minutes
RUN_TIMING  <- TRUE
RUN_REPORT  <- TRUE     # summaries, tables and figures

if (sys.nframe() == 0L) {
  NEI_FMT <- detect_nei_format()
  cat(sprintf("R %s, mgcv %s, nei format: %s\n", getRversion(), packageVersion("mgcv"), NEI_FMT))
  dir.create(CFG$out_dir, showWarnings = FALSE)
  if (RUN_CHECKS) sanity_checks()
  if (RUN_MAIN)   run_study(B = CFG$B, tag = "main")
  if (RUN_EXACT)  run_exact()
  if (RUN_TIMING) run_timing()
  if (RUN_REPORT) {
    library(ggplot2)
    res  <- load_results("main")
    summ <- summarise_results(res); best <- best_of_family(summ)
    write.csv(res,  file.path(CFG$out_dir, "raw_main.csv"), row.names = FALSE)
    write.csv(summ, file.path(CFG$out_dir, "summary_main.csv"), row.names = FALSE)
    write.csv(best, file.path(CFG$out_dir, "best_of_family.csv"), row.names = FALSE)
    ex  <- run_exact(); off <- theory_offsets(ex)
    write.csv(off, file.path(CFG$out_dir, "theory_offsets.csv"), row.names = FALSE)
    lm  <- local_minima(ex, res)
    write.csv(lm, file.path(CFG$out_dir, "local_minima.csv"), row.names = FALSE)
    tm  <- run_timing()
    make_tables(summ, best, lm)
    save_fig("fig01_acf", fig_acf(), h = 3.6)
    save_fig("fig02_example", fig_example(res, best), h = 2.6)
    save_fig("fig03_criteria", fig_criteria(), h = 3)
    save_fig("fig04_lambda", fig_lambda(res, best), h = 5.2)
    save_fig("fig05_heatmap", fig_heatmap(summ), h = 4.4)
    save_fig("fig06_best", fig_best(res, best), h = 5.2)
    save_fig("fig07_tradeoff", fig_tradeoff(summ), h = 3.6)
    save_fig("fig08_strength", fig_strength(summ, best), h = 3.2)
    save_fig("fig09_theory", fig_theory(off, summ), h = 3.6)
    save_fig("fig10_coverage", fig_coverage(summ, best), h = 5)
    save_fig("fig11_auto", fig_auto(res, best), h = 2.8)
    save_fig("fig12_time", fig_time(tm), w = 6.3, h = 2.6)
  }
}
