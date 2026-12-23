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

library(mgcv)
library(parallel)

## ---- 0. Configuration --------------------------------------------------------
CFG <- list(
  n         = 400,                         # number of observation
  B         = 200,                         # montecarlo iteration
  k_basis   = 40,                          # number of splines
  sigma_eps = 0.6,                         # sd of the errors
  burn      = 500,                         # burn-in of the ARMA recursion
  
  #settings for CV
  block_K   = c(40, 20, 10, 5, 4),         # Block CV: number of contiguous folds (block size n/K)
  buf_K     = 10,                          # Buffered CV: 10 blocks of 40 points 
  buf_h     = c(2, 6, 12, 24, 40),         #plus h removed points on each side (h = 0 is BLK_K10)
  ncv_h     = c(1, 2, 6, 12, 24, 40),      # NCV: predict i, remove {i-h, ..., i+h}

  #questa parte non ho capito a cosa serve in NCV
  auto_pilot = 12,                         # NCV-auto: pilot neighbourhood
  auto_thr  = 0.05,                        # NCV-auto: h = last lag with |acf| >= thr
  auto_max  = 40,
  se_h      = 24,                          # neighbourhood of the dependence-aware covariance
  
  
  out_dir   = "results",
  fig_dir   = "figs",
  n_cores   = max(1, parallel::detectCores() - 1) #parallelization for montecarlo excecution
)

## Error Scenarios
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

## Rescaling for ARMA errors
sigma_eta <- function(ar, ma, sigma_eps) {
  if (length(ar) + length(ma) == 0) return(sigma_eps) #iid scenario
  psi <- ARMAtoMA(ar = ar, ma = ma, lag.max = 1000)
  sigma_eps / sqrt(1 + sum(psi^2))
}

# Construction of errors
arma_filter <- function(z, ar, ma) {
  p <- length(ar); q <- length(ma)
  u <- z
  #if error is MA
  if (q > 0) {
    u[1:q] <- 0
    for (t in (q + 1):length(z)) u[t] <- z[t] + sum(ma * z[(t - 1):(t - q)])
  }
  if (p == 0) return(u)
  e <- numeric(length(z))
  #if error is AR
  for (t in seq_along(z)) {
    k <- min(p, t - 1)
    e[t] <- u[t] + if (k > 0) sum(ar[1:k] * e[(t - 1):(t - k)]) else 0
  }
  e
}

#Error generation*correction for sd
gen_errors <- function(n, scen_id, z, sigma_eps = CFG$sigma_eps, burn = CFG$burn) {
  sc <- SCEN[[scen_id]]
  e  <- arma_filter(z, sc$ar, sc$ma) * sigma_eta(sc$ar, sc$ma, sigma_eps)
  e[(burn + 1):(burn + n)]
}

## Data generation. All scenarios use the same seed, so that different methods can be compared
gen_data <- function(fun_id, scen_id, b, n = CFG$n) {
  set.seed(b)
  z <- rnorm(n + CFG$burn)
  x <- seq(0, 1, length.out = n)
  f <- FUNS[[fun_id]](x)
  data.frame(x = x, f = f, y = f + gen_errors(n, scen_id, z))
}
##BOH io questa non la metterei
## Theoretical autocorrelation of each process (lag 0..L)
acf_theory <- function(scen_id, L) {
  sc <- SCEN[[scen_id]]
  if (length(sc$ar) + length(sc$ma) == 0) return(c(1, rep(0, L)))
  as.numeric(ARMAacf(sc$ar, sc$ma, lag.max = L))[1:(L + 1)]
}

## ---- 2. Cross-validation schemes as neighbourhood structures ----------------------
## Every scheme is represented as a list of (a_k and d_k) for every fold k
## a_k: points to be excluded from the fit
## d_k: points to be validated 

# Unpack list of a_k and d_k into a single list of excluded and included for fit and validation
# ma and md contain ending indices for blocks
nei_from_lists <- function(d_list, a_list)
  list(d = unlist(d_list, use.names = FALSE), md = cumsum(lengths(d_list)),
       a = unlist(a_list, use.names = FALSE), ma = cumsum(lengths(a_list)))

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

## Random 10-fold CV (folds drawn independently of the replicate's data seed)
nei_random <- function(n, K, b) {
  set.seed(1e6 + b)
  fold   <- sample(rep_len(seq_len(K), n))
  d_list <- lapply(seq_len(K), function(k) sort(which(fold == k)))
  nei_from_lists(d_list, d_list)
}

#da eliminare
nei_loo <- function(n) nei_from_lists(as.list(seq_len(n)), as.list(seq_len(n)))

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
METHOD_LEVELS <- c("GCV", "LOOCV", "RAND10", paste0("BLK_K", CFG$block_K),
                   paste0("BUF_h", CFG$buf_h), paste0("NCV_h", CFG$ncv_h), "NCV_auto")

## ---- 3. Fitting and the linear smoother ------------------------------------------
fit_gam <- function(dat, method, nei = NULL, sp = NULL) {
  gam(y ~ s(x, k = CFG$k_basis, bs = "cr"), data = dat,
      method = method, sp = sp, nei = nei,
      control = gam.control(ncv.threads = 1))
}

# X and S from a fitted gam (they only depend on x, not on y or lambda)
get_matrices <- function(mod) {
  X <- predict(mod, type = "lpmatrix")
  S <- matrix(0, ncol(X), ncol(X))
  S[-1, -1] <- mod$smooth[[1]]$S[[1]]
  list(X = X, S = S, XtX = t(X) %*% X)
}

#fitted curve for a given lambda
fhat_lambda <- function(P, y, lambda) {
  A <- P$XtX + lambda * P$S
  b <- t(P$X) %*% y
  beta <- solve(A, b)
  as.numeric(P$X %*% beta)
}

# H such that fhat = H y
hat_matrix <- function(P, lambda) {
  A <- P$XtX + lambda * P$S
  P$X %*% solve(A, t(P$X))
}

# standard errors of the curve, assuming independent errors
se_standard <- function(P, y, lambda) {
  A_inv <- solve(P$XtX + lambda * P$S)
  fhat <- fhat_lambda(P, y, lambda)
  
  edf <- sum(diag(A_inv %*% P$XtX))
  sigma2 <- sum((y - fhat)^2) / (length(y) - edf)
  
  V <- sigma2 * A_inv                        # covariance of beta
  se <- sqrt(diag(P$X %*% V %*% t(P$X)))
  list(fit = fhat, se = se, edf = edf)
}


# best possible lambda for this data set (uses the true f)
oracle <- function(P, dat, rho_ref) {
  ise <- function(rho) {
    fhat <- fhat_lambda(P, dat$y, exp(rho))
    mean((fhat - dat$f)^2)
  }
  
  # grid search on rho = log(lambda), then refine around the best point
  grid <- seq(rho_ref - 12, rho_ref + 12, by = 0.25)
  values <- sapply(grid, ise)
  best <- which.min(values)
  opt <- optimize(ise, c(grid[best] - 0.25, grid[best] + 0.25))
  
  list(lambda = exp(opt$minimum), ise = opt$objective,
       at_edge = best == 1 || best == length(grid))
}

# choose h from the residuals of a pilot fit: last lag before the
# autocorrelation of a fitted AR(p) falls below thr
choose_h <- function(res, thr = CFG$auto_thr, hmax = CFG$auto_max) {
  fit <- ar(res, order.max = 10)
  if (fit$order == 0) return(0)
  
  rho <- ARMAacf(ar = fit$ar, lag.max = hmax + 1)[-1]   # remove lag 0
  for (h in 0:hmax) {
    if (abs(rho[h + 1]) < thr) return(h)
  }
  hmax
}

## ---- 4. One replicate: every method on the same data set -----------------------------
# one replicate: all methods on the same data set
one_rep <- function(fun_id, scen_id, b) {
  dat <- gen_data(fun_id, scen_id, b)
  n <- nrow(dat)
  specs <- method_specs(n, b)
  
  # fit every method
  mods <- list()
  for (nm in names(specs)) {
    mods[[nm]] <- fit_gam(dat, specs[[nm]]$method, specs[[nm]]$nei)
  }
  
  # NCV-auto: h chosen from the residuals of a pilot NCV fit
  pilot <- mods[[paste0("NCV_h", CFG$auto_pilot)]]
  h_auto <- choose_h(dat$y - fitted(pilot))
  mods$NCV_auto <- fit_gam(dat, "NCV", nei_ncv(n, h_auto))
  specs$NCV_auto <- list(family = "NCV-auto", par = h_auto)
  
  # oracle: same for all methods
  P <- get_matrices(mods$GCV)
  orc <- oracle(P, dat, log(mods$GCV$sp[[1]]))
  
  # share of points where the 95% interval contains the true curve
  coverage <- function(fhat, se) mean(abs(dat$f - fhat) <= 1.96 * se)
  
  # one row per method
  res <- NULL
  for (nm in names(mods)) {
    mod <- mods[[nm]]
    lambda <- mod$sp[[1]]
    pred <- predict(mod, se.fit = TRUE)
    fhat <- as.numeric(pred$fit)
    
    # three standard errors for the same curve
    se_own <- pred$se.fit                             # returned by mgcv
    se_std <- se_standard(P, dat$y, lambda)$se        # independent errors
    refit <- fit_gam(dat, "NCV", nei_ncv(n, CFG$se_h), sp = lambda)
    se_wood <- predict(refit, se.fit = TRUE)$se.fit   # NCV covariance
    
    res <- rbind(res, data.frame(
      fun = fun_id, scen = scen_id, rep = b, method = nm,
      family = specs[[nm]]$family, par = specs[[nm]]$par,
      lambda = lambda, edf = sum(mod$edf), ise = mean((fhat - dat$f)^2),
      cov_own = coverage(fhat, se_own),
      cov_std = coverage(fhat, se_std),
      cov_wood = coverage(fhat, se_wood),
      se_own = mean(se_own), se_std = mean(se_std), se_wood = mean(se_wood),
      lambda_or = orc$lambda, ise_or = orc$ise, or_edge = orc$at_edge))
  }
  res
}

# a failed replicate gives a message and NULL, without stopping the others
safe_rep <- function(b, fn, sc) {
  tryCatch(one_rep(fn, sc, b), error = function(e) {
    message("Error in ", fn, "/", sc, ", rep ", b, ": ", conditionMessage(e))
    NULL
  })
}

# objects to copy to the workers
EXPORTS <- c("CFG", "SCEN", "FUNS", "sigma_eta", "arma_filter", "gen_errors", "gen_data",
             "nei_from_lists", "nei_ncv", "nei_block", "nei_random",
             "method_specs", "fit_gam", "get_matrices", "fhat_lambda", "se_standard",
             "oracle", "choose_h", "one_rep", "safe_rep")

# B replicates for each function and scenario, one .rds file each.
# Existing files are skipped: delete them after changing B or the methods.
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
      
      res <- parLapplyLB(cl, 1:B, safe_rep, fn = fn, sc = sc)
      n_fail <- sum(sapply(res, is.null))
      if (n_fail > 0) warning(fn, "/", sc, ": ", n_fail, " failed replicates", immediate. = TRUE)
      
      saveRDS(do.call(rbind, res), out_file)
      message(fn, "/", sc, " done")
    }
  }
  load_results(tag)
}

# all results in one table
load_results <- function(tag = "main") {
  files <- list.files(file.path(CFG$out_dir, "sim"),
                      pattern = paste0("^", tag, "_.*\\.rds$"), full.names = TRUE)
  res <- do.call(rbind, lapply(files, readRDS))
  res$ise_ratio <- res$ise / res$ise_or
  res$dlog10 <- log10(res$lambda / res$lambda_or)
  res$method <- factor(res$method, levels = METHOD_LEVELS)
  res$scen <- factor(res$scen, levels = names(SCEN))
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

## ---- 7. Exact computations on a grid of lambda (no Monte Carlo noise) ------------------
## Every criterion except GCV is V(lambda) = |G_lambda y|^2 / n. Because X and S are the
## same for all data sets, G_lambda is computed once per lambda and applied to all
## 3600 data sets at once. This gives
##(a) the expected criterion E V = (|G m|^2 + tr(G Sigma G')) / n for each process and
##function, and the expected ISE (MASE) = (|m - H m|^2 + tr(H Sigma H)) / n;
##(b) the exact criterion curve of every simulated data set, to check whether mgcv
##found the global minimum.
EXACT_METHODS <- c("LOOCV", paste0("BLK_K", CFG$block_K), paste0("BUF_h", CFG$buf_h),
                   paste0("NCV_h", CFG$ncv_h))

## points that are not affected by the boundary: the two outer blocks for block schemes,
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

# y and true curve of every simulated data set, one row per data set
all_data_matrix <- function() {
  key <- expand.grid(rep = 1:CFG$B, scen = names(SCEN), fun = names(FUNS), stringsAsFactors = FALSE)
  Y <- matrix(NA, nrow(key), CFG$n)
  Ftrue <- matrix(NA, nrow(key), CFG$n)
  for (j in 1:nrow(key)) {
    dat <- gen_data(key$fun[j], key$scen[j], key$rep[j])
    Y[j, ] <-dat$y
    Ftrue[j, ] <-dat$f
  }
  list(key = key, Y = Y, Ftrue = Ftrue)
}

# expected ISE (MASE) and expected criteria for one lambda
# G_list: matrix G of every CV scheme, M: true curves, Sigma: error covariances,
# interior: points away from the boundary for every scheme
expected_values <- function(rho, H, G_list, M, Sigma, interior) {
  n <- nrow(H)
  IH <- diag(n) - H
  out <- NULL
  for (sc in names(SCEN)) {
    # variance terms: tr(A Sigma A') = sum((A Sigma) * A)
    var_fit <- sum((H %*% Sigma[[sc]]) * H)
    var_res <- sum((IH %*% Sigma[[sc]]) * IH)
    for (fn in names(FUNS)) {
      bias2 <- sum((IH %*% M[, fn])^2)
      mase <- (bias2 + var_fit) / n
      gcv <- n * (bias2 + var_res) / (n - sum(diag(H)))^2
      out <- rbind(out, data.frame(rho = rho, scen = sc, fun = fn, method = c("MASE", "GCV"),
                                   crit = c(mase, gcv), crit_int = NA, bias_edge = NA))
    }
    
    for (nm in names(G_list)) {
      G <- G_list[[nm]]
      inside <- interior[[nm]]
      variance <- rowSums((G %*% Sigma[[sc]]) * G)# one value per point
      for (fn in names(FUNS)) {
        bias2 <- as.numeric(G %*% M[, fn])^2# one value per point
        crit <- bias2 + variance
        out <- rbind(out, data.frame(rho = rho, scen = sc, fun = fn, method = nm,
                                     crit = mean(crit), crit_int = mean(crit[inside]),
                                     bias_edge = 1 - sum(bias2[inside]) / sum(bias2)))
      }
    }
  }
  out
}

# all criteria on a grid of rho = log(lambda), for the simulated data and in expectation
run_exact <- function(rho = seq(-6, 18, by = 0.1)) {
  file <- file.path(CFG$out_dir, "exact.rds")
  if (file.exists(file)) return(invisible(readRDS(file)))
  
  n <- CFG$n
  dat <- gen_data("m1", "iid", 1)# only x matter here
  P <- get_matrices(fit_gam(dat, "GCV.Cp"))
  specs <- method_specs(n, 1)
  sims <- all_data_matrix()
  
  # true curves and error covariance matrice
  M <- sapply(FUNS, function(f) f(dat$x))
  Sigma <- list()
  for (sc in names(SCEN)) Sigma[[sc]] <- CFG$sigma_eps^2 * toeplitz(acf_theory(sc, n - 1))
  
  interior <- list()
  for (nm in EXACT_METHODS) interior[[nm]] <- interior_points(nm, n)
  
  methods <- c("GCV", EXACT_METHODS)
  Vgrid <- array(NA, c(length(rho), length(methods), nrow(sims$Y)),
                 dimnames = list(NULL, methods, NULL))
  ISEgrid <- matrix(NA, length(rho), nrow(sims$Y))
  theory <- list()
  
  for (r in 1:length(rho)) {
    H <- hat_matrix(P, exp(rho[r]))
    
    # simulated data --> one data set per row, so H and G multiply from right
    fhat <- sims$Y %*% t(H)
    ISEgrid[r, ] <- rowMeans((fhat - sims$Ftrue)^2)
    Vgrid[r, "GCV", ] <- n * rowSums((sims$Y - fhat)^2) / (n - sum(diag(H)))^2
    
    G_list <- list()
    for (nm in EXACT_METHODS) {
      G_list[[nm]] <- G_matrix(H, specs[[nm]]$nei)
      Vgrid[r, nm, ] <- rowMeans((sims$Y %*% t(G_list[[nm]]))^2)
    }
    
    theory[[r]] <- expected_values(rho[r], H, G_list, M, Sigma, interior)
    if (r %% 20 == 0) message("exact grid: ", r, " / ", length(rho))
  }
  
  out <- list(rho = rho, key = sims$key, Vgrid = Vgrid, ISEgrid = ISEgrid,
              theory = do.call(rbind, theory))
  saveRDS(out, file)
  invisible(out)
}

## Argmin of a curve on the grid, refined by a parabola through the three nearest points
grid_argmin <- function(rho, v) {
  j <- which.min(v); q <- rho[j]
  if (j > 1 && j < length(v)) {
    y <- v[(j - 1):(j+1)]; den <-y[1] - 2*y[2] +y[3]
    if (den > 0) q <-q + (rho[2] - rho[1]) / 2 * (y[1]-y[3]) / den
  }
  q
}

# distance between the minimum of each expected criterion and the best lambda (log10)
theory_offsets <- function(ex) {
  out <- NULL
  for (fn in names(FUNS)) {
    for (sc in names(SCEN)) {
      d <- ex$theory[ex$theory$fun == fn & ex$theory$scen == sc, ]
      mase <- d[d$method == "MASE", ]
      rho_best <- grid_argmin(mase$rho, mase$crit)
      
      for (m in c("GCV", EXACT_METHODS)) {
        q <- d[d$method == m, ]
        rho_all <- grid_argmin(q$rho, q$crit)
        rho_int <- NA                                    # GCV has no interior version
        if (m != "GCV") rho_int <- grid_argmin(q$rho, q$crit_int)
        
        nearest <- which.min(abs(q$rho - rho_all))
        out <- rbind(out, data.frame(
          scen = sc, fun = fn, method = m,
          d_all = (rho_all - rho_best) / log(10),
          d_int = (rho_int - rho_best) / log(10),
          bias_edge = q$bias_edge[nearest]))
      }
    }
  }
  out
}

# did mgcv stop at the global minimum of the criterion?
# local = TRUE if the grid minimum is lower by more than min_drop (relative)
# and further than min_dist in log(lambda)
local_minima <- function(ex, res, min_drop = 0.01, min_dist = 0.5) {
  res <- res[res$method %in% dimnames(ex$Vgrid)[[2]], ]
  method <- as.character(res$method)
  rho <- ex$rho
  
  # column of Vgrid that contains the data set of each fit
  id <- match(paste(res$fun, res$scen, res$rep),
              paste(ex$key$fun, ex$key$scen, ex$key$rep))
  
  N <- nrow(res)
  local <- logical(N)
  at_edge <- logical(N)
  d_global <- numeric(N)
  ise_global <- res$ise
  
  for (i in 1:N) {
    V <- ex$Vgrid[, method[i], id[i]]
    j <- which.min(V)                                    # global minimum on the grid
    
    # value of the criterion at mgcv's lambda (kept inside the grid)
    rho_mgcv <- log(res$lambda[i])
    rho_in <- min(max(rho_mgcv, min(rho)), max(rho))
    V_mgcv <- spline(rho, V, xout = rho_in)$y
    
    lower <- V[j] < (1 - min_drop) * V_mgcv
    far <- abs(rho[j] - rho_mgcv) > min_dist
    local[i] <- lower && far
    if (local[i]) ise_global[i] <- ex$ISEgrid[j, id[i]]
    
    d_global[i] <- (rho_mgcv - rho[j]) / log(10)
    at_edge[i] <- j == 1 || j == length(rho)
  }
  
  data.frame(fun = res$fun, scen = as.character(res$scen), rep = res$rep, method = method,
             local = local, d_global = d_global, ise = res$ise, ise_global = ise_global,
             global_at_edge = at_edge)
}


## ---- 9. Summaries -------------------------------------------------------------------------
mcse <- function(v) sd(v) / sqrt(length(v))
gm_change <- function(r) {                         # r = paired ISE ratios
  D <- log(r); s <- sd(D) / sqrt(length(D))
  c(chg = 100 * (exp(mean(D)) - 1), lo = 100 * (exp(mean(D) - 1.96 * s) - 1),
    hi = 100 * (exp(mean(D) + 1.96 * s) - 1), win = 100 * mean(D < 0))
}

# one row per function, process and method (averages over the replicates)
summarise_results <- function(res) {
  out <- NULL
  for (fn in names(FUNS)) {
    for (sc in names(SCEN)) {
      d_all <- res[res$fun == fn & res$scen == sc, ]
      gcv <- d_all[d_all$method == "GCV", ]
      
      for (m in METHOD_LEVELS) {
        d <- d_all[d_all$method == m, ]
        if (nrow(d) == 0) next
        
        # ISE against GCV on the same data sets
        ise_gcv <- gcv$ise[match(d$rep, gcv$rep)]
        change <- gm_change(d$ise / ise_gcv)
        
        # NCV-auto has a different h in every replicate
        auto <- m == "NCV_auto"
        par <- if (auto) NA else d$par[1]
        h_auto <- if (auto) median(d$par) else NA
        
        info <- data.frame(fun = fn, scen = sc, method = m, family = d$family[1],
                           par = par, R = nrow(d))
        ise <- data.frame(ratio_or_med = median(d$ise_ratio),
                          ratio_or_gm = exp(mean(log(d$ise_ratio))),
                          ise_mean = mean(d$ise), ise_mcse = mcse(d$ise),
                          chg = change[["chg"]], lo = change[["lo"]],
                          hi = change[["hi"]], win = change[["win"]])
        lambda <- data.frame(dlog10 = mean(d$dlog10), dlog10_mcse = mcse(d$dlog10),
                             dlog10_sd = sd(d$dlog10), edf = mean(d$edf))
        cover <- data.frame(cov_own = mean(d$cov_own), cov_std = mean(d$cov_std),
                            cov_wood = mean(d$cov_wood),
                            cov_mcse = max(mcse(d$cov_own), mcse(d$cov_wood)),
                            se_own = mean(d$se_own), se_std = mean(d$se_std),
                            se_wood = mean(d$se_wood))
        
        out <- rbind(out, cbind(info, ise, lambda, cover,
                                rmse = sqrt(mean(d$ise)), h_auto_med = h_auto))
      }
    }
  }
  out
}

# best parameter of each family, chosen with the oracle:
# smallest geometric mean of ISE/ISE_oracle
best_of_family <- function(summ) {
  out <- NULL
  for (fn in names(FUNS)) {
    for (sc in names(SCEN)) {
      for (fam in c("Block", "Buffered", "NCV")) {
        d <- summ[summ$fun == fn & summ$scen == sc & summ$family == fam, ]
        out <- rbind(out, d[which.min(d$ratio_or_gm), ])
      }
    }
  }
  out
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
  d <- gen_data(fn, sc, b); n <- nrow(d); P <- get_matrices(fit_gam(d, "GCV.Cp"))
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

## ---- 11. LaTeX tables -------------------------------------------------------------------------
## Each table is saved as rows "a & b & c \\" in results/tables/<name>.tex.
## The header of each table is written in the report.

# one row of a LaTeX table
tex_row <- function(cells) paste(paste(cells, collapse = " & "), "\\\\")

write_tex <- function(rows, name) {
  folder <- file.path(CFG$out_dir, "tables")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  rows <- gsub("+", "{+}", rows, fixed = TRUE)
  writeLines(rows, file.path(folder, paste0(name, ".tex")))
}

# change in percent with its 95% interval; adding 0 turns -0 into 0
fmt_ci <- function(est, lo, hi) {
  v <- round(c(est, lo, hi)) + 0
  sprintf("$%+.0f$ {\\scriptsize[%+.0f, %+.0f]}", v[1], v[2], v[3])
}

make_tables <- function(summ, best, minima) {
  scens <- scen_order()
  
  # 1. error processes: coefficients, autocorrelation at lags 1, 2, 10, and tau
  rows <- c()
  for (sc in scens) {
    p <- SCEN[[sc]]
    r <- acf_theory(sc, 10)                    # r[1] is lag 0
    ar <- if (length(p$ar) > 0) paste(p$ar, collapse = ", ") else "--"
    ma <- if (length(p$ma) > 0) paste(p$ma, collapse = ", ") else "--"
    nums <- sprintf("%.2f", c(r[2], r[3], r[11], tau_scen(sc)))
    rows <- c(rows, tex_row(c(p$label, ar, ma, nums)))
  }
  write_tex(rows, "tab_processes")
  
  # 2. best of each family against GCV
  #    dagger: more than 25% of the fits stopped at a local minimum
  rows <- c()
  for (fn in names(FUNS)) {
    title <- if (fn == "m1") "$m_1$" else "$m_2$"
    rows <- c(rows, sprintf("\\multicolumn{6}{l}{\\textit{%s}} \\\\", title))
    for (sc in scens) {
      gcv <- summ[summ$fun == fn & summ$scen == sc & summ$method == "GCV", ]
      auto <- summ[summ$fun == fn & summ$scen == sc & summ$method == "NCV_auto", ]
      cells <- c(SCEN[[sc]]$label, sprintf("%.2f", gcv$ratio_or_gm))
      for (fam in c("Block", "Buffered", "NCV")) {
        q <- best[best$fun == fn & best$scen == sc & best$family == fam, ]
        cell <- paste0(fmt_ci(q$chg, q$lo, q$hi), sprintf(" (%g)", q$par))
        local <- minima$local[minima$fun == fn & minima$scen == sc & minima$method == q$method]
        if (isTRUE(mean(local) > 0.25)) cell <- paste0(cell, "$^\\dagger$")
        cells <- c(cells, cell)
      }
      cells <- c(cells, fmt_ci(auto$chg, auto$lo, auto$hi))
      rows <- c(rows, tex_row(cells))
    }
  }
  write_tex(rows, "tab_best")
  
  # 3. local minima: % of fits, worst process, largest change of the ISE
  rows <- c()
  summary_minima <- NULL
  for (m in METHOD_LEVELS) {
    if (!(m %in% minima$method)) next
    cells <- method_lab(m)
    for (fn in names(FUNS)) {
      d <- minima[minima$fun == fn & minima$method == m, ]
      share <- tapply(d$local, d$scen, mean)                       # per process
      ise_chg <- tapply(log(d$ise_global / d$ise), d$scen, mean)
      pct <- 100 * mean(d$local)
      worst <- 100 * max(share)
      chg <- 100 * max(abs(exp(ise_chg) - 1))
      cells <- c(cells, sprintf("%.1f", pct), sprintf("%.0f", worst), sprintf("%.0f", chg))
      summary_minima <- rbind(summary_minima, data.frame(
        fun = fn, method = m, pct = pct, worst = worst, worst_s = names(which.max(share)),
        ise_chg = chg, toosmall = 100 * mean(d$d_global[d$local] < 0)))
    }
    rows <- c(rows, tex_row(cells))
  }
  write_tex(rows, "tab_minima")
  write.csv(summary_minima, file.path(CFG$out_dir, "local_minima_summary.csv"), row.names = FALSE)
  
  # 4. appendix: ISE / oracle (geometric mean) for every method
  for (fn in names(FUNS)) {
    rows <- c()
    for (m in METHOD_LEVELS) {
      s <- summ[summ$fun == fn & summ$method == m, ]
      ratio <- s$ratio_or_gm[match(scens, s$scen)]
      rows <- c(rows, tex_row(c(method_lab(m), sprintf("%.2f", ratio))))
    }
    write_tex(rows, paste0("tab_all_", fn))
  }
}

## ---- 12. Execution ------------------------------------------------------------------------------
RUN_MAIN    <- TRUE     # about 2 hours on 2 cores (B = 200, 9 processes x 2 functions)
RUN_EXACT   <- TRUE     # exact criteria on a grid: about 15 minutes
RUN_REPORT  <- TRUE     # summaries, tables and figures

if (sys.nframe() == 0L) {
  cat(sprintf("R %s, mgcv %s\n", getRversion(), packageVersion("mgcv")))
  dir.create(CFG$out_dir, showWarnings = FALSE)
  if (RUN_MAIN)   run_study(B = CFG$B, tag = "main")
  if (RUN_EXACT)  run_exact()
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
  }
}