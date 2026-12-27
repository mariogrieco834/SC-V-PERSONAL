## =============================================================================
## scripts/local_minima.R
## Post-processing of the main study (no new simulation):
##   1. how often mgcv stops away from the global minimum of the CV criterion
##      (Table tab:minima of the report);
##   2. mean ISE with the lambda of mgcv and with the global minimiser;
##   3. contribution of the boundary points to the NCV criterion.
##
## Needs results/raw_main.csv, written by scripts/main.R.
## Run from the project root:
##   Rscript scripts/local_minima.R
## =============================================================================

source("scripts/main.R")   # only defines the functions: the study is not run

RHO     <- seq(-8, 22, by = 0.25)   # grid of log(lambda)
TOL_RHO <- 0.75                     # minimum distance in log(lambda)
TOL_V   <- 0.001                    # minimum relative excess of the criterion

res <- read.csv(file.path(CFG$out_dir, "raw_main.csv"))
res <- res[res$family %in% c("Block", "Buffered", "NCV"), ]

## The design is the same in every data set, so the matrices that give the
## cross-validation residuals depend only on lambda and on the scheme.
P     <- get_matrices(fit_gam(gen_data("m1", "iid", 1), "GCV.Cp"))
specs <- method_specs(CFG$n)
meths <- unique(res$method)

keys <- expand.grid(rep = seq_len(CFG$B), scen = names(SCEN), fun = names(FUNS),
                    stringsAsFactors = FALSE)
Y  <- mapply(function(f, s, b) gen_data(f, s, b)$y, keys$fun, keys$scen, keys$rep)
FX <- sapply(FUNS, function(f) f(seq(0, 1, length.out = CFG$n)))
F0 <- FX[, keys$fun]

## Exact criterion (one matrix per method: grid x data sets) and ISE
crit <- setNames(lapply(meths, function(m) matrix(NA_real_, length(RHO), ncol(Y))), meths)
ise  <- matrix(NA_real_, length(RHO), ncol(Y))
for (j in seq_along(RHO)) {
  H <- hat_matrix(P, exp(RHO[j]))
  ise[j, ] <- colMeans((H %*% Y - F0)^2)
  for (m in meths) crit[[m]][j, ] <- colMeans((G_matrix(H, specs[[m]]$nei) %*% Y)^2)
}

## ---- 1. Selections far from the global minimum ------------------------------

id  <- paste(keys$fun, keys$scen, keys$rep)
out <- do.call(rbind, lapply(meths, function(m) {
  r <- res[res$method == m, ]
  r <- r[match(id, paste(r$fun, r$scen, r$rep)), ]
  V <- crit[[m]]
  g <- apply(V, 2, which.min)
  rho_mgcv <- pmin(pmax(log(r$lambda), min(RHO)), max(RHO))
  v_mgcv <- vapply(seq_len(ncol(V)), function(i)
    exp(spline(RHO, log(V[, i]), xout = rho_mgcv[i])$y), 0)
  v_min <- V[cbind(g, seq_along(g))]
  far   <- abs(rho_mgcv - RHO[g]) > TOL_RHO & v_mgcv > (1 + TOL_V) * v_min
  data.frame(keys, method = m, family = r$family, par = r$par,
             rho_mgcv = rho_mgcv, rho_global = RHO[g], excess = v_mgcv / v_min - 1,
             non_global = far, too_small = far & rho_mgcv < RHO[g],
             ise_mgcv = r$ise, ise_global = ise[cbind(g, seq_along(g))])
}))
write.csv(out, file.path(CFG$out_dir, "local_minima_raw.csv"), row.names = FALSE)

## ---- 2. Summary by function and method --------------------------------------

tab <- aggregate(cbind(non_global = 100 * non_global, too_small = 100 * too_small,
                       ise_mgcv, ise_global) ~ method + family + par + fun, data = out, FUN = mean)
tab <- tab[order(tab$fun, tab$family, tab$par), ]
write.csv(tab, file.path(CFG$out_dir, "local_minima.csv"), row.names = FALSE)
print(tab, digits = 3, row.names = FALSE)

## ---- 3. Boundary effect in NCV, independent errors --------------------------

h    <- CFG$se_h
edge <- c(seq_len(h), (CFG$n - h + 1):CFG$n)
bnd  <- do.call(rbind, lapply(names(FUNS), function(fn) {
  f <- FX[, fn]
  E <- t(sapply(RHO, function(r) {
    H <- hat_matrix(P, exp(r))
    G <- G_matrix(H, specs[[paste0("NCV_h", h)]]$nei)
    b2 <- as.numeric(G %*% f)^2                            # squared bias, by point
    e  <- b2 + CFG$sigma_eps^2 * rowSums(G^2)              # expected criterion, by point
    c(all = mean(e), interior = mean(e[-edge]), share = sum(b2[edge]) / sum(b2),
      mise = mean((H %*% f - f)^2) + CFG$sigma_eps^2 * sum(H^2) / CFG$n)
  }))
  best <- function(v) RHO[which.min(v)]
  data.frame(fun = fn, h = h, rho_optimal = best(E[, "mise"]),
             edge_share_bias2 = E[which.min(E[, "mise"]), "share"],
             dlog10_all      = (best(E[, "all"])      - best(E[, "mise"])) / log(10),
             dlog10_interior = (best(E[, "interior"]) - best(E[, "mise"])) / log(10))
}))
write.csv(bnd, file.path(CFG$out_dir, "boundary_effect.csv"), row.names = FALSE)
print(bnd, digits = 3, row.names = FALSE)
