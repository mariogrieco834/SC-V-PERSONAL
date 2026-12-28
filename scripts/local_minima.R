# Local minima of the CV criteria and boundary effect in NCV
# Uses results/raw_main.csv, so scripts/main.R has to be run first
# Run from the project root: Rscript scripts/local_minima.R

source("scripts/main.R")   # only loads the functions

rho <- seq(-8, 22, by = 0.25)   # grid of log(lambda)
n <- CFG$n

res <- read.csv(file.path(CFG$out_dir, "raw_main.csv"))
res <- res[res$family %in% c("Block", "Buffered", "NCV"), ]
methods <- unique(res$method)
specs <- method_specs(n)

# x is the same in all data sets, so for a given lambda the hat matrix is always the same
# and the criterion can be computed for all the data sets together (columns of Y)
P <- get_matrices(fit_gam(gen_data("m1", "iid", 1), "GCV.Cp"))
sets <- expand.grid(rep = 1:CFG$B, scen = names(SCEN), fun = names(FUNS), stringsAsFactors = FALSE)
Y <- matrix(0, n, nrow(sets))
Ftrue <- matrix(0, n, nrow(sets))
for (i in 1:nrow(sets)) {
  d <- gen_data(sets$fun[i], sets$scen[i], sets$rep[i])
  Y[, i] <- d$y
  Ftrue[, i] <- d$f
}

ise <- matrix(0, length(rho), nrow(sets))
crit <- list()
for (m in methods) crit[[m]] <- ise
for (j in 1:length(rho)) {
  H <- hat_matrix(P, exp(rho[j]))
  ise[j, ] <- colMeans((H %*% Y - Ftrue)^2)
  for (m in methods) {
    crit[[m]][j, ] <- colMeans((G_matrix(H, specs[[m]]$nei) %*% Y)^2)
  }
}

# Compare the lambda of mgcv with the global minimum on the grid.
# It is counted as non global if log(lambda) differs by more than 0.75
# and the criterion is more than 0.1% higher
out <- NULL
for (m in methods) {
  r <- res[res$method == m, ]
  r <- r[match(paste(sets$fun, sets$scen, sets$rep), paste(r$fun, r$scen, r$rep)), ]
  rho_mgcv <- pmin(pmax(log(r$lambda), min(rho)), max(rho))

  rho_global <- excess <- ise_global <- numeric(nrow(sets))
  for (i in 1:nrow(sets)) {
    v <- crit[[m]][, i]
    k <- which.min(v)
    v_mgcv <- exp(spline(rho, log(v), xout = rho_mgcv[i])$y)
    rho_global[i] <- rho[k]
    excess[i] <- v_mgcv / v[k] - 1
    ise_global[i] <- ise[k, i]
  }
  non_global <- abs(rho_mgcv - rho_global) > 0.75 & excess > 0.001

  out <- rbind(out, data.frame(sets, method = m, family = r$family, par = r$par,
                               rho_mgcv, rho_global, excess, non_global,
                               too_small = non_global & rho_mgcv < rho_global,
                               ise_mgcv = r$ise, ise_global))
}
write.csv(out, file.path(CFG$out_dir, "local_minima_raw.csv"), row.names = FALSE)

# Percentages and mean ISE for each method
out$non_global <- 100 * out$non_global
out$too_small <- 100 * out$too_small
tab <- aggregate(cbind(non_global, too_small, ise_mgcv, ise_global) ~ method + family + par + fun,
                 data = out, FUN = mean)
tab <- tab[order(tab$fun, tab$family, tab$par), ]
write.csv(tab, file.path(CFG$out_dir, "local_minima.csv"), row.names = FALSE)
print(tab, digits = 3)

# Boundary effect: expected NCV criterion with i.i.d. errors,
# with all the points and without the first and last h
h <- CFG$se_h
edge <- c(1:h, (n - h + 1):n)
x <- seq(0, 1, length.out = n)
s2 <- CFG$sigma_eps^2

bnd <- NULL
for (fn in names(FUNS)) {
  f <- FUNS[[fn]](x)
  all <- interior <- share <- mise <- numeric(length(rho))
  for (j in 1:length(rho)) {
    H <- hat_matrix(P, exp(rho[j]))
    G <- G_matrix(H, nei_ncv(n, h))
    bias2 <- as.numeric(G %*% f)^2
    e <- bias2 + s2 * rowSums(G^2)
    all[j] <- mean(e)
    interior[j] <- mean(e[-edge])
    share[j] <- sum(bias2[edge]) / sum(bias2)
    mise[j] <- mean((H %*% f - f)^2) + s2 * sum(H^2) / n
  }
  k <- which.min(mise)
  bnd <- rbind(bnd, data.frame(fun = fn, h = h, rho_optimal = rho[k], edge_share_bias2 = share[k],
                               dlog10_all = (rho[which.min(all)] - rho[k]) / log(10),
                               dlog10_interior = (rho[which.min(interior)] - rho[k]) / log(10)))
}
write.csv(bnd, file.path(CFG$out_dir, "boundary_effect.csv"), row.names = FALSE)
print(bnd, digits = 3)
