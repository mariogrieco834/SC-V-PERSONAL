# Figures of the report
library(ggplot2)

theme_set(theme_bw(base_size = 10) + theme(legend.position = "bottom"))
#Same colors in all figures, black is the truth/oracle
cols <-c(GCV = "orange", LOOCV = "gray50", Block = "blue", Buffered = "red", NCV = "forestgreen")
best_labels<- c(GCV = "GCV", LOOCV = "LOOCV", Block = "Block (best)",
                 Buffered = "Buffered (best)", NCV = "NCV (best)")

scen_lab <-function(s) {
  labels<- sapply(SCEN, function(sc) sc$label)
  factor(labels[as.character(s)],levels = labels)
}

fun_lab<-function(f) ifelse(f =="m1", "m1 (smooth)", "m2 (local peak)")

method_lab <-function(m) {
  if (startsWith(m, "BLK_K")) return(paste("Block b =", CFG$n/as.numeric(sub("BLK_K", "", m))))
  m<- sub("BUF_h", "Buffered h = ", m)
  sub("NCV_h", "NCV h = ", m)
}
#Keep baseline methods and the best block, buffered and NCV of each setting
keep_best<- function(d, best, baseline) {
  is_best <- rep(FALSE, nrow(d))
  for (j in 1:nrow(best)) {
    is_best[d$fun == best$fun[j] & d$scen == best$scen[j] & d$method == best$method[j]] <- TRUE
  }
  d <-d[d$method %in% baseline |is_best, ]
  d$family<-factor(d$family, levels = names(cols))
  d$scen <- scen_lab(d$scen)
  d$fun <- fun_lab(d$fun)
  d
}

# Block, buffered and NCV with the number of points left out of each fit
add_gap <- function(summ) {
  s <- summ[summ$family %in% c("Block", "Buffered", "NCV"), ]
  s$gap <- s$par       # block: b
  i <-s$family =="Buffered"; s$gap[i]<-40 + 2 * s$par[i]
  i<- s$family == "NCV"; s$gap[i] <- 2 * s$par[i] + 1
  s$scen <- scen_lab(s$scen)
  s$fun<-fun_lab(s$fun)
  s}
# Fig 1: the true functions
fig_functions <- function() {
  x <- seq(0, 1, length.out = 400)
  d <- data.frame(x =  x, y =  c(FUNS$m1(x), FUNS$m2(x)),
                  fun = rep(fun_lab(c("m1", "m2")),  each = 400))
  ggplot(d, aes(x, y)) + geom_line() + facet_wrap(~  fun) + labs(y = "m(x)")
}

# Fig 2: GCV and NCV on three data sets (m1)
fig_example <- function(best) {
  # replicate with the median ISE / oracle ISE for GCV
  # (the 100st of the 200 ordered values)
  reps <- c(iid = 179, ar06 = 23, ar085 = 134)
  
  df <- NULL
  for (sc in names(reps)) {
    d <- gen_data("m1", sc, reps[sc])
    h<-best$par[best$fun == "m1" & best$scen == sc & best$family == "NCV"]
    d$gcv <-as.numeric(predict(fit_gam(d, "GCV.Cp")))
    d$ncv<-as.numeric(predict(fit_gam(d, "NCV", nei_ncv(CFG$n, h))))
    d$scen<-scen_lab(sc)
    df <-rbind(df, d)
  }

  ggplot(df, aes(x)) +
    geom_point(aes(y = y), colour = "gray", size = 0.5) +
    geom_line(aes(y = ncv, colour = "NCV (best h)"), linewidth = 1.2) +
    geom_line(aes(y = gcv, colour = "GCV")) +
    geom_line(aes(y = f, colour = "True function"), linetype = "dashed") +
    scale_colour_manual(values = c("GCV" = "orange", "NCV (best h)" = "forestgreen",
                                   "True function" = "black")) +
    facet_wrap(~ scen) +
    labs(x = "x", y = "y", colour = NULL)
}

# Fig 3: selected lambda / oracle lambda
fig_lambda <- function(res, best) {
  d <- keep_best(res, best, c("GCV", "LOOCV"))

  ggplot(d, aes(dlog10, scen, colour = family)) +
    geom_vline(xintercept = 0) +
    geom_boxplot(outlier.size = 0.3) +
    scale_y_discrete(limits = rev) +
    scale_colour_manual(values = cols, labels =best_labels) +
    facet_wrap(~ fun) +
    labs(x = expression(log[10](hat(lambda) /lambda[oracle])), y = NULL,colour = NULL)
}

# Fig 6: ISE against the number of omitted points (band: 95% Monte Carlo interval)
fig_tradeoff <- function(summ) {
  s <-add_gap(summ)
  s$lo <- s$ratio_or_mean- 1.96 * s$ratio_or_mcse
  s$hi <- s$ratio_or_mean +1.96 * s$ratio_or_mcse

  gcv <- summ[summ$method == "GCV", ]
  gcv$scen <- scen_lab(gcv$scen)
  gcv$fun <- fun_lab(gcv$fun)

  ggplot(s, aes(gap, ratio_or_mean, colour = family)) +
    geom_hline(yintercept = 1) +
    geom_hline(data = gcv, aes(yintercept = ratio_or_mean, colour = family), linetype = "dashed") +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = family), alpha = 0.2, colour = NA,show.legend = FALSE) +
    geom_line() +
    geom_point(size = 1) +
    scale_x_log10() +
    scale_y_log10() +
    scale_colour_manual(values = cols) +
    scale_fill_manual(values = cols) +
    facet_grid(scen ~ fun, scales = "free_y") +
    labs(x = "Number of omitted points", y = "Mean ISE / oracle ISE", colour = NULL)
}

# Fig 8: lambda against the number of omitted points (band: first to third quartile)
fig_lambda_gap <- function(summ) {
  s <- add_gap(summ[summ$scen %in% c("iid", "ar06", "ma6", "ar085"), ])

  ggplot(s, aes(gap, dlog10, colour = family)) +
    geom_hline(yintercept = 0) +
    geom_ribbon(aes(ymin = dlog10_q25, ymax = dlog10_q75, fill = family), alpha = 0.2,
                colour = NA, show.legend = FALSE) +
    geom_line() +
    geom_point(size = 1) +
    scale_x_log10() +
    scale_colour_manual(values = cols) +
    scale_fill_manual(values = cols) +
    facet_grid(fun ~ scen) +
    labs(x = "Number of omitted points",
         y = expression(log[10](hat(lambda) / lambda[oracle])), colour = NULL)
}

# Fig 9: CV criteria on one data set (m1, AR(1) with 0.85, replicate 12)
# Block CV with b = 40 has a local minimum here and mgcv stops there
fig_criteria <- function() {
  d <-gen_data("m1", "ar085", 12)
  n <-CFG$n
  P <- get_matrices(fit_gam(d,"GCV.Cp"))
  rho <- seq(-2.3, 16, by = 0.1) # log(lambda)

  ise <-gcv <-numeric(length(rho))
  for (j in 1:length(rho)) {
    H <- hat_matrix(P, exp(rho[j]))
    fhat <- H %*% d$y
    ise[j] <- mean((fhat - d$f)^2)
    gcv[j] <- n * sum((d$y - fhat)^2) / (n - sum(diag(H)))^2
  }
  nei <- list("Block b = 40" = nei_block(n, 10), "Buffered h = 6"= nei_block(n, 10, 6),
              "NCV h = 6" = nei_ncv(n, 6), "NCV h = 24"= nei_ncv(n, 24))
  crit <-list("ISE" = ise, "GCV" = gcv)
  lambda<- c("GCV" = fit_gam(d, "GCV.Cp")$sp[[1]])
  for (m in names(nei)) {
    crit[[m]]<- crit_exact(P, d$y,nei[[m]], rho)
    lambda[m] <- fit_gam(d, "NCV", nei[[m]])$sp[[1]]
  }

  #log of each criterion, rescalated to [0, 1]
  df <-NULL
  selected <- NULL
  for (m in names(crit)) {
    v <- log(crit[[m]])
    v <- (v - min(v)) / (max(v) - min(v))
    df <- rbind(df, data.frame(curve = m, l = rho / log(10), v = v))
    if (m != "ISE") {
      v_sel <- approx(rho, v, log(lambda[[m]]))$y
      selected <- rbind(selected, data.frame(curve = m, l = log10(lambda[[m]]), v = v_sel))
    }
  }
  curve_cols <-c("ISE" = "black", "GCV" = "orange", "Block b = 40" = "blue",
                  "Buffered h = 6" = "red", "NCV h = 6" = "green", "NCV h = 24" = "forestgreen")

  #cross: global minimum, dot: lambda selected by mgcv
  ggplot(df, aes(l, v, colour = curve)) +
    geom_line() +
    geom_point(data = df[df$v == 0, ], shape = 4, size = 3) +
    geom_point(data = selected, size = 2) +
    scale_colour_manual(values = curve_cols, breaks = names(curve_cols)) +
    labs(x = expression(log[10](lambda)), y = "Rescaled log criterion", colour = NULL)
}

# Fig 10: coverage with two covariance estimators and the same lambda
# (buffered is not shown because it is very close to block)
fig_coverage <- function(summ, best) {
  d <- keep_best(summ, best, "GCV")
  d <- d[d$family != "Buffered", ]
  d$family <- factor(best_labels[as.character(d$family)], levels = best_labels)
  ggplot(d, aes(y = scen)) +
    geom_vline(xintercept = 0.95, linetype = "dashed") +
    geom_point(aes(cov_std, shape = "Independent errors")) +
    geom_point(aes(cov_wood, shape = "Neighbourhood covariance (h = 24)")) +
    scale_y_discrete(limits = rev) +
    scale_shape_manual(values = c(1, 16)) +
    facet_grid(fun ~ family) +
    labs(x ="Mean pointwise coverage", y = NULL, shape = NULL)
}
# Fig 12: ISE / oracle ISE, the white diamonds are the means
fig_best<- function(res, best) {
  d<- keep_best(res, best, "GCV")
  means <-aggregate(ise_ratio ~ family + scen + fun, data = d, FUN = mean)

  ggplot(d, aes(ise_ratio, scen, colour = family)) +
    geom_vline(xintercept = 1) +
    geom_boxplot(outlier.size = 0.3) +
    geom_point(data = means, aes(group = family), position = position_dodge(0.75),
               shape = 23, fill = "white", colour= "black", size = 1.2) +
    scale_x_log10() +
    scale_y_discrete(limits = rev) +
    scale_colour_manual(values = cols, labels = best_labels) +
    facet_wrap(~ fun) +
    labs(x = "ISE / oracle ISE", y = NULL, colour = NULL)
}

save_fig <- function(name, p, w, h) {
  dir.create(CFG$fig_dir, showWarnings = FALSE)
  ggsave(file.path(CFG$fig_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(CFG$fig_dir, paste0(name, ".png")), p, width = w, height = h)
}
save_all_figures <- function(res, summ, best) {
  save_fig("fig01_functions", fig_functions(), 7, 3)
  save_fig("fig02_example", fig_example(best), 7, 3)
  save_fig("fig03_lambda", fig_lambda(res, best), 8, 6)
  save_fig("fig06_tradeoff", fig_tradeoff(summ), 7, 9)
  save_fig("fig08_lambda_gap", fig_lambda_gap(summ), 8, 4.5)
  save_fig("fig09_criteria", fig_criteria(), 7, 4)
  save_fig("fig10_coverage", fig_coverage(summ, best), 7, 5)
  save_fig("fig12_ise_oracle", fig_best(res, best), 8, 6)
}
