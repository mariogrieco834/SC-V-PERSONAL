# Funzioni grafiche per il report (Figure 2, 3, 6, 8, 9, 10, 12)

FAM_COL <- c(
  "GCV"      = "#3d3d3a",
  "LOOCV"    = "#8a8983",
  "Block"    = "#257de0",
  "Buffered" = "#f47230",
  "NCV"      = "#00b894",
  "NCV-auto" = "#6a4ce2"
)

MCOL <- c(
  "GCV"             = "#3d3d3a",
  "LOOCV"           = "#8a8983",
  "Block (best)"    = "#257de0",
  "Buffered (best)" = "#f47230",
  "NCV (best)"      = "#00b894",
  "NCV-auto"        = "#6a4ce2"
)

MSHAPE <- c(
  "GCV"             = 16,   # cerchio pieno
  "Block (best)"    = 15,   # quadrato pieno
  "Buffered (best)" = 17,   # triangolo pieno
  "NCV (best)"      = 18,   # rombo pieno
  "NCV-auto"        = 4     # croce x
)

INK <- "#191919"
MUTED <- "#666666"

theme_rep <- function(base = 9.5) {
  ggplot2::theme_minimal(base_size = base) +
    ggplot2::theme(
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major   = ggplot2::element_line(colour = "#e8e7e3", linewidth = 0.3),
      strip.text         = ggplot2::element_text(face = "bold", hjust = 0, colour = INK),
      axis.text          = ggplot2::element_text(colour = INK),
      plot.subtitle      = ggplot2::element_text(colour = MUTED, size = base * 0.92),
      plot.caption       = ggplot2::element_text(colour = MUTED, size = base * 0.88),
      legend.position    = "top",
      legend.justification = "left",
      plot.margin        = ggplot2::margin(4, 6, 4, 4)
    )
}

save_fig <- function(name, p, w = 6.5, h = 3.5) {
  dir.create(CFG$fig_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(CFG$fig_dir, paste0(name, ".pdf")), p, width = w, height = h, device = grDevices::cairo_pdf)
  ggplot2::ggsave(file.path(CFG$fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 220, bg = "white")
}

scen_order <- function() names(SCEN)

scen_lab <- function(s) {
  o <- scen_order()
  l <- sapply(SCEN, `[[`, "label")[o]
  factor(l[match(s, o)], levels = l)
}

fun_lab <- function(f) {
  factor(c(m1 = "m1 (smooth)", m2 = "m2 (local peak)")[f],
         levels = c("m1 (smooth)", "m2 (local peak)"))
}

method_lab <- function(m) {
  m <- as.character(m)
  out <- m
  i <- startsWith(m, "BLK_K"); out[i] <- paste0("Block b = ", CFG$n / as.numeric(sub("BLK_K", "", m[i])))
  i <- startsWith(m, "BUF_h"); out[i] <- paste0("Buffered h = ", sub("BUF_h", "", m[i]))
  i <- startsWith(m, "NCV_h"); out[i] <- paste0("NCV h = ", sub("NCV_h", "", m[i]))
  out[m == "NCV_auto"] <- "NCV-auto"
  out
}

pick_rows <- function(res, best, extra = c("GCV", "NCV_auto")) {
  key <- paste(best$fun, best$scen, best$method)
  r <- res[as.character(res$method) %in% extra | paste(res$fun, res$scen, res$method) %in% key, ]
  r$M <- ifelse(r$family %in% c("Block", "Buffered", "NCV"), paste0(r$family, " (best)"), r$family)
  r$M <- factor(r$M, levels = c("GCV", "LOOCV", "Block (best)", "Buffered (best)", "NCV (best)", "NCV-auto"))
  r
}

# Numero totale di osservazioni rimosse dal training in ciascun fit:
#   Block CV:    b
#   Buffered CV: 40 + 2*h
#   NCV:         2*h + 1
gap_size <- function(family, par) {
  ifelse(family == "Block", par,
         ifelse(family == "Buffered", CFG$n / CFG$buf_K + 2 * par, 2 * par + 1))
}


# Figura 2: Esempio tipico su m1, GCV contro NCV
# GCV e' una linea sottile disegnata sopra quella spessa di NCV: con errori i.i.d. le due
# curve coincidono e cosi' restano visibili entrambe
fig_example <- function(res, best, scens = c("iid", "ar06", "ar085"), fn = "m1") {
  library(ggplot2)
  B <- do.call(rbind, lapply(scens, function(sc) {
    hb <- as.character(best$method[best$fun == fn & best$scen == sc & best$family == "NCV"])
    a <- res[res$fun == fn & res$scen == sc & res$method == "GCV", ]
    a <- a[order(a$rep), ]
    z <- function(v) { s <- mad(v); if (s == 0) rep(0, length(v)) else abs(v - median(v)) / s }
    j <- a$rep[which.min(z(log(a$ise_ratio)) + z(a$cov_own))]

    d <- gen_data(fn, sc, j)
    sp <- method_specs(nrow(d))
    fit_gcv <- as.numeric(predict(fit_gam(d, "GCV.Cp")))
    fit_ncv <- as.numeric(predict(fit_gam(d, "NCV", sp[[hb]]$nei)))

    rbind(
      data.frame(scen = sc, x = d$x, y = d$y, fit = d$f,     curve = "True function m1"),
      data.frame(scen = sc, x = d$x, y = d$y, fit = fit_gcv, curve = "GCV"),
      data.frame(scen = sc, x = d$x, y = d$y, fit = fit_ncv, curve = "NCV (best h)")
    )
  }))
  B$S <- scen_lab(B$scen)
  levels(B$S) <- sub("^AR\\(1\\), ", "AR(1), \u03c6 = ", levels(B$S))
  B$curve <- factor(B$curve, levels = c("GCV", "NCV (best h)", "True function m1"))
  pts <- B[!duplicated(B[, c("scen", "x")]), ]

  ggplot(B, aes(x, fit)) +
    geom_point(data = pts, aes(y = y), colour = "#c7c6c1", size = 0.45) +
    geom_line(data = B[B$curve == "NCV (best h)", ],
              aes(colour = curve, linetype = curve, linewidth = curve)) +
    geom_line(data = B[B$curve == "GCV", ],
              aes(colour = curve, linetype = curve, linewidth = curve)) +
    geom_line(data = B[B$curve == "True function m1", ],
              aes(colour = curve, linetype = curve, linewidth = curve)) +
    scale_colour_manual(
      values = c("True function m1" = INK, "GCV" = "#d63031", "NCV (best h)" = "#009e73"),
      breaks = levels(B$curve), name = NULL
    ) +
    scale_linetype_manual(
      values = c("True function m1" = "22", "GCV" = "solid", "NCV (best h)" = "solid"),
      breaks = levels(B$curve), name = NULL
    ) +
    scale_linewidth_manual(
      values = c("True function m1" = 0.6, "GCV" = 0.5, "NCV (best h)" = 1.5),
      breaks = levels(B$curve), name = NULL
    ) +
    facet_wrap(~ S, nrow = 1) +
    labs(x = "x", y = "y") +
    theme_rep()
}


# Figura 3: Bias di lambda rispetto all'oracolo — pannelli grandi affiancati in orizzontale
fig_lambda <- function(res, best) {
  library(ggplot2)
  r <- pick_rows(res, best, extra = c("GCV", "LOOCV", "NCV_auto"))
  r$S <- factor(scen_lab(as.character(r$scen)), levels = rev(levels(scen_lab(names(SCEN)))))
  r$F <- fun_lab(r$fun)

  ggplot(r, aes(S, dlog10, fill = M)) +
    geom_hline(yintercept = 0, colour = INK, linewidth = 0.55) +
    geom_boxplot(outlier.size = 0.3, linewidth = 0.28, width = 0.78,
                 position = position_dodge(0.84)) +
    scale_fill_manual(values = MCOL, name = NULL) +
    coord_flip(ylim = c(-5.5, 3.5)) +
    facet_wrap(~ F, nrow = 1) +
    labs(
      x = NULL,
      y = expression(log[10](hat(lambda) / lambda[oracle])),
      subtitle = "Closer to the black line (0) is better   |   negative (< 0): undersmoothing,  positive (> 0): oversmoothing"
    ) +
    theme_rep(10) +
    guides(fill = guide_legend(nrow = 1))
}


# Figura 6: Errore medio (ISE / ISE_oracle, media aritmetica + banda IC 95%) vs numero di punti rimossi
fig_tradeoff <- function(summ) {
  library(ggplot2)
  s <- summ[summ$family %in% c("Block", "Buffered", "NCV"), ]
  s$gap <- gap_size(s$family, s$par)
  s$lo_r <- pmax(1, s$ratio_or_mean - 1.96 * s$ratio_or_mcse)
  s$hi_r <- s$ratio_or_mean + 1.96 * s$ratio_or_mcse
  s$S <- scen_lab(s$scen)
  s$F <- fun_lab(s$fun)

  g <- summ[summ$method == "GCV", ]
  g$S <- scen_lab(g$scen)
  g$F <- fun_lab(g$fun)

  gap_ticks <- c(3, 6, 12, 25, 50, 100)

  ggplot(s, aes(gap, ratio_or_mean, colour = family, fill = family)) +
    geom_hline(data = g, aes(yintercept = ratio_or_mean),
               colour = "#7f7e78", linetype = "22", linewidth = 0.45) +
    geom_hline(yintercept = 1, colour = INK, linewidth = 0.35) +
    geom_ribbon(aes(ymin = lo_r, ymax = hi_r), alpha = 0.16, colour = NA, show.legend = FALSE) +
    geom_line(linewidth = 0.65) +
    geom_point(size = 1.5) +
    scale_x_log10(breaks = gap_ticks, labels = gap_ticks) +
    scale_y_log10() +
    scale_colour_manual(values = FAM_COL[c("Block", "Buffered", "NCV")], name = NULL) +
    scale_fill_manual(values = FAM_COL[c("Block", "Buffered", "NCV")], guide = "none") +
    facet_grid(S ~ F, scales = "free_y") +
    labs(
      x = "Number of points omitted from each training fit:  b (Block),  40 + 2h (Buffered),  2h + 1 (NCV)",
      y = "Mean ISE / ISE_oracle across replicates (log scale; lower = closer to 1 is better)",
      subtitle = "Solid line = arithmetic mean (+/- 95% MC band)   |   Dashed grey = GCV baseline   |   Black line (1) = oracle"
    ) +
    theme_rep(9)
}


# Figura 8: Sostituisce il grafico teorico di Overleaf con la versione Monte Carlo chiara + bande IQR (25%--75%)
fig_lambda_gap <- function(summ, scens = c("iid", "ar06", "ma6", "ar085")) {
  library(ggplot2)
  s <- summ[summ$family %in% c("Block", "Buffered", "NCV") & summ$scen %in% scens, ]
  s$gap <- gap_size(s$family, s$par)
  s$S <- scen_lab(s$scen)
  s$F <- fun_lab(s$fun)

  gap_ticks <- c(3, 6, 12, 25, 50, 100)

  ggplot(s, aes(gap, dlog10, colour = family, fill = family)) +
    geom_hline(yintercept = 0, colour = INK, linewidth = 0.45) +
    geom_ribbon(aes(ymin = dlog10_q25, ymax = dlog10_q75),
                alpha = 0.17, colour = NA, show.legend = FALSE) +
    geom_line(linewidth = 0.65) +
    geom_point(size = 1.6) +
    scale_x_log10(breaks = gap_ticks, labels = gap_ticks) +
    scale_colour_manual(values = FAM_COL[c("Block", "Buffered", "NCV")], name = NULL) +
    scale_fill_manual(values = FAM_COL[c("Block", "Buffered", "NCV")], guide = "none") +
    facet_grid(F ~ S) +
    labs(
      x = "Number of points omitted from each training fit:  b (Block),  40 + 2h (Buffered),  2h + 1 (NCV)",
      y = expression(log[10](hat(lambda) / lambda[oracle])),
      subtitle = "Mean selected lambda bias (shaded band = 25%--75% interquartile range across replicates; 0 = oracle)"
    ) +
    theme_rep(9.5)
}


# Figura 9: Curve esatte dei criteri su UNA SOLA RUN + evidenza del minimo locale di Block CV
# b = 12: tra le repliche m1/ar085 in cui Block b = 40 si ferma su un lambda troppo piccolo, e' la
# piu' vicina alla mediana per distanza da, ed eccesso su, il minimo globale (results/local_minima_raw.csv)
fig_criteria <- function(fn = "m1", sc = "ar085", b = 12) {
  library(ggplot2)
  d <- gen_data(fn, sc, b)
  n <- nrow(d)
  P <- get_matrices(fit_gam(d, "GCV.Cp"))
  rho <- seq(-2.3, 16, by = 0.1)
  sp <- method_specs(n)

  ise <- sapply(rho, function(r) mean((fhat_lambda(P, d$y, exp(r)) - d$f)^2))
  gcv <- sapply(rho, function(r) {
    H <- hat_matrix(P, exp(r))
    n * sum((d$y - H %*% d$y)^2) / (n - sum(diag(H)))^2
  })

  cur <- list(
    "ISE (truth)"    = ise,
    "GCV"            = gcv,
    "Block b = 40"   = crit_exact(P, d$y, sp$BLK_K10$nei, rho),
    "Buffered h = 6" = crit_exact(P, d$y, sp$BUF_h6$nei, rho),
    "NCV h = 6"      = crit_exact(P, d$y, sp$NCV_h6$nei, rho),
    "NCV h = 24"     = crit_exact(P, d$y, sp$NCV_h24$nei, rho)
  )

  df <- do.call(rbind, lapply(names(cur), function(nm) {
    v <- log(cur[[nm]])
    data.frame(curve = nm, l = rho / log(10), v = (v - min(v)) / (max(v) - min(v)))
  }))
  df$curve <- factor(df$curve, levels = names(cur))
  mins <- do.call(rbind, lapply(split(df, df$curve), function(q) q[which.min(q$v), ]))

  map <- c("GCV" = "GCV", "Block b = 40" = "BLK_K10", "Buffered h = 6" = "BUF_h6",
           "NCV h = 6" = "NCV_h6", "NCV h = 24" = "NCV_h24")
  mgcv_pts <- do.call(rbind, lapply(names(map), function(nm) {
    s <- sp[[map[[nm]]]]
    lam <- fit_gam(d, s$method, s$nei)$sp[[1]]
    q <- df[df$curve == nm, ]
    l_mgcv <- log10(lam)
    v_mgcv <- approx(q$l, q$v, xout = l_mgcv, rule = 2)$y
    data.frame(curve = factor(nm, levels = names(cur)), l = l_mgcv, v = v_mgcv)
  }))

  blk_pt  <- mgcv_pts[mgcv_pts$curve == "Block b = 40", ]
  blk_min <- mins[mins$curve == "Block b = 40", ]
  cols <- c("ISE (truth)" = INK, "GCV" = "#8a8983", "Block b = 40" = "#257de0",
            "Buffered h = 6" = "#f47230", "NCV h = 6" = "#00b894", "NCV h = 24" = "#008a17")

  ggplot(df, aes(l, v, colour = curve)) +
    geom_line(linewidth = 0.65) +
    geom_point(data = mins, shape = 4, size = 2.7, stroke = 1.05) +
    geom_point(data = mgcv_pts, aes(fill = curve), shape = 21, size = 2.4,
               colour = "white", stroke = 0.55, show.legend = FALSE) +
    annotate("segment",
             x = blk_pt$l, y = 0.62, xend = blk_pt$l, yend = blk_pt$v + 0.04,
             colour = "#257de0", linewidth = 0.45,
             arrow = arrow(length = grid::unit(0.14, "cm"))) +
    annotate("text", x = blk_pt$l, y = 0.70,
             label = "mgcv stops here\n(Block b = 40)", colour = "#1b5fad", size = 2.8) +
    annotate("segment",
             x = blk_min$l, y = 0.27, xend = blk_min$l, yend = 0.04,
             colour = "#257de0", linewidth = 0.45,
             arrow = arrow(length = grid::unit(0.14, "cm"))) +
    annotate("text", x = blk_min$l, y = 0.34,
             label = "global minimum\n(Block b = 40)", colour = "#1b5fad", size = 2.8) +
    scale_colour_manual(values = cols, name = NULL) +
    scale_fill_manual(values = cols, guide = "none") +
    labs(
      x = expression(log[10]~lambda),
      y = "log criterion, rescaled to [0, 1]",
      caption = "Cross (x) = global minimum on grid   |   Filled dot = lambda selected by mgcv"
    ) +
    theme_rep() +
    guides(colour = guide_legend(nrow = 1))
}


# Figura 10: Copertura empirica 95% con SIMBOLI DIVERSI per ciascun metodo
fig_coverage <- function(summ, best) {
  library(ggplot2)
  a <- summ[summ$method %in% c("GCV", "NCV_auto"), ]
  a$M <- ifelse(a$method == "GCV", "GCV", "NCV-auto")
  b <- best
  b$M <- paste0(b$family, " (best)")

  d <- rbind(a[, c("fun", "scen", "M", "cov_own", "cov_wood")],
             b[, c("fun", "scen", "M", "cov_own", "cov_wood")])
  L <- rbind(
    data.frame(d[, 1:3], cov = d$cov_own,  V = "Standard errors returned by mgcv"),
    data.frame(d[, 1:3], cov = d$cov_wood, V = sprintf("Neighbourhood covariance (h = %d, same lambda)", CFG$se_h))
  )
  L$S <- factor(scen_lab(L$scen), levels = rev(levels(scen_lab(names(SCEN)))))
  L$F <- fun_lab(L$fun)
  L$M <- factor(L$M, levels = names(MSHAPE))
  L$V <- factor(L$V, levels = unique(L$V))

  ggplot(L, aes(cov, S, colour = M, shape = M)) +
    geom_vline(xintercept = 0.95, linetype = "22", colour = INK, linewidth = 0.45) +
    geom_point(size = 2.3, stroke = 0.9, position = position_dodge(width = 0.62)) +
    scale_colour_manual(values = MCOL[names(MSHAPE)], name = NULL) +
    scale_shape_manual(values = MSHAPE, name = NULL) +
    scale_x_continuous(limits = c(0.25, 1.0)) +
    facet_grid(F ~ V) +
    labs(
      x = "Mean pointwise coverage (nominal level = 0.95, dashed vertical line)",
      y = NULL
    ) +
    theme_rep() +
    guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))
}


# Figura 12: ISE / ISE_oracle su scala log (con pallino bianco sulla media aritmetica)
fig_best <- function(res, best) {
  library(ggplot2)
  r <- pick_rows(res, best, extra = c("GCV", "NCV_auto"))
  r$S <- factor(scen_lab(as.character(r$scen)), levels = rev(levels(scen_lab(names(SCEN)))))
  r$F <- fun_lab(r$fun)

  ggplot(r, aes(S, ise_ratio, fill = M)) +
    geom_hline(yintercept = 1, colour = INK, linewidth = 0.55) +
    geom_boxplot(outlier.size = 0.25, linewidth = 0.28, width = 0.78,
                 position = position_dodge(0.84)) +
    stat_summary(aes(group = M), fun = function(v) log10(mean(10^v)),
                 geom = "point", shape = 23, size = 1.3,
                 fill = "white", colour = INK, stroke = 0.35,
                 position = position_dodge(0.84), show.legend = FALSE) +
    scale_y_log10(breaks = c(1, 2, 5, 10, 20)) +
    coord_flip(ylim = c(1, 25)) +
    scale_fill_manual(values = MCOL, name = NULL) +
    facet_wrap(~ F, nrow = 1) +
    labs(
      x = NULL,
      y = "ISE / ISE_oracle (log scale)",
      subtitle = "Closer to the black line (1) is better   |   white diamond = arithmetic mean,  'best' = lowest mean ISE / ISE_oracle"
    ) +
    theme_rep(10) +
    guides(fill = guide_legend(nrow = 1))
}


save_all_figures <- function(res, summ, best) {
  save_fig("fig02_example",    fig_example(res, best), h = 3.0, w = 7.2)
  save_fig("fig03_lambda",     fig_lambda(res, best),  h = 5.0, w = 8.6)
  save_fig("fig06_tradeoff",   fig_tradeoff(summ),     h = 8.6, w = 7.2)
  save_fig("fig08_lambda_gap", fig_lambda_gap(summ),   h = 4.3, w = 7.8)
  save_fig("fig09_criteria",   fig_criteria(),         h = 3.5, w = 6.8)
  save_fig("fig10_coverage",   fig_coverage(summ, best), h = 5.2, w = 7.2)
  save_fig("fig12_ise_oracle", fig_best(res, best),    h = 5.0, w = 8.6)
}
