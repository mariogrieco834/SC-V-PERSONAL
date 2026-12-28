# LaTeX tables, saved in results/tables

write_tex <- function(rows, name) {
  folder <- file.path(CFG$out_dir, "tables")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  rows <- gsub("+", "{+}", rows, fixed = TRUE)
  writeLines(rows, file.path(folder, paste0(name, ".tex")))
}

tex_row <- function(cells) paste(paste(cells, collapse = " & "), "\\\\")

# Change in ISE with its interval, + 0 avoids "-0"
fmt_ci <- function(d, bold) {
  v <- round(c(d$chg, d$lo, d$hi)) + 0
  est <- sprintf("%+.0f", v[1])
  if (bold) est <- paste0("\\mathbf{", est, "}")
  sprintf("$%s$ {\\scriptsize$[%+.0f, %+.0f]$}", est, v[2], v[3])
}

# Best member of each family against GCV
table_best <- function(summ, best) {
  rows <- c()
  for (fn in names(FUNS)) {
    title <- if (fn == "m1") "$m_1$" else "$m_2$"
    rows <- c(rows, sprintf("\\multicolumn{6}{l}{\\textit{%s}} \\\\", title))
    for (sc in names(SCEN)) {
      s <- summ[summ$fun == fn & summ$scen == sc, ]
      # Block, Buffered, NCV and then NCV-auto
      d <- rbind(best[best$fun == fn & best$scen == sc, ], s[s$method == "NCV_auto", ])
      cells <- c(SCEN[[sc]]$label, sprintf("%.2f", s$ratio_or_mean[s$method == "GCV"]))
      for (i in 1:4) {
        cell <- fmt_ci(d[i, ], bold = i == which.min(d$chg))
        if (i < 4) cell <- paste0(cell, sprintf(" (%g)", d$par[i]))
        cells <- c(cells, cell)
      }
      rows <- c(rows, tex_row(cells))
    }
  }
  write_tex(rows, "tab_best")
}

# All methods: change in ISE with respect to GCV (%), best one in bold
table_change <- function(summ, fn) {
  rows <- c()
  for (m in METHOD_LEVELS[-1]) {
    cells <- method_lab(m)
    for (sc in names(SCEN)) {
      s <- summ[summ$fun == fn & summ$scen == sc & summ$method != "GCV", ]
      val <- s$chg[s$method == m]
      txt <- sprintf("%+.0f\\%%", round(val) + 0)
      if (val == min(s$chg)) txt <- paste0("\\mathbf{", txt, "}")
      cells <- c(cells, paste0("$", txt, "$"))
    }
    rows <- c(rows, tex_row(cells))
  }
  write_tex(rows, paste0("tab_change_", fn))
}

# All methods: mean ISE / oracle ISE, best one in bold
table_all <- function(summ, fn) {
  rows <- c()
  for (m in METHOD_LEVELS) {
    cells <- method_lab(m)
    for (sc in names(SCEN)) {
      s <- summ[summ$fun == fn & summ$scen == sc, ]
      val <- s$ratio_or_mean[s$method == m]
      txt <- sprintf("%.2f", val)
      if (val == min(s$ratio_or_mean)) txt <- paste0("\\textbf{", txt, "}")
      cells <- c(cells, txt)
    }
    rows <- c(rows, tex_row(cells))
  }
  write_tex(rows, paste0("tab_all_", fn))
}

# R(h) = sum of the autocorrelations after lag h
# Green cell: best h of NCV for m1, bold: best h for m2
table_dependence <- function(best) {
  hs <- c(0, 1, 2, 6, 12, 24, 40)
  ncv <- best[best$family == "NCV", ]
  rows <- c()
  for (sc in names(SCEN)) {
    p <- SCEN[[sc]]
    # the extra 0 is needed for i.i.d., ARMAacf gives an error with an empty model
    rho <- ARMAacf(ar = c(p$ar, 0), ma = c(p$ma, 0), lag.max = 1000)[-1]
    b1 <- ncv$par[ncv$fun == "m1" & ncv$scen == sc]
    b2 <- ncv$par[ncv$fun == "m2" & ncv$scen == sc]

    cells <- c(p$label, max(0, which(abs(rho) >= 0.05)))
    for (h in hs) {
      R <- sum(rho[(h + 1):1000])
      txt <- sprintf("%.2f", round(R, 2) + 0)
      if (h == b2) txt <- paste0("\\mathbf{", txt, "}")
      txt <- paste0("$", txt, "$")
      if (h == b1) txt <- paste0("\\cellcolor{bestcell}", txt)
      cells <- c(cells, txt)
    }
    rows <- c(rows, tex_row(c(cells, b1, b2)))
  }
  write_tex(rows, "tab_dependence")
}

make_tables <- function(summ, best) {
  table_best(summ, best)
  for (fn in names(FUNS)) {
    table_change(summ, fn)
    table_all(summ, fn)
  }
  table_dependence(best)
}
