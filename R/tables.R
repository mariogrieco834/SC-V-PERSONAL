# Esportazione tabelle LaTeX in results/tables/<name>.tex
# (Sostituisce anche la vecchia Figura 4 heatmap con tabelle normali con il migliore in grassetto)

tex_row <- function(cells) paste(paste(cells, collapse = " & "), "\\\\")

write_tex <- function(rows, name) {
  folder <- file.path(CFG$out_dir, "tables")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  rows <- gsub("+", "{+}", rows, fixed = TRUE)
  writeLines(rows, file.path(folder, paste0(name, ".tex")))
}

fmt_ci <- function(est, lo, hi, bold = FALSE) {
  v <- round(c(est, lo, hi)) + 0
  main_num <- if (bold) sprintf("$\\mathbf{%+.0f}$", v[1]) else sprintf("$%+.0f$", v[1])
  sprintf("%s {\\scriptsize$[%+.0f, %+.0f]$}", main_num, v[2], v[3])
}

make_tables <- function(summ, best) {
  scens <- scen_order()
  methods_no_gcv <- setdiff(METHOD_LEVELS, "GCV")

  # 1. Tabella principale: miglior membro di ogni famiglia vs GCV (con il migliore della riga in grassetto)
  rows <- c()
  for (fn in names(FUNS)) {
    title <- if (fn == "m1") "$m_1$" else "$m_2$"
    rows <- c(rows, sprintf("\\multicolumn{6}{l}{\\textit{%s}} \\\\", title))
    for (sc in scens) {
      gcv  <- summ[summ$fun == fn & summ$scen == sc & summ$method == "GCV", ]
      auto <- summ[summ$fun == fn & summ$scen == sc & summ$method == "NCV_auto", ]

      q_blk <- best[best$fun == fn & best$scen == sc & best$family == "Block", ]
      q_buf <- best[best$fun == fn & best$scen == sc & best$family == "Buffered", ]
      q_ncv <- best[best$fun == fn & best$scen == sc & best$family == "NCV", ]

      chgs <- c(Block = q_blk$chg, Buffered = q_buf$chg, NCV = q_ncv$chg, Auto = auto$chg)
      win_idx <- which.min(chgs)

      cells <- c(
        SCEN[[sc]]$label,
        sprintf("%.2f", gcv$ratio_or_mean),
        paste0(fmt_ci(q_blk$chg, q_blk$lo, q_blk$hi, bold = (win_idx == 1)), sprintf(" (%g)", q_blk$par)),
        paste0(fmt_ci(q_buf$chg, q_buf$lo, q_buf$hi, bold = (win_idx == 2)), sprintf(" (%g)", q_buf$par)),
        paste0(fmt_ci(q_ncv$chg, q_ncv$lo, q_ncv$hi, bold = (win_idx == 3)), sprintf(" (%g)", q_ncv$par)),
        fmt_ci(auto$chg, auto$lo, auto$hi, bold = (win_idx == 4))
      )
      rows <- c(rows, tex_row(cells))
    }
  }
  write_tex(rows, "tab_best")

  # 2. Nuova Tabella al posto della Figura 4 (heatmap):
  #    variazione % dell'ISE rispetto a GCV per TUTTI i metodi, con il migliore per colonna in grassetto
  for (fn in names(FUNS)) {
    sub_fn <- summ[summ$fun == fn & summ$method %in% methods_no_gcv, ]
    best_per_sc <- tapply(sub_fn$chg, sub_fn$scen, min)

    rows <- c()
    for (m in methods_no_gcv) {
      s <- sub_fn[sub_fn$method == m, ]
      cells <- method_lab(m)
      for (sc in scens) {
        val <- s$chg[s$scen == sc]
        is_best <- abs(val - best_per_sc[[sc]]) < 1e-9
        num_txt <- sprintf("%+.0f\\%%", round(val) + 0)
        cells <- c(cells, if (is_best) sprintf("$\\mathbf{%s}$", num_txt) else sprintf("$%s$", num_txt))
      }
      rows <- c(rows, tex_row(cells))
    }
    write_tex(rows, paste0("tab_change_", fn))
  }

  # 3. Appendice: media aritmetica di ISE / ISE_oracle per tutti i metodi (migliore per colonna in grassetto)
  for (fn in names(FUNS)) {
    sub_fn <- summ[summ$fun == fn, ]
    best_per_sc <- tapply(sub_fn$ratio_or_mean, sub_fn$scen, min)

    rows <- c()
    for (m in METHOD_LEVELS) {
      s <- sub_fn[sub_fn$method == m, ]
      cells <- method_lab(m)
      for (sc in scens) {
        val <- s$ratio_or_mean[s$scen == sc]
        is_best <- abs(val - best_per_sc[[sc]]) < 1e-9
        txt <- sprintf("%.2f", val)
        cells <- c(cells, if (is_best) sprintf("\\textbf{%s}", txt) else txt)
      }
      rows <- c(rows, tex_row(cells))
    }
    write_tex(rows, paste0("tab_all_", fn))
  }

  # 4. Dipendenza residua R(h) e miglior raggio
  table_dependence(best)
}

# Tabella 5: R(h) = somma delle autocorrelazioni oltre il lag h, dai parametri del processo.
# Sfondo verde = miglior h di NCV per m1, grassetto = miglior h per m2.
table_dependence <- function(best) {
  H <- c(0, 1, 2, 6, 12, 24, 40)
  best_h <- function(fn, sc) best$par[best$fun == fn & best$scen == sc & best$family == "NCV"]
  rows <- sapply(scen_order(), function(sc) {
    p   <- SCEN[[sc]]
    # lo zero aggiunto serve per i.i.d.: ARMAacf non accetta un modello vuoto
    rho <- unname(ARMAacf(ar = c(p$ar, 0), ma = c(p$ma, 0), lag.max = 1000))[-1]
    R   <- round(sapply(H, function(h) sum(rho[seq_along(rho) > h])), 2) + 0
    b1  <- best_h("m1", sc); b2 <- best_h("m2", sc)
    txt <- sprintf("%.2f", R)
    txt <- ifelse(H == b2, sprintf("$\\mathbf{%s}$", txt), sprintf("$%s$", txt))
    txt <- ifelse(H == b1, paste0("\\cellcolor{bestcell}", txt), txt)
    tex_row(c(p$label, max(0, which(abs(rho) >= 0.05)), txt, b1, b2))
  })
  write_tex(unname(rows), "tab_dependence")
}