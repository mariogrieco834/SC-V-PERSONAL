# Configurazione generale della simulazione, scenari di errore e funzioni target

CFG <- list(
  n          = 400,                         # taglia campionaria
  B          = 200,                         # repliche Monte Carlo
  k_basis    = 40,                          # numero di basi cubic regression spline
  sigma_eps  = 0.6,                         # deviazione standard marginale degli errori
  burn       = 500,                         # burn-in iniziale per la stazionarieta' ARMA

  # Griglie dei parametri di Cross-Validation
  block_K    = c(40, 20, 10, 5, 4),         # Block CV: K fold contigui (blocco b = n / K)
  buf_K      = 10,                          # Buffered CV: 10 blocchi da 40 punti
  buf_h      = c(2, 6, 12, 24, 40),         # buffer rimosso su ciascun lato (h = 0 coincide con BLK_K10)
  ncv_h      = c(1, 2, 6, 12, 24, 40),      # NCV: predice i escludendo {i - h, ..., i + h}

  # NCV-auto (scelta data-driven del raggio h):
  #   1) fit NCV pilota con h = auto_pilot per ottenere i residui
  #   2) stima AR(p) sui residui (via AIC, p <= 10)
  #   3) sceglie h come l'ultimo lag prima che |ACF| scenda sotto auto_thr (max auto_max)
  auto_pilot = 12,
  auto_thr   = 0.05,
  auto_max   = 40,

  # Raggio fissato per ricalcolare la covarianza dependence-aware (Wood, 2024)
  se_h       = 24,

  out_dir    = "results",
  fig_dir    = "figs",
  n_cores    = max(1, parallel::detectCores() - 1)
)

# Scenari di autocorrelazione ARMA (tutti riscalati a sd marginale = 0.6)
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

# Funzioni target su [0, 1]
FUNS <- list(
  m1 = function(x) 2.5 * sin(4 * pi * x) * exp(-2 * x),
  m2 = function(x) sin(2 * pi * x) + 1.5 * exp(-100 * (x - 0.6)^2)
)

# Ordine dei metodi (Random 10-fold rimosso)
METHOD_LEVELS <- c(
  "GCV", "LOOCV",
  paste0("BLK_K", CFG$block_K),
  paste0("BUF_h", CFG$buf_h),
  paste0("NCV_h", CFG$ncv_h),
  "NCV_auto"
)
