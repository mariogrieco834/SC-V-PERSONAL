# Parameters of the simulation

CFG <- list(
  n          = 400,     # sample size
  B          = 200,     # number of replicates
  k_basis    = 40,      # spline basis dimension
  sigma_eps  = 0.6,     # sd of the errors, same for all processes
  burn       = 500,     # burn-in for the ARMA errors

  # CV parameters
  block_K    = c(40, 20, 10, 5, 4),       # number of blocks, block length is n / K
  buf_K      = 10,                        # buffered CV always uses 10 blocks of 40
  buf_h      = c(2, 6, 12, 24, 40),       # h = 0 is the same as block CV with K = 10
  ncv_h      = c(1, 2, 6, 12, 24, 40),

  # NCV-auto: h chosen from the ACF of the residuals of a first fit
  auto_pilot = 12,      # h of the first fit
  auto_thr   = 0.05,    # ACF threshold
  auto_max   = 40,

  se_h       = 24,      # h used for the covariance of Wood (2024)

  out_dir    = "results",
  fig_dir    = "figs",
  n_cores    = max(1, parallel::detectCores() - 1)
)

# Error processes
SCEN <- list(
  iid    = list(label = "i.i.d.",      ar = numeric(0),  ma = numeric(0)),
  ar03   = list(label = "AR(1), 0.3",  ar = 0.3,         ma = numeric(0)),
  ar06   = list(label = "AR(1), 0.6",  ar = 0.6,         ma = numeric(0)),
  ar085  = list(label = "AR(1), 0.85", ar = 0.85,        ma = numeric(0)),
  arm05  = list(label = "AR(1), -0.5", ar = -0.5,        ma = numeric(0)),
  ma1    = list(label = "MA(1)",       ar = numeric(0),  ma = 0.8),
  ma6    = list(label = "MA(6)",       ar = numeric(0),  ma = c(0.8, 0.65, 0.5, 0.35, 0.2, 0.1)),
  ar2    = list(label = "AR(2)",       ar = c(0.5, 0.3), ma = numeric(0)),
  arma11 = list(label = "ARMA(1,1)",   ar = 0.6,         ma = 0.4)
)

# True functions on [0, 1]
FUNS <- list(
  m1 = function(x) 2.5 * sin(4 * pi * x) * exp(-2 * x),
  m2 = function(x) sin(2 * pi * x) + 1.5 * exp(-100 * (x - 0.6)^2)
)

METHOD_LEVELS <- c("GCV", "LOOCV",
                   paste0("BLK_K", CFG$block_K),
                   paste0("BUF_h", CFG$buf_h),
                   paste0("NCV_h", CFG$ncv_h),
                   "NCV_auto")
