# ==============================================================================
# Section 4 forecasting study.
# ==============================================================================

# ==============================================================================
# load resources
# ==============================================================================

source("_packages.R")
source("_helpers/_helpers.R")
source("_helpers/_sim_dgp.R")
source("_helpers/_sim_metrics.R")

library(future)
library(future.apply)

REPO <- getwd()

plan(multisession, workers = max(1, availableCores() - 1))

SEED <- 8675309

# ==============================================================================
# exercise settings
# ==============================================================================

DGPS   <- c("varma", "varch", "varma_copula")

TSTART <- 25 # smallest training window (119 for test run)
TSTOP  <- 200 # largest training window
H      <- 1 # one step ahead; the 10-step version is dropped
ALPH   <- 0.05
BURNIN <- 200 # discarded inside make_dgp()

# Upper bound on the companion spectral radius of the drawn parameters
RHO_MAX <- 0.90

dfc_ndraw <- 5000
dfc_nburn <- 5000
dfc_nthin <- 1

bvar_ndraw <- 5000
bvar_nburn <- 5000
bvar_nthin <- 1
bvar_lag   <- 1

dlm_ndraw <- 1000
dlm_nburn <- 0
dlm_nthin <- 1
dlm_C0          <- 1
dlm_shape_y     <- 1
dlm_rate_y      <- 1
dlm_shape_theta <- 1
dlm_rate_theta  <- 1

TAG      <- sprintf("simfcast_T%d_s%d", TSTOP, SEED)
CKPT_DIR <- paste0("_ckpt_", TAG)
OUT_RDS  <- paste0(TAG, ".rds")

dir.create(CKPT_DIR, showWarnings = FALSE)

# ==============================================================================
# data
# ==============================================================================

set.seed(SEED)

draw_dgp <- function(g, burnin, rho_max, max_try = 200) {
  for (k in seq_len(max_try)) {
    d <- make_dgp(g, burnin = burnin)
    if (is.na(d$rho) || d$rho <= rho_max) {
      if (k > 1) message(sprintf("%s: accepted draw %d", g, k))
      return(d)
    }
  }
  stop("no draw for ", g, " with rho <= ", rho_max, " in ", max_try, " tries")
}

dgps <- lapply(DGPS, draw_dgp, burnin = BURNIN, rho_max = RHO_MAX)
names(dgps) <- DGPS

paths <- lapply(dgps, function(d) d$sim(TSTOP + 1))   # (TSTOP + 1) x n

for (g in DGPS) {
  message(sprintf("%-13s n = %d  rho = %s  discrete = %s",
                  g, dgps[[g]]$n,
                  ifelse(is.na(dgps[[g]]$rho), "NA",
                         sprintf("%.3f", dgps[[g]]$rho)),
                  paste(dgps[[g]]$discrete, collapse = "/")))
}

# ==============================================================================
# settings bundle
# ==============================================================================

settings <- list(
  H = H, ALPH = ALPH,
  repo = REPO, ckpt_dir = CKPT_DIR,
  paths = paths,
  disc  = lapply(dgps, `[[`, "discrete"),
  nvar  = vapply(dgps, `[[`, numeric(1), "n"),
  dfc_ndraw = dfc_ndraw, dfc_nburn = dfc_nburn, dfc_nthin = dfc_nthin,
  bvar_ndraw = bvar_ndraw, bvar_nburn = bvar_nburn,
  bvar_nthin = bvar_nthin, bvar_lag = bvar_lag,
  dlm_ndraw = dlm_ndraw, dlm_nburn = dlm_nburn, dlm_nthin = dlm_nthin,
  dlm_C0 = dlm_C0, dlm_shape_y = dlm_shape_y, dlm_rate_y = dlm_rate_y,
  dlm_shape_theta = dlm_shape_theta, dlm_rate_theta = dlm_rate_theta
)

cfg_file <- file.path(CKPT_DIR, "_config.rds")
cfg <- c(settings[setdiff(names(settings), c("repo", "ckpt_dir"))],
         list(seed = SEED, tstart = TSTART, tstop = TSTOP, dgps = DGPS,
              rho_max = RHO_MAX))
if (file.exists(cfg_file)) {
  if (!identical(readRDS(cfg_file), cfg))
    stop("checkpoint dir ", CKPT_DIR, " holds a different configuration; delete it")
} else saveRDS(cfg, cfg_file)

# ==============================================================================
# one forecast origin for one DGP. Returns a data frame of one row per (model, 
# variable), carrying both metric conventions. Four arms, n variables, so nrow = 4n.
# ==============================================================================

run_origin <- function(task, s) {
  
  ckpt <- file.path(s$repo, s$ckpt_dir,
                    sprintf("%s_%04d.rds", task$dgp, task$t))
  if (file.exists(ckpt)) {
    cached <- readRDS(ckpt)
    if (is.null(cached$error)) {
      message("Origin ", task$t, " of ", task$dgp, " loaded from checkpoint")
      return(cached)
    }
    message("Origin ", task$t, " of ", task$dgp, " checkpoint is an error; recomputing")
  }
  
  if (!exists("DGFC.mcmc", mode = "function")) {
    source(file.path(s$repo, "_packages.R"))
    source(file.path(s$repo, "_helpers", "_helpers.R"))
    source(file.path(s$repo, "_helpers", "_sim_dgp.R"))
    source(file.path(s$repo, "_helpers", "_sim_metrics.R"))
  }
  if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    RhpcBLASctl::blas_set_num_threads(1)
  }
  
  t0 <- Sys.time()
  
  out <- tryCatch({
    
    Y      <- s$paths[[task$dgp]]
    n      <- s$nvar[[task$dgp]]
    disc   <- s$disc[[task$dgp]]
    Ytr    <- Y[1:task$t, , drop = FALSE]
    actual <- Y[task$t + 1, ]
    sp <- !disc
    
    # DGFC, two arms from one fit
    draws <- DGFC.mcmc(Ytr, ndraw = s$dfc_ndraw,
                       burn = s$dfc_nburn, thin = s$dfc_nthin)
    
    rng <- if (exists(".Random.seed", envir = .GlobalEnv))
      get(".Random.seed", envir = .GlobalEnv) else NULL
    
    fc_ma <- DGFC.forecast(s$H, draws, use_spline = sp)
    
    if (!is.null(rng)) assign(".Random.seed", rng, envir = .GlobalEnv)
    
    fc_ec <- DGFC.forecast(s$H, draws, use_spline = sp,
                           use_ecdf = TRUE, Y = Ytr)
    
    # BVAR
    bv <- bvar(Ytr, lags = s$bvar_lag, verbose = FALSE,
               n_draw = s$bvar_ndraw * s$bvar_nthin + s$bvar_nburn,
               n_burn = s$bvar_nburn, n_thin = s$bvar_nthin)
    fc_bvar <- aperm(predict(bv, horizon = s$H)$fcast, c(2, 3, 1))
    
    # DLM, local level, fit univariately
    nd      <- s$dlm_ndraw
    keep    <- (s$dlm_nburn + 1):(s$dlm_nburn + nd)
    fc_dlm  <- array(0, c(s$H, n, nd))
    
    for (i in seq_len(n)) {
      g <- dlmGibbsDIG(Ytr[, i],
                       dlmModPoly(order = 1, m0 = 0, C0 = s$dlm_C0),
                       shape.y     = s$dlm_shape_y,
                       rate.y      = s$dlm_rate_y,
                       shape.theta = s$dlm_shape_theta,
                       rate.theta  = s$dlm_rate_theta,
                       n.sample    = s$dlm_nburn + nd,
                       thin        = s$dlm_nthin,
                       ind         = 1,
                       save.states = TRUE,
                       progressBar = FALSE)
      
      s_last <- g$theta[task$t + 1, 1, keep]                  # filtered state
      s_next <- rnorm(nd, mean = s_last, sd = sqrt(g$dW[keep, 1]))
      fc_dlm[1, i, ] <- rnorm(nd, mean = s_next, sd = sqrt(g$dV[keep]))
    }
    
    # score
    arms <- list(`DGFC-MA`   = fc_ma[1, , , drop = FALSE],
                 `DGFC-ECDF` = fc_ec[1, , , drop = FALSE],
                 BVAR        = fc_bvar[1, , , drop = FALSE],
                 DLM         = fc_dlm[1, , , drop = FALSE])
    
    rows <- do.call(rbind, lapply(names(arms), function(mod) {
      do.call(rbind, lapply(seq_len(n), function(i) {
        dr <- as.numeric(arms[[mod]][1, i, ])
        cm <- continuous_forecast_metrics(actual[i], s$ALPH, dr)
        dm <- discrete_forecast_metrics(actual[i], s$ALPH, dr)
        data.frame(dgp      = task$dgp,
                   t        = task$t,
                   model    = mod,
                   variable = i,
                   discrete = disc[i],
                   actual   = actual[i],
                   MSE      = cm[1],
                   MAE      = dm[1],
                   COV_HDI  = cm[2],
                   COV_EQT  = dm[2],
                   SIZE_HDI = cm[3],
                   SIZE_EQT = dm[3],
                   CRPS     = cm[4],
                   stringsAsFactors = FALSE)
      }))
    }))
    
    list(rows = rows, dgp = task$dgp, t = task$t)
    
  }, error = function(e) {
    list(error = conditionMessage(e), dgp = task$dgp, t = task$t)
  })
  
  message(sprintf("%s origin %d%s%.2f min", task$dgp, task$t,
                  if (is.null(out$error)) " done in " else " FAILED after ",
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  
  if (is.null(out$error)) saveRDS(out, ckpt)
  out
}

# ==============================================================================
# run it hot!
# ==============================================================================

grid  <- expand.grid(t = TSTART:TSTOP, dgp = DGPS, stringsAsFactors = FALSE)

# Longest training windows first. Cost grows with t, so dispatching the
# expensive tasks early means the run ends on cheap ones instead of waiting on
# a single straggler fitting T = 200 after everyone else has finished.
grid  <- grid[order(-grid$t), ]
tasks <- split(grid, seq_len(nrow(grid)))

message("dispatching ", length(tasks), " tasks across ", nbrOfWorkers(), " workers")

run_start <- Sys.time()

results <- future_lapply(
  tasks, run_origin, s = settings,
  future.seed       = TRUE,
  future.chunk.size = 1,
  future.packages   = c("MASS", "MCMCpack", "mvtnorm", "sn", "matrixNormal",
                        "KFAS", "BVAR", "dlm", "HDInterval",
                        "scoringRules", "scoringutils")
)

message(sprintf("Loop total: %.2f min",
                as.numeric(difftime(Sys.time(), run_start, units = "mins"))))

# ==============================================================================
# assemble
# ==============================================================================

failed <- which(vapply(results, function(r) !is.null(r$error), logical(1)))
if (length(failed)) {
  message("FAILED tasks: ", length(failed))
  for (k in failed)
    message("  ", results[[k]]$dgp, " t = ", results[[k]]$t, ": ",
            results[[k]]$error)
} else {
  message("All ", length(results), " origins completed.")
}

ok   <- vapply(results, function(r) is.null(r$error), logical(1))
long <- do.call(rbind, lapply(results[ok], `[[`, "rows"))

saveRDS(list(
  long   = long,
  paths  = paths,
  rho    = vapply(dgps, `[[`, numeric(1), "rho"),
  disc   = lapply(dgps, `[[`, "discrete"),
  config = cfg,
  built  = Sys.time()
), OUT_RDS)

message("wrote ", OUT_RDS, ": ", nrow(long), " rows")

# ==============================================================================
# quick look, so a bad run is obvious before anything is plotted
# ==============================================================================

cat("\n--- mean CRPS by DGP and model, pooled over origins and variables ---\n")
print(round(tapply(long$CRPS, list(long$dgp, long$model), mean), 3))

cat("\n--- mean 95% interval coverage (HDI) ---\n")
print(round(tapply(long$COV_HDI, list(long$dgp, long$model), mean), 3))

cat("\ndone\n")