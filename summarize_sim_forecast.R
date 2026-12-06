# ==============================================================================
# Run from the repo root.
# ==============================================================================

RDS <- "simfcast_T200_s8675309.rds"

res   <- readRDS(RDS)
long  <- res$long
BINW  <- 25

cat("rows:", nrow(long),
    " origins:", length(unique(long$t)),
    " dgps:", length(unique(long$dgp)),
    " models:", length(unique(long$model)), "\n")
cat("persistence (companion spectral radius):\n"); print(round(res$rho, 3))

# ==============================================================================
# 0. Integrity. Anything here that is not zero needs explaining before the
# numbers below mean anything.
# ==============================================================================

cat("\n=== integrity ===\n")
cat("non-finite values:",
    sum(!is.finite(as.matrix(long[, c("MSE","MAE","CRPS",
                                      "SIZE_HDI","SIZE_EQT")]))), "\n")
cat("zero-width intervals:",
    sum(long$SIZE_HDI <= 0 | long$SIZE_EQT <= 0), "\n")
expected <- length(unique(long$t)) * 4 * 2
cat("rows per dgp (expect ", expected, "): ", sep = "")
cat(paste(table(long$dgp), collapse = " "), "\n")

# pick the reported convention per row
long$point <- ifelse(long$discrete, long$MAE,      long$MSE)
long$cov   <- ifelse(long$discrete, long$COV_EQT,  long$COV_HDI)
long$size  <- ifelse(long$discrete, long$SIZE_EQT, long$SIZE_HDI)
long$pname <- ifelse(long$discrete, "MAE", "MSE")

MODS <- c("DGFC-MA", "DGFC-ECDF", "BVAR", "DLM")

# ==============================================================================
# 1. The headline table. Per DGP and variable, because the variables are on
# different scales and pooling them hides which one is driving a result
# ==============================================================================

cat("\n=== per variable, averaged over all", length(unique(long$t)),
    "origins ===\n")

for (g in unique(long$dgp)) {
  for (v in sort(unique(long$variable[long$dgp == g]))) {
    sub <- long[long$dgp == g & long$variable == v, ]
    tab <- t(vapply(MODS, function(m) {
      z <- sub[sub$model == m, ]
      c(point = mean(z$point), COV = mean(z$cov),
        SIZE = mean(z$size), CRPS = mean(z$CRPS))
    }, numeric(4)))
    colnames(tab)[1] <- sub$pname[1]
    cat("\n", g, "  variable ", v,
        if (sub$discrete[1]) "  (count)" else "  (continuous)", "\n", sep = "")
    print(round(tab, 3))
  }
}

# ==============================================================================
# 2. Who wins, counted over origins rather than averaged. This is the best on k 
# of n series language the applications sections already use
# ==============================================================================

cat("\n=== share of origins on which each model has the lowest CRPS ===\n")

for (g in unique(long$dgp)) {
  sub <- long[long$dgp == g, ]
  tab <- t(vapply(sort(unique(sub$variable)), function(v) {
    z   <- sub[sub$variable == v, ]
    w   <- tapply(seq_len(nrow(z)), z$t, function(ix)
             z$model[ix][which.min(z$CRPS[ix])])
    vapply(MODS, function(m) mean(w == m), numeric(1))
  }, numeric(length(MODS))))
  rownames(tab) <- paste("variable", sort(unique(sub$variable)))
  cat("\n", g, "\n", sep = "")
  print(round(tab, 3))
}

# ==============================================================================
# 3. Margin adjustment against fixed ECDF, paired
# ==============================================================================

cat("\n=== margin adjustment vs fixed ECDF (paired) ===\n")

ma <- long[long$model == "DGFC-MA",   ]
ec <- long[long$model == "DGFC-ECDF", ]
key_ma <- paste(ma$dgp, ma$t, ma$variable)
key_ec <- paste(ec$dgp, ec$t, ec$variable)
ec <- ec[match(key_ma, key_ec), ]
stopifnot(identical(paste(ma$dgp, ma$t, ma$variable),
                    paste(ec$dgp, ec$t, ec$variable)))

pair <- data.frame(dgp = ma$dgp, variable = ma$variable,
                   d_crps = ma$CRPS - ec$CRPS,       # negative favours MA
                   d_size = ma$size - ec$size,
                   cov_ma = ma$cov, cov_ec = ec$cov)

tab <- t(vapply(split(pair, list(pair$dgp, pair$variable), drop = TRUE),
                function(z) c(`MA better CRPS` = mean(z$d_crps < 0),
                              `mean dCRPS`     = mean(z$d_crps),
                              `mean dSIZE`     = mean(z$d_size),
                              `COV MA`         = mean(z$cov_ma),
                              `COV ECDF`       = mean(z$cov_ec)),
                numeric(5)))
print(round(tab, 3))

# ==============================================================================
# 4. Behaviour against training size. This is the data behind the Figure 5 replacement
# ==============================================================================

cat("\n=== coverage by training-size bin (width", BINW, ") ===\n")

long$bin <- cut(long$t, breaks = seq(min(long$t) - 1, max(long$t) + BINW, BINW),
                dig.lab = 4)

for (g in unique(long$dgp)) {
  sub <- long[long$dgp == g, ]
  cat("\n", g, "  coverage\n", sep = "")
  print(round(tapply(sub$cov, list(sub$bin, sub$model), mean), 3))
}

cat("\n=== CRPS by training-size bin, pooled over DGPs and variables ===\n")
cat("(scales differ across DGPs, so read the trend within a column,",
    "not across rows)\n")
print(round(tapply(long$CRPS, list(long$bin, long$model), mean), 3))

# ==============================================================================
# 5. In the smoke test BVAR led DGFC-MA on varma_copula, which is the DGP the
# paper most expects to win, having a count margin and a skew-t margin.
# ==============================================================================

cat("\n=== varma_copula, DGFC-MA against BVAR, per variable ===\n")

vc <- long[long$dgp == "varma_copula", ]
for (v in sort(unique(vc$variable))) {
  a <- vc[vc$variable == v & vc$model == "DGFC-MA", ]
  b <- vc[vc$variable == v & vc$model == "BVAR",    ]
  b <- b[match(a$t, b$t), ]
  cat(sprintf("variable %d (%s): DGFC-MA mean CRPS %.3f, BVAR %.3f, ",
              v, if (a$discrete[1]) "count" else "continuous",
              mean(a$CRPS), mean(b$CRPS)))
  cat(sprintf("DGFC-MA lower on %.0f%% of origins\n",
              100 * mean(a$CRPS < b$CRPS)))
}

cat("\ndone\n")
