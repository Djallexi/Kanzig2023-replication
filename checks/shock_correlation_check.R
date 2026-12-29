# =============================================================================
#  Why is a shock built with the OLS impact vector correlated 0.995, and not 1,
#  with Känzig's published shock? (Answer: he builds it with the bias-corrected
#  impact vector, 2 * OLS - bootstrap median; see section 4.)
#
#  Run from the repository folder:   Rscript checks/shock_correlation_check.R
#  Writes output/check_shock_correlation.txt
# =============================================================================

suppressPackageStartupMessages(library(readxl))
set.seed(2026)
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE); dir.create("output", showWarnings = FALSE)
# Känzig's files are in data/raw; a missing one is downloaded from the commit in
# data/manifest.csv, and each is checked against its MD5 there.
manifest <- read.csv("data/manifest.csv", stringsAsFactors = FALSE)
for (i in seq_len(nrow(manifest))) {
  dest <- file.path("data/raw", manifest$file[i])
  if (!file.exists(dest)) download.file(manifest$url[i], dest, mode = "wb", quiet = TRUE)
  if (unname(tools::md5sum(dest)) != manifest$md5[i]) stop(dest, " is not the file listed in data/manifest.csv")
}
sink("output/check_shock_correlation.txt", split = TRUE)

## Data and baseline VAR ------------------------------------------------------------
raw   <- as.data.frame(read_excel("data/raw/dataCPS.xlsx", sheet = "Data"))
mon   <- as.data.frame(read_excel("data/raw/carbonPolicyShocks.xlsx", sheet = "Monthly"))
daily <- as.data.frame(read_excel("data/raw/carbonPolicyShocks.xlsx", sheet = "Daily"))
dates <- raw$Date; p <- 6; Tn <- nrow(raw); keep <- (p + 1):Tn

build_Y <- function(oil = "real")
  cbind(100 * log(raw$EKESCPENF_SA), 100 * log(raw$GHGTotal_IP), 100 * log(raw$EKCPHARMF_SA),
        100 * log(raw$EKIPTOTG), raw$EMECB2Y, raw$EKESUNEMO, 100 * log(raw$DJSTO50),
        if (oil == "real") 100 * log(raw$DCOILBRENTEU / raw$EKCPHARMF_SA) else 100 * log(raw$DCOILBRENTEU))
Y <- build_Y()
z_full <- mon$Surprise[match(dates, mon$Date)]; z_full[is.na(z_full)] <- 0
z   <- z_full[keep]
pub <- mon$Shock[match(dates, mon$Date)][keep]
D   <- as.numeric(dates >= "2011M07" & dates <= "2012M03")

fit_var <- function(Y, p, D) {
  Tn <- nrow(Y)
  X  <- cbind(1, if (!is.null(D)) D[(p + 1):Tn],
              do.call(cbind, lapply(1:p, function(l) Y[(p + 1 - l):(Tn - l), , drop = FALSE])))
  Yt <- Y[(p + 1):Tn, , drop = FALSE]
  B  <- solve(crossprod(X), crossprod(X, Yt))
  list(B = B, X = X, Yt = Yt, U = Yt - X %*% B)
}
s1_of <- function(U, z) {
  Uc <- sweep(U, 2, colMeans(U)); zc <- z - mean(z)
  as.vector(crossprod(zc, Uc)) / sum(zc * Uc[, 1])
}
first_stage <- function(u1, z) {
  X <- cbind(1, z); XtXi <- solve(crossprod(X)); b <- XtXi %*% crossprod(X, u1)
  e <- as.vector(u1 - X %*% b); m <- length(u1)
  V <- XtXi %*% crossprod(X * e) %*% XtXi * m / (m - 2)
  c(F = b[2]^2 / V[2, 2], R2 = 100 * (1 - sum(e^2) / sum((u1 - mean(u1))^2)))
}
shock_corr <- function(U, s1, Sig) cor(as.vector(U %*% solve(Sig, s1)), pub)

f0    <- fit_var(Y, p, D); U <- f0$U
Sigma <- crossprod(U) / (nrow(U) - nrow(f0$B))
s1    <- s1_of(U, z)
fs    <- first_stage(U[, 1], z)
A <- lapply(1:p, function(l) t(f0$B[2 + (l - 1) * 8 + 1:8, ]))
C <- rbind(do.call(cbind, A), cbind(diag(8 * (p - 1)), matrix(0, 8 * (p - 1), 8)))

cat("== 1. Baseline, step by step ==\n")
cat("Data:", Tn, "months;", nrow(daily), "event days;", sum(z_full != 0), "months with a non-zero surprise\n")
cat("Monthly surprise = sum of daily surprises? max gap:",
    max(abs(as.numeric(tapply(daily$Surprise, format(as.Date(daily$Date), "%YM%m"), sum)[dates]) - z_full), na.rm = TRUE), "\n")
cat("VAR:", nrow(U), "usable months,", nrow(f0$B), "coefficients per equation, largest root",
    round(max(Mod(eigen(C, only.values = TRUE)$values)), 4), "\n")
cat(sprintf("First stage: robust F = %.2f (paper 16.85), R2 = %.2f%% (paper 2.38%%)\n", fs["F"], fs["R2"]))
cat("Impact vector s1:", paste(sprintf("%.3f", s1), collapse = " "), "\n")
cat(sprintf("Correlation with the published shock: %.4f\n\n", shock_corr(U, s1, Sigma)))

## 2. Change one ingredient at a time --------------------------------------------------
run <- function(label, Y = build_Y(), p = 6, D = D_base, id_from = "1999M07", sig_T = FALSE, U_over = NULL) {
  f <- fit_var(Y, p, D); Ux <- if (is.null(U_over)) f$U else U_over
  d <- dates[(p + 1):nrow(Y)]; zz <- z_full[(p + 1):nrow(Y)]; k <- d >= id_from
  s <- s1_of(Ux[k, , drop = FALSE], zz[k]); fsx <- first_stage(Ux[k, 1], zz[k])
  Sg <- crossprod(Ux) / (if (sig_T) nrow(Ux) else nrow(Ux) - nrow(f$B))
  pb <- mon$Shock[match(dates, mon$Date)][(p + 1):nrow(Y)]
  data.frame(test = label, corr = round(cor(as.vector(Ux %*% solve(Sg, s)), pb), 4),
             F = round(fsx["F"], 2), R2 = round(fsx["R2"], 2), row.names = NULL)
}
D_base <- D
lag_rows <- 3:50
sim <- function(B, Us) { Ys <- matrix(0, nrow(Us) + p, 8); Ys[1:p, ] <- Y[1:p, ]; Ac <- t(B[lag_rows, ])
  for (t in (p + 1):nrow(Ys)) Ys[t, ] <- B[1, ] + B[2, ] * D[t] + Ac %*% as.vector(t(Ys[(t - 1):(t - p), ])) + Us[t - p, ]; Ys }
Bsum <- 0 * f0$B
for (b in 1:500) { Us <- U[sample.int(nrow(U), replace = TRUE), ]; Us <- sweep(Us, 2, colMeans(Us)); Bsum <- Bsum + fit_var(sim(f0$B, Us), p, D)$B }
Bc <- f0$B; Bc[lag_rows, ] <- 2 * f0$B[lag_rows, ] - (Bsum / 500)[lag_rows, ]
U_bc <- f0$Yt - f0$X %*% Bc

cat("== 2. One ingredient changed at a time ==\n")
print(rbind(
  run("Baseline"),
  run("Sigma divided by T instead of T-k", sig_T = TRUE),
  run("s1 identified on 2005-2019 only", id_from = "2005M01"),
  run("Brent not deflated by the HICP", Y = build_Y("nominal")),
  run("No crisis dummy", D = NULL),
  run("12 lags instead of 6", p = 12),
  run("Residuals from bias-corrected coefficients", U_over = U_bc)), row.names = FALSE)

## 3. The decisive test ------------------------------------------------------------------
cat("\n== 3. Is the published shock a combination of OUR residuals? ==\n")
fit_pub <- lm(pub ~ U - 1)
cat(sprintf("R2 of the published shock on our 8 VAR residuals: %.6f\n", summary(fit_pub)$r.squared))
s1_pub <- as.vector(Sigma %*% coef(fit_pub)); s1_pub <- s1_pub / s1_pub[1]

# Robust sampling spread of s1 from the moving-block bootstrap
l <- 20; Teff <- nrow(U); nbk <- ceiling(Teff / l); pos <- rep(1:l, nbk)[1:Teff]
cmU <- t(sapply(1:l, function(j) colMeans(U[j:(Teff - l + j), ])))
cmz <- sapply(1:l, function(j) { s <- z[j:(Teff - l + j)]; mean(s[s != 0]) - mean(z[z != 0]) })  # as in the author's code
S1 <- matrix(NA, 2000, 8)
for (b in 1:2000) {
  st <- sample.int(Teff - l + 1, nbk, replace = TRUE); idx <- as.vector(outer(0:(l - 1), st, "+"))[1:Teff]
  zb <- z[idx]; nz <- zb != 0; zb[nz] <- zb[nz] - cmz[pos][nz]
  fb <- fit_var(sim(f0$B, U[idx, ] - cmU[pos, ]), p, D)
  S1[b, ] <- s1_of(fb$U, zb)
}
spread <- apply(S1, 2, IQR) / 1.349
tab <- data.frame(variable = c("HICP energy", "GHG emissions", "HICP", "Industrial production",
                               "Two-year rate", "Unemployment", "Stock prices", "Oil price"),
                  s1_replication = round(s1, 3), s1_implied_by_published_shock = round(s1_pub, 3),
                  gap = round(s1 - s1_pub, 3), bootstrap_spread = round(spread, 3),
                  gap_in_spreads = round((s1 - s1_pub) / spread, 2))
print(tab[-1, ], row.names = FALSE)

## 4. Candidate sources of the published impact vector --------------------------------
cat("\n== 4. Which impact vector reproduces the published shock? ==\n")
cand <- list("Baseline surprise" = s1)
for (sh in c("Baseline", "Pct")) {
  lg <- as.data.frame(read_excel("data/raw/carbonPolicyShocks_legacy.xlsx", sheet = sh))
  zl <- lg$Surprise[match(dates, lg$Date)]; zl[is.na(zl)] <- 0
  cand[[paste0("Legacy 2023 surprise (", sh, ")")]] <- s1_of(U, zl[keep])
}
cand[["s1 from bias-corrected residuals"]] <- s1_of(U_bc, z)
cand[["Hall-corrected s1"]] <- 2 * s1 - colMeans(S1)
cand[["Bootstrap median of s1"]] <- apply(S1, 2, median)
cand[["Author's method: 2 * s1 - bootstrap median"]] <- 2 * s1 - apply(S1, 2, median)
print(data.frame(candidate = names(cand),
                 corr = round(sapply(cand, function(s) shock_corr(U, s, Sigma)), 4), row.names = NULL), row.names = FALSE)

## 5. Where do the shocks differ? ---------------------------------------------------------
gap <- residuals(lm(scale(pub) ~ scale(as.vector(U %*% solve(Sigma, s1)))))
d <- dates[keep]
cat(sprintf("\nGap: first-order autocorrelation %.3f; correlation before 2005 %.4f, from 2005 %.4f\n",
            acf(gap, plot = FALSE)$acf[2],
            cor(as.vector(U %*% solve(Sigma, s1))[d < "2005M01"], pub[d < "2005M01"]),
            cor(as.vector(U %*% solve(Sigma, s1))[d >= "2005M01"], pub[d >= "2005M01"])))
sink()
