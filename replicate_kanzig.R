# =============================================================================
#  Replication of the baseline proxy SVAR in
#  Känzig, D. R. "The Unequal Economic Consequences of Carbon Pricing",
#  NBER Working Paper 31221 (conditionally accepted, American Economic Review).
#
#  Reproduces: Figure 3 (impulse responses to a carbon policy shock),
#              the first-stage statistics, and the monthly shock series.
#  The method follows the author's replication package (openICPSR 246171-V1,
#  Codes/Empirics/s3a_proxyVAR_baseline.m and subfiles/runProxyVAR.m),
#  re-implemented here in R.
#
#  HOW TO RUN (one command, nothing to prepare):
#    in R / RStudio, with this folder as working directory:
#        source("replicate_kanzig.R")
#    or in a terminal opened in this folder:
#        Rscript replicate_kanzig.R
#
#  Känzig's public data (CC BY 4.0) are in data/raw, listed in data/manifest.csv;
#  the script checks them and writes every result into output/. A full run (10,000 bootstrap draws) takes about
#  a minute; set the environment variable KANZIG_NBOOT=500 for a quick test.
# =============================================================================

## 0. Settings (as in the author's baseSettings) ---------------------------------
cfg <- list(
  p          = 6,      # VAR lag order
  H          = 36,     # horizons shown in Figure 3 (months)
  nboot      = as.integer(Sys.getenv("KANZIG_NBOOT", "10000")),  # bootstrap draws
  bias_corr  = as.logical(Sys.getenv("KANZIG_BIASCORR", "TRUE")),  # 2 * OLS - bootstrap median
  min_proxy  = 15,     # a bootstrap draw needs at least 15 non-zero surprises
  alpha      = c(0.10, 0.32),  # 90% and 68% bands (Hall percentile intervals)
  seed       = 123,    # Matlab's rng(123) in the author's s3a_proxyVAR_baseline.m
  data_dir   = "data/raw",
  manifest   = "data/manifest.csv",
  out_dir    = "output"
)

pkgs <- c("readxl", "ggplot2")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages({ library(readxl); library(ggplot2) })

dir.create(cfg$data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cfg$out_dir, showWarnings = FALSE)
t_start <- Sys.time()

## 1. Känzig's data ---------------------------------------------------------------
# The files are in data/raw. A missing file is downloaded from the commit of Känzig's
# repository given in data/manifest.csv. Every file is checked against its MD5 in the
# manifest, so the run stops if a file is not the one used for the results.
manifest <- read.csv(cfg$manifest, stringsAsFactors = FALSE)
for (i in seq_len(nrow(manifest))) {
  dest <- file.path(cfg$data_dir, manifest$file[i])
  if (!file.exists(dest)) {
    message("Downloading ", manifest$file[i], " ...")
    download.file(manifest$url[i], dest, mode = "wb", quiet = TRUE)
  }
  if (unname(tools::md5sum(dest)) != manifest$md5[i])
    stop(dest, " is not the file listed in ", cfg$manifest)
}

## 2. Build the VAR dataset (Section 3.2; author's modelVariableSpec.m) ----------
raw <- as.data.frame(read_excel(file.path(cfg$data_dir, "dataCPS.xlsx"), sheet = "Data"))
mon <- as.data.frame(read_excel(file.path(cfg$data_dir, "carbonPolicyShocks.xlsx"), sheet = "Monthly"))

var_names <- c("HICP energy", "GHG emissions", "HICP", "Industrial production",
               "Two-year rate", "Unemployment rate", "Stock prices", "Oil price")
var_units <- c("%", "%", "%", "%", "ppt", "ppt", "%", "%")

# Log levels x100, except the two rates in levels. Stock and oil prices are
# deflated by the HICP (real prices), as in the author's code.
Y <- cbind(
  100 * log(raw$EKESCPENF_SA),                           # HICP energy
  100 * log(raw$GHGTotal_IP),                            # GHG emissions (monthly, disaggregated)
  100 * log(raw$EKCPHARMF_SA),                           # HICP headline
  100 * log(raw$EKIPTOTG),                               # industrial production
  raw$EMECB2Y,                                           # two-year rate
  raw$EKESUNEMO,                                         # unemployment rate
  100 * log(raw$DJSTO50 / raw$EKCPHARMF_SA * 100),       # real EUROSTOXX50
  100 * log(raw$DCOILBRENTEU / raw$EKCPHARMF_SA * 100)   # real Brent price
)
colnames(Y) <- var_names
dates <- raw$Date                                        # "1999M01" ... "2019M12"
stopifnot(!anyNA(Y), dates[1] == "1999M01", tail(dates, 1) == "2019M12")

# Instrument: monthly carbon policy surprise, censored to zero before 2005.
z_full <- mon$Surprise[match(dates, mon$Date)]
z_full[is.na(z_full)] <- 0
kanzig_shock <- mon$Shock[match(dates, mon$Date)]        # his published shock, used as a check

# Dummy for the European sovereign debt crisis, July 2011 to March 2012.
D <- as.numeric(dates >= "2011M07" & dates <= "2012M03")

n <- ncol(Y); p <- cfg$p; Tn <- nrow(Y); Teff <- Tn - p
z <- z_full[(p + 1):Tn]
lag_rows <- 2 + seq_len(n * p)                           # rows of B holding lag coefficients

## 3. Helper functions --------------------------------------------------------------
lag_matrix <- function(Y, p) {
  Tn <- nrow(Y)
  do.call(cbind, lapply(seq_len(p), function(l) Y[(p + 1 - l):(Tn - l), , drop = FALSE]))
}

# OLS VAR in levels with a constant and the crisis dummy. B is (2 + n*p) x n.
fit_var <- function(Y, p, D) {
  Tn <- nrow(Y)
  X  <- cbind(1, D[(p + 1):Tn], lag_matrix(Y, p))
  Yt <- Y[(p + 1):Tn, , drop = FALSE]
  B  <- qr.coef(qr(X), Yt)                                # QR, like Matlab's backslash
  list(B = B, U = Yt - X %*% B)
}

# Simulate the VAR forward from the first p observations and given residuals.
simulate_var <- function(B, Y0, U, D, p) {
  n <- ncol(U); Tn <- nrow(U) + p
  Acat <- t(B[lag_rows, , drop = FALSE])                 # n x (n*p): [A1 A2 ... Ap]
  Ys <- matrix(0, Tn, n); Ys[1:p, ] <- Y0
  for (t in (p + 1):Tn) {
    lags <- as.vector(t(Ys[(t - 1):(t - p), , drop = FALSE]))
    Ys[t, ] <- B[1, ] + B[2, ] * D[t] + Acat %*% lags + U[t - p, ]
  }
  Ys
}

# External-instrument identification by 2SLS: regress each residual on the
# energy residual, instrumented by z (with a constant). Normalisation: s1[1] = 1.
identify_s1 <- function(U, z) {
  Uc <- sweep(U, 2, colMeans(U)); zc <- z - mean(z)
  as.vector(crossprod(zc, Uc)) / sum(zc * Uc[, 1])
}

# First stage: energy residual on the surprise, with heteroskedasticity-robust F.
first_stage <- function(u1, z) {
  X <- cbind(1, z); XtXi <- solve(crossprod(X))
  b <- as.vector(XtXi %*% crossprod(X, u1)); e <- as.vector(u1 - X %*% b); m <- length(u1)
  V0 <- XtXi %*% crossprod(X * e) %*% XtXi
  c(coef = b[2],
    F_robust = b[2]^2 / (V0[2, 2] * m / (m - 2)),
    R2 = 1 - sum(e^2) / sum((u1 - mean(u1))^2))
}

# Matlab's random numbers, reproduced in R. Matlab's rng(seed) seeds the
# Mersenne Twister with init_genrand(seed), and rand() builds each draw from two
# 32-bit outputs (genrand_res53). R uses the same Mersenne Twister, so we load
# Matlab's initial state into .Random.seed and rebuild Matlab's draws from R's
# 32-bit outputs. Check: after matlab_rng(1), matlab_rand(3) gives 0.4170,
# 0.7203, 0.0001, as rng(1); rand(1,3) does in Matlab.
mul32 <- function(x, a) {                                # x * a mod 2^32, exact in doubles
  xl <- x %% 65536; xh <- x %/% 65536; al <- a %% 65536; ah <- a %/% 65536
  (xl * al + ((xh * al + xl * ah) %% 65536) * 65536) %% 2^32
}
matlab_rng <- function(seed) {
  mt <- numeric(624); mt[1] <- seed
  for (i in 2:624) {
    x <- mt[i - 1]
    x <- x - x %% 4 + bitwXor(as.integer(x %% 4), as.integer(x %/% 2^30))  # x xor (x >> 30)
    mt[i] <- (mul32(x, 1812433253) + (i - 1)) %% 2^32
  }
  s <- ifelse(mt >= 2^31, mt - 2^32, mt)                 # as signed 32-bit integers
  stopifnot(!any(s == -2^31))
  set.seed(1, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  assign(".Random.seed", c(.Random.seed[1], 624L, as.integer(s)), envir = globalenv())
  invisible(NULL)
}
matlab_rand <- function(n) {                             # n draws of Matlab's rand()
  y <- floor(runif(2 * n) * 2^32)                        # R's raw 32-bit outputs
  (y[c(TRUE, FALSE)] %/% 32 * 67108864 + y[c(FALSE, TRUE)] %/% 64) / 9007199254740992
}

impulse_responses <- function(B, s1, n, p, H) {
  A <- lapply(seq_len(p), function(l) t(B[2 + (l - 1) * n + seq_len(n), , drop = FALSE]))
  Psi <- vector("list", H + 1); Psi[[1]] <- diag(n)
  for (h in seq_len(H)) {
    M <- matrix(0, n, n)
    for (l in seq_len(min(h, p))) M <- M + A[[l]] %*% Psi[[h + 1 - l]]
    Psi[[h + 1]] <- M
  }
  t(vapply(Psi, function(P) as.vector(P %*% s1), numeric(n)))   # (H+1) x n
}

# Residual-based moving-block bootstrap (Jentsch and Lunsford, 2019), as in the author's
# runProxyVAR.m. Blocks of (residuals, surprise) are drawn jointly and centred; the VAR is
# rebuilt recursively, re-estimated, and the shock re-identified in each draw. A draw with
# fewer than min_proxy non-zero surprises is redrawn. Draws use Matlab's rng(seed) stream.
# fit: fit_var() result on the data Y; z: surprise aligned with the VAR residuals.
# Returns list(boot = nboot x (H+1) x n array of impulse responses, l = block length).
block_bootstrap <- function(fit, Y, z, D, p, H, nboot, min_proxy, seed) {
  n <- ncol(Y); Teff <- nrow(fit$U)
  l <- round(5.03 * Teff^(1 / 4)); n_blocks <- ceiling(Teff / l)
  pos <- rep(1:l, n_blocks)[1:Teff]
  cmU <- t(vapply(1:l, function(j) colMeans(fit$U[j:(Teff - l + j), , drop = FALSE]), numeric(n)))
  # The surprise is centred over its non-zero values only, so zeros stay zeros.
  cmz <- vapply(1:l, function(j) { s <- z[j:(Teff - l + j)]; mean(s[s != 0]) - mean(z[z != 0]) }, numeric(1))

  message("Bootstrap: ", nboot, " draws, block length ", l, " ...")
  matlab_rng(seed)                                       # same random stream as the author
  boot <- array(NA_real_, dim = c(nboot, H + 1, n))
  b <- 1
  while (b <= nboot) {
    st  <- ceiling((Teff - l + 1) * matlab_rand(n_blocks))   # block starts, as in runProxyVAR.m
    idx <- as.vector(outer(0:(l - 1), st, "+"))[1:Teff]
    zb  <- z[idx]
    if (sum(zb != 0) < min_proxy) next                   # too few surprises: draw again
    nz  <- zb != 0
    zb[nz] <- zb[nz] - cmz[pos][nz]
    Ub  <- fit$U[idx, , drop = FALSE] - cmU[pos, , drop = FALSE]
    fb  <- fit_var(simulate_var(fit$B, Y[1:p, ], Ub, D, p), p, D)
    boot[b, , ] <- impulse_responses(fb$B, identify_s1(fb$U, zb), n, p, H)
    if (b %% 2000 == 0) message("  ", b, " / ", nboot)
    b <- b + 1
  }
  list(boot = boot, l = l)
}

## 4. Point estimates (OLS) -------------------------------------------------------
message("Estimating the VAR ...")
fit <- fit_var(Y, p, D)
s1  <- identify_s1(fit$U, z)
fs  <- first_stage(fit$U[, 1], z)
irf_ols <- impulse_responses(fit$B, s1, n, p, cfg$H)
Sigma <- crossprod(fit$U) / (Teff - nrow(fit$B))         # T - n*p - n_exo

## 5. Residual-based moving-block bootstrap (Jentsch and Lunsford, 2019) ---------
bs   <- block_bootstrap(fit, Y, z, D, p, cfg$H, cfg$nboot, cfg$min_proxy, cfg$seed)
boot <- bs$boot; l <- bs$l

## 6. Bias correction and Hall percentile bands (author's runProxyVAR.m) ---------
# Matlab's quantile() interpolates as R's type 5.
q <- function(pr) apply(boot, c(2, 3), quantile, probs = pr, type = 5, na.rm = TRUE)
irf_point <- if (cfg$bias_corr) 2 * irf_ols - q(0.5) else irf_ols
bands <- list(q05 = 2 * irf_ols - q(1 - cfg$alpha[1] / 2), q95 = 2 * irf_ols - q(cfg$alpha[1] / 2),
              q16 = 2 * irf_ols - q(1 - cfg$alpha[2] / 2), q84 = 2 * irf_ols - q(cfg$alpha[2] / 2))
colnames(irf_point) <- var_names

# Shock series (Stock and Watson, 2018), built as in the author's code with the
# bias-corrected impact vector and unit normalisation.
b1 <- irf_point[1, ]
w  <- solve(Sigma, b1)
shock <- as.vector(fit$U %*% w) / as.numeric(t(b1) %*% w)
pub <- kanzig_shock[(p + 1):Tn]; ok <- !is.na(pub)
corr_shock <- cor(shock[ok], pub[ok])
maxdiff_shock <- max(abs(shock[ok] - pub[ok]))

## 7. Tables ------------------------------------------------------------------------
irf_tab <- do.call(rbind, lapply(seq_len(n), function(i) data.frame(
  variable = var_names[i], unit = var_units[i], horizon = 0:cfg$H,
  point = irf_point[, i], point_ols = irf_ols[, i], q05 = bands$q05[, i], q16 = bands$q16[, i],
  q84 = bands$q84[, i], q95 = bands$q95[, i])))
write.csv(irf_tab, file.path(cfg$out_dir, "irf_carbon_policy_shock.csv"), row.names = FALSE)
write.csv(data.frame(date = dates[(p + 1):Tn], surprise = z, shock_replicated = shock, shock_kanzig = pub),
          file.path(cfg$out_dir, "shock_series.csv"), row.names = FALSE)

peak <- function(i, fun) { v <- irf_point[, i]; k <- if (fun == "min") which.min(v) else which.max(v)
  sprintf("%6.2f %-3s at month %2d", v[k], var_units[i], k - 1) }
summary_lines <- c(
  "Replication of Känzig, The Unequal Economic Consequences of Carbon Pricing (baseline VAR, Figure 3)",
  sprintf("Run on %s, %s", format(Sys.time(), "%Y-%m-%d %H:%M"), R.version.string),
  sprintf("Sample 1999M01-2019M12, VAR(%d) in levels, %d usable months, bias correction: %s",
          p, Teff, cfg$bias_corr),
  sprintf("Bootstrap: %d moving-block draws, block length %d, Matlab's rng(%d) stream", cfg$nboot, l, cfg$seed),
  "",
  "First stage (energy residual on the surprise)        replication   paper",
  sprintf("  robust F-statistic                               %8.2f      16.85", fs["F_robust"]),
  sprintf("  R-squared (percent)                              %8.2f       2.38", 100 * fs["R2"]),
  "",
  sprintf("Shock series vs Känzig's published shock: correlation %.4f, largest absolute gap %.3f",
          corr_shock, maxdiff_shock),
  "",
  "Peak responses to a shock raising HICP energy by 1% on impact (paper, Section 4.1):",
  paste("  GHG emissions        ", peak(2, "min"), "  (paper: about -0.75)"),
  paste("  Industrial production", peak(4, "min"), "  (paper: nearly -1)"),
  paste("  HICP                 ", peak(3, "max"), "  (paper: nearly +0.2)"),
  paste("  Unemployment rate    ", peak(6, "max"), "  (paper: about +0.15)"),
  paste("  Stock prices (real)  ", peak(7, "min"), "  (paper: nearly -3)"),
  "",
  sprintf("Run time: %.1f minutes", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
writeLines(summary_lines, file.path(cfg$out_dir, "results_summary.txt"))
cat(summary_lines, sep = "\n")

## 8. Figures -----------------------------------------------------------------------
irf_tab$panel <- factor(paste0(irf_tab$variable, " (", irf_tab$unit, ")"),
                        levels = paste0(var_names, " (", var_units, ")"))
fig3 <- ggplot(irf_tab, aes(x = horizon)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_ribbon(aes(ymin = q05, ymax = q95, fill = "90% band")) +
  geom_ribbon(aes(ymin = q16, ymax = q84, fill = "68% band")) +
  geom_line(aes(y = point, colour = "Point estimate"), linewidth = 0.8) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  scale_fill_manual(NULL, values = c("90% band" = "#c6dbef", "68% band" = "#6baed6")) +
  scale_colour_manual(NULL, values = c("Point estimate" = "black")) +
  scale_x_continuous(breaks = seq(0, cfg$H, 6)) +
  labs(x = "Months after the shock", y = NULL,
       title = "Impulse responses to a carbon policy shock (replication of Figure 3)",
       subtitle = sprintf("Shock raises HICP energy by 1%% on impact. First stage: robust F = %.2f, R2 = %.2f%%",
                          fs["F_robust"], 100 * fs["R2"]),
       caption = sprintf("VAR(%d) in levels, 1999M01-2019M12; %d moving-block bootstrap draws. Data: Känzig (CC BY 4.0).",
                         p, cfg$nboot)) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"), plot.title.position = "plot")
ggsave(file.path(cfg$out_dir, "fig3_irf_carbon_policy_shock.png"), fig3, width = 7.2, height = 9, dpi = 300)

sdf <- data.frame(date = as.Date(paste0(substr(dates, 1, 4), "-", substr(dates, 6, 7), "-01")), z = z_full)
sdf <- sdf[sdf$date >= as.Date("2005-01-01"), ]
fig_s <- ggplot(sdf, aes(date, z)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_col(width = 25, fill = "#2171b5") +
  labs(x = NULL, y = "Surprise",
       title = "Monthly carbon policy surprises, 2005-2019",
       caption = "Sum of daily surprises on EU ETS event days. Data: Känzig (CC BY 4.0).") +
  theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), plot.title.position = "plot")
ggsave(file.path(cfg$out_dir, "fig_surprise_series.png"), fig_s, width = 7.2, height = 3.6, dpi = 300)

cdf <- data.frame(date = as.Date(paste0(substr(dates[(p + 1):Tn], 1, 4), "-", substr(dates[(p + 1):Tn], 6, 7), "-01")),
                  Replication = shock, Kanzig = pub)
fig_c <- ggplot(cdf, aes(date)) +
  geom_line(aes(y = Kanzig, colour = "Känzig's published shock"), linewidth = 0.5) +
  geom_line(aes(y = Replication, colour = "Replication"), linewidth = 0.5, linetype = "22") +
  scale_colour_manual(NULL, values = c("Känzig's published shock" = "grey30", "Replication" = "#e6550d")) +
  labs(x = NULL, y = "Shock (unit normalisation)",
       title = sprintf("Replicated vs published carbon policy shock (correlation %.4f)", corr_shock)) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank(), plot.title.position = "plot")
ggsave(file.path(cfg$out_dir, "fig_shock_check.png"), fig_c, width = 7.2, height = 3.6, dpi = 300)

writeLines(capture.output(sessionInfo()), file.path(cfg$out_dir, "sessionInfo.txt"))
message("Done. Results are in ", normalizePath(cfg$out_dir))
