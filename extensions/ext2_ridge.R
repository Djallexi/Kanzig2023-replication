# =============================================================================
#  Extension 2: re-estimate Känzig's VAR by ridge regression.
#
#  Question: the VAR has 50 coefficients per equation for 246 months. Does
#  shrinking them (ridge, towards a random walk) change the responses to a carbon
#  policy shock, and does it tighten the bands?
#
#  Steps
#    1. Choose the penalty by generalised cross-validation (GCV).
#    2. Estimate the ridge VAR; same identification (2SLS with the carbon surprise).
#    3. Bootstrap OLS and ridge with the same draws; compare responses and bands.
#    4. How the responses move with the penalty (0 = OLS, then 0.1x to 100x).
#    5. How the coefficients and the persistence of the VAR change.
#    6. Out-of-sample forecasts 2013-2019: does ridge predict better than OLS?
#    7. Variants: one penalty per equation, and shrinking only the short-run dynamics.
#
#  Main specification: ridge towards a random walk with ONE penalty for the whole
#  system, chosen by GCV (like the single overall tightness of a Minnesota prior).
#  One penalty per equation makes the VAR explosive (step 7), so it is not used.
#
#  Run from the repository's root folder:
#      Rscript extensions/ext2_ridge.R
#  Results go to extensions/output/ridge/. Set EXT_NBOOT=500 for a quick test.
# =============================================================================

cfg <- list(
  H         = 36,
  nboot     = as.integer(Sys.getenv("EXT_NBOOT", "10000")),
  min_proxy = 15,
  seed      = 123,                              # same draws as the replication
  grid      = 10^seq(-3, 4, length.out = 141),  # penalties tried by GCV
  mult      = c(0, 0.1, 1, 10, 100),            # penalty multipliers for step 4
  fc_start  = "2013M01",                        # first forecast target (step 6)
  fc_h      = c(1, 3, 12),
  out_dir   = "extensions/output/ridge"
)
pkgs <- c("readxl", "ggplot2")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages(library(ggplot2))
source("extensions/var_tools.R")
dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()

kd <- load_kanzig_data()
Y <- kd$Y; p <- kd$p; D <- kd$D; z <- kd$z; n <- ncol(Y); H <- cfg$H
vn <- kd$var_names; vu <- kd$var_units
lab_of <- function(v) paste0(v, " (", vu[match(v, vn)], ")")
panel_levels <- lab_of(vn)
theme_ext <- theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"), plot.title.position = "plot")
col_ols <- "#636363"; col_ridge <- "#2166ac"; col_red <- "#b2182b"
irf_of <- function(f) impulse_responses(f$B, identify_s1(f$U, z), n, p, H)

## 0. OLS baseline, checked against the replication ---------------------------------
f_ols <- fit_var(Y, p, D)
irf_ols <- irf_of(f_ols)
rep_irf <- read.csv("output/irf_carbon_policy_shock.csv")
stopifnot(max(abs(c(irf_ols) - rep_irf$point_ols)) < 1e-8)   # same VAR as replicate_kanzig.R

## 1. Penalty by GCV -------------------------------------------------------------------
message("1. GCV ...")
des <- ridge_design(Y, p, D, "levels")
gcv <- gcv_ridge(Y, p, D, cfg$grid, des)
ch  <- choose_lambda(gcv)
lam <- ch$common                                        # main specification
gcv$variable <- vn[gcv$eq]
write.csv(gcv, file.path(cfg$out_dir, "gcv_curves.csv"), row.names = FALSE)
write.csv(ch$system, file.path(cfg$out_dir, "gcv_system.csv"), row.names = FALSE)

## 2. Ridge VAR -------------------------------------------------------------------------
f_r <- fit_ridge(Y, p, D, lam, des)
irf_r <- irf_of(f_r)
fs_o <- first_stage(f_ols$U[, 1], z); fs_r <- first_stage(f_r$U[, 1], z)
gcv_at <- function(i, l) { d <- gcv[gcv$eq == i, ]; d$gcv[which.min(abs(log(d$lambda) - log(l)))] }
lam_tab <- data.frame(variable = vn, lambda_common = lam, df_common = f_r$df,
                      gcv_ratio_common = vapply(seq_len(n), function(i) gcv_at(i, lam) / ch$gcv0[i], 0),
                      lambda_own = ch$per_eq,
                      gcv_ratio_own = vapply(seq_len(n), function(i) gcv_at(i, ch$per_eq[i]) / ch$gcv0[i], 0))
write.csv(lam_tab, file.path(cfg$out_dir, "lambda_gcv.csv"), row.names = FALSE)

## 3. Bootstrap: OLS and ridge, same draws ----------------------------------------------
message("3. Bootstrap, ", cfg$nboot, " draws each ...")
bs_o <- block_bootstrap(f_ols, Y, z, D, p, H, cfg$nboot, cfg$min_proxy, cfg$seed)
bs_r <- block_bootstrap(f_r, Y, z, D, p, H, cfg$nboot, cfg$min_proxy, cfg$seed,
                        estimator = function(Yb, p, D) fit_ridge(Yb, p, D, lam))   # same penalty in every draw
# Bands centred on the point estimate, point + (quantile - median), no bias correction:
# the same rule for both estimators, so band widths compare like with like.
qs <- function(boot, pr) apply(boot, c(2, 3), quantile, probs = pr, type = 5, na.rm = TRUE)
bands <- function(boot, point) {
  med <- qs(boot, 0.5)
  lapply(c(q05 = 0.05, q16 = 0.16, q84 = 0.84, q95 = 0.95), function(pr) point + qs(boot, pr) - med)
}
b_o <- bands(bs_o$boot, irf_ols); b_r <- bands(bs_r$boot, irf_r)
long_irf <- function(est, pt, b) do.call(rbind, lapply(seq_len(n), function(i) data.frame(
  estimator = est, variable = vn[i], unit = vu[i], horizon = 0:H, point = pt[, i],
  q05 = b$q05[, i], q16 = b$q16[, i], q84 = b$q84[, i], q95 = b$q95[, i])))
irf_tab <- rbind(long_irf("OLS", irf_ols, b_o), long_irf("Ridge", irf_r, b_r))
write.csv(irf_tab, file.path(cfg$out_dir, "irf_ols_vs_ridge.csv"), row.names = FALSE)
hh <- 2:(H + 1)                                         # months 1-36 (energy's width is 0 at impact)
bw <- data.frame(variable = vn,
  ratio68 = vapply(seq_len(n), function(i) mean((b_r$q84 - b_r$q16)[hh, i] / (b_o$q84 - b_o$q16)[hh, i]), 0),
  ratio90 = vapply(seq_len(n), function(i) mean((b_r$q95 - b_r$q05)[hh, i] / (b_o$q95 - b_o$q05)[hh, i]), 0))
write.csv(bw, file.path(cfg$out_dir, "band_width_ratio.csv"), row.names = FALSE)

## 4. Responses as the penalty grows ----------------------------------------------------
message("4. Penalty sensitivity ...")
sens <- do.call(rbind, lapply(cfg$mult, function(m) {
  f <- if (m == 0) f_ols else fit_ridge(Y, p, D, m * lam, des)
  data.frame(mult = m, variable = rep(vn, each = H + 1), horizon = rep(0:H, n), point = c(irf_of(f)),
             max_root = max_root(f$B, n, p))
}))
write.csv(sens, file.path(cfg$out_dir, "penalty_sensitivity.csv"), row.names = FALSE)

## 5. Coefficients and persistence --------------------------------------------------------
lag_no <- rep(seq_len(p), each = n); from_var <- rep(vn, p)
coef_tab <- do.call(rbind, lapply(seq_len(n), function(i) data.frame(
  equation = vn[i], lag = lag_no, regressor = from_var, own_first_lag = (lag_no == 1 & from_var == vn[i]),
  ols = f_ols$B[2 + seq_len(n * p), i], ridge = f_r$B[2 + seq_len(n * p), i])))
write.csv(coef_tab, file.path(cfg$out_dir, "coefficients.csv"), row.names = FALSE)
root_o <- max_root(f_ols$B, n, p); root_r <- max_root(f_r$B, n, p)

## 6. Out-of-sample forecasts, expanding window ------------------------------------------
message("6. Out-of-sample forecasts ...")
forecast_var <- function(B, Yh, h) {                     # iterated h-step forecast; dummy is 0 after 2012M03
  hist <- Yh[(nrow(Yh) - p + 1):nrow(Yh), , drop = FALSE]
  Acat <- t(B[2 + seq_len(n * p), , drop = FALSE])
  for (s in seq_len(h)) {
    lags <- as.vector(t(hist[nrow(hist):(nrow(hist) - p + 1), , drop = FALSE]))
    hist <- rbind(hist, t(B[1, ] + Acat %*% lags))
  }
  hist[nrow(hist), ]
}
first_t <- which(kd$dates == cfg$fc_start); fgrid <- cfg$grid[seq(1, length(cfg$grid), 4)]
fc <- list()
for (o in (first_t - 1):(nrow(Y) - 1)) {                 # forecast origin: data up to row o
  Yo <- Y[1:o, , drop = FALSE]; Do <- D[1:o]
  fo <- fit_var(Yo, p, Do)
  deso <- ridge_design(Yo, p, Do)
  lo <- choose_lambda(gcv_ridge(Yo, p, Do, fgrid, deso))$common    # penalty re-chosen each month
  fr <- fit_ridge(Yo, p, Do, lo, deso)
  for (h in cfg$fc_h) if (o + h <= nrow(Y) && o + h >= first_t)
    fc[[length(fc) + 1]] <- data.frame(origin = kd$dates[o], h = h, variable = vn,
      err_ols = Y[o + h, ] - forecast_var(fo$B, Yo, h), err_ridge = Y[o + h, ] - forecast_var(fr$B, Yo, h))
}
fc <- do.call(rbind, fc)
rmse <- aggregate(cbind(err_ols, err_ridge) ~ variable + h, fc, function(e) sqrt(mean(e^2)))
names(rmse)[3:4] <- c("rmse_ols", "rmse_ridge"); rmse$ratio <- rmse$rmse_ridge / rmse$rmse_ols
rmse$n_forecasts <- aggregate(err_ols ~ variable + h, fc, length)$err_ols
rmse <- rmse[order(rmse$h, match(rmse$variable, vn)), ]
write.csv(rmse, file.path(cfg$out_dir, "forecast_rmse.csv"), row.names = FALSE)

## 7. Variants --------------------------------------------------------------------------------
message("7. Variants ...")
f_own <- fit_ridge(Y, p, D, ch$per_eq, des)             # one penalty per equation (rejected: explosive)
des_g <- ridge_design(Y, p, D, "gamma")
ch_g  <- choose_lambda(gcv_ridge(Y, p, D, cfg$grid, des_g))
f_g   <- fit_ridge(Y, p, D, ch_g$per_eq, des_g)         # short-run dynamics only, penalty per equation
variants <- list("OLS" = f_ols, "Ridge, common penalty (main)" = f_r,
                 "Ridge, one penalty per equation" = f_own, "Ridge on short-run dynamics only" = f_g)
var_tab <- data.frame(variant = names(variants),
  max_root = vapply(variants, function(f) max_root(f$B, n, p), 0),
  F_first_stage = vapply(variants, function(f) first_stage(f$U[, 1], z)["F_robust"], 0),
  ghg_trough = vapply(variants, function(f) min(irf_of(f)[, 2]), 0),
  ip_trough = vapply(variants, function(f) min(irf_of(f)[, 4]), 0),
  stocks_trough = vapply(variants, function(f) min(irf_of(f)[, 7]), 0), row.names = NULL)
write.csv(var_tab, file.path(cfg$out_dir, "variants.csv"), row.names = FALSE)
var_irf <- do.call(rbind, lapply(names(variants), function(v) data.frame(variant = v,
  variable = rep(vn, each = H + 1), horizon = rep(0:H, n), point = c(irf_of(variants[[v]])))))

## 8. Figures --------------------------------------------------------------------------------
message("8. Figures ...")
# Fig 1: GCV curves, per equation and for the whole system
g1 <- gcv; g1$rel <- g1$gcv / ch$gcv0[g1$eq]; g1$panel <- lab_of(g1$variable)
g1 <- rbind(g1[, c("lambda", "rel", "panel")],
            data.frame(lambda = ch$system$lambda, rel = ch$system$rel_gcv, panel = "All equations (mean)"))
g1$panel <- factor(g1$panel, levels = c(panel_levels, "All equations (mean)"))
own_pts <- data.frame(panel = factor(panel_levels, levels = levels(g1$panel)), lambda = ch$per_eq,
                      rel = lam_tab$gcv_ratio_own)
sys_pt <- data.frame(panel = factor("All equations (mean)", levels = levels(g1$panel)), lambda = lam,
                     rel = min(ch$system$rel_gcv), lab = sprintf("lambda = %.2g", lam))
p1 <- ggplot(g1, aes(lambda, rel)) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = "grey50", linetype = "22") +
  geom_vline(xintercept = lam, linewidth = 0.4, colour = col_red) +
  geom_line(colour = col_ridge, linewidth = 0.7) +
  geom_point(data = own_pts, aes(shape = "Own minimum"), colour = "grey20", size = 1.8) +
  geom_point(data = sys_pt, aes(shape = "Common penalty (used)"), colour = col_red, size = 2.4) +
  scale_shape_manual(NULL, values = c("Common penalty (used)" = 16, "Own minimum" = 1)) +
  scale_x_log10(breaks = 10^(-3:4), labels = c("0.001", "0.01", "0.1", "1", "10", "100", "1000", "10000")) +
  facet_wrap(~ panel, ncol = 3, scales = "free_y") +
  labs(x = "Penalty lambda (log scale)", y = "GCV relative to OLS (lambda = 0)",
       title = "Choosing the penalty by generalised cross-validation",
       subtitle = sprintf("Red line: the common penalty, lambda = %.2g, minimising the mean relative GCV.\nBelow the dashed line, ridge beats OLS out of sample (by GCV).", lam)) +
  theme_ext + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
ggsave(file.path(cfg$out_dir, "fig1_gcv_lambda.png"), p1, width = 7.2, height = 7.5, dpi = 300)

# Fig 2: responses, OLS vs ridge, 68% bands
irf_tab$panel <- factor(lab_of(irf_tab$variable), levels = panel_levels)
p2 <- ggplot(irf_tab, aes(horizon, point, colour = estimator, fill = estimator, linetype = estimator)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_ribbon(aes(ymin = q16, ymax = q84), alpha = 0.22, colour = NA) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  scale_colour_manual(NULL, values = c(OLS = col_ols, Ridge = col_ridge)) +
  scale_fill_manual(NULL, values = c(OLS = col_ols, Ridge = col_ridge)) +
  scale_linetype_manual(NULL, values = c(OLS = "22", Ridge = "solid")) +
  scale_x_continuous(breaks = seq(0, H, 6)) +
  labs(x = "Months after the shock", y = NULL,
       title = "Responses to a carbon policy shock: OLS vs ridge VAR",
       subtitle = sprintf("Shock raises HICP energy by 1%% on impact. Ridge: common penalty lambda = %.2g.\nShaded: 68%% bands, no bias correction for either estimator.", lam),
       caption = sprintf("%d moving-block bootstrap draws, the same for both; band = estimate + (quantile - median).\nData: Känzig (CC BY 4.0).", cfg$nboot)) +
  theme_ext
ggsave(file.path(cfg$out_dir, "fig2_irf_ols_vs_ridge.png"), p2, width = 7.2, height = 9, dpi = 300)

# Fig 3: band width ratio
bw_long <- rbind(data.frame(variable = vn, band = "68% band", ratio = bw$ratio68),
                 data.frame(variable = vn, band = "90% band", ratio = bw$ratio90))
bw_long$variable <- factor(bw_long$variable, levels = rev(vn))
p3 <- ggplot(bw_long, aes(ratio, variable, fill = band)) +
  geom_vline(xintercept = 1, linewidth = 0.4, colour = "grey30") +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = sprintf("%.2f", ratio)), position = position_dodge(width = 0.75), hjust = -0.15, size = 3) +
  scale_fill_manual(NULL, values = c("68% band" = col_ridge, "90% band" = "#92c5de")) +
  scale_x_continuous(limits = c(0, max(1.2, max(bw_long$ratio) * 1.18)), expand = c(0, 0)) +
  labs(x = "Band width, ridge / OLS (average over months 1-36)", y = NULL,
       title = "Does ridge tighten the bands?", subtitle = "Below 1: ridge bands are narrower than OLS bands.") +
  theme_ext
ggsave(file.path(cfg$out_dir, "fig3_band_width_ratio.png"), p3, width = 7.2, height = 4.2, dpi = 300)

# Fig 4: responses as the penalty grows
sens$panel <- factor(lab_of(sens$variable), levels = panel_levels)
mult_lab <- setNames(c("OLS (0)", "0.1 x", "GCV choice", "10 x", "100 x"), cfg$mult)
sens$penalty <- factor(mult_lab[as.character(sens$mult)], levels = mult_lab)
p4 <- ggplot(sens, aes(horizon, point, colour = penalty, linetype = penalty)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_line(linewidth = 0.7) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  scale_colour_manual(NULL, values = c("grey35", "#9ecae1", col_ridge, "#e08214", col_red)) +
  scale_linetype_manual(NULL, values = c("22", "solid", "solid", "42", "12")) +
  scale_x_continuous(breaks = seq(0, H, 6)) +
  labs(x = "Months after the shock", y = NULL, title = "How the responses move with the penalty",
       subtitle = sprintf("Penalty = multiple of the GCV choice (%.2g). Point estimates.", lam)) +
  theme_ext + guides(colour = guide_legend(nrow = 1))
ggsave(file.path(cfg$out_dir, "fig4_penalty_sensitivity.png"), p4, width = 7.2, height = 9, dpi = 300)

# Fig 5: coefficients, OLS vs ridge. Plotted as what the penalty acts on: each coefficient's
# distance from the random walk (1 for the own first lag, 0 otherwise), times the regressor's
# sd over the sd of the equation's monthly change, so that all 384 share one scale.
target <- as.numeric(coef_tab$own_first_lag)
sd_x  <- rep(des$sdv, n); sd_dy <- rep(apply(des$dY, 2, sd), each = n * p)
coef_tab$dev_ols <- (coef_tab$ols - target) * sd_x / sd_dy
coef_tab$dev_ridge <- (coef_tab$ridge - target) * sd_x / sd_dy
coef_tab$type <- factor(ifelse(coef_tab$own_first_lag, "Own first lag",
                        ifelse(coef_tab$lag == 1, "Other first lags", "Lags 2 to 6")),
                        levels = c("Own first lag", "Other first lags", "Lags 2 to 6"))
med_o <- median(abs(coef_tab$dev_ols)); med_r <- median(abs(coef_tab$dev_ridge))
lim5 <- max(abs(c(coef_tab$dev_ols, coef_tab$dev_ridge))) * 1.1
br5 <- c(-30, -3, -0.3, 0, 0.3, 3, 30); br5 <- br5[abs(br5) <= lim5]
p5 <- ggplot(coef_tab, aes(dev_ols, dev_ridge, colour = type, shape = type)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, colour = "grey40", linetype = "22") +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_point(alpha = 0.8, size = 1.8) +
  scale_colour_manual(NULL, values = c(col_red, col_ridge, "grey55")) +
  scale_shape_manual(NULL, values = c(17, 16, 1)) +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 0.05), breaks = br5, labels = format(br5)) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.05), breaks = br5, labels = format(br5)) +
  coord_equal(xlim = c(-lim5, lim5), ylim = c(-lim5, lim5)) +
  labs(x = "OLS: distance from the random walk (standardised)", y = "Ridge: distance from the random walk (standardised)",
       title = "Ridge pulls the 384 lag coefficients towards a random walk",
       subtitle = sprintf("Symmetric log scales. Dashed: no change; at 0 on the vertical axis: the random walk.\nMedian distance: OLS %.2f, ridge %.2f. Largest root: OLS %.4f, ridge %.4f.", med_o, med_r, root_o, root_r)) +
  theme_ext
ggsave(file.path(cfg$out_dir, "fig5_coefficients.png"), p5, width = 7.2, height = 7.4, dpi = 300)

# Fig 6: forecast accuracy
rmse$variable <- factor(rmse$variable, levels = rev(vn))
hl <- paste0("h = ", cfg$fc_h, ifelse(cfg$fc_h > 1, " months", " month"))
rmse$horizon <- factor(paste0("h = ", rmse$h, ifelse(rmse$h > 1, " months", " month")), levels = hl)
p6 <- ggplot(rmse, aes(ratio, variable)) +
  geom_vline(xintercept = 1, linewidth = 0.4, colour = "grey30") +
  geom_col(fill = col_ridge, width = 0.65) +
  geom_text(aes(label = sprintf("%.2f", ratio)), hjust = -0.15, size = 3) +
  facet_wrap(~ horizon, nrow = 1) +
  scale_x_continuous(limits = c(0, max(1.3, max(rmse$ratio) * 1.22)), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  labs(x = "Forecast RMSE, ridge / OLS", y = NULL, title = "Out-of-sample forecasts, 2013-2019",
       subtitle = "Expanding window; common penalty re-chosen by GCV each month.\nBelow 1: ridge forecasts better than OLS.") +
  theme_ext + theme(panel.spacing.x = unit(1.5, "lines"))
ggsave(file.path(cfg$out_dir, "fig6_forecast_rmse.png"), p6, width = 7.2, height = 4.2, dpi = 300)

# Fig 7: variants
var_irf$panel <- factor(lab_of(var_irf$variable), levels = panel_levels)
var_irf$variant <- factor(var_irf$variant, levels = names(variants))
p7 <- ggplot(var_irf, aes(horizon, point, colour = variant, linetype = variant)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_line(linewidth = 0.7) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  scale_colour_manual(NULL, values = c(col_ols, col_ridge, col_red, "#1b9e77")) +
  scale_linetype_manual(NULL, values = c("22", "solid", "12", "42")) +
  scale_x_continuous(breaks = seq(0, H, 6)) +
  labs(x = "Months after the shock", y = NULL, title = "Ridge variants",
       subtitle = sprintf("Largest root: %s.", paste(sprintf("%s %.3f", c("OLS", "main", "per equation", "short-run only"), var_tab$max_root), collapse = ", "))) +
  theme_ext + guides(colour = guide_legend(nrow = 2))
ggsave(file.path(cfg$out_dir, "fig7_variants.png"), p7, width = 7.2, height = 9, dpi = 300)

## 9. Summary --------------------------------------------------------------------------------
pk <- function(irf, i) { v <- irf[, i]; k <- which.min(v); sprintf("%6.2f at month %2d", v[k], k - 1) }
lines <- c(
  "Extension 2: ridge VAR (Känzig's baseline, 1999M01-2019M12)",
  sprintf("Run on %s, %s; %d bootstrap draws per estimator", format(Sys.time(), "%Y-%m-%d %H:%M"), R.version.string, cfg$nboot),
  "",
  sprintf("1. Common penalty chosen by GCV: lambda = %.3g (mean GCV relative to OLS: %.3f)", lam, min(ch$system$rel_gcv)),
  "   Effective parameters per equation (OLS: 50), GCV relative to OLS, and each equation's own minimum:",
  sprintf("   %-22s df = %5.1f   GCV ratio = %.3f   own lambda = %8.3g", vn, f_r$df, lam_tab$gcv_ratio_common, ch$per_eq),
  "",
  "2. First stage (energy residual on the surprise)",
  sprintf("   OLS:   F = %.2f, R2 = %.2f%%", fs_o["F_robust"], 100 * fs_o["R2"]),
  sprintf("   Ridge: F = %.2f, R2 = %.2f%%", fs_r["F_robust"], 100 * fs_r["R2"]),
  "",
  "3. Troughs (shock raising HICP energy by 1%)                OLS                 Ridge",
  sprintf("   %-22s %s   %s", c("GHG emissions", "Industrial production", "Stock prices"),
          vapply(c(2, 4, 7), function(i) pk(irf_ols, i), ""), vapply(c(2, 4, 7), function(i) pk(irf_r, i), "")),
  "",
  "   Band width, ridge / OLS (average over months 1-36)",
  sprintf("   %-22s 68%%: %.2f   90%%: %.2f", vn, bw$ratio68, bw$ratio90),
  "",
  sprintf("5. Largest root of the VAR: OLS %.4f, ridge %.4f", root_o, root_r),
  sprintf("   Median absolute standardised distance of the 384 lag coefficients from the random walk: OLS %.3f, ridge %.3f", med_o, med_r),
  "",
  "6. Out-of-sample forecast RMSE, ridge / OLS (2013-2019, expanding window)",
  unlist(lapply(cfg$fc_h, function(h) { r <- rmse[rmse$h == h, ]
    sprintf("   h = %2d: %s", h, paste(sprintf("%s %.2f", vn, r$ratio[match(vn, as.character(r$variable))]), collapse = " | ")) })),
  "",
  "7. Variants                              largest root   first-stage F   troughs: GHG    IP   stocks",
  sprintf("   %-36s %8.4f %12.2f %17.2f %6.2f %7.2f", var_tab$variant, var_tab$max_root, var_tab$F_first_stage,
          var_tab$ghg_trough, var_tab$ip_trough, var_tab$stocks_trough),
  "",
  sprintf("Run time: %.1f minutes", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
writeLines(lines, file.path(cfg$out_dir, "summary.txt"))
cat(lines, sep = "\n")
