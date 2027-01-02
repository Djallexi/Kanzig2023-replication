# =============================================================================
#  Shared tools for the extensions of Känzig's baseline proxy SVAR.
#
#  The data, the VAR, the 2SLS identification, the impulse responses and the
#  moving-block bootstrap are the same as in replicate_kanzig.R (copied from it,
#  including block_bootstrap()). Two things are added:
#    - block_bootstrap() takes the estimator as an argument (OLS by default), so
#      an extension can re-estimate each draw with its own estimator;
#    - fit_ridge(), the ridge VAR of extension 2, and gcv_ridge() to choose its
#      penalty.
#  Source this file from the repository's root folder.
# =============================================================================

suppressPackageStartupMessages(library(readxl))

## Data (replicate_kanzig.R, sections 1-2) ------------------------------------------
load_kanzig_data <- function(data_dir = "data/raw", manifest = "data/manifest.csv", p = 6) {
  man <- read.csv(manifest, stringsAsFactors = FALSE)
  for (i in seq_len(nrow(man))) {
    dest <- file.path(data_dir, man$file[i])
    if (!file.exists(dest)) download.file(man$url[i], dest, mode = "wb", quiet = TRUE)
    if (unname(tools::md5sum(dest)) != man$md5[i]) stop(dest, " is not the file listed in ", manifest)
  }
  raw <- as.data.frame(read_excel(file.path(data_dir, "dataCPS.xlsx"), sheet = "Data"))
  mon <- as.data.frame(read_excel(file.path(data_dir, "carbonPolicyShocks.xlsx"), sheet = "Monthly"))
  var_names <- c("HICP energy", "GHG emissions", "HICP", "Industrial production",
                 "Two-year rate", "Unemployment rate", "Stock prices", "Oil price")
  Y <- cbind(100 * log(raw$EKESCPENF_SA), 100 * log(raw$GHGTotal_IP), 100 * log(raw$EKCPHARMF_SA),
             100 * log(raw$EKIPTOTG), raw$EMECB2Y, raw$EKESUNEMO,
             100 * log(raw$DJSTO50 / raw$EKCPHARMF_SA * 100),
             100 * log(raw$DCOILBRENTEU / raw$EKCPHARMF_SA * 100))
  colnames(Y) <- var_names
  dates <- raw$Date
  stopifnot(!anyNA(Y), dates[1] == "1999M01", tail(dates, 1) == "2019M12")
  z_full <- mon$Surprise[match(dates, mon$Date)]; z_full[is.na(z_full)] <- 0
  D <- as.numeric(dates >= "2011M07" & dates <= "2012M03")
  list(Y = Y, dates = dates, D = D, z = z_full[(p + 1):nrow(Y)], p = p,
       var_names = var_names, var_units = c("%", "%", "%", "%", "ppt", "ppt", "%", "%"))
}

## VAR tools (replicate_kanzig.R, section 3) ---------------------------------------
lag_matrix <- function(Y, p) {
  Tn <- nrow(Y)
  do.call(cbind, lapply(seq_len(p), function(l) Y[(p + 1 - l):(Tn - l), , drop = FALSE]))
}

# OLS VAR in levels with a constant and the crisis dummy. B is (2 + n*p) x n.
fit_var <- function(Y, p, D) {
  Tn <- nrow(Y)
  X  <- cbind(1, D[(p + 1):Tn], lag_matrix(Y, p))
  Yt <- Y[(p + 1):Tn, , drop = FALSE]
  B  <- qr.coef(qr(X), Yt)
  list(B = B, U = Yt - X %*% B)
}

simulate_var <- function(B, Y0, U, D, p) {
  n <- ncol(U); Tn <- nrow(U) + p
  Acat <- t(B[2 + seq_len(n * p), , drop = FALSE])
  Ys <- matrix(0, Tn, n); Ys[1:p, ] <- Y0
  for (t in (p + 1):Tn) {
    lags <- as.vector(t(Ys[(t - 1):(t - p), , drop = FALSE]))
    Ys[t, ] <- B[1, ] + B[2, ] * D[t] + Acat %*% lags + U[t - p, ]
  }
  Ys
}

identify_s1 <- function(U, z) {
  Uc <- sweep(U, 2, colMeans(U)); zc <- z - mean(z)
  as.vector(crossprod(zc, Uc)) / sum(zc * Uc[, 1])
}

first_stage <- function(u1, z) {
  X <- cbind(1, z); XtXi <- solve(crossprod(X))
  b <- as.vector(XtXi %*% crossprod(X, u1)); e <- as.vector(u1 - X %*% b); m <- length(u1)
  V0 <- XtXi %*% crossprod(X * e) %*% XtXi
  c(coef = b[2], F_robust = b[2]^2 / (V0[2, 2] * m / (m - 2)), R2 = 1 - sum(e^2) / sum((u1 - mean(u1))^2))
}

impulse_responses <- function(B, s1, n, p, H) {
  A <- lapply(seq_len(p), function(l) t(B[2 + (l - 1) * n + seq_len(n), , drop = FALSE]))
  Psi <- vector("list", H + 1); Psi[[1]] <- diag(n)
  for (h in seq_len(H)) {
    M <- matrix(0, n, n)
    for (l in seq_len(min(h, p))) M <- M + A[[l]] %*% Psi[[h + 1 - l]]
    Psi[[h + 1]] <- M
  }
  t(vapply(Psi, function(P) as.vector(P %*% s1), numeric(n)))
}

# Largest modulus of the eigenvalues of the companion matrix: 1 = unit root.
max_root <- function(B, n, p) {
  C <- matrix(0, n * p, n * p)
  C[1:n, ] <- t(B[2 + seq_len(n * p), , drop = FALSE])
  if (p > 1) C[(n + 1):(n * p), 1:(n * (p - 1))] <- diag(n * (p - 1))
  max(Mod(eigen(C, only.values = TRUE)$values))
}

## Matlab's random numbers (replicate_kanzig.R, section 3) -------------------------
mul32 <- function(x, a) {
  xl <- x %% 65536; xh <- x %/% 65536; al <- a %% 65536; ah <- a %/% 65536
  (xl * al + ((xh * al + xl * ah) %% 65536) * 65536) %% 2^32
}
matlab_rng <- function(seed) {
  mt <- numeric(624); mt[1] <- seed
  for (i in 2:624) {
    x <- mt[i - 1]
    x <- x - x %% 4 + bitwXor(as.integer(x %% 4), as.integer(x %/% 2^30))
    mt[i] <- (mul32(x, 1812433253) + (i - 1)) %% 2^32
  }
  s <- ifelse(mt >= 2^31, mt - 2^32, mt)
  stopifnot(!any(s == -2^31))
  set.seed(1, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  assign(".Random.seed", c(.Random.seed[1], 624L, as.integer(s)), envir = globalenv())
  invisible(NULL)
}
matlab_rand <- function(n) {
  y <- floor(runif(2 * n) * 2^32)
  (y[c(TRUE, FALSE)] %/% 32 * 67108864 + y[c(FALSE, TRUE)] %/% 64) / 9007199254740992
}

## Moving-block bootstrap (replicate_kanzig.R, block_bootstrap) --------------------
# Same as in replicate_kanzig.R, with one addition: `estimator` re-estimates each
# bootstrap sample. It takes (Y, p, D) and returns list(B, U); OLS by default.
# The draws use Matlab's rng(seed) stream, so two calls with the same seed use the
# same blocks, and differences between estimators are not due to the random draws.
block_bootstrap <- function(fit, Y, z, D, p, H, nboot, min_proxy, seed, estimator = fit_var) {
  n <- ncol(Y); Teff <- nrow(fit$U)
  l <- round(5.03 * Teff^(1 / 4)); n_blocks <- ceiling(Teff / l)
  pos <- rep(1:l, n_blocks)[1:Teff]
  cmU <- t(vapply(1:l, function(j) colMeans(fit$U[j:(Teff - l + j), , drop = FALSE]), numeric(n)))
  cmz <- vapply(1:l, function(j) { s <- z[j:(Teff - l + j)]; mean(s[s != 0]) - mean(z[z != 0]) }, numeric(1))
  matlab_rng(seed)
  boot <- array(NA_real_, dim = c(nboot, H + 1, n))
  b <- 1
  while (b <= nboot) {
    st  <- ceiling((Teff - l + 1) * matlab_rand(n_blocks))
    idx <- as.vector(outer(0:(l - 1), st, "+"))[1:Teff]
    zb  <- z[idx]
    if (sum(zb != 0) < min_proxy) next
    nz  <- zb != 0
    zb[nz] <- zb[nz] - cmz[pos][nz]
    Ub  <- fit$U[idx, , drop = FALSE] - cmU[pos, , drop = FALSE]
    fb  <- estimator(simulate_var(fit$B, Y[1:p, ], Ub, D, p), p, D)
    boot[b, , ] <- impulse_responses(fb$B, identify_s1(fb$U, zb), n, p, H)
    b <- b + 1
  }
  list(boot = boot, l = l)
}

## Ridge VAR (extension 2) -----------------------------------------------------------
# The ridge VAR is shrunk towards a random walk, y_t = y_t-1 + u_t. Two forms:
#  form = "levels" (main): regress dy_t = y_t - y_t-1 on the same regressors as the
#    VAR (constant, dummy, p lags of all variables) and penalise the lag coefficients;
#    then add 1 back to each own first lag. Lags 1..p are shrunk towards (I, 0, ..., 0).
#  form = "gamma" (robustness): the same VAR written in differences,
#    dy_t = c + d D_t + Pi y_t-1 + sum_{l<p} G_l dy_t-l + u_t;
#    Pi (the levels part, which drives persistence) is left free and only the
#    short-run dynamics G_l are shrunk towards 0.
# Penalised columns are standardised, so the penalty does not depend on units; the
# unpenalised columns (constant, dummy, and Pi in the "gamma" form) are partialled
# out first. For equation i this minimises
#   sum_t (dy_it - q_t' a_i - x_t' b_i)^2 + lambda_i * sum_j (sd_j * b_ij)^2.
# lambda = 0 gives OLS in both forms. lambda can be one number or one per equation.
ridge_design <- function(Y, p, D, form = c("levels", "gamma")) {
  form <- match.arg(form)
  Tn <- nrow(Y); n <- ncol(Y); rows <- (p + 1):Tn; dYall <- rbind(NA, diff(Y))
  Yt <- Y[rows, , drop = FALSE]; dY <- dYall[rows, , drop = FALSE]
  if (form == "levels") { Q <- cbind(1, D[rows]); XL <- lag_matrix(Y, p) }
  if (form == "gamma")  { Q <- cbind(1, D[rows], Y[rows - 1, , drop = FALSE])
    XL <- do.call(cbind, lapply(seq_len(p - 1), function(l) dYall[rows - l, , drop = FALSE])) }
  QtQi <- solve(crossprod(Q))
  MQ <- function(A) A - Q %*% (QtQi %*% crossprod(Q, A))
  sdv <- apply(XL, 2, sd)
  Z  <- MQ(XL) / rep(sdv, each = length(rows))       # residualised, standardised penalised columns
  list(form = form, Q = Q, QtQi = QtQi, XL = XL, Yt = Yt, dY = dY, R = MQ(dY), Z = Z, sdv = sdv,
       n = n, p = p, X_levels = cbind(1, D[rows], lag_matrix(Y, p)))
}

fit_ridge <- function(Y, p, D, lambda, des = NULL, form = "levels") {
  if (is.null(des)) des <- ridge_design(Y, p, D, form)
  n <- des$n; k <- ncol(des$Z); cq <- ncol(des$Q); lambda <- rep_len(lambda, n)
  ZtZ <- crossprod(des$Z); ZtR <- crossprod(des$Z, des$R)
  cf <- matrix(0, cq + k, n); df <- numeric(n)
  for (i in seq_len(n)) {
    A  <- ZtZ + diag(lambda[i], k)
    bl <- solve(A, ZtR[, i]) / des$sdv                # back to the original units
    ac <- des$QtQi %*% crossprod(des$Q, des$dY[, i] - des$XL %*% bl)
    cf[, i] <- c(ac, bl)
    df[i] <- cq + sum(diag(solve(A, ZtZ)))            # effective number of parameters
  }
  if (des$form == "levels") {                         # add back the random walk: own first lags
    B <- cf; B[2 + seq_len(n), ] <- B[2 + seq_len(n), ] + diag(n)
  } else {                                            # map (Pi, G_1..G_p-1) to the levels VAR
    Pi <- t(cf[2 + seq_len(n), , drop = FALSE])
    G  <- lapply(seq_len(p - 1), function(l) t(cf[2 + n + (l - 1) * n + seq_len(n), , drop = FALSE]))
    A  <- vector("list", p); A[[1]] <- diag(n) + Pi + G[[1]]
    if (p > 2) for (l in 2:(p - 1)) A[[l]] <- G[[l]] - G[[l - 1]]
    A[[p]] <- -G[[p - 1]]
    B <- rbind(cf[1:2, , drop = FALSE], do.call(rbind, lapply(A, t)))
  }
  list(B = B, U = des$Yt - des$X_levels %*% B, df = df, lambda = lambda)
}

# Generalised cross-validation for each equation over a grid of lambdas:
#   GCV_i(lambda) = T^-1 ||(I - H) dy_i||^2 / (1 - tr(H)/T)^2,
# with H the hat matrix of the ridge fit (unpenalised columns included).
gcv_ridge <- function(Y, p, D, grid, des = NULL, form = "levels") {
  if (is.null(des)) des <- ridge_design(Y, p, D, form)
  sv <- svd(des$Z); d2 <- sv$d^2; Tt <- nrow(des$Z); cq <- ncol(des$Q)
  UR <- crossprod(sv$u, des$R); RR <- colSums(des$R^2)
  out <- expand.grid(lambda = grid, eq = seq_len(des$n))
  out$gcv <- NA_real_; out$df <- NA_real_
  for (j in seq_len(nrow(out))) {
    shrink <- d2 / (d2 + out$lambda[j]); i <- out$eq[j]
    rss <- RR[i] - sum((2 * shrink - shrink^2) * UR[, i]^2)   # ||R - U diag(shrink) U'R||^2
    df  <- cq + sum(shrink)
    out$gcv[j] <- (rss / Tt) / (1 - df / Tt)^2; out$df[j] <- df
  }
  out
}

# Penalties from a gcv_ridge() table: one per equation (minimum of its own GCV), and
# one common to the whole system (minimum of the sum over equations of GCV relative
# to OLS, so that equations in different units weigh the same).
choose_lambda <- function(gcv) {
  eqs <- sort(unique(gcv$eq))
  per_eq <- vapply(eqs, function(i) { d <- gcv[gcv$eq == i, ]; d$lambda[which.min(d$gcv)] }, numeric(1))
  gcv0 <- vapply(eqs, function(i) { d <- gcv[gcv$eq == i, ]; d$gcv[which.min(d$lambda)] }, numeric(1))
  rel  <- gcv$gcv / gcv0[match(gcv$eq, eqs)]
  lams <- sort(unique(gcv$lambda))
  tot  <- vapply(lams, function(l) mean(rel[gcv$lambda == l]), numeric(1))
  list(per_eq = per_eq, common = lams[which.min(tot)], gcv0 = gcv0,
       system = data.frame(lambda = lams, rel_gcv = tot))
}
