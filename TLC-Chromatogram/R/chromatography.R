# Core analytical chromatography equations, regression, and peak summaries

# Component-specific mass loading ratio on silica (g analyte / g SiO2)
calc_LA <- function(Xa, crude_mass, SiOg) {
  if (is.na(SiOg) || SiOg <= 0) {
    return(rep(0, length(Xa)))
  }
  (Xa * crude_mass) / SiOg
}

# Unified effective plate number (Neff) across easy and hard separations
calc_Neff <- function(L_A) {
  eff <- 5.54 * (pmax(L_A, 1e-12)^(-0.442))
  eff[is.na(L_A) | L_A <= 0] <- 100
  pmin(100, eff)
}

# Recommended total silica mass (SiO_g) based on Still's guidelines
# Easy: when deltaRf >= 0.2; Hard: when deltaRf < 0.2
siog_easy <- function(crude_mass) {
  59.8 * crude_mass
}

siog_hard <- function(crude_mass) {
  151.2 * crude_mass + 0.5
}

calc_rec_silica <- function(crude_mass, is_hard) {
  if (isTRUE(is_hard)) siog_hard(crude_mass) else siog_easy(crude_mass)
}

# Column volume (Vcol), transference slope (alpha), and void/dead intercept (beta)
calc_Vcol <- function(SiOg, column_type = "commercial") {
  if (column_type == "commercial") 1.75 * SiOg + 1.47 else 1.80 * SiOg + 0.30
}

calc_alpha <- function(column_type = "commercial") {
  if (column_type == "commercial") 0.92 else 0.64
}

calc_beta <- function(SiOg, column_type = "commercial") {
  if (column_type == "commercial") {
    if (is.na(SiOg) || SiOg <= 0) 0.48 else 0.48 + 1.95 / SiOg
  } else {
    0.64
  }
}

# Column void/dead volume (Vm = beta * Vcol)
calc_Vm <- function(SiOg, column_type = "commercial") {
  calc_beta(SiOg, column_type) * calc_Vcol(SiOg, column_type)
}

# Retention volume (Vr) using calibrated CV_mid = alpha * k' + beta
calc_Vr <- function(SiOg, rf, column_type = "commercial") {
  rf_safe <- pmax(rf, 1e-4)
  k_prime <- (1 - rf_safe) / rf_safe
  alpha <- calc_alpha(column_type)
  beta <- calc_beta(SiOg, column_type)
  Vcol <- calc_Vcol(SiOg, column_type)
  (alpha * k_prime + beta) * Vcol
}

# Bandwidth (Vb) from Vr and Neff
calc_bandsize <- function(Vr, Neff) {
  4 * Vr / sqrt(Neff)
}

# Elution curve (y): skew-normal profile capturing Langmuir overload tailing
elution_curve <- function(x, Vr, Xa, bandsize, L_A = 0) {
  lam <- 8 * sqrt(pmax(L_A, 0))
  delta <- lam / sqrt(1 + lam^2)
  sigma <- pmax(bandsize / 4, 1e-6)
  omega <- sigma / sqrt(1 - TWO_OVER_PI * delta^2)
  xi <- Vr - omega * delta * SQRT_2_PI
  z <- (x - xi) / omega
  Xa * (2 / omega) * dnorm(z) * pnorm(lam * z)
}

# Single source of truth for column sizing and loading parameters
compute_column_params <- function(rf, Xa, crude_mass, user_silica,
                                  user_fraction_size, column_type) {
  is_hard <- any(diff(sort(rf)) < 0.2)
  rec_silica <- calc_rec_silica(crude_mass, is_hard)

  has_user_silica <- !is.na(user_silica) && user_silica != 0
  silica_mass <- if (has_user_silica) user_silica else rec_silica
  less_than_still <- has_user_silica && (user_silica < rec_silica)

  Vcol <- calc_Vcol(silica_mass, column_type)
  alpha <- calc_alpha(column_type)
  beta <- calc_beta(silica_mass, column_type)
  Vm <- beta * Vcol
  LA_vec <- calc_LA(Xa, crude_mass, silica_mass)
  Neff_vec <- calc_Neff(LA_vec)

  has_user_frac <- !is.na(user_fraction_size) && user_fraction_size != 0
  fraction_size <- if (has_user_frac) user_fraction_size else Vm / 3

  list(
    is_hard = is_hard,
    rec_silica = rec_silica,
    silica_mass = silica_mass,
    less_than_still = less_than_still,
    Vcol = Vcol,
    alpha = alpha,
    beta = beta,
    ratio = alpha / beta,
    Vm = Vm,
    LA_vec = LA_vec,
    Neff_vec = Neff_vec,
    fraction_size = fraction_size
  )
}

# Jandera-Churacek Rf model evaluation
jandera_rf <- function(a, phi_nought, m, phi_pct) {
  pmax(a + phi_nought * phi_pct, 1e-12)^m
}

# Jandera-Churacek regression with L-BFGS-B optim fallback
perform_regression <- function(data) {
  phi <- data$solvent_percent
  rf <- data$Rf
  mod <- tryCatch(
    gsl_nls(
      Rf ~ (a + phi_nought * solvent_percent)^(m),
      data = data,
      start = list(phi_nought = 0.1, m = 0.5, a = 0.3),
      algorithm = "lm",
      control = list(scale = "levenberg"),
      lower = list(phi_nought = 0, m = 0, a = 0)
    ),
    error = function(e) NULL
  )
  if (!is.null(mod)) {
    cf <- coef(mod)
    res <- residuals(mod)
  } else {
    opt <- optim(
      par = c(0.3, 0.1, 0.5),
      fn = function(p) {
        sum((jandera_rf(p[1], p[2], p[3], phi) - rf)^2)
      },
      method = "L-BFGS-B",
      lower = c(0, 0, 0)
    )
    cf <- c(a = opt$par[1], phi_nought = opt$par[2], m = opt$par[3])
    res <- rf - jandera_rf(cf[["a"]], cf[["phi_nought"]], cf[["m"]], phi)
  }
  total_sum_squares <- sum((rf - mean(rf))^2)
  r_squared <- if (total_sum_squares == 0) {
    NA_real_
  } else {
    1 - sum(res^2) / total_sum_squares
  }
  list(coefficients = cf, r_squared = r_squared)
}

eval_rf_at_phi <- function(fits, phi_pct) {
  rf_values <- vapply(
    fits,
    function(fit) {
      cf <- fit$coefficients
      jandera_rf(cf[["a"]], cf[["phi_nought"]], cf[["m"]], phi_pct)
    },
    numeric(1)
  )
  pmin(1, pmax(0, rf_values))
}

# Shared helper attaching resolution and fraction-cut columns to a peak table
add_resolution_metrics <- function(df, frac_sz) {
  n <- nrow(df)
  mid <- df$Peak_Middle_mL
  bw <- df$Bandwidth_mL
  if (n > 1L) {
    prev_mid <- c(NA_real_, mid[-n])
    prev_bw <- c(NA_real_, bw[-n])
    rs <- 2 * (mid - prev_mid) / (bw + prev_bw)
  } else {
    rs <- rep(NA_real_, n)
  }
  sep <- ifelse(
    is.na(rs),
    NA_character_,
    ifelse(rs > 1.5, "Good", ifelse(rs > 0.8, "Moderate", "Bad"))
  )
  f_start <- df$Peak_Start_mL / frac_sz
  f_mid <- mid / frac_sz
  f_end <- df$Peak_End_mL / frac_sz
  f_sep <- if (n > 1L) f_start - c(NA_real_, f_end[-n]) else rep(NA_real_, n)

  df$Rs <- rs
  df$Separation <- sep
  df$Fraction_Start <- f_start
  df$Fraction_Mid <- f_mid
  df$Fraction_End <- f_end
  df$Fraction_sep <- f_sep
  df
}

# Peak summary table for analytical isocratic mode
summarize_isocratic_peaks <- function(tlc_df, frac_sz, Vm) {
  peak_start <- pmax(0.85 * Vm, tlc_df$Vr - tlc_df$bandsize / 2)
  peak_end <- tlc_df$Vr + tlc_df$bandsize / 2
  df <- data.frame(
    Spot = paste("Spot", seq_len(nrow(tlc_df))),
    Rf = round(tlc_df$Rf, 2),
    Xa = round(tlc_df$Xa, 2),
    Load_wt_pct = round(100 * tlc_df$L_A, 3),
    Neff = round(tlc_df$efficiency, 1),
    Bandwidth_mL = round(tlc_df$bandsize, 2),
    Peak_Start_mL = peak_start,
    Peak_Middle_mL = tlc_df$Vr,
    Peak_End_mL = peak_end,
    stringsAsFactors = FALSE
  )
  df <- add_resolution_metrics(df, frac_sz)
  df[, c(
    "Spot", "Rf", "Xa", "Load_wt_pct", "Neff", "Bandwidth_mL",
    "Rs", "Separation",
    "Peak_Start_mL", "Peak_Middle_mL", "Peak_End_mL",
    "Fraction_Start", "Fraction_Mid", "Fraction_End", "Fraction_sep"
  )]
}

# Peak summary table for simulated gradient chromatograms (vectorized, no per-spot tibble overhead)
summarize_gradient_peaks <- function(C, x_ml, Vcol, frac_sz, xa_vec, la_vec,
                                     neff_vec, rf_start, rf_end) {
  cv <- x_ml / Vcol
  n_spots <- ncol(C)

  bw_ml <- rep(NA_real_, n_spots)
  cv_mean <- rep(NA_real_, n_spots)
  cv_05 <- rep(NA_real_, n_spots)
  cv_95 <- rep(NA_real_, n_spots)
  skew_vec <- rep(NA_real_, n_spots)
  p_start <- rep(NA_real_, n_spots)
  p_mid <- rep(NA_real_, n_spots)
  p_end <- rep(NA_real_, n_spots)

  for (j in seq_len(n_spots)) {
    y <- C[, j]
    tot <- sum(y)
    if (is.na(tot) || tot <= 1e-12) next

    p <- y / tot
    mu_ml <- sum(x_ml * p)
    sd_ml <- sqrt(sum(((x_ml - mu_ml)^2) * p))
    mu_cv <- sum(cv * p)
    sd_cv <- sqrt(sum(((cv - mu_cv)^2) * p))
    cdf <- cumsum(p)
    i05 <- which(cdf >= 0.05)[1L]
    i95 <- which(cdf >= 0.95)[1L]

    bw_ml[j] <- round(4 * sd_ml, 2)
    cv_mean[j] <- round(mu_cv, 3)
    cv_05[j] <- round(cv[i05], 3)
    cv_95[j] <- round(cv[i95], 3)
    skew_vec[j] <- if (sd_cv > 0) round(sum((((cv - mu_cv) / sd_cv)^3) * p), 3) else NA_real_
    p_start[j] <- x_ml[i05]
    p_mid[j] <- mu_ml
    p_end[j] <- x_ml[i95]
  }

  df <- data.frame(
    Spot = paste("Spot", seq_len(n_spots)),
    Rf_Start = round(rf_start, 2),
    Rf_End = round(rf_end, 2),
    Xa = round(xa_vec, 2),
    Load_wt_pct = round(100 * la_vec, 3),
    Neff = round(neff_vec, 1),
    Bandwidth_mL = bw_ml,
    CV_mean = cv_mean,
    CV_05 = cv_05,
    CV_95 = cv_95,
    Skew = skew_vec,
    Peak_Start_mL = p_start,
    Peak_Middle_mL = p_mid,
    Peak_End_mL = p_end,
    stringsAsFactors = FALSE
  )

  ord <- order(df$Peak_Middle_mL, na.last = TRUE)
  df <- df[ord, , drop = FALSE]
  rownames(df) <- NULL
  df <- add_resolution_metrics(df, frac_sz)
  df[, c(
    "Spot", "Rf_Start", "Rf_End", "Xa", "Load_wt_pct", "Neff",
    "Bandwidth_mL", "CV_mean", "CV_05", "CV_95", "Skew",
    "Rs", "Separation",
    "Peak_Start_mL", "Peak_Middle_mL", "Peak_End_mL",
    "Fraction_Start", "Fraction_Mid", "Fraction_End", "Fraction_sep"
  )]
}
