library(shiny)
library(bslib)
library(bsicons)
library(rhandsontable)
library(DT)
library(tidyverse)
library(ggplot2)
library(ggtext)
library(plotly)
library(gslnls)
library(purrr)

cbbPalette <- c(
  '#EE7733', '#0077BB', '#33BBEE', '#EE3377', '#CC3311', '#009988', '#BBBBBB'
)
theme_set(theme_bw())

default_gradient_df <- tibble(
  CV = c(0.0, 8.0, 9.0),
  Solvent_pct = c(0.0, 50.0, 50.0)
)

#--------------------------------------------------------------------------------------------------------------------
## CORE CHROMATOGRAPHIC FUNCTIONS -----------------------------------------------------------------------------------

# Component-specific mass loading ratio on silica (g analyte / g SiO2)
calc_LA <- function(Xa, crude_mass, SiOg) {
  if (is.na(SiOg) || SiOg <= 0) {
    return(rep(0, length(Xa)))
  }
  (Xa * crude_mass) / SiOg
}

# Unified effective plate number (Neff) across easy and hard separations
calc_Neff <- function(L_A) {
  eff <- 5.54 * (pmax(L_A, 1e-12) ^ (-0.442))
  eff[is.na(L_A) | L_A <= 0] <- 100
  pmin(100, eff)
}

# Recommended total silica mass (SiO_g) based on Still's guidelines
# Easy: when deltaRf >= 0.2; Hard: when deltaRf < 0.2
siog_easy <- function(crude_mass) {
  return(59.8 * crude_mass)
}

siog_hard <- function(crude_mass) {
  return(151.2 * crude_mass + 0.5)
}

# Column volume (Vcol), transference slope (alpha), and void/dead intercept (beta)
calc_Vcol <- function(SiOg, column_type = "commercial") {
  if (column_type == "commercial") {
    return(1.75 * SiOg + 1.47)
  } else {
    return(1.80 * SiOg + 0.30)
  }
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
  Vcol <- calc_Vcol(SiOg, column_type)
  beta <- calc_beta(SiOg, column_type)
  return(beta * Vcol)
}

# Retention volume (Vr) using calibrated CV_mid = alpha * k' + beta
calc_Vr <- function(SiOg, rf, column_type = "commercial") {
  rf_safe <- pmax(rf, 1e-4)
  k_prime <- (1 - rf_safe) / rf_safe
  alpha <- calc_alpha(column_type)
  beta <- calc_beta(SiOg, column_type)
  Vcol <- calc_Vcol(SiOg, column_type)
  cv_mid <- alpha * k_prime + beta
  return(cv_mid * Vcol)
}

# Bandwidth (Vb) from Vr and Neff
calc_bandsize <- function(Vr, Neff) {
  Vb <- 4 * Vr / sqrt(Neff)
  return(Vb)
}

# Elution curve calculation (y): skew-normal profile capturing Langmuir overload tailing
elution_curve <- function(x, Vr, Xa, bandsize, L_A = 0) {
  lam <- 8 * sqrt(pmax(L_A, 0))
  delta <- lam / sqrt(1 + lam^2)
  sigma <- pmax(bandsize / 4, 1e-6)
  omega <- sigma / sqrt(1 - (2 * delta^2) / pi)
  xi <- Vr - omega * delta * sqrt(2 / pi)
  z <- (x - xi) / omega
  Xa * (2 / omega) * dnorm(z) * pnorm(lam * z)
}

# Jandera-Churacek regression function with optim fallback for robustness
perform_regression <- function(data) {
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
        sum((pmax(p[1] + p[2] * data$solvent_percent, 1e-12)^p[3] - data$Rf)^2)
      },
      method = "L-BFGS-B",
      lower = c(0, 0, 0)
    )
    cf <- c(a = opt$par[1], phi_nought = opt$par[2], m = opt$par[3])
    pred <- pmax(cf[["a"]] + cf[["phi_nought"]] * data$solvent_percent, 1e-12)^cf[["m"]]
    res <- data$Rf - pred
  }
  total_sum_squares <- sum((data$Rf - mean(data$Rf))^2)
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
      pmax(cf[["a"]] + cf[["phi_nought"]] * phi_pct, 1e-12)^cf[["m"]]
    },
    numeric(1)
  )
  pmin(1, pmax(0, rf_values))
}

#--------------------------------------------------------------------------------------------------------------------
## GRADIENT SCHEDULE & STOCHASTIC SIMULATION FUNCTIONS --------------------------------------------------------------

# Safe matrix-returning retention factor evaluator: always returns length(phi_pct) x n_spots
make_k_col_fn <- function(fits, ratio) {
  n_spots <- length(fits)
  function(phi_pct) {
    n_phi <- length(phi_pct)
    if (n_phi == 0L || n_spots == 0L) {
      return(matrix(numeric(0), nrow = n_phi, ncol = n_spots))
    }
    mat <- vapply(fits, function(fit) {
      cf <- fit$coefficients
      rf <- pmax(cf[["a"]] + cf[["phi_nought"]] * phi_pct, 1e-12)^cf[["m"]]
      rf_safe <- pmin(1, pmax(1e-4, rf))
      ratio * ((1 - rf_safe) / rf_safe)
    }, numeric(n_phi))
    matrix(mat, nrow = n_phi, ncol = n_spots)
  }
}

# Convert editable (CV, Solvent_pct) table into segments_cv for make_schedule()
# Repeating the same CV on two consecutive rows produces an instantaneous step jump
gradient_df_to_segments <- function(grad_df) {
  if (!is.data.frame(grad_df) || ncol(grad_df) < 2L) return(NULL)
  df <- tibble(
    CV = suppressWarnings(as.numeric(grad_df[[1]])),
    Solvent_pct = suppressWarnings(as.numeric(grad_df[[2]]))
  )
  if (nrow(df) < 2L || any(is.na(df$CV)) || any(is.na(df$Solvent_pct))) return(NULL)
  if (any(df$CV < 0) || any(df$Solvent_pct < 0) || any(df$Solvent_pct > 100)) return(NULL)
  if (any(diff(df$CV) < 0) || max(df$CV) <= 0) return(NULL)
  
  segs <- list()
  if (df$CV[1] > 0) {
    segs[[length(segs) + 1L]] <- c(0, df$CV[1], df$Solvent_pct[1], df$Solvent_pct[1])
  }
  for (i in seq_len(nrow(df) - 1L)) {
    cv1 <- df$CV[i]
    cv2 <- df$CV[i + 1L]
    if (cv2 > cv1) {
      segs[[length(segs) + 1L]] <- c(cv1, cv2, df$Solvent_pct[i], df$Solvent_pct[i + 1L])
    }
  }
  cv_end <- df$CV[nrow(df)]
  p_end <- df$Solvent_pct[nrow(df)]
  segs[[length(segs) + 1L]] <- c(cv_end, Inf, p_end, p_end)
  segs
}

get_breakpoint_cvs <- function(grad_df) {
  cv_vals <- suppressWarnings(as.numeric(grad_df[[1]]))
  cv_vals <- cv_vals[!is.na(cv_vals)]
  if (length(cv_vals) == 0L) return(numeric(0))
  cv_max <- max(cv_vals)
  brks <- unique(cv_vals)
  brks[brks > 0 & brks < cv_max]
}

build_grad_curve_df <- function(grad_df, Vcol, x_max_ml) {
  df <- tibble(
    CV = suppressWarnings(as.numeric(grad_df[[1]])),
    Solvent_pct = suppressWarnings(as.numeric(grad_df[[2]]))
  ) %>%
    mutate(v_ml = CV * Vcol)
  if (df$v_ml[1] > 0) {
    df <- bind_rows(
      tibble(CV = 0, Solvent_pct = df$Solvent_pct[1], v_ml = 0),
      df
    )
  }
  if (tail(df$v_ml, 1) < x_max_ml) {
    df <- bind_rows(
      df,
      tibble(
        CV = x_max_ml / Vcol,
        Solvent_pct = tail(df$Solvent_pct, 1),
        v_ml = x_max_ml
      )
    )
  }
  df
}

make_schedule <- function(segments_cv, Vcol) {
  segs <- lapply(segments_cv, function(s) {
    list(vs = s[1] * Vcol, ve = s[2] * Vcol, ps = s[3], pe = s[4])
  })
  step_vols <- c()
  if (length(segs) > 1L) {
    for (i in 2:length(segs)) {
      if (abs(segs[[i - 1L]]$pe - segs[[i]]$ps) > 1e-9) {
        step_vols <- c(step_vols, segs[[i]]$vs)
      }
    }
  }
  phi_in <- function(V_eff) {
    out <- rep(segs[[length(segs)]]$pe, length(V_eff))
    for (s in segs) {
      idx <- which(V_eff >= s$vs & V_eff < s$ve)
      if (length(idx) > 0L) {
        if (is.infinite(s$ve) || abs(s$ps - s$pe) < 1e-9) {
          out[idx] <- s$ps
        } else {
          out[idx] <- s$ps + ((V_eff[idx] - s$vs) / (s$ve - s$vs)) * (s$pe - s$ps)
        }
      }
    }
    out
  }
  list(phi_in = phi_in, step_vols = step_vols)
}

# Helper: exponential sojourn draw truncated at max_win and any upcoming step shock
draw_sojourn <- function(v_cur, z_cur, sp_sub, sched, k_fn, n_j_vec, Vm, max_win, eps_phi = 0.0) {
  phi_loc <- sched$phi_in(pmax(0, v_cur - z_cur * Vm + eps_phi))
  k_mat   <- k_fn(phi_loc)
  kj      <- pmax(k_mat[cbind(seq_along(sp_sub), sp_sub)], 1e-4)
  kd_loc  <- n_j_vec[sp_sub] / (Vm * kj)
  dv_stat <- rexp(length(sp_sub), rate = kd_loc)
  
  cap <- rep(max_win, length(sp_sub))
  if (length(sched$step_vols) > 0L) {
    for (Vs in sched$step_vols) {
      v_shock_z <- Vs + z_cur * Vm
      ahead <- which(v_shock_z > v_cur + 1e-6 & (v_shock_z - v_cur) < cap)
      if (length(ahead) > 0L) cap[ahead] <- v_shock_z[ahead] - v_cur[ahead]
    }
  }
  trunc <- dv_stat > cap
  list(v_next = v_cur + pmin(dv_stat, cap), trunc = trunc)
}

# M2: Coarse Volume SDE (from simulate_4_chromatograms.R)
sim_m2 <- function(x_grid, Vcol, Vm, k_fn, sched, Xa_vec, Neff_vec, LA_vec,
                   n_particles = 30000L, n_steps = 280L, q_sat = 0.05, seed = 42L) {
  set.seed(seed)
  n_spots <- length(Xa_vec)
  V_max   <- max(x_grid) * 1.05
  dV      <- V_max / n_steps
  M_bins  <- 64L
  dx      <- x_grid[2] - x_grid[1]
  edges   <- c(
    x_grid[1] - 0.5 * dx,
    0.5 * (x_grid[-1] + x_grid[-length(x_grid)]),
    x_grid[length(x_grid)] + 0.5 * dx
  )
  C <- matrix(0, nrow = length(x_grid), ncol = n_spots)
  
  z_list   <- replicate(n_spots, rep(0, n_particles), simplify = FALSE)
  ve_list  <- replicate(n_spots, rep(NA_real_, n_particles), simplify = FALSE)
  act_list <- replicate(n_spots, rep(TRUE, n_particles), simplify = FALSE)
  
  V <- 0
  while (V < V_max && any(vapply(act_list, any, logical(1)))) {
    occ_num     <- numeric(M_bins)
    k_spot_list <- vector("list", n_spots)
    for (j in seq_len(n_spots)) {
      idx <- which(act_list[[j]])
      if (length(idx) == 0L) next
      zj      <- z_list[[j]][idx]
      phi_loc <- sched$phi_in(pmax(0, V - pmax(0, zj) * Vm))
      kj      <- k_fn(phi_loc)[, j]
      k_spot_list[[j]] <- kj
      bins    <- pmin(M_bins, pmax(1L, as.integer(floor(zj * M_bins)) + 1L))
      rho_hat <- (tabulate(bins, nbins = M_bins) / n_particles) * M_bins
      occ_num <- occ_num + (LA_vec[j] / q_sat) * rho_hat * mean(kj)
    }
    theta_grid <- occ_num / (1 + occ_num)
    
    for (j in seq_len(n_spots)) {
      idx <- which(act_list[[j]])
      if (length(idx) == 0L) next
      zj      <- z_list[[j]][idx]
      kj      <- k_spot_list[[j]]
      bins    <- pmin(M_bins, pmax(1L, as.integer(floor(zj * M_bins)) + 1L))
      theta_p <- theta_grid[bins]
      k_raw   <- kj * (1 - theta_p)
      v_raw   <- 1 / (Vm * (1 + k_raw))
      v_mean  <- 1 / (Vm * (1 + kj))
      v_eff   <- v_raw * (mean(v_mean) / mean(v_raw))
      
      D_stoch <- (v_mean^2) * Vm * (1 + kj) / (2 * Neff_vec[j])
      z_new   <- zj + v_eff * dV + sqrt(2 * D_stoch * dV) * rnorm(length(zj))
      
      for (Vs in sched$step_vols) {
        if (Vs <= V + dV) {
          denom   <- pmax(1 - v_eff * Vm, 1e-6)
          V_cross <- (Vs + Vm * (zj - v_eff * V)) / denom
          hit     <- which(V_cross > max(V, Vs) & V_cross < V + dV)
          if (length(hit) > 0L) {
            k_after    <- k_fn(sched$phi_in(Vs + 1e-5))[, j]
            v_after    <- 1 / (Vm * (1 + k_after))
            z_new[hit] <- z_new[hit] + (v_after - v_eff[hit]) * ((V + dV) - V_cross[hit])
          }
        }
      }
      
      exited <- which(z_new >= 1.0)
      if (length(exited) > 0L) {
        frac <- (1.0 - zj[exited]) / pmax(z_new[exited] - zj[exited], 1e-12)
        ve_list[[j]][idx[exited]]  <- V + frac * dV
        act_list[[j]][idx[exited]] <- FALSE
      }
      z_list[[j]][idx] <- pmax(0, z_new)
    }
    V <- V + dV
  }
  
  for (j in seq_len(n_spots)) {
    ve <- ve_list[[j]][!is.na(ve_list[[j]])]
    ve <- ve[ve >= edges[1] & ve <= edges[length(edges)]]
    if (length(ve) > 0L) {
      h <- hist(ve, breaks = edges, plot = FALSE)
      C[, j] <- Xa_vec[j] * (h$counts / (n_particles * dx))
    }
  }
  C
}

# M3: Two-State Markov Walk (from simulate_4_chromatograms.R)
sim_m3 <- function(x_grid, Vm, k_fn, sched, Xa_vec, Neff_vec,
                   n_particles = 25000L, n_steps = 1200L, seed = 42L) {
  set.seed(seed)
  n_spots <- length(Xa_vec)
  V_max   <- max(x_grid) * 1.05
  dV      <- V_max / n_steps
  dx      <- x_grid[2] - x_grid[1]
  edges   <- c(
    x_grid[1] - 0.5 * dx,
    0.5 * (x_grid[-1] + x_grid[-length(x_grid)]),
    x_grid[length(x_grid)] + 0.5 * dx
  )
  C <- matrix(0, nrow = length(x_grid), ncol = n_spots)
  
  for (j in seq_len(n_spots)) {
    n_j    <- max(25, 2 * Neff_vec[j])
    k0     <- k_fn(sched$phi_in(0))[, j]
    ka0    <- n_j / Vm
    kd0    <- n_j / (Vm * max(k0, 1e-4))
    z      <- rep(0, n_particles)
    mobile <- runif(n_particles) < (kd0 / (ka0 + kd0))
    ve     <- rep(NA_real_, n_particles)
    act    <- rep(TRUE, n_particles)
    V      <- 0
    while (V < V_max && any(act)) {
      idx     <- which(act)
      z_act   <- z[idx]
      mob_old <- mobile[idx]
      phi_loc <- sched$phi_in(pmax(0, V - pmax(0, z_act) * Vm))
      kj      <- pmax(k_fn(phi_loc)[, j], 1e-4)
      
      ka       <- n_j / Vm
      kd       <- n_j / (Vm * kj)
      lam_rate <- ka + kd
      pi_mob   <- kd / lam_rate
      pi_ads   <- ka / lam_rate
      e_term   <- 1 - exp(-lam_rate * dV)
      
      u       <- runif(length(idx))
      mob_new <- ifelse(mob_old, u >= pi_ads * e_term, u < pi_mob * e_term)
      mobile[idx] <- mob_new
      
      Vr_loc   <- Vm * (1 + kj)
      var_disp <- pmax(0, (Vr_loc^2) / Neff_vec[j] - 2 * n_j * ((1 / kd)^2))
      sig_mob  <- sqrt(var_disp) / (Vr_loc * sqrt(Vm)) * sqrt(dV / pmax(pi_mob, 1e-6))
      
      f_mob <- 0.5 * (as.numeric(mob_old) + as.numeric(mob_new))
      z_new <- z_act + f_mob * (dV / Vm) + sqrt(f_mob) * sig_mob * rnorm(length(idx))
      
      exited <- which(z_new >= 1.0)
      if (length(exited) > 0L) {
        frac <- (1.0 - z_act[exited]) / pmax(z_new[exited] - z_act[exited], 1e-12)
        ve[idx[exited]]  <- V + frac * dV
        act[idx[exited]] <- FALSE
      }
      z[idx] <- pmax(0, z_new)
      V <- V + dV
    }
    ve_ok <- ve[!is.na(ve)]
    ve_ok <- ve_ok[ve_ok >= edges[1] & ve_ok <= edges[length(edges)]]
    if (length(ve_ok) > 0L) {
      h <- hist(ve_ok, breaks = edges, plot = FALSE)
      C[, j] <- Xa_vec[j] * (h$counts / (n_particles * dx))
    }
  }
  C
}

# M4 (Overloaded): Coupled Global-Clock Discrete-Site Lattice Event MC
# Referenced as sim_m4_overloaded in test_multistep_m4_overload.r; implementation from simulate_4_chromatograms.R (sim_m4)
sim_m4_overloaded <- function(x_grid, Vcol, Vm, k_fn, sched, Xa_vec, Neff_vec, LA_vec,
                              M_cells = 64L, S_cell = 200L, q_sat = 0.05,
                              dV_sync_cv = 0.002, max_win_frac = 0.05,
                              n_reps = 3L, use_linear_N0 = TRUE,
                              axial_disp = FALSE, seed = 42L,
                              progress_cb = NULL) {
  set.seed(seed)
  n_spots <- length(Xa_vec)
  N_sites <- M_cells * S_cell
  dx      <- x_grid[2] - x_grid[1]
  edges   <- c(
    x_grid[1] - 0.5 * dx,
    0.5 * (x_grid[-1] + x_grid[-length(x_grid)]),
    x_grid[length(x_grid)] + 0.5 * dx
  )
  V_max   <- max(x_grid) * 1.05
  dV_sync <- dV_sync_cv * Vcol
  max_win <- max_win_frac * Vm
  
  # Use baseline N0 = 100 when use_linear_N0 = TRUE so empirical plate-loss
  # isn't double-counted on top of mechanistic Langmuir site blocking.
  Neff_sim  <- if (use_linear_N0) rep(100, n_spots) else Neff_vec
  n_j_vec   <- pmax(25, 2 * Neff_sim)
  ka_vec    <- n_j_vec / Vm
  n_mol_vec <- as.integer(round((LA_vec / q_sat) * N_sites))
  N_tot     <- sum(n_mol_vec)
  
  counts_tot <- matrix(0, nrow = length(x_grid), ncol = n_spots)
  if (N_tot <= 0L) return(counts_tot)
  
  for (rep_i in seq_len(n_reps)) {
    sp       <- rep(seq_len(n_spots), times = n_mol_vec)
    z        <- numeric(N_tot)
    cell     <- rep(1L, N_tot)
    state    <- rep(0L, N_tot)       # 0 = mobile, 1 = adsorbed
    active   <- rep(TRUE, N_tot)
    is_trunc <- rep(FALSE, N_tot)
    v_pos    <- numeric(N_tot)
    v_ev     <- rexp(N_tot, rate = ka_vec[sp])
    v_elute  <- rep(NA_real_, N_tot)
    n_occ    <- integer(M_cells)     # discrete occupied sites per cell (0..S_cell)
    
    V <- 0
    while (V < V_max && any(active)) {
      V_hi <- min(V + dV_sync, V_max)
      
      # Step A: Process scheduled desorptions & shock/window sojourn redraws
      while (TRUE) {
        due <- which(active & state == 1L & v_ev <= V_hi)
        if (length(due) == 0L) break
        
        idx_des  <- due[!is_trunc[due]]
        idx_redo <- due[is_trunc[due]]
        
        if (length(idx_des) > 0L) {
          n_occ <- n_occ - tabulate(cell[idx_des], nbins = M_cells)
          state[idx_des]    <- 0L
          is_trunc[idx_des] <- FALSE
          v_pos[idx_des]    <- v_ev[idx_des]
          v_ev[idx_des]     <- v_pos[idx_des] + rexp(length(idx_des), rate = ka_vec[sp[idx_des]])
        }
        if (length(idx_redo) > 0L) {
          draw <- draw_sojourn(
            v_ev[idx_redo], z[idx_redo], sp[idx_redo],
            sched, k_fn, n_j_vec, Vm, max_win, eps_phi = 1e-7
          )
          v_pos[idx_redo]    <- v_ev[idx_redo]
          v_ev[idx_redo]     <- draw$v_next
          is_trunc[idx_redo] <- draw$trunc
        }
      }
      
      # Step B + C: Propagate mobile molecules & resolve discrete site-blocking
      while (TRUE) {
        mob_idx <- which(active & state == 0L & v_pos < V_hi)
        if (length(mob_idx) == 0L) break
        
        v_end  <- pmin(v_ev[mob_idx], V_hi)
        dv_mob <- v_end - v_pos[mob_idx]
        z_new  <- z[mob_idx] + dv_mob / Vm
        
        if (axial_disp) {
          phi_m  <- sched$phi_in(pmax(0, v_pos[mob_idx] - z[mob_idx] * Vm))
          k_m    <- pmax(k_fn(phi_m)[cbind(seq_along(mob_idx), sp[mob_idx])], 0)
          inv_Nd <- pmax(0, 1 / Neff_sim[sp[mob_idx]] - (2 / n_j_vec[sp[mob_idx]]) * (k_m / (1 + k_m))^2)
          sig_dz <- sqrt((inv_Nd * dv_mob) / Vm)
          z_new  <- pmax(0, z_new + sig_dz * rnorm(length(mob_idx)))
        }
        
        exited <- z_new >= 1.0
        if (any(exited)) {
          idx_ex <- mob_idx[exited]
          frac   <- (1.0 - z[idx_ex]) / pmax(z_new[exited] - z[idx_ex], 1e-12)
          v_elute[idx_ex] <- v_pos[idx_ex] + frac * dv_mob[exited]
          active[idx_ex]  <- FALSE
        }
        
        stay <- !exited
        if (any(stay)) {
          idx_st        <- mob_idx[stay]
          z[idx_st]     <- z_new[stay]
          v_pos[idx_st] <- v_end[stay]
          cell[idx_st]  <- pmin(M_cells, pmax(1L, as.integer(floor(z[idx_st] * M_cells)) + 1L))
          
          cand <- idx_st[v_ev[idx_st] <= V_hi]
          if (length(cand) > 0L) {
            cand         <- cand[order(v_ev[cand])]
            c_ids        <- cell[cand]
            vac_c        <- pmax(0L, S_cell - n_occ[c_ids])
            rank_in_cell <- as.integer(ave(seq_along(cand), c_ids, FUN = seq_along))
            acc_flag     <- rank_in_cell <= vac_c
            
            idx_acc <- cand[acc_flag]
            idx_rej <- cand[!acc_flag]
            
            if (length(idx_acc) > 0L) {
              n_occ <- n_occ + tabulate(cell[idx_acc], nbins = M_cells)
              state[idx_acc] <- 1L
              draw <- draw_sojourn(
                v_pos[idx_acc], z[idx_acc], sp[idx_acc],
                sched, k_fn, n_j_vec, Vm, max_win, eps_phi = 0.0
              )
              v_ev[idx_acc]     <- draw$v_next
              is_trunc[idx_acc] <- draw$trunc
            }
            if (length(idx_rej) > 0L) {
              # Site occupied -> blocked molecule stays mobile & draws next flight
              v_ev[idx_rej] <- v_pos[idx_rej] + rexp(length(idx_rej), rate = ka_vec[sp[idx_rej]])
            }
          }
        }
      }
      
      V <- V_hi
    }
    
    for (j in seq_len(n_spots)) {
      ve <- v_elute[sp == j & !is.na(v_elute)]
      ve <- ve[ve >= min(edges) & ve <= max(edges)]
      if (length(ve) > 0L) {
        h <- hist(ve, breaks = edges, plot = FALSE)
        counts_tot[, j] <- counts_tot[, j] + h$counts
      }
    }
    
    if (!is.null(progress_cb)) progress_cb(rep_i / n_reps)
  }
  
  C <- matrix(0, nrow = length(x_grid), ncol = n_spots)
  for (j in seq_len(n_spots)) {
    if (n_mol_vec[j] > 0L) {
      C[, j] <- Xa_vec[j] * (counts_tot[, j] / (n_reps * n_mol_vec[j] * dx))
    }
  }
  C
}

# Peak summary metrics for simulated gradient chromatograms
summarize_gradient_peaks <- function(C, x_ml, Vcol, frac_sz, xa_vec, la_vec, neff_vec, rf_start, rf_end) {
  cv <- x_ml / Vcol
  n_spots <- ncol(C)
  rows <- lapply(seq_len(n_spots), function(j) {
    y <- C[, j]
    tot <- sum(y)
    if (is.na(tot) || tot <= 1e-12) {
      return(tibble(
        Spot = paste("Spot", j),
        Rf_Start = round(rf_start[j], 2),
        Rf_End = round(rf_end[j], 2),
        Xa = round(xa_vec[j], 2),
        Load_wt_pct = round(100 * la_vec[j], 3),
        Neff = round(neff_vec[j], 1),
        Bandwidth_mL = NA_real_,
        CV_mean = NA_real_,
        CV_05 = NA_real_,
        CV_95 = NA_real_,
        Skew = NA_real_,
        Peak_Start_mL = NA_real_,
        Peak_Middle_mL = NA_real_,
        Peak_End_mL = NA_real_
      ))
    }
    p <- y / tot
    mu_ml <- sum(x_ml * p)
    sd_ml <- sqrt(sum(((x_ml - mu_ml)^2) * p))
    mu_cv <- sum(cv * p)
    sd_cv <- sqrt(sum(((cv - mu_cv)^2) * p))
    cdf <- cumsum(p)
    v_05 <- x_ml[which(cdf >= 0.05)[1]]
    v_95 <- x_ml[which(cdf >= 0.95)[1]]
    skew <- if (sd_cv > 0) sum(((cv - mu_cv) / sd_cv)^3 * p) else NA_real_
    tibble(
      Spot = paste("Spot", j),
      Rf_Start = round(rf_start[j], 2),
      Rf_End = round(rf_end[j], 2),
      Xa = round(xa_vec[j], 2),
      Load_wt_pct = round(100 * la_vec[j], 3),
      Neff = round(neff_vec[j], 1),
      Bandwidth_mL = round(4 * sd_ml, 2),
      CV_mean = round(mu_cv, 3),
      CV_05 = round(cv[which(cdf >= 0.05)[1]], 3),
      CV_95 = round(cv[which(cdf >= 0.95)[1]], 3),
      Skew = round(skew, 3),
      Peak_Start_mL = v_05,
      Peak_Middle_mL = mu_ml,
      Peak_End_mL = v_95
    )
  })
  bind_rows(rows) %>%
    arrange(Peak_Middle_mL) %>%
    mutate(
      Rs = 2 * (Peak_Middle_mL - lag(Peak_Middle_mL)) /
        (Bandwidth_mL + lag(Bandwidth_mL)),
      Separation = case_when(
        is.na(Rs) ~ NA_character_,
        Rs > 1.5 ~ "Good",
        Rs > 0.8 ~ "Moderate",
        .default = "Bad"
      ),
      Fraction_Start = Peak_Start_mL / frac_sz,
      Fraction_Mid = Peak_Middle_mL / frac_sz,
      Fraction_End = Peak_End_mL / frac_sz,
      Fraction_sep = Fraction_Start - lag(Fraction_End)
    ) %>%
    select(
      Spot, Rf_Start, Rf_End, Xa, Load_wt_pct, Neff,
      Bandwidth_mL, CV_mean, CV_05, CV_95, Skew,
      Rs, Separation,
      Peak_Start_mL, Peak_Middle_mL, Peak_End_mL,
      Fraction_Start, Fraction_Mid, Fraction_End, Fraction_sep
    )
}

#--------------------------------------------------------------------------------------------------------
# UI ----------------------------------------------------------------------------------------------------

accordion_filters <- accordion(
  accordion_panel(
    tags$head(
      tags$style(HTML(
        "
        input[type=number] {
          -moz-appearance:textfield;
        }
        input[type=number]::{
          -moz-appearance:textfield;
        }
        input[type=number]::-webkit-outer-spin-button,
        input[type=number]::-webkit-inner-spin-button {
          -webkit-appearance: none;
          margin: 0;
        }
        "
      ))
    ),
    title = "Data Entry",
    icon = bs_icon("menu-app"),
    selectInput(
      "elution_mode",
      "Elution mode:",
      choices = c("Isocratic", "Gradient"),
      selected = "Isocratic"
    ),
    conditionalPanel(
      condition = "input.elution_mode == 'Isocratic'",
      selectInput(
        "data_entry",
        "Rf values:",
        c("Empirical", "Predicted"),
        selected = "Empirical"
      )
    ),
    numericInput("crude_mass", "Crude Mass (g)", 0.5, min = 0),
    numericInput("no_spots", "Number of Spots", value = 3, min = 1, step = 1),
    rHandsontableOutput("Xa"),
    conditionalPanel(
      condition = "input.elution_mode == 'Isocratic' && input.data_entry == 'Empirical'",
      uiOutput("sliders")
    ),
    conditionalPanel(
      condition = "input.elution_mode == 'Isocratic' && input.data_entry == 'Predicted'",
      sliderInput(
        "chosen_solvent_percent",
        "Strong solvent %",
        0,
        100,
        15,
        animate = animationOptions(interval = 800, loop = TRUE),
        post = "%"
      )
    ),
    conditionalPanel(
      condition = "input.elution_mode == 'Gradient' || input.data_entry == 'Predicted'",
      span(
        "Spot data",
        tooltip(
          bs_icon("info-circle"),
          p(
            "Input at least 3 Rf values for each spot. You can add/remove datapoints by right clicking and navigating the pop-up menu."
          )
        )
      ),
      rHandsontableOutput("data"),
      tableOutput("pred")
    ),
    conditionalPanel(
      condition = "input.elution_mode == 'Gradient'",
      tags$hr(),
      selectInput(
        "grad_model",
        "Gradient simulation model:",
        choices = c(
          "Coarse Volume SDE" = "m2",
          "Two-State Markov Walk" = "m3",
          "Microscopic Event MC (Overloaded)" = "m4"
        ),
        selected = "m2"
      ),
      span(
        "Gradient program (CV vs. Solvent %)",
        tooltip(
          bs_icon("info-circle"),
          p(
            "Enter non-decreasing CV values and solvent % (0–100). Repeat the same CV on two consecutive rows for an instant step jump. Right-click to add/remove rows."
          )
        )
      ),
      rHandsontableOutput("gradient_table"),
      tags$small(
        class = "text-muted d-block mt-1",
        "Typical runtimes: SDE ~2 s, Markov Walk ~7 s, Event MC ~20 s."
      ),
      actionButton(
        "run_grad",
        "Run Gradient Simulation",
        icon = icon("play"),
        class = "btn-primary w-100 mt-2"
      ),
      uiOutput("grad_stale_notice")
    )
  ),
  accordion_panel(
    title = "Optional Settings",
    icon = bs_icon("sliders"),
    radioButtons(
      "column_type",
      "Column type:",
      c(
        "Commercial Pre-Packed Cartridge" = "commercial",
        "Manually Packed Column" = "manual"
      ),
      selected = "commercial"
    ),
    card(
      "Column size and fraction size is automatically calculated based off Still's recommendations. If you wish to set your own column size or fraction size, you can do so here. Otherwise, set to 0."
    ),
    numericInput("user_silica", "Silica (g):", value = 0, min = 0),
    verbatimTextOutput("silica_warning"),
    numericInput("user_fraction_size", "Fraction size (mL):", value = 0, min = 0),
    numericInput(
      "q_sat",
      "Silica saturation capacity q_sat (g/g SiO2):",
      value = 0.05,
      min = 0.001,
      step = 0.01
    )
  )
)

ui <- page_navbar(
  title = "Chromatogram Simulator",
  nav_panel(
    "Chromatogram",
    layout_sidebar(
      sidebar = sidebar(accordion_filters, width = 360),
      # Main
      layout_columns(
        col_widths = c(6, 6, 9, 3, 12, 12),
        fill = FALSE,
        value_box(
          title = "Recommended Silica (g)",
          value = textOutput("rec_sil"),
          showcase = bs_icon("bar-chart"),
          p("Selected silica"),
          textOutput("user_sil")
        ),
        value_box(
          title = "Recommended Fraction Size (mL)",
          value = textOutput("rec_frac"),
          showcase = bs_icon("graph-up"),
          p("Selected fraction size"),
          textOutput("user_frac")
        ),
        card(
          card_header(
            span(
              "Chromatogram",
              tags$small(
                class = "text-muted ms-2",
                textOutput("chrom_subtitle", inline = TRUE)
              )
            ),
            popover(
              title = "Plot settings",
              bs_icon("gear"),
              radioButtons(
                "x_axis_scale",
                "X axis:",
                c(
                  "mL Eluent" = "ml",
                  "Fractions" = "frac",
                  "Column Volumes" = "cv"
                ),
                selected = "ml"
              ),
              radioButtons(
                "frac_lines",
                "Show fraction lines:",
                c("Yes" = "y", "No" = "n"),
                selected = "n"
              )
            ),
            class = "d-flex justify-content-between align-items-center"
          ),
          plotlyOutput(outputId = "chromatogram", height = "560px"),
          max_height = 680
        ),
        card(
          card_header("TLC"),
          plotOutput(outputId = "tlc"),
          max_height = 680
        ),
        card(
          card_header("Separation details"),
          div(style = "overflow-x: auto;", tableOutput("resolution"))
        ),
        # Gutter -----------------------------------------------------------------------------------------
        tags$div(
          "This Shiny app was inspired by the work of J. D. Fair and C. M. Kormos, Journal of Chromatography A, 2008, 1211, 49–54.",
          tags$br(),
          "Rf prediction algorithm uses the equation derived by Pavel Jandera and Jaroslav Churáček",
          tags$br(),
          "Code and documentation can be found on ",
          tags$a(
            "Github",
            href = "https://github.com/gilbertblanson/TLC-to-Chromatogram"
          ),
          style = "font-size:10px;"
        )
      )
    )
  ),
  nav_panel(
    "About",
    layout_columns(
      col_widths = c(12, 6, 6, 6, 6),
      fill = FALSE,
      
      # Overview Card
      card(
        card_header("About the Simulator"),
        p(
          "This Shiny app helps bench chemists find the right column conditions by simulating the resulting flash chromatogram as accurately as possible from your TLC data, crude sample mass, and silica mass."
        ),
        p(
          strong("Theoretical Foundation: "),
          "The core workflow builds on the TLC-to-flash chromatography spreadsheet developed by ",
          tags$a(
            "J. D. Fair and C. M. Kormos (J. Chromatogr. A, 2008, 1211, 49–54)",
            href = "https://doi.org/10.1016/j.chroma.2008.09.085",
            target = "_blank"
          ),
          ", using Still's recommended silica-to-sample ratios and fraction sizing as baseline defaults. The spot ",
          HTML("R<sub>f</sub>"),
          " interpolation uses the equation derived by Pavel Jandera and Jaroslav Churáček."
        )
      ),
      
      # Model Improvements Card
      card(
        card_header("Changes to the Original Spreadsheet"),
        tags$ul(
          tags$li(
            strong("Peak Center (V_R): "),
            "Replaces a single fixed retention multiplier with a calibrated linear retention equation (",
            HTML("CV<sub>mid</sub> = &alpha; &middot; ((1 &minus; R<sub>f</sub>)/R<sub>f</sub>) + &beta;"),
            "), eliminating systematic early-elution bias across retention regimes."
          ),
          tags$li(
            strong("Unified Effective Efficiency (N_eff): "),
            "Replaces separate 'easy' and 'hard' step equations with a single continuous loading law based on component-specific mass loading on silica (",
            HTML("L<sub>A</sub> = (X<sub>A</sub> &middot; m<sub>sample</sub>) / M<sub>SiO2</sub>"),
            "): ",
            HTML("N<sub>eff</sub> = min(100, 5.54 &middot; L<sub>A</sub><sup>&minus;0.442</sup>)"),
            ". Minor impurities remain sharp while overloaded major bands broaden naturally."
          ),
          tags$li(
            strong("Bandwidth (V_b): "),
            "Computes peak width directly from calibrated retention volume and component efficiency (",
            HTML("V<sub>b</sub> = 4 V<sub>R</sub> / &radic;N<sub>eff</sub>"),
            ") rather than subtracting noisy start and end boundaries."
          ),
          tags$li(
            strong("Asymmetric Elution Peak Shape: "),
            "Replaces symmetric Gaussian peaks with a mass-fraction-weighted skew-normal profile (",
            HTML("&lambda; = 8&radic;L<sub>A</sub>"),
            ") to capture Langmuir tailing at high sample loads."
          )
        )
      ),
      
      # Column Support Card
      card(
        card_header("Supports both Manual and Commercial Columns"),
        p(
          "The program supports the simulation of both commerially packed and manually packed columns. You can toggle between the two in",
          strong("Optional Settings"),
          "."
        ),
        tags$table(
          class = "table table-sm table-bordered",
          tags$thead(
            tags$tr(
              tags$th("Parameter"),
              tags$th("Commercial Pre-Packed Cartridge"),
              tags$th("Manually Packed Column")
            )
          ),
          tags$tbody(
            tags$tr(
              tags$td(HTML("Column Volume (CV)")),
              tags$td(HTML("1.75 &middot; M<sub>SiO2</sub> + 1.47 mL")),
              tags$td(HTML("1.80 &middot; M<sub>SiO2</sub> + 0.30 mL"))
            ),
            tags$tr(
              tags$td(HTML("Transference Slope (&alpha;)")),
              tags$td("0.92"),
              tags$td("0.64")
            ),
            tags$tr(
              tags$td(HTML("Void/Dead Intercept (&beta;)")),
              tags$td(HTML("0.48 + 1.95 / M<sub>SiO2</sub>")),
              tags$td("0.64")
            ),
            tags$tr(
              tags$td(HTML("Effective Plate Number (N<sub>eff</sub>)")),
              tags$td(colspan = "2", HTML("min(100, 5.54 &middot; L<sub>A</sub><sup>&minus;0.442</sup>)"))
            )
          )
        )
      ),
      
      # Combined Benchmark Chart & Metrics Table Card
      card(
        card_header("Model Validation"),
        plotOutput("about_benchmark_plot", height = "280px"),
        tags$hr(),
        tableOutput("about_metrics_table"),
        tags$small(
          class = "text-muted",
          "Benchmarked across 1473 flash chromatography runs from the dataset by Xu et al. Lower MAE and RMSE indicate higher accuracy."
        )
      ),
      
      # Predicted vs. Actual Parity Scatter Plot Card
      card(
        card_header("Predicted vs. Actual Retention Parity"),
        tags$img(
          src = "performance_predicted_vs_actual.png",
          alt = "Predicted vs. Actual CV-middle parity scatter plot across flash column specifications",
          style = "width: 100%; height: auto; border-radius: 4px;"
        ),
        tags$small(
          class = "text-muted",
          "Comparison of predicted vs. experimental for various flash chromatography runs. Dataset provided by Xu et al."
        )
      )
    )
  )
)

#----------------------------------------------------------------------------------------------------------
# SERVER --------------------------------------------------------------------------------------------------

server <- function(input, output, session) {
  pred_values <- reactiveValues(
    data = tibble( # placeholder data
      "spot" = factor(c(1, 2, 3, 1, 2, 3, 1, 2, 3), levels = 1:3),
      "solvent_percent" = c(10, 10, 10, 15, 15, 15, 20, 20, 20),
      "Rf" = c(0.54, 0.23, 0.1, 0.64, 0.42, 0.17, 0.7, 0.56, 0.28)
    ),
    Xa = c(0.7, 0.1, 0.2),
    emp_Rf = c(0.54, 0.23, 0.1),
    no_spots = 3,
    gradient = default_gradient_df
  )
  
  # High priority so edits always flush before simulation trigger fires
  observe(priority = 10, {
    req(input$no_spots)
    req(input$no_spots > 0)
    pred_values$no_spots <- input$no_spots
  })
  
  observe(priority = 5, {
    req(input$data)
    pred_values$data <- hot_to_r(input$data)
  })
  
  observe(priority = 5, {
    req(input$Xa)
    pred_values$Xa <- as.numeric(unlist(hot_to_r(input$Xa), use.names = FALSE))
  })
  
  observe(priority = 5, {
    req(input$gradient_table)
    df <- hot_to_r(input$gradient_table)
    if (is.data.frame(df) && ncol(df) >= 2L) {
      pred_values$gradient <- tibble(
        CV = suppressWarnings(as.numeric(df[[1]])),
        Solvent_pct = suppressWarnings(as.numeric(df[[2]]))
      )
    }
  })
  
  observe(label = "val_update", priority = 1, {
    req(pred_values$no_spots)
    l_max <- max(as.numeric(levels(pred_values$data$spot)))
    spot_diff <- pred_values$no_spots - l_max
    if (spot_diff > 0) {
      levels(pred_values$data$spot) <- 1:pred_values$no_spots
      pred_values$emp_Rf <- append(pred_values$emp_Rf, rep(0.2, spot_diff))
      pred_values$Xa <- append(pred_values$Xa, rep(0.5, spot_diff))
    } else if (spot_diff < 0) {
      pred_values$data <- filter(
        pred_values$data,
        as.numeric(spot) <= pred_values$no_spots
      ) %>%
        droplevels()
      levels(pred_values$data$spot) <- 1:pred_values$no_spots
      pred_values$emp_Rf <- pred_values$emp_Rf[1:pred_values$no_spots]
      pred_values$Xa <- pred_values$Xa[1:pred_values$no_spots]
    }
  }) %>%
    bindEvent(pred_values$no_spots)
  
  ## USER TLC DATA INPUT -- ISOCRATIC EMPIRICAL -----------------------------------------------------------
  observe({
    map(1:pred_values$no_spots, ~ {
      observeEvent(input[[paste0("Spot ", .x)]], {
        pred_values$emp_Rf[.x] <- input[[paste0("Spot ", .x)]]
      })
    })
  }) %>%
    bindEvent(pred_values$no_spots)
  
  output$sliders <- renderUI({
    sliders <- map(1:pred_values$no_spots, ~ {
      inputName <- paste0("Spot ", .x)
      sliderInput(
        inputName,
        inputName,
        min = 0,
        max = 1,
        value = pred_values$emp_Rf[.x]
      )
    })
    do.call(tagList, sliders)
  }) %>%
    bindEvent(pred_values$no_spots)
  
  ## USER TLC DATA INPUT -- RF PREDICTION (ISOCRATIC PREDICTED & GRADIENT) --------------------------------
  predict_data_coef <- reactive({
    req(input$elution_mode == "Gradient" || input$data_entry == "Predicted")
    validate(
      need(any(is.na(pred_values$data)) == FALSE, "Please populate all cells in Spot data.")
    )
    spot_counts <- table(pred_values$data$spot)
    validate(
      need(
        length(spot_counts) > 0 && all(spot_counts >= 3),
        "You need at least 3 Rf values per spot."
      )
    )
    pred_values$data %>%
      group_split(spot) %>%
      map(perform_regression)
  }) %>%
    bindCache(pred_values$data)
  
  predicted_rf_values <- reactive({
    req(input$elution_mode == "Isocratic", input$data_entry == "Predicted")
    fits <- predict_data_coef()
    eval_rf_at_phi(fits, input$chosen_solvent_percent)
  }) %>%
    bindCache(predict_data_coef(), input$chosen_solvent_percent)
  
  # Outputs & editable tables
  output$pred <- renderTable(
    {
      fits <- predict_data_coef()
      if (input$elution_mode == "Gradient") {
        valid_grad <- !is.null(gradient_df_to_segments(pred_values$gradient))
        if (valid_grad) {
          phi_s <- pred_values$gradient$Solvent_pct[1]
          phi_e <- tail(pred_values$gradient$Solvent_pct, 1)
          rf_s <- eval_rf_at_phi(fits, phi_s)
          rf_e <- eval_rf_at_phi(fits, phi_e)
          tibble(
            Spot = paste("Spot", seq_along(fits)),
            `Rf Start` = sprintf("%.2f", rf_s),
            `Rf End` = sprintf("%.2f", rf_e),
            `R²` = round(vapply(fits, `[[`, numeric(1), "r_squared"), 3)
          )
        } else {
          tibble(
            Spot = paste("Spot", seq_along(fits)),
            `R²` = round(vapply(fits, `[[`, numeric(1), "r_squared"), 3)
          )
        }
      } else {
        tibble(
          Spot = paste("Spot", seq_along(fits)),
          `Predicted Rf` = sprintf("%.2f", predicted_rf_values()),
          `R²` = round(vapply(fits, `[[`, numeric(1), "r_squared"), 3)
        )
      }
    },
    rownames = FALSE,
    digits = 3
  )
  
  output$Xa <- renderRHandsontable(
    rhandsontable(as.matrix(pred_values$Xa) %>% `colnames<-`("Mass Balance"))
  )
  
  output$data <- renderRHandsontable(
    rhandsontable(pred_values$data)
  )
  
  # Use static default_gradient_df inside renderRHandsontable so cell edits never lose focus
  output$gradient_table <- renderRHandsontable({
    rhandsontable(
      default_gradient_df,
      colHeaders = c("CV", "Solvent %"),
      rowHeaders = TRUE,
      stretchH = "all",
      contextMenu = TRUE
    ) %>%
      hot_col(1, type = "numeric", format = "0.00") %>%
      hot_col(2, type = "numeric", format = "0.0")
  })
  
  #-------------------------------------------------------------------------------------------------------
  # GRADIENT SIMULATION TRIGGER & SOLVER -----------------------------------------------------------------
  
  make_grad_input_sig <- function() {
    paste(
      input$grad_model,
      input$crude_mass,
      input$user_silica,
      input$column_type,
      input$q_sat,
      paste(pred_values$Xa, collapse = ","),
      paste(pred_values$gradient$CV, collapse = ","),
      paste(pred_values$gradient$Solvent_pct, collapse = ","),
      paste(
        pred_values$data$spot,
        pred_values$data$solvent_percent,
        pred_values$data$Rf,
        collapse = ","
      ),
      sep = "|"
    )
  }
  
  grad_trigger <- reactiveVal(0L)
  
  # Auto-run when entering Gradient mode or switching simulation model
  observeEvent(list(input$elution_mode, input$grad_model), {
    if (identical(input$elution_mode, "Gradient")) {
      grad_trigger(grad_trigger() + 1L)
    }
  })
  
  # Manual re-run button after editing table/parameters
  observeEvent(input$run_grad, {
    if (identical(input$elution_mode, "Gradient")) {
      grad_trigger(grad_trigger() + 1L)
    }
  })
  
  grad_sim_result <- eventReactive(grad_trigger(), {
    req(grad_trigger() > 0L, identical(input$elution_mode, "Gradient"))
    
    grad_df <- pred_values$gradient
    segs <- gradient_df_to_segments(grad_df)
    validate(
      need(
        !is.null(segs),
        "Invalid gradient table. Provide at least 2 rows with non-decreasing CV (>= 0), Solvent % between 0 and 100, and total CV > 0."
      )
    )
    
    fits <- predict_data_coef()
    Xa_vec <- pred_values$Xa
    validate(
      need(
        length(fits) == length(Xa_vec) && length(Xa_vec) > 0L && all(!is.na(Xa_vec)),
        "Mass balance (Xa) rows must match the number of spots with no missing values."
      ),
      need(
        !is.na(input$crude_mass) && input$crude_mass > 0,
        "Crude mass must be greater than 0 g to run a gradient simulation."
      )
    )
    
    # Compute column parameters directly so there is no observer race condition
    phi_start <- grad_df$Solvent_pct[1]
    phi_end   <- tail(grad_df$Solvent_pct, 1)
    rf_start  <- eval_rf_at_phi(fits, phi_start)
    rf_end    <- eval_rf_at_phi(fits, phi_end)
    
    is_hard <- any(diff(sort(rf_start)) < 0.2)
    silica_mass <- if (is_hard) siog_hard(input$crude_mass) else siog_easy(input$crude_mass)
    if (!is.na(input$user_silica) && input$user_silica != 0) {
      silica_mass <- input$user_silica
    }
    validate(need(!is.na(silica_mass) && silica_mass > 0, "Silica mass must be greater than 0 g."))
    
    Vcol     <- calc_Vcol(silica_mass, input$column_type)
    alpha    <- calc_alpha(input$column_type)
    beta     <- calc_beta(silica_mass, input$column_type)
    Vm       <- beta * Vcol
    ratio    <- alpha / beta
    LA_vec   <- calc_LA(Xa_vec, input$crude_mass, silica_mass)
    Neff_vec <- calc_Neff(LA_vec)
    q_sat_val <- if (!is.na(input$q_sat) && input$q_sat > 0) input$q_sat else 0.05
    
    frac_sz <- if (!is.na(input$user_fraction_size) && input$user_fraction_size != 0) {
      input$user_fraction_size
    } else {
      Vm / 3
    }
    
    k_fn   <- make_k_col_fn(fits, ratio)
    sched  <- make_schedule(segs, Vcol)
    cv_max <- max(grad_df$CV)
    x_ml   <- seq(0, cv_max * Vcol, length.out = 550L)
    
    model_id <- input$grad_model
    model_label <- switch(
      model_id,
      m2 = "Coarse Volume SDE",
      m3 = "Two-State Markov Walk",
      m4 = "Microscopic Event MC (Overloaded)"
    )
    
    t0 <- proc.time()[["elapsed"]]
    C_mat <- withProgress(
      message = paste("Running", model_label, "..."),
      value = if (model_id == "m4") 0 else 0.3,
      {
        switch(
          model_id,
          m2 = sim_m2(
            x_ml, Vcol, Vm, k_fn, sched, Xa_vec, Neff_vec, LA_vec,
            q_sat = q_sat_val
          ),
          m3 = sim_m3(
            x_ml, Vm, k_fn, sched, Xa_vec, Neff_vec
          ),
          m4 = sim_m4_overloaded(
            x_ml, Vcol, Vm, k_fn, sched, Xa_vec, Neff_vec, LA_vec,
            M_cells = 64L, S_cell = 200L, q_sat = q_sat_val,
            dV_sync_cv = 0.002, n_reps = 3L, use_linear_N0 = TRUE,
            progress_cb = function(frac) setProgress(value = frac)
          )
        )
      }
    )
    runtime_sec <- proc.time()[["elapsed"]] - t0
    
    list(
      C = C_mat,
      x_ml = x_ml,
      Vcol = Vcol,
      Vm = Vm,
      fraction_size = frac_sz,
      grad_df = grad_df,
      sched = sched,
      vlines_cv = get_breakpoint_cvs(grad_df),
      rf_start = rf_start,
      rf_end = rf_end,
      Xa_vec = Xa_vec,
      LA_vec = LA_vec,
      Neff_vec = Neff_vec,
      model_label = model_label,
      runtime_sec = runtime_sec,
      input_sig = make_grad_input_sig()
    )
  })
  
  output$grad_stale_notice <- renderUI({
    req(identical(input$elution_mode, "Gradient"))
    res <- tryCatch(grad_sim_result(), error = function(e) NULL)
    if (is.null(res)) return(NULL)
    if (!identical(make_grad_input_sig(), res$input_sig)) {
      tags$small(
        class = "text-warning d-block mt-1",
        bs_icon("exclamation-triangle"),
        " Inputs changed — click Run Gradient Simulation to refresh."
      )
    } else {
      tags$small(
        class = "text-muted d-block mt-1",
        sprintf("Last run: %s (%.2f s)", res$model_label, res$runtime_sec)
      )
    }
  })
  
  #-------------------------------------------------------------------------------------------------------
  # CALCULATIONS (COLUMN SIZING & ISOCRATIC TABLE) -------------------------------------------------------
  
  rv <- reactiveValues(
    tlc_data = NULL,
    is_hard = NULL,
    silica_mass = NULL,
    Vcol = NULL,
    Vm = NULL,
    sep = NULL,
    fraction_size = NULL,
    less_than_still = NULL
  )
  
  # Load Rf/Xa data into calculations
  observe(
    {
      if (input$elution_mode == "Gradient") {
        fits <- predict_data_coef()
        valid_grad <- !is.null(gradient_df_to_segments(pred_values$gradient))
        phi_s <- if (valid_grad) pred_values$gradient$Solvent_pct[1] else 0
        phi_e <- if (valid_grad) tail(pred_values$gradient$Solvent_pct, 1) else 0
        rf_s <- eval_rf_at_phi(fits, phi_s)
        rf_e <- eval_rf_at_phi(fits, phi_e)
        req(length(rf_s) == length(pred_values$Xa))
        rv$tlc_data <- tibble(
          "Rf" = rf_s,
          "Rf_end" = rf_e,
          "Xa" = pred_values$Xa
        )
      } else if (input$data_entry == "Empirical") {
        req(length(pred_values$emp_Rf) == length(pred_values$Xa))
        rv$tlc_data <- tibble("Rf" = pred_values$emp_Rf, "Xa" = pred_values$Xa)
      } else {
        predicted_rf <- predicted_rf_values()
        req(length(predicted_rf) == length(pred_values$Xa))
        rv$tlc_data <- tibble("Rf" = predicted_rf, "Xa" = pred_values$Xa)
      }
    },
    label = "TLC table"
  )
  
  # Perform chromatographic calculations using unified L_A -> Neff and bandwidth algorithm
  observe({
    req(
      is.data.frame(rv$tlc_data),
      all(c("Rf", "Xa") %in% names(rv$tlc_data)),
      nrow(rv$tlc_data) > 0,
      all(!is.na(rv$tlc_data$Xa))
    )
    
    rv$is_hard <- any(diff(sort(rv$tlc_data$Rf)) < 0.2)
    
    # Recommended silica mass based on separation difficulty
    if (rv$is_hard) {
      rv$silica_mass <- siog_hard(input$crude_mass)
    } else {
      rv$silica_mass <- siog_easy(input$crude_mass)
    }
    
    rv$less_than_still <- FALSE
    # Override if user supplies custom silica mass
    if (!is.na(input$user_silica) && input$user_silica != 0) {
      rv$silica_mass <- input$user_silica
      rv$less_than_still <- if_else(
        rv$is_hard,
        input$user_silica < siog_hard(input$crude_mass),
        input$user_silica < siog_easy(input$crude_mass)
      )
    }
    
    # Component-specific mass loading ratio (L_A) and unified effective plates (Neff)
    rv$tlc_data$L_A <- calc_LA(
      rv$tlc_data$Xa,
      input$crude_mass,
      rv$silica_mass
    )
    rv$tlc_data$efficiency <- calc_Neff(rv$tlc_data$L_A)
    
    # Column volume (Vcol), void volume (Vm), retention volume (Vr), and bandwidth (Vb)
    rv$Vcol <- calc_Vcol(rv$silica_mass, input$column_type)
    rv$Vm <- calc_Vm(rv$silica_mass, input$column_type)
    rv$tlc_data$Vr <- calc_Vr(
      rv$silica_mass,
      rv$tlc_data$Rf,
      input$column_type
    )
    rv$tlc_data$bandsize <- calc_bandsize(
      rv$tlc_data$Vr,
      rv$tlc_data$efficiency
    )
    
    if (!is.na(input$user_fraction_size)) {
      rv$fraction_size <- case_when(
        input$user_fraction_size != 0 ~ input$user_fraction_size,
        .default = rv$Vm / 3
      )
    } else {
      rv$fraction_size <- rv$Vm / 3
    }
    
    peak_start <- pmax(
      0.85 * rv$Vm,
      rv$tlc_data$Vr - rv$tlc_data$bandsize / 2
    )
    peak_end <- rv$tlc_data$Vr + rv$tlc_data$bandsize / 2
    
    rv$sep <- data.frame(
      "Spot" = paste("Spot", seq_len(nrow(rv$tlc_data))),
      "Rf" = round(rv$tlc_data$Rf, 2),
      "Xa" = round(rv$tlc_data$Xa, 2),
      "Load_wt_pct" = round(100 * rv$tlc_data$L_A, 3),
      "Neff" = round(rv$tlc_data$efficiency, 1),
      "Bandwidth_mL" = round(rv$tlc_data$bandsize, 2),
      "Rs" = 2 *
        (rv$tlc_data$Vr - lag(rv$tlc_data$Vr)) /
        (rv$tlc_data$bandsize + lag(rv$tlc_data$bandsize))
    ) %>%
      mutate(
        Separation = case_when(
          is.na(Rs) == TRUE ~ NA,
          Rs > 1.5 ~ "Good",
          Rs > 0.8 ~ "Moderate",
          .default = "Bad"
        ),
        Peak_Start_mL = peak_start,
        Peak_Middle_mL = rv$tlc_data$Vr,
        Peak_End_mL = peak_end,
        Fraction_Start = Peak_Start_mL / rv$fraction_size,
        Fraction_Mid = Peak_Middle_mL / rv$fraction_size,
        Fraction_End = Peak_End_mL / rv$fraction_size,
        Fraction_sep = Fraction_Start - lag(Fraction_End)
      )
  }) %>%
    bindEvent(
      {
        rv$tlc_data
        input$crude_mass
        input$user_silica
        input$user_fraction_size
        input$column_type
      },
      label = "calculations"
    )
  
  # Resolution Data Output
  output$resolution <- renderTable({
    if (identical(input$elution_mode, "Gradient")) {
      res <- grad_sim_result()
      frac_sz <- if (!is.null(rv$fraction_size) && !is.na(rv$fraction_size) && rv$fraction_size > 0) {
        rv$fraction_size
      } else {
        res$fraction_size
      }
      summarize_gradient_peaks(
        res$C, res$x_ml, res$Vcol, frac_sz,
        res$Xa_vec, res$LA_vec, res$Neff_vec,
        res$rf_start, res$rf_end
      )
    } else {
      rv$sep
    }
  })
  
  # Silica and Fraction Data Output
  output$silica_warning <- renderText({
    if (isTRUE(rv$less_than_still)) {
      "Warning: Silica is below recommended amount!"
    }
  })
  output$user_frac <- renderText({
    req(rv$fraction_size)
    round(rv$fraction_size, 2)
  })
  output$rec_frac <- renderText({
    req(rv$Vm)
    round(rv$Vm / 3, 2)
  })
  output$user_sil <- renderText({
    req(rv$silica_mass)
    round(rv$silica_mass, 2)
  })
  output$rec_sil <- renderText({
    rec <- if (isTRUE(rv$is_hard)) {
      siog_hard(input$crude_mass)
    } else {
      siog_easy(input$crude_mass)
    }
    round(rec, 2)
  })
  
  output$chrom_subtitle <- renderText({
    if (identical(input$elution_mode, "Gradient")) {
      res <- tryCatch(grad_sim_result(), error = function(e) NULL)
      if (!is.null(res)) sprintf("— Gradient: %s", res$model_label) else "— Gradient"
    } else {
      "— Isocratic"
    }
  })
  
  #---------------------------------------------------------------------------------------------------------
  # PLOTTING -----------------------------------------------------------------------------------------------
  
  output$tlc <- renderPlot({
    req(is.data.frame(rv$tlc_data), nrow(rv$tlc_data) > 0)
    n_sp <- nrow(rv$tlc_data)
    plot_df <- rv$tlc_data %>%
      mutate(spot_id = factor(seq_len(n_sp)))
    
    if (identical(input$elution_mode, "Gradient") && "Rf_end" %in% names(plot_df)) {
      tlc <- ggplot(plot_df, aes(x = 0, colour = spot_id)) +
        geom_segment(
          aes(xend = 0, y = Rf, yend = Rf_end),
          linewidth = 1,
          alpha = 0.55
        ) +
        geom_point(aes(y = Rf), size = 4.5, shape = 1, stroke = 1.4) +
        geom_point(aes(y = Rf_end), size = 5, shape = 16) +
        labs(x = NULL, y = "Rf", subtitle = "Open: Start %  |  Solid: End %")
    } else {
      tlc <- ggplot(plot_df, aes(x = 0, y = Rf, colour = spot_id)) +
        geom_point(size = 5) +
        labs(x = NULL, y = "Rf")
    }
    
    tlc +
      ylim(0, 1) +
      scale_x_continuous(limits = c(-0.5, 0.5), breaks = NULL, labels = NULL) +
      scale_colour_manual(values = cbbPalette) +
      geom_hline(yintercept = 0) +
      geom_hline(yintercept = 1) +
      theme(
        legend.position = "none",
        panel.grid.minor = element_blank(),
        axis.title.y = element_markdown(),
        plot.subtitle = element_text(size = 11, hjust = 0.5),
        aspect.ratio = 2,
        text = element_text(size = 20)
      )
  })
  
  output$chromatogram <- renderPlotly({
    if (identical(input$elution_mode, "Gradient")) {
      res <- grad_sim_result()
      Vcol <- res$Vcol
      frac_sz <- if (!is.null(rv$fraction_size) && !is.na(rv$fraction_size) && rv$fraction_size > 0) {
        rv$fraction_size
      } else {
        res$fraction_size
      }
      x_max_ml <- max(res$x_ml)
      
      x_scale <- switch(
        input$x_axis_scale,
        ml = 1,
        frac = 1 / frac_sz,
        cv = 1 / Vcol
      )
      x_label <- switch(
        input$x_axis_scale,
        ml = "Eluent (mL)",
        frac = "Fraction number",
        cv = sprintf("Column Volumes (CV)  [1 CV = %.2f mL]", Vcol)
      )
      
      # Top panel: solvent percent over solvent amount (exact vertices via geom_path + geom_ribbon)
      grad_curve_df <- build_grad_curve_df(res$grad_df, Vcol, x_max_ml) %>%
        mutate(x_plot = v_ml * x_scale)
      
      p_grad <- ggplot(grad_curve_df, aes(x = x_plot, y = Solvent_pct)) +
        geom_ribbon(aes(ymin = 0, ymax = Solvent_pct), fill = "#94A3B8", alpha = 0.25) +
        geom_path(color = "#0F172A", linewidth = 0.9) +
        scale_y_continuous(limits = c(0, 105), breaks = c(0, 25, 50, 75, 100)) +
        labs(x = NULL, y = "Solvent %") +
        theme_bw(base_size = 12) +
        theme(panel.grid.minor = element_blank())
      
      # Bottom panel: simulated gradient chromatogram
      n_spots <- ncol(res$C)
      long_df <- as.data.frame(res$C)
      names(long_df) <- paste("Spot", seq_len(n_spots))
      long_df <- long_df %>%
        mutate(x_plot = res$x_ml * x_scale) %>%
        pivot_longer(
          cols = starts_with("Spot "),
          names_to = "spot",
          values_to = "intensity"
        ) %>%
        mutate(spot = factor(spot, levels = paste("Spot", seq_len(n_spots))))
      
      p_chrom <- ggplot(long_df, aes(x = x_plot, y = intensity, colour = spot)) +
        geom_line(linewidth = 0.8) +
        scale_colour_manual(values = cbbPalette) +
        labs(x = x_label, y = "Intensity (AU/mL)", colour = "") +
        theme_bw(base_size = 12) +
        theme(panel.grid.minor = element_blank())
      
      if (length(res$vlines_cv) > 0L) {
        vlines_plot <- res$vlines_cv * Vcol * x_scale
        p_grad <- p_grad +
          geom_vline(xintercept = vlines_plot, linetype = "dashed", color = "#64748B", alpha = 0.7)
        p_chrom <- p_chrom +
          geom_vline(xintercept = vlines_plot, linetype = "dashed", color = "#64748B", alpha = 0.7)
      }
      
      if (identical(input$frac_lines, "y")) {
        frac_x <- seq(0, x_max_ml, by = frac_sz) * x_scale
        p_chrom <- p_chrom +
          geom_vline(
            xintercept = frac_x,
            alpha = 0.45,
            linetype = 3,
            linewidth = 0.5,
            colour = "#009988"
          )
      }
      
      pg <- ggplotly(p_grad, tooltip = c("x", "y"))
      pc <- ggplotly(p_chrom, tooltip = c("x", "y", "colour"))
      x_range <- c(0, x_max_ml * x_scale)
      
      subplot(
        pg,
        pc,
        nrows = 2,
        heights = c(0.24, 0.76),
        shareX = TRUE,
        titleY = TRUE,
        margin = 0.03
      ) %>%
        layout(
          xaxis = list(range = x_range),
          legend = list(orientation = "h", x = 0.5, xanchor = "center", y = 1.08),
          hovermode = "closest"
        )
    } else {
      req(
        is.data.frame(rv$tlc_data),
        all(c("Vr", "Xa", "bandsize", "L_A") %in% names(rv$tlc_data)),
        !is.null(rv$Vcol),
        !is.null(rv$Vm),
        !is.null(rv$fraction_size)
      )
      
      x_max_ml <- max(
        rv$Vm * 10,
        max(rv$tlc_data$Vr + rv$tlc_data$bandsize, na.rm = TRUE) * 1.15
      )
      x_scale <- switch(
        input$x_axis_scale,
        ml = 1,
        frac = 1 / rv$fraction_size,
        cv = 1 / rv$Vcol
      )
      x_label <- switch(
        input$x_axis_scale,
        ml = "Eluent (mL)",
        frac = "Fraction number",
        cv = sprintf("Column Volumes (CV)  [1 CV = %.2f mL]", rv$Vcol)
      )
      
      plot_data <- tidyr::expand_grid(
        x = seq(0, x_max_ml, length.out = 500),
        spot = seq_len(nrow(rv$tlc_data))
      ) %>%
        mutate(
          x_plot = x * x_scale,
          intensity = elution_curve(
            x,
            rv$tlc_data$Vr[spot],
            rv$tlc_data$Xa[spot],
            rv$tlc_data$bandsize[spot],
            rv$tlc_data$L_A[spot]
          ),
          spot = factor(
            paste("Spot", spot),
            levels = paste("Spot", seq_len(nrow(rv$tlc_data)))
          )
        )
      
      p_chrom <- ggplot(plot_data, aes(x = x_plot, y = intensity, colour = spot)) +
        geom_line(linewidth = 0.8) +
        scale_colour_manual(values = cbbPalette) +
        labs(x = x_label, y = "Relative peak intensity", colour = "") +
        theme_bw(base_size = 12) +
        theme(panel.grid.minor = element_blank())
      
      if (identical(input$frac_lines, "y")) {
        p_chrom <- p_chrom +
          geom_vline(
            xintercept = seq(0, x_max_ml, by = rv$fraction_size) * x_scale,
            alpha = 0.5,
            linetype = 3,
            linewidth = 0.5,
            colour = "#009988"
          )
      }
      
      if (identical(input$data_entry, "Predicted")) {
        iso_grad_df <- tibble(
          x_plot = c(0, x_max_ml * x_scale),
          Solvent_pct = rep(input$chosen_solvent_percent, 2)
        )
        p_grad <- ggplot(iso_grad_df, aes(x = x_plot, y = Solvent_pct)) +
          geom_ribbon(aes(ymin = 0, ymax = Solvent_pct), fill = "#94A3B8", alpha = 0.25) +
          geom_path(color = "#0F172A", linewidth = 0.9) +
          scale_y_continuous(limits = c(0, 105), breaks = c(0, 25, 50, 75, 100)) +
          labs(x = NULL, y = "Solvent %") +
          theme_bw(base_size = 12) +
          theme(panel.grid.minor = element_blank())
        
        subplot(
          ggplotly(p_grad, tooltip = c("x", "y")),
          ggplotly(p_chrom, tooltip = c("x", "y", "colour")),
          nrows = 2,
          heights = c(0.24, 0.76),
          shareX = TRUE,
          titleY = TRUE,
          margin = 0.03
        ) %>%
          layout(
            xaxis = list(range = c(0, x_max_ml * x_scale)),
            legend = list(orientation = "h", x = 0.5, xanchor = "center", y = 1.08),
            hovermode = "closest"
          )
      } else {
        ggplotly(p_chrom + theme(text = element_text(size = 14)))
      }
    }
  })
  
  # About section: Benchmark metrics table & chart
  benchmark_df <- tibble(
    Target = c(
      "Peak Center (CV-mid)", "Peak Center (CV-mid)",
      "Bandwidth (Delta-CV)", "Bandwidth (Delta-CV)"
    ),
    Model = c(
      "Fair & Kormos, 2008", "Adjusted Algorithm",
      "Fair & Kormos, 2008", "Adjusted Algorithm"
    ),
    R2 = c(0.700, 0.830, 0.186, 0.725),
    MAE_CV = c(0.568, 0.411, 0.794, 0.438),
    RMSE_CV = c(1.152, 0.868, 1.318, 0.766)
  )
  
  output$about_metrics_table <- renderTable(
    {
      benchmark_df %>%
        rename(
          `R²` = R2,
          `MAE (CV)` = MAE_CV,
          `RMSE (CV)` = RMSE_CV
        )
    },
    rownames = FALSE,
    digits = 3
  )
  
  output$about_benchmark_plot <- renderPlot({
    plot_metrics <- benchmark_df %>%
      pivot_longer(
        cols = c(MAE_CV, RMSE_CV),
        names_to = "Metric",
        values_to = "Error_CV"
      ) %>%
      mutate(
        Metric = recode(
          Metric,
          MAE_CV = "MAE (Column Volumes)",
          RMSE_CV = "RMSE (Column Volumes)"
        ),
        Model = factor(
          Model,
          levels = c("Fair & Kormos, 2008", "Adjusted Algorithm")
        )
      )
    
    ggplot(plot_metrics, aes(x = Target, y = Error_CV, fill = Model)) +
      geom_col(position = position_dodge(width = 0.7), width = 0.6) +
      geom_text(
        aes(label = sprintf("%.2f", Error_CV)),
        position = position_dodge(width = 0.7),
        vjust = -0.4,
        size = 3.8
      ) +
      facet_wrap(~Metric) +
      scale_fill_manual(values = c("#BBBBBB", "#0077BB")) +
      ylim(0, max(plot_metrics$Error_CV) * 1.18) +
      labs(
        x = NULL,
        y = "Prediction Error (CV)",
        fill = NULL
      ) +
      theme_bw(base_size = 13) +
      theme(
        legend.position = "bottom",
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "#F8FAFC")
      )
  })
}

# Call the shinyapp
shinyApp(ui = ui, server = server)