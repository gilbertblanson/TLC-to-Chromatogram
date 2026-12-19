# Gradient schedule parsing and optimized stochastic simulation engines (M2, M3, M4)

# Coerce raw table (e.g. from rhandsontable) into a numeric (CV, Solvent_pct) data.frame
normalize_gradient_df <- function(grad_df) {
  if (!is.data.frame(grad_df) || ncol(grad_df) < 2L) return(NULL)
  data.frame(
    CV = suppressWarnings(as.numeric(grad_df[[1L]])),
    Solvent_pct = suppressWarnings(as.numeric(grad_df[[2L]])),
    stringsAsFactors = FALSE
  )
}

# Shared histogram bin edges matching cell-centered x_grid
make_bin_edges <- function(x_grid) {
  n <- length(x_grid)
  dx <- x_grid[2L] - x_grid[1L]
  c(
    x_grid[1L] - 0.5 * dx,
    0.5 * (x_grid[-1L] + x_grid[-n]),
    x_grid[n] + 0.5 * dx
  )
}

# Fast count binning equivalent to hist(ve, breaks = edges, plot = FALSE)$counts
bin_elution_counts <- function(ve, edges, n_bins) {
  ve <- ve[!is.na(ve) & ve >= edges[1L] & ve <= edges[n_bins + 1L]]
  if (length(ve) == 0L) return(integer(n_bins))
  tabulate(
    findInterval(ve, edges, rightmost.closed = TRUE, left.open = TRUE),
    nbins = n_bins
  )
}

# Retention-factor evaluators pre-extracting fitted parameters into flat numeric vectors.
# Provides $spot(phi, j) and $indexed(phi, sp) to avoid allocating unused matrix columns.
make_k_evaluators <- function(fits, ratio) {
  n_spots <- length(fits)
  a_vec <- vapply(fits, function(f) f$coefficients[["a"]], numeric(1), USE.NAMES = FALSE)
  phi0_vec <- vapply(fits, function(f) f$coefficients[["phi_nought"]], numeric(1), USE.NAMES = FALSE)
  m_vec <- vapply(fits, function(f) f$coefficients[["m"]], numeric(1), USE.NAMES = FALSE)

  eval_spot <- function(phi_pct, j) {
    rf <- a_vec[j] + phi0_vec[j] * phi_pct
    rf[rf < 1e-12] <- 1e-12
    rf <- rf^m_vec[j]
    rf[rf < 1e-4] <- 1e-4
    rf[rf > 1] <- 1
    ratio * ((1 - rf) / rf)
  }

  eval_indexed <- function(phi_pct, sp) {
    rf <- a_vec[sp] + phi0_vec[sp] * phi_pct
    rf[rf < 1e-12] <- 1e-12
    rf <- rf^m_vec[sp]
    rf[rf < 1e-4] <- 1e-4
    rf[rf > 1] <- 1
    ratio * ((1 - rf) / rf)
  }

  eval_matrix <- function(phi_pct) {
    n_phi <- length(phi_pct)
    if (n_phi == 0L || n_spots == 0L) {
      return(matrix(numeric(0), nrow = n_phi, ncol = n_spots))
    }
    mat <- matrix(0, nrow = n_phi, ncol = n_spots)
    for (j in seq_len(n_spots)) {
      mat[, j] <- eval_spot(phi_pct, j)
    }
    mat
  }

  list(spot = eval_spot, indexed = eval_indexed, matrix = eval_matrix)
}

# Backward-compatible matrix-returning retention factor evaluator
make_k_col_fn <- function(fits, ratio) {
  make_k_evaluators(fits, ratio)$matrix
}

# Adapt either a make_k_evaluators() list or a legacy matrix-returning function
as_k_evaluator <- function(k_fn) {
  if (is.list(k_fn) && is.function(k_fn$spot) && is.function(k_fn$indexed)) {
    return(k_fn)
  }
  list(
    spot = function(phi_pct, j) k_fn(phi_pct)[, j],
    indexed = function(phi_pct, sp) k_fn(phi_pct)[cbind(seq_along(sp), sp)],
    matrix = k_fn
  )
}

# Convert editable (CV, Solvent_pct) table into segments_cv for make_schedule()
# Repeating the same CV on two consecutive rows produces an instantaneous step jump.
gradient_df_to_segments <- function(grad_df) {
  df <- normalize_gradient_df(grad_df)
  if (is.null(df)) return(NULL)
  cv <- df$CV
  sol <- df$Solvent_pct
  n <- length(cv)
  if (n < 2L || anyNA(cv) || anyNA(sol)) return(NULL)
  if (any(cv < 0) || any(sol < 0) || any(sol > 100)) return(NULL)
  if (any(diff(cv) < 0) || max(cv) <= 0) return(NULL)

  segs <- vector("list", n + 1L)
  k <- 0L
  if (cv[1L] > 0) {
    k <- k + 1L
    segs[[k]] <- c(0, cv[1L], sol[1L], sol[1L])
  }
  for (i in seq_len(n - 1L)) {
    if (cv[i + 1L] > cv[i]) {
      k <- k + 1L
      segs[[k]] <- c(cv[i], cv[i + 1L], sol[i], sol[i + 1L])
    }
  }
  k <- k + 1L
  segs[[k]] <- c(cv[n], Inf, sol[n], sol[n])
  segs[seq_len(k)]
}

get_breakpoint_cvs <- function(grad_df) {
  cv_vals <- suppressWarnings(as.numeric(grad_df[[1L]]))
  cv_vals <- cv_vals[!is.na(cv_vals)]
  if (length(cv_vals) == 0L) return(numeric(0))
  cv_max <- max(cv_vals)
  brks <- unique(cv_vals)
  brks[brks > 0 & brks < cv_max]
}

build_grad_curve_df <- function(grad_df, Vcol, x_max_ml) {
  cv <- suppressWarnings(as.numeric(grad_df[[1L]]))
  sol <- suppressWarnings(as.numeric(grad_df[[2L]]))
  v_ml <- cv * Vcol
  n <- length(v_ml)

  if (v_ml[1L] > 0) {
    cv <- c(0, cv)
    sol <- c(sol[1L], sol)
    v_ml <- c(0, v_ml)
    n <- n + 1L
  }
  if (v_ml[n] < x_max_ml) {
    cv <- c(cv, x_max_ml / Vcol)
    sol <- c(sol, sol[n])
    v_ml <- c(v_ml, x_max_ml)
  }
  data.frame(CV = cv, Solvent_pct = sol, v_ml = v_ml)
}

# Build vectorized piecewise-linear gradient schedule using C-level findInterval()
make_schedule <- function(segments_cv, Vcol) {
  n_seg <- length(segments_cv)
  vs <- vapply(segments_cv, `[[`, numeric(1), 1L) * Vcol
  ve <- vapply(segments_cv, `[[`, numeric(1), 2L) * Vcol
  ps <- vapply(segments_cv, `[[`, numeric(1), 3L)
  pe <- vapply(segments_cv, `[[`, numeric(1), 4L)

  is_const <- is.infinite(ve) | abs(ps - pe) < 1e-9
  slope <- numeric(n_seg)
  lin_seg <- !is_const
  if (any(lin_seg)) {
    slope[lin_seg] <- (pe[lin_seg] - ps[lin_seg]) / (ve[lin_seg] - vs[lin_seg])
  }

  step_vols <- if (n_seg > 1L) {
    step_idx <- which(abs(pe[-n_seg] - ps[-1L]) > 1e-9)
    if (length(step_idx) > 0L) vs[step_idx + 1L] else numeric(0)
  } else {
    numeric(0)
  }

  is_all_const_one <- (n_seg == 1L && is_const[1L])
  is_contiguous <- (n_seg >= 1L && vs[1L] <= 0 &&
    (n_seg == 1L || all(abs(ve[-n_seg] - vs[-1L]) <= 1e-12)) &&
    is.infinite(ve[n_seg]))
  has_linear <- any(lin_seg)
  p_fallback <- pe[n_seg]
  max_vs <- vs[n_seg]

  phi_in <- if (is_all_const_one) {
    p0 <- ps[1L]
    function(V_eff) rep.int(p0, length(V_eff))
  } else if (is_contiguous) {
    function(V_eff) {
      if (length(V_eff) == 0L) return(numeric(0))
      if (has_linear) {
        V_c <- V_eff
        V_c[V_c > max_vs] <- max_vs
        idx <- findInterval(V_c, vs)
        if (any(idx == 0L)) idx[idx == 0L] <- n_seg
        ps[idx] + (V_c - vs[idx]) * slope[idx]
      } else {
        idx <- findInterval(V_eff, vs)
        if (any(idx == 0L)) idx[idx == 0L] <- n_seg
        ps[idx]
      }
    }
  } else {
    function(V_eff) {
      out <- rep.int(p_fallback, length(V_eff))
      for (i in seq_len(n_seg)) {
        idx <- which(V_eff >= vs[i] & V_eff < ve[i])
        if (length(idx) > 0L) {
          out[idx] <- if (is_const[i]) {
            ps[i]
          } else {
            ps[i] + (V_eff[idx] - vs[i]) * slope[i]
          }
        }
      }
      out
    }
  }

  list(phi_in = phi_in, step_vols = step_vols)
}

# Exponential sojourn draw truncated at max_win and any upcoming step shock
draw_sojourn <- function(v_cur, z_cur, sp_sub, sched, k_eval, n_j_vec, Vm,
                         max_win, eps_phi = 0.0) {
  n_sub <- length(sp_sub)
  v_eff <- v_cur - z_cur * Vm + eps_phi
  v_eff[v_eff < 0] <- 0
  phi_loc <- sched$phi_in(v_eff)
  kj <- k_eval$indexed(phi_loc, sp_sub)
  kj[kj < 1e-4] <- 1e-4
  kd_loc <- n_j_vec[sp_sub] / (Vm * kj)
  dv_stat <- rexp(n_sub, rate = kd_loc)

  cap <- rep.int(max_win, n_sub)
  step_vols <- sched$step_vols
  if (length(step_vols) > 0L) {
    for (Vs in step_vols) {
      dv_shock <- (Vs + z_cur * Vm) - v_cur
      ahead <- which(dv_shock > 1e-6 & dv_shock < cap)
      if (length(ahead) > 0L) cap[ahead] <- dv_shock[ahead]
    }
  }
  trunc <- dv_stat > cap
  dv_step <- dv_stat
  dv_step[trunc] <- cap[trunc]
  list(v_next = v_cur + dv_step, trunc = trunc)
}

# M2: Coarse Volume SDE (compacted active vectors + direct count binning)
sim_m2 <- function(x_grid, Vcol, Vm, k_fn, sched, Xa_vec, Neff_vec, LA_vec,
                   n_particles = 30000L, n_steps = 280L, q_sat = 0.05, seed = 42L) {
  set.seed(seed)
  k_eval <- as_k_evaluator(k_fn)
  n_spots <- length(Xa_vec)
  n_bins <- length(x_grid)
  V_max <- max(x_grid) * 1.05
  dV <- V_max / n_steps
  inv_Vm <- 1 / Vm
  M_bins <- 64L
  dx <- x_grid[2L] - x_grid[1L]
  edges <- make_bin_edges(x_grid)
  counts <- matrix(0L, nrow = n_bins, ncol = n_spots)

  step_vols <- sched$step_vols
  n_sv <- length(step_vols)
  v_after_steps <- if (n_sv > 0L) {
    phi_after <- sched$phi_in(step_vols + 1e-5)
    va <- matrix(0, nrow = n_sv, ncol = n_spots)
    for (j in seq_len(n_spots)) {
      va[, j] <- inv_Vm / (1 + k_eval$spot(phi_after, j))
    }
    va
  } else {
    NULL
  }

  occ_scale <- (LA_vec / q_sat) * (M_bins / n_particles)
  dV_over_Neff <- dV / Neff_vec

  z_list <- replicate(n_spots, numeric(n_particles), simplify = FALSE)
  n_active <- rep.int(n_particles, n_spots)
  k_spot_list <- vector("list", n_spots)
  bins_list <- vector("list", n_spots)

  V <- 0
  while (V < V_max && sum(n_active) > 0L) {
    V_next <- V + dV
    occ_num <- numeric(M_bins)

    for (j in seq_len(n_spots)) {
      if (n_active[j] == 0L) next
      zj <- z_list[[j]]
      v_eff_loc <- V - zj * Vm
      v_eff_loc[v_eff_loc < 0] <- 0
      kj <- k_eval$spot(sched$phi_in(v_eff_loc), j)
      bins <- as.integer(zj * M_bins) + 1L
      bins[bins > M_bins] <- M_bins
      k_spot_list[[j]] <- kj
      bins_list[[j]] <- bins
      occ_num <- occ_num + (occ_scale[j] * mean(kj)) * tabulate(bins, nbins = M_bins)
    }
    theta_grid <- occ_num / (1 + occ_num)

    for (j in seq_len(n_spots)) {
      n_act <- n_active[j]
      if (n_act == 0L) next
      zj <- z_list[[j]]
      kj <- k_spot_list[[j]]
      theta_p <- theta_grid[bins_list[[j]]]

      v_raw <- inv_Vm / (1 + kj * (1 - theta_p))
      v_mean <- inv_Vm / (1 + kj)
      v_eff <- v_raw * (mean(v_mean) / mean(v_raw))

      # Algebraically simplified from sqrt(2 * D_stoch * dV) where 2*D_stoch = v_mean / Neff
      z_new <- zj + v_eff * dV + sqrt(v_mean * dV_over_Neff[j]) * rnorm(n_act)

      if (n_sv > 0L) {
        for (s_i in seq_len(n_sv)) {
          Vs <- step_vols[s_i]
          if (Vs <= V_next) {
            denom <- 1 - v_eff * Vm
            denom[denom < 1e-6] <- 1e-6
            V_cross <- (Vs + Vm * (zj - v_eff * V)) / denom
            V_lo <- if (V > Vs) V else Vs
            hit <- which(V_cross > V_lo & V_cross < V_next)
            if (length(hit) > 0L) {
              z_new[hit] <- z_new[hit] +
                (v_after_steps[s_i, j] - v_eff[hit]) * (V_next - V_cross[hit])
            }
          }
        }
      }

      exited <- z_new >= 1.0
      if (any(exited)) {
        dz <- z_new[exited] - zj[exited]
        dz[dz < 1e-12] <- 1e-12
        ve <- V + ((1.0 - zj[exited]) / dz) * dV
        counts[, j] <- counts[, j] + bin_elution_counts(ve, edges, n_bins)
        z_keep <- z_new[!exited]
        z_keep[z_keep < 0] <- 0
        z_list[[j]] <- z_keep
        n_active[j] <- length(z_keep)
      } else {
        z_new[z_new < 0] <- 0
        z_list[[j]] <- z_new
      }
    }
    V <- V_next
  }

  C <- matrix(0, nrow = n_bins, ncol = n_spots)
  inv_norm <- 1 / (n_particles * dx)
  for (j in seq_len(n_spots)) {
    C[, j] <- Xa_vec[j] * (counts[, j] * inv_norm)
  }
  C
}

# M3: Two-State Markov Walk (hoisted invariants, no ifelse(), compacted active vectors)
sim_m3 <- function(x_grid, Vm, k_fn, sched, Xa_vec, Neff_vec,
                   n_particles = 25000L, n_steps = 1200L, seed = 42L) {
  set.seed(seed)
  k_eval <- as_k_evaluator(k_fn)
  n_spots <- length(Xa_vec)
  n_bins <- length(x_grid)
  V_max <- max(x_grid) * 1.05
  dV <- V_max / n_steps
  dV_over_Vm <- dV / Vm
  dx <- x_grid[2L] - x_grid[1L]
  edges <- make_bin_edges(x_grid)
  inv_norm <- 1 / (n_particles * dx)
  C <- matrix(0, nrow = n_bins, ncol = n_spots)

  for (j in seq_len(n_spots)) {
    neff_j <- Neff_vec[j]
    inv_neff <- 1 / neff_j
    n_j <- max(25, 2 * neff_j)
    two_over_nj <- 2 / n_j
    ka_dV <- (n_j / Vm) * dV

    k0 <- max(k_eval$spot(sched$phi_in(0), j), 1e-4)
    z <- numeric(n_particles)
    mobile <- runif(n_particles) < (1 / (1 + k0))
    counts_j <- integer(n_bins)
    V <- 0

    while (V < V_max && length(z) > 0L) {
      n_act <- length(z)
      v_eff_loc <- V - z * Vm
      v_eff_loc[v_eff_loc < 0] <- 0
      kj <- k_eval$spot(sched$phi_in(v_eff_loc), j)
      kj[kj < 1e-4] <- 1e-4

      inv_1pk <- 1 / (1 + kj)
      pi_mob <- inv_1pk
      pi_ads <- kj * inv_1pk
      e_term <- 1 - exp(-ka_dV * ((1 + kj) / kj))

      u <- runif(n_act)
      mob_new <- u < (pi_mob * e_term)
      if (any(mobile)) {
        mob_new[mobile] <- u[mobile] >= (pi_ads[mobile] * e_term[mobile])
      }

      # Equivalent to sqrt(var_disp) / (Vr_loc * sqrt(Vm)) * sqrt(dV / pmax(pi_mob, 1e-6))
      ratio_k <- kj * inv_1pk
      inv_Nd <- inv_neff - two_over_nj * ratio_k * ratio_k
      inv_Nd[inv_Nd < 0] <- 0
      pi_safe <- pi_mob
      pi_safe[pi_safe < 1e-6] <- 1e-6
      sig_mob <- sqrt(inv_Nd * dV_over_Vm / pi_safe)

      m_sum <- mobile + mob_new
      z_new <- z + (0.5 * m_sum) * dV_over_Vm + SQRT_MOB_STATES[m_sum + 1L] * sig_mob * rnorm(n_act)

      exited <- z_new >= 1.0
      if (any(exited)) {
        dz <- z_new[exited] - z[exited]
        dz[dz < 1e-12] <- 1e-12
        ve <- V + ((1.0 - z[exited]) / dz) * dV
        counts_j <- counts_j + bin_elution_counts(ve, edges, n_bins)
        keep <- !exited
        z_keep <- z_new[keep]
        z_keep[z_keep < 0] <- 0
        z <- z_keep
        mobile <- mob_new[keep]
      } else {
        z_new[z_new < 0] <- 0
        z <- z_new
        mobile <- mob_new
      }
      V <- V + dV
    }
    C[, j] <- Xa_vec[j] * (counts_j * inv_norm)
  }
  C
}

# M4 (Overloaded): Coupled Global-Clock Discrete-Site Lattice Event MC
# Optimized with compacted active index, incremental due/mobile queues, and vectorized cell ranking.
sim_m4_overloaded <- function(x_grid, Vcol, Vm, k_fn, sched, Xa_vec, Neff_vec, LA_vec,
                              M_cells = 64L, S_cell = 200L, q_sat = 0.05,
                              dV_sync_cv = 0.002, max_win_frac = 0.05,
                              n_reps = 3L, use_linear_N0 = TRUE,
                              axial_disp = FALSE, seed = 42L,
                              progress_cb = NULL) {
  set.seed(seed)
  k_eval <- as_k_evaluator(k_fn)
  n_spots <- length(Xa_vec)
  n_bins <- length(x_grid)
  N_sites <- M_cells * S_cell
  dx <- x_grid[2L] - x_grid[1L]
  edges <- make_bin_edges(x_grid)
  inv_Vm <- 1 / Vm
  V_max <- max(x_grid) * 1.05
  dV_sync <- dV_sync_cv * Vcol
  max_win <- max_win_frac * Vm

  # Use baseline N0 = 100 when use_linear_N0 = TRUE so empirical plate-loss
  # isn't double-counted on top of mechanistic Langmuir site blocking.
  Neff_sim <- if (use_linear_N0) rep(100, n_spots) else Neff_vec
  inv_Neff_sim <- 1 / Neff_sim
  n_j_vec <- pmax(25, 2 * Neff_sim)
  two_over_nj <- 2 / n_j_vec
  ka_vec <- n_j_vec / Vm
  n_mol_vec <- as.integer(round((LA_vec / q_sat) * N_sites))
  N_tot <- sum(n_mol_vec)

  counts_tot <- matrix(0L, nrow = n_bins, ncol = n_spots)
  if (N_tot <= 0L) return(matrix(0, nrow = n_bins, ncol = n_spots))

  sp_offsets <- c(0L, cumsum(n_mol_vec))
  sp_template <- rep(seq_len(n_spots), times = n_mol_vec)
  ka_all <- ka_vec[sp_template]

  for (rep_i in seq_len(n_reps)) {
    sp <- sp_template
    z <- numeric(N_tot)
    cell <- rep.int(1L, N_tot)
    state <- integer(N_tot)         # 0L = mobile, 1L = adsorbed
    active <- rep.int(TRUE, N_tot)
    act_idx <- seq_len(N_tot)
    is_trunc <- logical(N_tot)
    v_pos <- numeric(N_tot)
    v_ev <- rexp(N_tot, rate = ka_all)
    v_elute <- rep(NA_real_, N_tot)
    n_occ <- integer(M_cells)       # discrete occupied sites per cell (0..S_cell)

    V <- 0
    while (V < V_max && length(act_idx) > 0L) {
      V_hi <- min(V + dV_sync, V_max)

      # Step A: Process scheduled desorptions & shock/window sojourn redraws
      is_ads <- state[act_idx] == 1L
      ads_idx <- act_idx[is_ads]
      due <- ads_idx[v_ev[ads_idx] <= V_hi]
      had_des <- FALSE
      while (length(due) > 0L) {
        tr <- is_trunc[due]
        idx_des <- due[!tr]
        idx_redo <- due[tr]

        if (length(idx_des) > 0L) {
          had_des <- TRUE
          n_occ <- n_occ - tabulate(cell[idx_des], nbins = M_cells)
          state[idx_des] <- 0L
          is_trunc[idx_des] <- FALSE
          v_pos[idx_des] <- v_ev[idx_des]
          v_ev[idx_des] <- v_pos[idx_des] + rexp(length(idx_des), rate = ka_all[idx_des])
        }
        if (length(idx_redo) > 0L) {
          draw <- draw_sojourn(
            v_ev[idx_redo], z[idx_redo], sp[idx_redo],
            sched, k_eval, n_j_vec, Vm, max_win, eps_phi = 1e-7
          )
          v_pos[idx_redo] <- v_ev[idx_redo]
          v_ev[idx_redo] <- draw$v_next
          is_trunc[idx_redo] <- draw$trunc
          due <- idx_redo[draw$v_next <= V_hi]
        } else {
          due <- integer(0L)
        }
      }

      # Step B + C: Propagate mobile molecules & resolve discrete site-blocking
      mob_cand <- if (had_des) act_idx[state[act_idx] == 0L] else act_idx[!is_ads]
      mob_idx <- mob_cand[v_pos[mob_cand] < V_hi]
      while (length(mob_idx) > 0L) {
        v_end <- v_ev[mob_idx]
        over_hi <- v_end > V_hi
        if (any(over_hi)) v_end[over_hi] <- V_hi
        dv_mob <- v_end - v_pos[mob_idx]
        z_new <- z[mob_idx] + dv_mob * inv_Vm

        if (axial_disp) {
          sp_m <- sp[mob_idx]
          v_eff_m <- v_pos[mob_idx] - z[mob_idx] * Vm
          v_eff_m[v_eff_m < 0] <- 0
          k_m <- k_eval$indexed(sched$phi_in(v_eff_m), sp_m)
          k_m[k_m < 0] <- 0
          ratio_m <- k_m / (1 + k_m)
          inv_Nd <- inv_Neff_sim[sp_m] - two_over_nj[sp_m] * ratio_m * ratio_m
          inv_Nd[inv_Nd < 0] <- 0
          z_new <- z_new + sqrt(inv_Nd * dv_mob * inv_Vm) * rnorm(length(mob_idx))
          z_new[z_new < 0] <- 0
        }

        exited <- z_new >= 1.0
        if (any(exited)) {
          idx_ex <- mob_idx[exited]
          dz <- z_new[exited] - z[idx_ex]
          dz[dz < 1e-12] <- 1e-12
          v_elute[idx_ex] <- v_pos[idx_ex] + ((1.0 - z[idx_ex]) / dz) * dv_mob[exited]
          active[idx_ex] <- FALSE
          act_idx <- act_idx[active[act_idx]]
        }

        next_mob <- integer(0L)
        stay <- !exited
        if (any(stay)) {
          idx_st <- mob_idx[stay]
          z_st <- z_new[stay]
          v_end_st <- v_end[stay]
          z[idx_st] <- z_st
          v_pos[idx_st] <- v_end_st
          c_st <- as.integer(z_st * M_cells) + 1L
          c_st[c_st < 1L] <- 1L
          c_st[c_st > M_cells] <- M_cells
          cell[idx_st] <- c_st

          cand <- idx_st[v_ev[idx_st] <= V_hi]
          if (length(cand) > 0L) {
            c_ids <- cell[cand]
            cnt <- tabulate(c_ids, nbins = M_cells)
            if (all(n_occ + cnt <= S_cell)) {
              idx_acc <- cand
              idx_rej <- integer(0L)
            } else {
              # Single radix sort by (cell, v_ev) + C-level sequence() instead of ave()
              ord_c <- order(c_ids, v_ev[cand], method = "radix")
              cand <- cand[ord_c]
              c_sorted <- c_ids[ord_c]
              n_c <- length(c_sorted)
              starts <- c(1L, which(c_sorted[-1L] != c_sorted[-n_c]) + 1L)
              lens <- diff(c(starts, n_c + 1L))
              vac_c <- S_cell - n_occ[c_sorted]
              vac_c[vac_c < 0L] <- 0L
              acc_flag <- sequence(lens) <= vac_c
              idx_acc <- cand[acc_flag]
              idx_rej <- cand[!acc_flag]
            }

            if (length(idx_acc) > 0L) {
              n_occ <- n_occ + tabulate(cell[idx_acc], nbins = M_cells)
              state[idx_acc] <- 1L
              draw <- draw_sojourn(
                v_pos[idx_acc], z[idx_acc], sp[idx_acc],
                sched, k_eval, n_j_vec, Vm, max_win, eps_phi = 0.0
              )
              v_ev[idx_acc] <- draw$v_next
              is_trunc[idx_acc] <- draw$trunc
            }
            if (length(idx_rej) > 0L) {
              # Site occupied -> blocked molecule stays mobile & draws next flight
              v_ev[idx_rej] <- v_pos[idx_rej] + rexp(length(idx_rej), rate = ka_all[idx_rej])
              next_mob <- idx_rej[v_pos[idx_rej] < V_hi]
            }
          }
        }
        mob_idx <- next_mob
      }

      V <- V_hi
    }

    for (j in seq_len(n_spots)) {
      n_m <- n_mol_vec[j]
      if (n_m == 0L) next
      slice <- (sp_offsets[j] + 1L):sp_offsets[j + 1L]
      counts_tot[, j] <- counts_tot[, j] + bin_elution_counts(v_elute[slice], edges, n_bins)
    }

    if (!is.null(progress_cb)) progress_cb(rep_i / n_reps)
  }

  C <- matrix(0, nrow = n_bins, ncol = n_spots)
  for (j in seq_len(n_spots)) {
    if (n_mol_vec[j] > 0L) {
      C[, j] <- Xa_vec[j] * (counts_tot[, j] / (n_reps * n_mol_vec[j] * dx))
    }
  }
  C
}
