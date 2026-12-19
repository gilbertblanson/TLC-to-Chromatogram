# TLC to Chromatogram Simulator - Shiny Entrypoint
# Shiny automatically loads R/*.R (starting with 00_packages.R) before executing app.R.

server <- function(input, output, session) {
  pred_values <- reactiveValues(
    data = DEFAULT_SPOT_DATA,
    Xa = DEFAULT_XA,
    emp_Rf = DEFAULT_EMP_RF,
    no_spots = 3L,
    gradient = DEFAULT_GRADIENT_DF
  )

  # High priority so edits always flush before simulation trigger fires
  observe(priority = 10, {
    req(input$no_spots, is.finite(input$no_spots), input$no_spots >= 1)
    pred_values$no_spots <- as.integer(input$no_spots)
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
    norm_grad <- normalize_gradient_df(hot_to_r(input$gradient_table))
    if (!is.null(norm_grad)) {
      pred_values$gradient <- norm_grad
    }
  })

  observe(label = "val_update", priority = 1, {
    n <- pred_values$no_spots
    req(n)
    spot_levels <- levels(pred_values$data$spot)
    l_max <- if (length(spot_levels) > 0L) {
      max(suppressWarnings(as.integer(spot_levels)), na.rm = TRUE)
    } else {
      0L
    }
    spot_diff <- n - l_max
    if (spot_diff > 0L) {
      levels(pred_values$data$spot) <- as.character(seq_len(n))
      pred_values$emp_Rf <- c(pred_values$emp_Rf, rep(0.2, spot_diff))
      pred_values$Xa <- c(pred_values$Xa, rep(0.5, spot_diff))
    } else if (spot_diff < 0L) {
      df <- pred_values$data
      spot_nums <- suppressWarnings(as.integer(as.character(df$spot)))
      keep <- !is.na(spot_nums) & spot_nums <= n
      df <- df[keep, , drop = FALSE]
      df$spot <- factor(spot_nums[keep], levels = seq_len(n))
      pred_values$data <- df
      pred_values$emp_Rf <- pred_values$emp_Rf[seq_len(n)]
      pred_values$Xa <- pred_values$Xa[seq_len(n)]
    }
  }) |>
    bindEvent(pred_values$no_spots)

  # Single observer handles all dynamic Spot sliders without leaking observers on resize
  observe({
    n <- pred_values$no_spots
    req(n >= 1L)
    vals <- vapply(seq_len(n), function(i) {
      v <- input[[paste0("Spot ", i)]]
      if (is.null(v)) NA_real_ else as.numeric(v)
    }, numeric(1))
    ok <- !is.na(vals)
    if (any(ok)) {
      cur <- isolate(pred_values$emp_Rf)
      if (length(cur) >= n && any(cur[ok] != vals[ok])) {
        cur[ok] <- vals[ok]
        pred_values$emp_Rf <- cur
      }
    }
  })

  output$sliders <- renderUI({
    n <- pred_values$no_spots
    emp_rf <- isolate(pred_values$emp_Rf)
    sliders <- lapply(seq_len(n), function(i) {
      nm <- paste0("Spot ", i)
      sliderInput(nm, nm, min = 0, max = 1, value = emp_rf[i])
    })
    do.call(tagList, sliders)
  }) |>
    bindEvent(pred_values$no_spots)

  #-------------------------------------------------------------------------------------------------------
  # RF PREDICTION & GRADIENT VALIDATION ------------------------------------------------------------------

  gradient_segments <- reactive({
    gradient_df_to_segments(pred_values$gradient)
  })

  predict_data_coef <- reactive({
    df <- pred_values$data
    validate(
      need(!anyNA(df), "Please populate all cells in Spot data.")
    )
    spot_counts <- table(df$spot)
    validate(
      need(
        length(spot_counts) > 0L && all(spot_counts >= 3L),
        "You need at least 3 Rf values per spot."
      )
    )
    lapply(split(df, df$spot), perform_regression)
  }) |>
    bindCache(pred_values$data, cache = "session")

  predicted_rf_values <- reactive({
    req(input$elution_mode == "Isocratic", input$data_entry == "Predicted")
    eval_rf_at_phi(predict_data_coef(), input$chosen_solvent_percent)
  })

  output$pred <- renderTable(
    {
      req(identical(input$elution_mode, "Gradient") || identical(input$data_entry, "Predicted"))
      fits <- predict_data_coef()
      r2 <- round(vapply(fits, `[[`, numeric(1), "r_squared"), 3)
      spot_labels <- paste("Spot", seq_along(fits))

      if (identical(input$elution_mode, "Gradient")) {
        if (!is.null(gradient_segments())) {
          grad_df <- pred_values$gradient
          rf_s <- eval_rf_at_phi(fits, grad_df$Solvent_pct[1L])
          rf_e <- eval_rf_at_phi(fits, grad_df$Solvent_pct[nrow(grad_df)])
          data.frame(
            Spot = spot_labels,
            `Rf Start` = sprintf("%.2f", rf_s),
            `Rf End` = sprintf("%.2f", rf_e),
            `R²` = r2,
            check.names = FALSE
          )
        } else {
          data.frame(Spot = spot_labels, `R²` = r2, check.names = FALSE)
        }
      } else {
        data.frame(
          Spot = spot_labels,
          `Predicted Rf` = sprintf("%.2f", predicted_rf_values()),
          `R²` = r2,
          check.names = FALSE
        )
      }
    },
    rownames = FALSE,
    digits = 3
  )

  # Editable tables
  output$Xa <- renderRHandsontable({
    mat <- matrix(pred_values$Xa, ncol = 1L, dimnames = list(NULL, "Mass Balance"))
    rhandsontable(mat)
  })

  output$data <- renderRHandsontable({
    rhandsontable(pred_values$data)
  })

  # Static DEFAULT_GRADIENT_DF prevents rhandsontable focus loss during cell edits
  output$gradient_table <- renderRHandsontable({
    rhandsontable(
      DEFAULT_GRADIENT_DF,
      colHeaders = c("CV", "Solvent %"),
      rowHeaders = TRUE,
      stretchH = "all",
      contextMenu = TRUE
    ) |>
      hot_col(1, type = "numeric", format = "0.00") |>
      hot_col(2, type = "numeric", format = "0.0")
  })

  #-------------------------------------------------------------------------------------------------------
  # GRADIENT SIMULATION TRIGGER & SOLVER -----------------------------------------------------------------

  grad_input_sig <- reactive({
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
  })

  grad_trigger <- reactiveVal(0L)

  observeEvent(list(input$elution_mode, input$grad_model), {
    if (identical(input$elution_mode, "Gradient")) {
      grad_trigger(grad_trigger() + 1L)
    }
  })

  observeEvent(input$run_grad, {
    if (identical(input$elution_mode, "Gradient")) {
      grad_trigger(grad_trigger() + 1L)
    }
  })

  grad_sim_result <- eventReactive(grad_trigger(), {
    req(grad_trigger() > 0L, identical(input$elution_mode, "Gradient"))

    grad_df <- pred_values$gradient
    segs <- gradient_segments()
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
        length(fits) == length(Xa_vec) && length(Xa_vec) > 0L && !anyNA(Xa_vec),
        "Mass balance (Xa) rows must match the number of spots with no missing values."
      ),
      need(
        !is.na(input$crude_mass) && input$crude_mass > 0,
        "Crude mass must be greater than 0 g to run a gradient simulation."
      )
    )

    rf_start <- eval_rf_at_phi(fits, grad_df$Solvent_pct[1L])
    rf_end <- eval_rf_at_phi(fits, grad_df$Solvent_pct[nrow(grad_df)])

    params <- compute_column_params(
      rf = rf_start,
      Xa = Xa_vec,
      crude_mass = input$crude_mass,
      user_silica = input$user_silica,
      user_fraction_size = input$user_fraction_size,
      column_type = input$column_type
    )
    validate(need(!is.na(params$silica_mass) && params$silica_mass > 0, "Silica mass must be greater than 0 g."))

    q_sat_val <- if (!is.na(input$q_sat) && input$q_sat > 0) input$q_sat else 0.05
    k_eval <- make_k_evaluators(fits, params$ratio)
    sched <- make_schedule(segs, params$Vcol)
    x_ml <- seq(0, max(grad_df$CV) * params$Vcol, length.out = 550L)

    model_id <- input$grad_model
    model_label <- GRAD_MODEL_LABELS[[model_id]]

    t0 <- proc.time()[["elapsed"]]
    C_mat <- withProgress(
      message = paste("Running", model_label, "..."),
      value = if (model_id == "m4") 0 else 0.3,
      {
        switch(
          model_id,
          m2 = sim_m2(
            x_ml, params$Vcol, params$Vm, k_eval, sched,
            Xa_vec, params$Neff_vec, params$LA_vec,
            q_sat = q_sat_val
          ),
          m3 = sim_m3(
            x_ml, params$Vm, k_eval, sched,
            Xa_vec, params$Neff_vec
          ),
          m4 = sim_m4_overloaded(
            x_ml, params$Vcol, params$Vm, k_eval, sched,
            Xa_vec, params$Neff_vec, params$LA_vec,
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
      Vcol = params$Vcol,
      Vm = params$Vm,
      fraction_size = params$fraction_size,
      grad_df = grad_df,
      vlines_cv = get_breakpoint_cvs(grad_df),
      rf_start = rf_start,
      rf_end = rf_end,
      Xa_vec = Xa_vec,
      LA_vec = params$LA_vec,
      Neff_vec = params$Neff_vec,
      model_label = model_label,
      runtime_sec = runtime_sec,
      input_sig = grad_input_sig()
    )
  })

  output$grad_stale_notice <- renderUI({
    req(identical(input$elution_mode, "Gradient"))
    res <- tryCatch(grad_sim_result(), error = function(e) NULL)
    if (is.null(res)) return(NULL)
    if (!identical(grad_input_sig(), res$input_sig)) {
      tags$small(
        class = "text-warning d-block mt-1",
        bs_icon("exclamation-triangle"),
        " Inputs changed \u2014 click Run Gradient Simulation to refresh."
      )
    } else {
      tags$small(
        class = "text-muted d-block mt-1",
        sprintf("Last run: %s (%.2f s)", res$model_label, res$runtime_sec)
      )
    }
  })

  #-------------------------------------------------------------------------------------------------------
  # REACTIVE COLUMN SIZING & ANALYTICAL ISOCRATIC CALCULATIONS -------------------------------------------

  tlc_data <- reactive({
    Xa <- pred_values$Xa
    if (identical(input$elution_mode, "Gradient")) {
      fits <- predict_data_coef()
      valid_grad <- !is.null(gradient_segments())
      grad_df <- pred_values$gradient
      phi_s <- if (valid_grad) grad_df$Solvent_pct[1L] else 0
      phi_e <- if (valid_grad) grad_df$Solvent_pct[nrow(grad_df)] else 0
      rf_s <- eval_rf_at_phi(fits, phi_s)
      rf_e <- eval_rf_at_phi(fits, phi_e)
      req(length(rf_s) == length(Xa))
      data.frame(Rf = rf_s, Rf_end = rf_e, Xa = Xa)
    } else if (identical(input$data_entry, "Empirical")) {
      rf <- pred_values$emp_Rf
      req(length(rf) == length(Xa))
      data.frame(Rf = rf, Xa = Xa)
    } else {
      rf <- predicted_rf_values()
      req(length(rf) == length(Xa))
      data.frame(Rf = rf, Xa = Xa)
    }
  })

  calc_state <- reactive({
    df <- tlc_data()
    req(nrow(df) > 0L, !anyNA(df$Xa))

    params <- compute_column_params(
      rf = df$Rf,
      Xa = df$Xa,
      crude_mass = input$crude_mass,
      user_silica = input$user_silica,
      user_fraction_size = input$user_fraction_size,
      column_type = input$column_type
    )

    df$L_A <- params$LA_vec
    df$efficiency <- params$Neff_vec
    df$Vr <- calc_Vr(params$silica_mass, df$Rf, input$column_type)
    df$bandsize <- calc_bandsize(df$Vr, df$efficiency)

    list(
      tlc_data = df,
      is_hard = params$is_hard,
      rec_silica = params$rec_silica,
      silica_mass = params$silica_mass,
      less_than_still = params$less_than_still,
      Vcol = params$Vcol,
      Vm = params$Vm,
      fraction_size = params$fraction_size,
      sep = summarize_isocratic_peaks(df, params$fraction_size, params$Vm)
    )
  })

  #-------------------------------------------------------------------------------------------------------
  # TABLE & VALUE BOX OUTPUTS ----------------------------------------------------------------------------

  output$resolution <- renderTable({
    if (identical(input$elution_mode, "Gradient")) {
      res <- grad_sim_result()
      cs <- tryCatch(calc_state(), error = function(e) NULL)
      frac_sz <- if (!is.null(cs) && !is.na(cs$fraction_size) && cs$fraction_size > 0) {
        cs$fraction_size
      } else {
        res$fraction_size
      }
      summarize_gradient_peaks(
        res$C, res$x_ml, res$Vcol, frac_sz,
        res$Xa_vec, res$LA_vec, res$Neff_vec,
        res$rf_start, res$rf_end
      )
    } else {
      calc_state()$sep
    }
  })

  output$silica_warning <- renderText({
    if (isTRUE(calc_state()$less_than_still)) {
      "Warning: Silica is below recommended amount!"
    }
  })

  output$user_frac <- renderText({
    round(calc_state()$fraction_size, 2)
  })

  output$rec_frac <- renderText({
    round(calc_state()$Vm / 3, 2)
  })

  output$user_sil <- renderText({
    round(calc_state()$silica_mass, 2)
  })

  output$rec_sil <- renderText({
    round(calc_state()$rec_silica, 2)
  })

  output$chrom_subtitle <- renderText({
    if (identical(input$elution_mode, "Gradient")) {
      res <- tryCatch(grad_sim_result(), error = function(e) NULL)
      if (!is.null(res)) sprintf("\u2014 Gradient: %s", res$model_label) else "\u2014 Gradient"
    } else {
      "\u2014 Isocratic"
    }
  })

  #-------------------------------------------------------------------------------------------------------
  # PLOTTING ---------------------------------------------------------------------------------------------

  output$tlc <- renderPlot({
    df <- tlc_data()
    req(nrow(df) > 0L)
    build_tlc_plot(df, identical(input$elution_mode, "Gradient"))
  })

  output$chromatogram <- renderPlotly({
    if (identical(input$elution_mode, "Gradient")) {
      res <- grad_sim_result()
      cs <- tryCatch(calc_state(), error = function(e) NULL)
      frac_sz <- if (!is.null(cs) && !is.na(cs$fraction_size) && cs$fraction_size > 0) {
        cs$fraction_size
      } else {
        res$fraction_size
      }
      x_max_ml <- max(res$x_ml)
      axis_spec <- get_x_axis_spec(input$x_axis_scale, res$Vcol, frac_sz)
      grad_curve_df <- build_grad_curve_df(res$grad_df, res$Vcol, x_max_ml)
      vlines_plot <- if (length(res$vlines_cv) > 0L) {
        res$vlines_cv * res$Vcol * axis_spec$scale
      } else {
        NULL
      }
      frac_x <- if (identical(input$frac_lines, "y")) {
        seq(0, x_max_ml, by = frac_sz) * axis_spec$scale
      } else {
        NULL
      }

      build_chrom_plotly(
        x_plot = res$x_ml * axis_spec$scale,
        C_mat = res$C,
        x_label = axis_spec$label,
        y_label = "Intensity (AU/mL)",
        x_range = c(0, x_max_ml * axis_spec$scale),
        grad_x = grad_curve_df$v_ml * axis_spec$scale,
        grad_y = grad_curve_df$Solvent_pct,
        vlines_plot = vlines_plot,
        frac_x = frac_x,
        frac_color = "rgba(0, 153, 136, 0.45)"
      )
    } else {
      cs <- calc_state()
      df <- cs$tlc_data
      x_max_ml <- max(cs$Vm * 10, max(df$Vr + df$bandsize, na.rm = TRUE) * 1.15)
      axis_spec <- get_x_axis_spec(input$x_axis_scale, cs$Vcol, cs$fraction_size)
      x_ml <- seq(0, x_max_ml, length.out = 500L)
      n_spots <- nrow(df)
      C_mat <- matrix(0, nrow = 500L, ncol = n_spots)
      for (j in seq_len(n_spots)) {
        C_mat[, j] <- elution_curve(x_ml, df$Vr[j], df$Xa[j], df$bandsize[j], df$L_A[j])
      }
      frac_x <- if (identical(input$frac_lines, "y")) {
        seq(0, x_max_ml, by = cs$fraction_size) * axis_spec$scale
      } else {
        NULL
      }
      is_pred <- identical(input$data_entry, "Predicted")
      x_max_plot <- x_max_ml * axis_spec$scale

      build_chrom_plotly(
        x_plot = x_ml * axis_spec$scale,
        C_mat = C_mat,
        x_label = axis_spec$label,
        y_label = "Relative peak intensity",
        x_range = c(0, x_max_plot),
        grad_x = if (is_pred) c(0, x_max_plot) else NULL,
        grad_y = if (is_pred) rep(input$chosen_solvent_percent, 2L) else NULL,
        frac_x = frac_x,
        frac_color = "rgba(0, 153, 136, 0.5)"
      )
    }
  })

  output$about_metrics_table <- renderTable(
    BENCHMARK_TABLE_DF,
    rownames = FALSE,
    digits = 3
  )

  output$about_benchmark_plot <- renderPlot({
    build_about_benchmark_plot()
  })
}

shinyApp(ui = ui, server = server)
