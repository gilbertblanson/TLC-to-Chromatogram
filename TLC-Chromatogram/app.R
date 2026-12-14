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

#--------------------------------------------------------------------------------------------------------------------
## FUNCTIONS ---------------------------------------------------------------------------------------------------------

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

# Regression function for predicted Rfs
perform_regression <- function(data) {
  model <- gsl_nls(
    Rf ~ (a + phi_nought * solvent_percent)^(m),
    data,
    start = list(phi_nought = 0.1, m = 0.5, a = 0.3),
    algorithm = "lm",
    control = list(scale = "levenberg"),
    lower = list(phi_nought = 0, m = 0, a = 0)
  )
  total_sum_squares <- sum((data$Rf - mean(data$Rf))^2)
  r_squared <- if (total_sum_squares == 0) {
    NA_real_
  } else {
    1 - sum(residuals(model)^2) / total_sum_squares
  }
  list(coefficients = coef(model), r_squared = r_squared)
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
      "data_entry",
      "Rf values:",
      c("Empirical", "Predicted"),
      selected = "Empirical"
    ),
    numericInput("crude_mass", "Crude Mass (g)", 0.5, min = 0),
    numericInput("no_spots", "Number of Spots", value = 3, min = 1, step = 1),
    rHandsontableOutput("Xa"),
    conditionalPanel(
      condition = "input.data_entry == 'Empirical'",
      uiOutput("sliders")
    ),
    conditionalPanel(
      condition = "input.data_entry == 'Predicted'",
      sliderInput(
        "chosen_solvent_percent",
        "Strong solvent %",
        0,
        100,
        15,
        animate = animationOptions(interval = 800, loop = TRUE),
        post = "%"
      ),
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
    numericInput("user_fraction_size", "Fraction size (mL):", value = 0, min = 0)
  )
)

ui <- page_navbar(
  title = "Chromatogram Simulator",
  nav_panel(
    "Chromatogram",
    layout_sidebar(
      sidebar = sidebar(accordion_filters, width = 350),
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
            "Chromatogram",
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
            class = "d-flex justify-content-between"
          ),
          plotlyOutput(outputId = "chromatogram"),
          max_height = 500
        ),
        card(
          card_header("TLC"),
          plotOutput(outputId = "tlc"),
          max_height = 500
        ),
        card(
          card_header("Separation details"),
          tableOutput("resolution")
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
          "Benchmarked across 1473 flash chromatography runs from the dataset by by Xu et al. Lower MAE and RMSE indicate higher accuracy."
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
    data = tibble( #placeholder data
      "spot" = factor(c(1, 2, 3, 1, 2, 3, 1, 2, 3), levels = 1:3),
      "solvent_percent" = c(10, 10, 10, 15, 15, 15, 20, 20, 20),
      "Rf" = c(0.54, 0.23, 0.1, 0.64, 0.42, 0.17, 0.7, 0.56, 0.28)
    ),
    Xa = c(0.7, 0.1, 0.2),
    emp_Rf = c(0.54, 0.23, 0.1),
    no_spots = 3
  )
  
  # Update values
  observe(priority = 10, {
    req(input$no_spots)
    req(input$no_spots > 0)
    pred_values$no_spots <- input$no_spots
  })
  
  observe({
    req(input$data)
    pred_values$data <- hot_to_r(input$data)
  })
  
  observe({
    req(input$Xa)
    pred_values$Xa <- as.numeric(unlist(hot_to_r(input$Xa), use.names = FALSE))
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
  
  ## USER TLC DATA INPUT -- ISOCRATIC --------------------------------------------------------------------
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
  
  ## USER TLC DATA INPUT -- RF PREDICTION ----------------------------------------------------------------
  predict_data_coef <- reactive({
    req(input$data_entry == "Predicted")
    validate(
      need(any(is.na(pred_values$data)) == FALSE, "Please populate all cells")
    )
    spot_counts <- table(pred_values$data$spot)
    req(length(spot_counts) > 0, all(spot_counts >= 3))
    pred_values$data %>%
      group_split(spot) %>%
      map(perform_regression)
  }) %>%
    bindCache(input$data_entry, pred_values$data)
  
  predicted_rf_values <- reactive({
    req(input$data_entry == "Predicted")
    fits <- predict_data_coef()
    rf_values <- vapply(
      fits,
      function(fit) {
        coefficients <- fit$coefficients
        (coefficients[["a"]] +
            coefficients[["phi_nought"]] * input$chosen_solvent_percent)^coefficients[[
              "m"
            ]]
      },
      numeric(1)
    )
    pmin(1, pmax(0, rf_values))
  }) %>%
    bindCache(
      input$data_entry,
      predict_data_coef(),
      input$chosen_solvent_percent
    )
  
  # Outputs & editable tables
  output$pred <- renderTable(
    {
      spot_counts <- table(pred_values$data$spot)
      validate(
        need(
          length(spot_counts) > 0 && all(spot_counts >= 3),
          "You need at least 3 Rf values per spot."
        )
      )
      fits <- predict_data_coef()
      tibble(
        Spot = paste("Spot", seq_along(fits)),
        `Predicted Rf` = sprintf("%.2f", predicted_rf_values()),
        `R-squared` = round(vapply(fits, `[[`, numeric(1), "r_squared"), 3)
      )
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
  
  #-------------------------------------------------------------------------------------------------------
  # CALCULATIONS -----------------------------------------------------------------------------------------
  
  rv <- reactiveValues(
    tlc_data = NULL,
    is_hard = NULL,
    silica_mass = NULL,
    Vcol = NULL,
    Vm = NULL,
    plotdata = data.frame("solvent" = rep(0, length = 500)),
    sep = NULL,
    comb_plot = NULL,
    fraction_size = NULL,
    less_than_still = NULL
  )
  
  # Load Rf/Xa data into calculations
  observe(
    {
      if (input$data_entry == "Empirical") {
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
      nrow(rv$tlc_data) > 0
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
  output$resolution <- renderTable(rv$sep)
  
  # Silica and Fraction Data Output
  output$silica_warning <- renderText({
    if (isTRUE(rv$less_than_still)) {
      "Warning: Silica is below recommended amount!"
    }
  })
  output$user_frac <- renderText(round(rv$fraction_size, 2))
  output$rec_frac <- renderText(round(rv$Vm / 3, 2))
  output$user_sil <- renderText(round(rv$silica_mass, 2))
  output$rec_sil <- renderText({
    rec <- if (isTRUE(rv$is_hard)) {
      siog_hard(input$crude_mass)
    } else {
      siog_easy(input$crude_mass)
    }
    round(rec, 2)
  })
  
  #---------------------------------------------------------------------------------------------------------
  # PLOTTING -----------------------------------------------------------------------------------------------
  
  output$tlc <- renderPlot({
    tlc <- ggplot(
      data = rv$tlc_data,
      aes(
        x = rep(0, pred_values$no_spots),
        y = Rf,
        colour = as.factor(1:pred_values$no_spots)
      )
    ) +
      geom_point(size = 5) +
      ylim(0, 1) +
      scale_x_discrete(labels = NULL, breaks = NULL) +
      labs(x = NULL, y = "Rf") +
      theme(
        legend.position = "none",
        panel.grid.minor = element_blank(),
        axis.title.y = element_markdown(),
        aspect.ratio = 2,
        text = element_text(size = 20)
      )
    tlc +
      scale_colour_manual(values = cbbPalette) +
      geom_hline(yintercept = 0) +
      geom_hline(yintercept = 1)
  }) %>%
    bindCache(rv$tlc_data$Rf)
  
  output$chromatogram <- renderPlotly({
    req(
      is.data.frame(rv$tlc_data),
      all(c("Vr", "Xa", "bandsize", "L_A") %in% names(rv$tlc_data))
    )
    
    x_max <- max(
      rv$Vm * 10,
      max(rv$tlc_data$Vr + rv$tlc_data$bandsize, na.rm = TRUE) * 1.15
    )
    
    plot_data <- tidyr::expand_grid(
      x = seq(0, x_max, length.out = 500),
      spot = seq_len(nrow(rv$tlc_data))
    ) %>%
      mutate(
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
    
    comb_plot <- ggplot(plot_data, aes(x = x, y = intensity, colour = spot)) +
      geom_line()
    
    if (input$frac_lines == "y") {
      comb_plot <- comb_plot +
        geom_vline(
          xintercept = seq(0, x_max, by = rv$fraction_size),
          alpha = 0.5,
          linetype = 3,
          linewidth = 0.5,
          colour = "#009988"
        )
    }
    
    comb_plot <- switch(
      input$x_axis_scale,
      ml = comb_plot +
        labs(
          x = "Eluent (mL)",
          y = "Relative peak intensity \n",
          colour = ""
        ),
      frac = comb_plot +
        labs(
          x = "Fraction number",
          y = "Relative peak intensity \n",
          colour = ""
        ) +
        scale_x_continuous(
          labels = scales::label_number(scale = 1 / rv$fraction_size),
          breaks = seq(0, x_max, by = rv$fraction_size * 2)
        ),
      cv = comb_plot +
        labs(
          x = "Column Volume",
          y = "Relative peak intensity \n",
          colour = ""
        ) +
        scale_x_continuous(
          labels = scales::label_number(scale = 1 / rv$Vcol),
          breaks = seq(0, x_max, by = rv$Vcol)
        )
    )
    
    ggplotly(
      comb_plot +
        theme(text = element_text(size = 14)) +
        scale_colour_manual(values = cbbPalette)
    )
  }) %>%
    bindCache(
      rv$tlc_data,
      input$x_axis_scale,
      rv$Vm,
      rv$Vcol,
      rv$fraction_size,
      input$frac_lines
    )
  #About section
  # Benchmark metrics table & chart for About tab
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
