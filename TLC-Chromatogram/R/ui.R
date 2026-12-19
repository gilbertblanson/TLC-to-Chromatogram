# Shiny UI definition

accordion_filters <- accordion(
  accordion_panel(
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
        choices = GRAD_MODEL_CHOICES,
        selected = "m2"
      ),
      span(
        "Gradient program (CV vs. Solvent %)",
        tooltip(
          bs_icon("info-circle"),
          p(
            "Enter non-decreasing CV values and solvent % (0\u2013100). Repeat the same CV on two consecutive rows for an instant step jump. Right-click to add/remove rows."
          )
        )
      ),
      rHandsontableOutput("gradient_table"),
      tags$small(
        id = "grad_runtime_hint",
        class = "text-muted d-block mt-1",
        "Typical runtimes: SDE ~1 s, Markov Walk ~4 s, Event MC ~1\u201311 s (scales with overload)."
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
  header = tags$head(
    tags$style(HTML(
      "
      input[type=number] {
        -moz-appearance: textfield;
      }
      input[type=number]::-webkit-outer-spin-button,
      input[type=number]::-webkit-inner-spin-button {
        -webkit-appearance: none;
        margin: 0;
      }
      "
    ))
  ),
  nav_panel(
    "Chromatogram",
    layout_sidebar(
      sidebar = sidebar(accordion_filters, width = 360),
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
        tags$div(
          "This Shiny app was inspired by the work of J. D. Fair and C. M. Kormos, Journal of Chromatography A, 2008, 1211, 49\u201354.",
          tags$br(),
          "Rf prediction algorithm uses the equation derived by Pavel Jandera and Jaroslav Chur\u00E1\u010Dek",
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
      card(
        card_header("About the Simulator"),
        p(
          "This Shiny app helps bench chemists find the right column conditions by simulating the resulting flash chromatogram as accurately as possible from your TLC data, crude sample mass, and silica mass."
        ),
        p(
          strong("Theoretical Foundation: "),
          "The core workflow builds on the TLC-to-flash chromatography spreadsheet developed by ",
          tags$a(
            "J. D. Fair and C. M. Kormos (J. Chromatogr. A, 2008, 1211, 49\u201354)",
            href = "https://doi.org/10.1016/j.chroma.2008.09.085",
            target = "_blank"
          ),
          ", using Still's recommended silica-to-sample ratios and fraction sizing as baseline defaults. The spot ",
          HTML("R<sub>f</sub>"),
          " interpolation uses the equation derived by Pavel Jandera and Jaroslav Chur\u00E1\u010Dek."
        )
      ),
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
      card(
        card_header("Supports both Manual and Commercial Columns"),
        p(
          "The program supports the simulation of both commercially packed and manually packed columns. You can toggle between the two in ",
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
