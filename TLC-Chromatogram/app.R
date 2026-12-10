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
cbbPalette <- c( '#EE7733', '#0077BB', '#33BBEE', '#EE3377', '#CC3311', '#009988', '#BBBBBB')
theme_set(theme_bw())

#--------------------------------------------------------------------------------------------------------------------
##FUNCTIONS----------------------------------------------------------------------------------------------------------
#Easy: when deltaRf >= 0.2; Hard: when deltaRf < 0.2
#Efficiency, N
N_easy <- function(mass_loading){
  return(33.64 * mass_loading ^ (-0.44) )
}
N_hard <- function(mass_loading){
  return(51.7 * mass_loading ^ (-0.44) )
}
# Total silica mass (SiO_g)
siog_easy <- function(crude_mass){
  return(59.8 * crude_mass)
}
siog_hard <- function(crude_mass){
  return(151.2 * crude_mass + 0.5)
}

# Column void volume (Vm)
calc_Vm <- function(SiOg){
  return(1.81*SiOg+0.31)
}
# Retention volume (Vr)
calc_Vr <- function(Vm, rf) {
  return(Vm * (1 + (0.8526*(1 - rf) / rf) + 0.9442))
}
# bandsize (Vb)
calc_bandsize <- function(Vr, efficiency){
  Vb <- 4 * Vr/sqrt(efficiency)
  return(Vb)
}
#Elution curve calculation (y)
elution_curve <- function(x, Vr, Xa, bandsize) {
  Xa * exp( -(x - Vr)^2 / (bandsize/2.8)^2 )
}
#regression function for predicted Rfs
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
#UI------------------------------------------------------------------------------------------------------
accordion_filters <- accordion(
  accordion_panel(
    tags$head( tags$style(HTML(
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
    )) ),
    title = "Data Entry", 
    icon = bs_icon("menu-app"),
    selectInput("data_entry", "Rf values:", c("Empirical", "Predicted"), selected = "Empirical" ),
    numericInput("crude_mass", "Crude Mass (g)", 0.5, min = 0),
    #uiOutput("no_spots_ui"),
    numericInput("no_spots", "Number of Spots", value = 3, min = 1, step = 1),
    rHandsontableOutput("Xa"),
    conditionalPanel(
      condition = "input.data_entry == 'Empirical'",
      uiOutput("sliders")
    ),
    conditionalPanel(
      condition = "input.data_entry == 'Predicted'",
      sliderInput("chosen_solvent_percent", "Strong solvent %", 0, 100, 15, animate = animationOptions(interval = 800, loop = TRUE), post="%"),
      span("Spot data", tooltip(bs_icon("info-circle"),
                                p("Input at least 3 Rf values for each spot. You can add/remove datapoints by right clicking and navigating the pop-up menu.")
      ) 
      ),
      rHandsontableOutput("data"),
      tableOutput("pred")
    )
  ),
  accordion_panel(
    title = "Optional Settings",
    icon = bs_icon("sliders"),
    card("Column size and fraction size is automatically calculated based off Still's recommendations. If you wish to set your own column size or fraction size, you can do so here. Otherwise, set to 0."),
    numericInput("user_silica", "Silica (g):", value = 0),
    verbatimTextOutput("silica_warning"),
    numericInput("user_fraction_size", "Fraction size (mL):", value = 0, min = 0),
  )
)

ui <- page_navbar(
  title = "Chromatogram Simulator",
  nav_panel("Chromatogram",
            layout_sidebar(
              sidebar = sidebar(accordion_filters, width = 350),
              
              #Main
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
                card(card_header("Chromatogram",
                                 popover(
                                   #Plot settings go here!
                                   title = "Plot settings",
                                   bs_icon("gear"),
                                   radioButtons("x_axis_scale", "X axis:", 
                                                c("mL Eluent" = "ml", 
                                                  "Fractions" = "frac", 
                                                  "Column Volumes" = "cv"), 
                                                selected = "ml"),
                                   radioButtons("frac_lines", "Show fraction lines:", 
                                                c("Yes" = "y", "No" = "n"), 
                                                selected = "n")
                                 ),
                                 class = "d-flex justify-content-between"),
                     plotlyOutput(outputId = "chromatogram"),
                     max_height = 500
                ),
                
                card( card_header("TLC"), plotOutput(outputId = "tlc"), max_height = 500 ), 
                
                card( card_header("Separation details"), tableOutput("resolution") ),
                #Gutter---------------------------------------------------------------------------------------------
                tags$div("This Shiny app is based off the work of J. D. Fair and C. M. Kormos, Journal of Chromatography A, 2008, 1211, 49–54.",tags$br(),
                         "Rf prediction algorithm is based off of P. Kręcisz, K. Czarnecka and P. Szymański, Journal of Chromatographic Science, 2022, 60, 472–477.", tags$br(),
                         "Code and documentation can be found on ", tags$a("Github", href = "https://github.com/gilbertblanson/TLC-to-Chromatogram"),
                         style = "font-size:10px;")
                )
              )
            ),
  nav_panel("About", 
            fluidPage(
              "Coming soon"
              )
            )
)


#----------------------------------------------------------------------------------------------------------
#SERVER----------------------------------------------------------------------------------------------------
server <- function(input, output, session) {
  
  pred_values <- reactiveValues(data = tibble("spot" = factor(c(1,2,3,1,2,3,1,2,3), levels = 1:3),
                                              "solvent_percent" = c(10, 10, 10, 15, 15, 15, 20, 20, 20),
                                              "Rf" = c(0.54, 0.23, 0.1, 0.64, 0.42, 0.17, 0.7, 0.56, 0.28) ),
                                Xa = c(0.7, 0.1, 0.2),
                                emp_Rf = c(0.54, 0.23, 0.1),
                                no_spots = 3
  )
  
  # output$no_spots_ui <- renderUI({
  #   switch(input$data_entry,
  #          "Empirical" = numericInput("no_spots_emp", "Number of Spots", value = 3, min = 1, step = 1),
  #          "Predicted" = numericInput("no_spots_pred", "Number of Spots", value = 3, min = 1, step = 1)
  #          )
  # })
  
  #update values
  observe(priority = 10, {
    req(input$no_spots)
    req(input$no_spots > 0)
    pred_values$no_spots = input$no_spots
  })
  
  observe({
    req(input$data)
    pred_values$data = hot_to_r(input$data)
  })
  
  observe({ #separate the two processes and make selectnum updateval to whatever process it's dealing with, emp or pred
    req(input$Xa)
    pred_values$Xa = as.vector(hot_to_r(input$Xa))
  })
  
  observe(label = "val_update", priority = 1, {
    req(pred_values$no_spots)
    
    l_max <- max(as.numeric(levels(pred_values$data$spot)))
    spot_diff <- pred_values$no_spots - l_max
    
    if (spot_diff > 0 ) {
      
      #increase levels of spot rows, emp_Rf, and Xa
      levels(pred_values$data$spot) <-  1:pred_values$no_spots
      pred_values$emp_Rf <-  append(pred_values$emp_Rf, rep(0.2, spot_diff))
      pred_values$Xa <-  append(pred_values$Xa, rep(0.5, spot_diff))
      
    } else if (spot_diff < 0 ) {
      #delete rows of larger spot no's, change levels of spot rows, emp_Rf, and Xa
      pred_values$data <- filter(pred_values$data, as.numeric(spot) <= pred_values$no_spots) %>%
        droplevels()
      levels(pred_values$data$spot) <-  1:pred_values$no_spots
      pred_values$emp_Rf <-  pred_values$emp_Rf[1:pred_values$no_spots]
      pred_values$Xa <-  pred_values$Xa[1:pred_values$no_spots]
    }
  }) %>% bindEvent(pred_values$no_spots)
  
  ##USER TLC DATA INPUT -- ISOCRATIC ---------------------------------------------------------------------------------------------
  
  # Make spot i slider update the value of Rf[i] using map
  observe({
    map(1:pred_values$no_spots, ~{
      observeEvent(input[[paste0("Spot ", .x)]], {
        pred_values$emp_Rf[.x] <- input[[paste0("Spot ", .x)]]
      })
    })
  }) %>% bindEvent(pred_values$no_spots)
  
  output$sliders <- renderUI({ 
    # First, create a list of sliders each with a different name
    sliders <- map(1:pred_values$no_spots, ~{
      inputName <- paste0("Spot ", .x)
      sliderInput(inputName, inputName, min = 0, max = 1, value = pred_values$emp_Rf[.x])
    })
    # Create a tagList of sliders (this is important)
    do.call(tagList, sliders)
  }) %>% bindEvent(pred_values$no_spots)
  
  ##USER TLC DATA INPUT -- RF PREDICTION ---------------------------------------------------------------------------------------- 
  
  # Group by spot and perform regression for each group only in Predicted mode
  predict_data_coef <- reactive({
    req(input$data_entry == "Predicted")
    validate(
      need(any(is.na(pred_values$data)) == FALSE, "Please populate all cells")
    )
    spot_counts <- table(pred_values$data$spot)
    # gsl_nls needs at least three input rows for this three-parameter fit.
    req(length(spot_counts) > 0, all(spot_counts >= 3))
    pred_values$data %>% group_split(spot) %>% map(perform_regression)
  }) %>%
    bindCache(input$data_entry, pred_values$data)

  # Apply the function to each element of predict_data_coef
  predicted_rf_values <- reactive({
    req(input$data_entry == "Predicted")
    fits <- predict_data_coef()
    rf_values <- vapply(fits, function(fit) {
      coefficients <- fit$coefficients
      (coefficients[["a"]] +
         coefficients[["phi_nought"]] * input$chosen_solvent_percent)^coefficients[["m"]]
    }, numeric(1))
    pmin(1, pmax(0, rf_values))
  }) %>% bindCache(input$data_entry, predict_data_coef(), input$chosen_solvent_percent)
  
  #outputs & editable tables
  output$pred <- renderTable({
    spot_counts <- table(pred_values$data$spot)
    validate(
      need(length(spot_counts) > 0 && all(spot_counts >= 3),
           "You need at least 3 Rf values per spot.")
    )
    fits <- predict_data_coef()
    tibble(
      Spot = paste("Spot", seq_along(fits)),
      `Predicted Rf` = sprintf("%.2f", predicted_rf_values()),
      `R-squared` = round(vapply(fits, `[[`, numeric(1), "r_squared"), 3)
    )
  }, rownames = FALSE, digits = 3)
  
  output$Xa <- renderRHandsontable( rhandsontable(as.matrix(pred_values$Xa)%>%`colnames<-`("Mass Balance")) )
  
  output$data <- renderRHandsontable( rhandsontable(pred_values$data) )
  
  
  #-----------------------------------------------------------------------------------------------------------------
  #CALCULATIONS ----------------------------------------------------------------------------------------------------
  
  #reactive values for storing data
  rv <- reactiveValues(tlc_data = NULL,
                       is_hard = NULL,
                       silica_mass = NULL,
                       Vm = NULL,
                       plotdata = data.frame("solvent" = rep(0, length = 500)),
                       sep = NULL,
                       comb_plot = NULL,
                       fraction_size = NULL,
                       less_than_still = NULL
  )
  
  #load Rf/Xa data into calculations
  observe({
    # Keep predicted-Rf regression out of the empirical input dependency path.
    if (input$data_entry == "Empirical") {
      req(length(pred_values$emp_Rf) == length(pred_values$Xa) )
      rv$tlc_data <- tibble("Rf" = pred_values$emp_Rf, "Xa" = pred_values$Xa)
    } else {
      #Stop app from crashing when number of predicted values doesn't match length of Xa (because we're still inputting the values)
      predicted_rf <- predicted_rf_values()
      req(length(predicted_rf) == length(pred_values$Xa) )
      rv$tlc_data <- tibble("Rf" = predicted_rf, "Xa" = pred_values$Xa)
    }
  }, label = "TLC table")
  
  
  #do calculations
  observe({ 
    req(is.data.frame(rv$tlc_data),
        all(c("Rf", "Xa") %in% names(rv$tlc_data)),
        nrow(rv$tlc_data) > 0)

    rv$is_hard <- any(diff(sort(rv$tlc_data$Rf)) < 0.2)
    #Calculate efficiency of each spot (N) and column silica mass
    if (rv$is_hard) {
      rv$tlc_data$efficiency <- N_hard(rv$tlc_data$Xa)
      rv$silica_mass <- siog_hard(input$crude_mass)
    } else {
      rv$tlc_data$efficiency <- N_easy(rv$tlc_data$Xa)
      rv$silica_mass <- siog_easy(input$crude_mass)
    }
    
    rv$less_than_still <- FALSE
    
    #if user supplies silica amt
    if (!is.na(input$user_silica) & input$user_silica != 0){
      rv$silica_mass <- input$user_silica
      rv$less_than_still <- if_else(rv$is_hard, input$user_silica < siog_hard(input$crude_mass), input$user_silica < siog_easy(input$crude_mass))
    }
    
    #Calculate void volume (Vm), retention volume (Vr), bandsize
    rv$Vm <- calc_Vm(rv$silica_mass)
    rv$tlc_data$Vr <- calc_Vr(rv$Vm, rv$tlc_data$Rf)
    rv$tlc_data$bandsize <- calc_bandsize(rv$tlc_data$Vr, rv$tlc_data$efficiency)
    if (!is.na(input$user_fraction_size)) {
      rv$fraction_size <- case_when(input$user_fraction_size != 0 ~ input$user_fraction_size, .default = rv$Vm/3)
    } else rv$fraction_size <- rv$Vm/3
    
    rv$sep <- data.frame("Rs" = 2*( rv$tlc_data$Vr - lag(rv$tlc_data$Vr) )/( rv$tlc_data$bandsize + lag(rv$tlc_data$bandsize) )) %>%
      mutate( Separation =  case_when(
        is.na(Rs) == TRUE ~ NA, 
        Rs > 1.5 ~ "Good", 
        Rs > 0.8 ~ "Moderate", 
        .default = "Bad"),
        Peak_Start_mL = rv$tlc_data$Vr - rv$tlc_data$bandsize/2,
        Peak_Middle_mL = rv$tlc_data$Vr,
        Peak_End_mL = rv$tlc_data$Vr + rv$tlc_data$bandsize/2,
        Fraction_Start = Peak_Start_mL/rv$fraction_size, 
        Fraction_Mid = Peak_Middle_mL/rv$fraction_size, 
        Fraction_End = Peak_End_mL/rv$fraction_size,
        Fraction_sep = Fraction_Start - lag(Fraction_End)
      ) 
    
  }) %>%
    bindEvent({ #make it update only when the table/crude_mass/user_silica is updated
      rv$tlc_data
      input$crude_mass
      input$user_silica
      input$user_fraction_size
    }, label = "calculations")
  
  #Resolution Data Output
  output$resolution <- renderTable(rv$sep)
  
  #Silica and Fraction Data output
  output$silica_warning <- renderText({
    if(rv$less_than_still == TRUE) "Warning: Silica is below recommended amount!"
  })
  
  output$user_frac <- renderText(rv$fraction_size)
  output$rec_frac <- renderText(rv$Vm/3)
  
  output$user_sil <- renderText(rv$silica_mass)
  output$rec_sil <- renderText({
    if (rv$is_hard == TRUE) siog_hard(input$crude_mass)
    else siog_easy(input$crude_mass)
  })
  
  
  #-----------------------------------------------------------------------------------------------------------
  #PLOTTING---------------------------------------------------------------------------------------------------
  output$tlc <- renderPlot({
    tlc <- ggplot(data=rv$tlc_data, aes(x = rep(0, pred_values$no_spots), y = Rf, colour = as.factor(1:pred_values$no_spots) )) +
      geom_point(size=5) +
      ylim(0,1) +
      scale_x_discrete(labels = NULL, breaks = NULL) +
      labs(x = NULL, y = "R<sub><i>f</i></sub>") +
      theme(legend.position="none", 
            panel.grid.minor=element_blank(),
            axis.title.y = element_markdown(),
            aspect.ratio = 2,
            text = element_text(size = 20))
    tlc + scale_colour_manual(values=cbbPalette) + geom_hline(yintercept = 0) + geom_hline(yintercept = 1)
  }) %>% bindCache(rv$tlc_data$Rf)
  
  
  
  output$chromatogram <- renderPlotly({
    req(is.data.frame(rv$tlc_data),
        all(c("Vr", "Xa", "bandsize") %in% names(rv$tlc_data)))
    
    # Calculate every spot on one shared grid to avoid a plot layer per peak.
    plot_data <- tidyr::expand_grid(
      x = seq(0, rv$Vm * 10, length.out = 400),
      spot = seq_len(nrow(rv$tlc_data))
    ) %>%
      mutate(
        intensity = elution_curve(
          x,
          rv$tlc_data$Vr[spot],
          rv$tlc_data$Xa[spot],
          rv$tlc_data$bandsize[spot]
        ),
        spot = factor(
          paste("Spot", spot),
          levels = paste("Spot", seq_len(nrow(rv$tlc_data)))
        )
      )
    
    comb_plot <- ggplot(plot_data, aes(x = x, y = intensity, colour = spot)) +
      geom_line()
    
    #show fraction lines if selected
    if(input$frac_lines == "y"){
      comb_plot <- comb_plot + geom_vline(xintercept = seq( 0, (rv$Vm * 10), by =  rv$fraction_size), alpha = 0.5, linetype = 3, linewidth = 0.5, colour = "#009988" )
    }
    
    comb_plot <- switch(input$x_axis_scale,
                        ml = comb_plot + labs( x = "Eluent (mL)", y = "Relative peak intensity \n", colour = ""),
                        frac =  comb_plot + labs( x = "Fraction number", y = "Relative peak intensity \n", colour = "") + scale_x_continuous(labels = scales::label_number(scale = 1/rv$fraction_size), breaks = seq( 0, rv$Vm * 10, by =  rv$fraction_size*2) ),
                        cv =  comb_plot + labs( x = "Column Volume", y = "Relative peak intensity \n", colour = "") + scale_x_continuous(labels = scales::label_number(scale = 1/rv$Vm), breaks = seq( 0, rv$Vm * 10, by =  rv$Vm) )
    )
    
    #display correct scale
    ggplotly(comb_plot + 
               theme(text = element_text(size = 14)) +
               scale_colour_manual(values=cbbPalette)
    )
  }) %>% bindCache(rv$tlc_data, input$x_axis_scale, rv$Vm, rv$fraction_size, input$frac_lines)
  
}

# Call the shinyapp
shinyApp(ui = ui, server = server)
