# Lean package imports (drops unused DT, heavy tidyverse, and redundant purrr).
# Prefixed with 00_ so Shiny's R/ autoloader runs this before all other modules.
library(shiny)
library(bslib)
library(bsicons)
library(rhandsontable)
library(ggplot2)
library(ggtext)
library(plotly)
library(gslnls)
library(tibble)

theme_set(theme_bw())
