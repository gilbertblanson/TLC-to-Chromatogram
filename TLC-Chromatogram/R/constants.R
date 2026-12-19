# Shared constants, default inputs, and static benchmark datasets
# Defined once at app startup rather than reallocated per user session.

CBB_PALETTE <- c(
  "#EE7733", "#0077BB", "#33BBEE", "#EE3377", "#CC3311", "#009988", "#BBBBBB"
)

SQRT_2_PI <- sqrt(2 / pi)
TWO_OVER_PI <- 2 / pi
SQRT_MOB_STATES <- c(0, sqrt(0.5), 1)

DEFAULT_GRADIENT_DF <- tibble(
  CV = c(0.0, 8.0, 9.0),
  Solvent_pct = c(0.0, 50.0, 50.0)
)

DEFAULT_SPOT_DATA <- tibble(
  spot = factor(c(1, 2, 3, 1, 2, 3, 1, 2, 3), levels = 1:3),
  solvent_percent = c(10, 10, 10, 15, 15, 15, 20, 20, 20),
  Rf = c(0.54, 0.23, 0.1, 0.64, 0.42, 0.17, 0.7, 0.56, 0.28)
)

DEFAULT_XA <- c(0.7, 0.1, 0.2)
DEFAULT_EMP_RF <- c(0.54, 0.23, 0.1)

GRAD_MODEL_CHOICES <- c(
  "Coarse Volume SDE" = "m2",
  "Two-State Markov Walk" = "m3",
  "Microscopic Event MC (Overloaded)" = "m4"
)

GRAD_MODEL_LABELS <- setNames(names(GRAD_MODEL_CHOICES), GRAD_MODEL_CHOICES)

BENCHMARK_DF <- tibble(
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

BENCHMARK_TABLE_DF <- setNames(
  BENCHMARK_DF,
  c("Target", "Model", "R\u00B2", "MAE (CV)", "RMSE (CV)")
)

BENCHMARK_PLOT_DF <- data.frame(
  Target = rep(BENCHMARK_DF$Target, times = 2L),
  Model = factor(
    rep(BENCHMARK_DF$Model, times = 2L),
    levels = c("Fair & Kormos, 2008", "Adjusted Algorithm")
  ),
  Metric = rep(
    c("MAE (Column Volumes)", "RMSE (Column Volumes)"),
    each = nrow(BENCHMARK_DF)
  ),
  Error_CV = c(BENCHMARK_DF$MAE_CV, BENCHMARK_DF$RMSE_CV),
  stringsAsFactors = FALSE
)
