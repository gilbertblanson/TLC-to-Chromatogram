# Shared plotting helpers (native plotly for fast, low-memory chromatograms)

get_x_axis_spec <- function(scale_type, Vcol, frac_sz) {
  switch(
    scale_type,
    ml = list(scale = 1, label = "Eluent (mL)"),
    frac = list(scale = 1 / frac_sz, label = "Fraction number"),
    cv = list(
      scale = 1 / Vcol,
      label = sprintf("Column Volumes (CV)  [1 CV = %.2f mL]", Vcol)
    )
  )
}

make_vline_shapes <- function(x_vals, yref, color, dash = "dash", width = 1) {
  if (is.null(x_vals) || length(x_vals) == 0L) return(list())
  line_spec <- list(color = color, dash = dash, width = width)
  lapply(x_vals, function(xv) {
    list(
      type = "line",
      xref = "x",
      yref = yref,
      x0 = xv,
      x1 = xv,
      y0 = 0,
      y1 = 1,
      line = line_spec,
      layer = "below"
    )
  })
}

build_chrom_plotly <- function(x_plot, C_mat, x_label, y_label, x_range,
                               grad_x = NULL, grad_y = NULL,
                               vlines_plot = NULL, frac_x = NULL,
                               frac_color = "rgba(0, 153, 136, 0.45)") {
  n_spots <- ncol(C_mat)
  pal <- rep_len(CBB_PALETTE, n_spots)

  p_chrom <- plot_ly(type = "scatter", mode = "lines")
  for (j in seq_len(n_spots)) {
    spot_name <- paste("Spot", j)
    p_chrom <- add_trace(
      p_chrom,
      x = x_plot,
      y = C_mat[, j],
      name = spot_name,
      legendgroup = spot_name,
      line = list(color = pal[j], width = 2),
      hovertemplate = paste0(
        spot_name, "<br>x: %{x:.2f}<br>y: %{y:.4g}<extra></extra>"
      )
    )
  }

  has_grad <- !is.null(grad_x) && !is.null(grad_y)
  if (!has_grad) {
    shapes <- make_vline_shapes(frac_x, "paper", frac_color, dash = "dot", width = 1)
    return(
      layout(
        p_chrom,
        xaxis = list(title = x_label, range = x_range, zeroline = FALSE),
        yaxis = list(title = y_label, zeroline = FALSE),
        legend = list(orientation = "h", x = 0.5, xanchor = "center", y = 1.08),
        hovermode = "closest",
        shapes = shapes
      )
    )
  }

  p_grad <- plot_ly(
    x = grad_x,
    y = grad_y,
    type = "scatter",
    mode = "lines",
    fill = "tozeroy",
    fillcolor = "rgba(148, 163, 184, 0.25)",
    line = list(color = "#0F172A", width = 2),
    showlegend = FALSE,
    name = "Solvent %",
    hovertemplate = "x: %{x:.2f}<br>Solvent: %{y:.1f}%<extra></extra>"
  )

  # Attach shapes before subplot() because plotly::subplot drops post-hoc layout(shapes=...)
  grad_shapes <- make_vline_shapes(
    vlines_plot, "y domain", "rgba(100, 116, 139, 0.7)", dash = "dash", width = 1.2
  )
  chrom_shapes <- c(
    make_vline_shapes(
      vlines_plot, "y2 domain", "rgba(100, 116, 139, 0.7)", dash = "dash", width = 1.2
    ),
    make_vline_shapes(frac_x, "y2 domain", frac_color, dash = "dot", width = 1)
  )
  if (length(grad_shapes) > 0L) p_grad <- layout(p_grad, shapes = grad_shapes)
  if (length(chrom_shapes) > 0L) p_chrom <- layout(p_chrom, shapes = chrom_shapes)

  subplot(
    p_grad,
    p_chrom,
    nrows = 2,
    heights = c(0.24, 0.76),
    shareX = TRUE,
    titleY = TRUE,
    margin = 0.03
  ) |>
    layout(
      xaxis = list(title = x_label, range = x_range, zeroline = FALSE),
      yaxis = list(
        title = "Solvent %",
        range = c(0, 105),
        tickvals = c(0, 25, 50, 75, 100),
        zeroline = FALSE
      ),
      yaxis2 = list(title = y_label, zeroline = FALSE),
      legend = list(orientation = "h", x = 0.5, xanchor = "center", y = 1.08),
      hovermode = "closest"
    )
}

build_tlc_plot <- function(tlc_df, is_gradient) {
  n_sp <- nrow(tlc_df)
  plot_df <- data.frame(
    Rf = tlc_df$Rf,
    spot_id = factor(seq_len(n_sp))
  )
  pal <- rep_len(CBB_PALETTE, n_sp)

  if (is_gradient && "Rf_end" %in% names(tlc_df)) {
    plot_df$Rf_end <- tlc_df$Rf_end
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
    scale_colour_manual(values = pal) +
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
}

build_about_benchmark_plot <- function(plot_metrics = BENCHMARK_PLOT_DF) {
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
    labs(x = NULL, y = "Prediction Error (CV)", fill = NULL) +
    theme_bw(base_size = 13) +
    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "#F8FAFC")
    )
}
