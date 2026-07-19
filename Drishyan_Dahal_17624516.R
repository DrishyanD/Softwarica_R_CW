# Packages
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(grid)

# Files and folders
time_file <- "time.csv"
x_file <- "X_.csv"
y_file <- "y_.csv"
graph_dir <- "graphs"

dir.create(graph_dir, showWarnings = FALSE)

# Read the three datasets
time_data <- read.csv(time_file, header = FALSE)
X_data <- read.csv(x_file, header = FALSE)
y_data <- read.csv(y_file, header = FALSE)

colnames(time_data) <- "time"
colnames(X_data) <- c("x1", "x2", "x3", "x4")
colnames(y_data) <- "y"

# Check file dimensions before combining
row_check <- data.frame(
  File = c("time", "X", "y"),
  Rows = c(nrow(time_data), nrow(X_data), nrow(y_data)),
  Columns = c(ncol(time_data), ncol(X_data), ncol(y_data))
)

same_number_of_rows <- length(unique(row_check$Rows)) == 1

if (!same_number_of_rows) {
  stop("The input files do not contain the same number of rows.")
}

# Combined EEG dataset
eeg <- cbind(time_data, X_data, y_data)
input_variables <- c("x1", "x2", "x3", "x4")
eeg_variables <- c(input_variables, "y")

# Data type check
data_type_check <- data.frame(
  Variable = names(eeg),
  Class = sapply(eeg, function(x) class(x)[1]),
  Is_Numeric = sapply(eeg, is.numeric),
  row.names = NULL
)

# Missing, NaN and infinite values
quality_table <- data.frame(
  Variable = names(eeg),
  Missing_Values = sapply(eeg, function(x) sum(is.na(x))),
  NaN_Values = sapply(eeg, function(x) sum(is.nan(x))),
  Infinite_Values = sapply(eeg, function(x) sum(is.infinite(x))),
  row.names = NULL
)

# Descriptive statistics
summary_table <- bind_rows(lapply(names(eeg), function(variable) {
  values <- eeg[[variable]]
  
  data.frame(
    Variable = variable,
    n = sum(!is.na(values)),
    Mean = mean(values, na.rm = TRUE),
    Median = median(values, na.rm = TRUE),
    SD = sd(values, na.rm = TRUE),
    Min = min(values, na.rm = TRUE),
    Q1 = as.numeric(quantile(values, 0.25, na.rm = TRUE)),
    Q3 = as.numeric(quantile(values, 0.75, na.rm = TRUE)),
    Max = max(values, na.rm = TRUE)
  )
}))

# IQR screening
get_iqr_summary <- function(data, variables) {
  bind_rows(lapply(variables, function(variable) {
    values <- data[[variable]]
    q1 <- as.numeric(quantile(values, 0.25, na.rm = TRUE))
    q3 <- as.numeric(quantile(values, 0.75, na.rm = TRUE))
    iqr_value <- IQR(values, na.rm = TRUE)
    lower_bound <- q1 - 1.5 * iqr_value
    upper_bound <- q3 + 1.5 * iqr_value
    
    data.frame(
      Variable = variable,
      Q1 = q1,
      Q3 = q3,
      IQR = iqr_value,
      Lower_Bound = lower_bound,
      Upper_Bound = upper_bound,
      Outlier_Count = sum(
        values < lower_bound | values > upper_bound,
        na.rm = TRUE
      )
    )
  }))
}

iqr_summary <- get_iqr_summary(eeg, eeg_variables)

# Colours used in the figures
signal_colours <- c(
  x1 = "#1b9e77",
  x2 = "#d95f02",
  x3 = "#7570b3",
  x4 = "#e7298a",
  y = "#e31a1c"
)

# Time-series plot for one signal
plot_signal_time <- function(data, signal_name, line_colour) {
  values <- data[[signal_name]]
  mean_value <- mean(values, na.rm = TRUE)
  sd_value <- sd(values, na.rm = TRUE)
  q1 <- as.numeric(quantile(values, 0.25, na.rm = TRUE))
  q3 <- as.numeric(quantile(values, 0.75, na.rm = TRUE))
  min_row <- data[which.min(values), , drop = FALSE]
  max_row <- data[which.max(values), , drop = FALSE]
  
  ggplot(data, aes(x = time, y = .data[[signal_name]])) +
    annotate(
      "rect",
      xmin = min(data$time),
      xmax = max(data$time),
      ymin = q1,
      ymax = q3,
      fill = line_colour,
      alpha = 0.08
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.7,
      colour = "grey35"
    ) +
    geom_hline(
      yintercept = mean_value,
      linetype = "dotted",
      linewidth = 0.9,
      colour = line_colour
    ) +
    geom_line(colour = line_colour, linewidth = 0.8) +
    geom_point(
      data = min_row,
      aes(x = time, y = .data[[signal_name]]),
      colour = "red",
      size = 3
    ) +
    geom_point(
      data = max_row,
      aes(x = time, y = .data[[signal_name]]),
      colour = "darkgreen",
      size = 3
    ) +
    labs(
      title = paste("Time-Series Plot of", signal_name),
      subtitle = paste0(
        "Mean = ", round(mean_value, 3),
        " | SD = ", round(sd_value, 3),
        " | Min = ", round(min(values, na.rm = TRUE), 3),
        " | Max = ", round(max(values, na.rm = TRUE), 3)
      ),
      x = "Time (seconds)",
      y = paste(signal_name, "signal value"),
      caption = "Dashed line = zero; dotted line = mean; shaded area = IQR."
    ) +
    scale_x_continuous(
      limits = c(min(data$time), max(data$time)),
      breaks = seq(min(data$time), max(data$time), by = 0.1)
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", size = 18),
      axis.title = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      plot.caption = element_text(size = 10, hjust = 0)
    )
}

# Individual time-series plots
time_series_plots <- setNames(
  lapply(names(signal_colours), function(signal_name) {
    plot_signal_time(eeg, signal_name, signal_colours[[signal_name]])
  }),
  names(signal_colours)
)

for (signal_name in names(time_series_plots)) {
  ggsave(
    filename = file.path(graph_dir, paste0("time_series_", signal_name, ".png")),
    plot = time_series_plots[[signal_name]],
    width = 10,
    height = 6,
    dpi = 300
  )
}

# Input signals in separate panels
eeg_inputs_long <- eeg %>%
  pivot_longer(
    cols = all_of(input_variables),
    names_to = "Signal",
    values_to = "Value"
  )

p_time_series_inputs <- ggplot(
  eeg_inputs_long,
  aes(x = time, y = Value, colour = Signal)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40",
    linewidth = 0.6
  ) +
  geom_line(linewidth = 0.8) +
  facet_grid(Signal ~ ., scales = "free_y") +
  scale_colour_manual(values = signal_colours[input_variables]) +
  scale_x_continuous(
    breaks = seq(min(eeg$time), max(eeg$time), by = 0.1),
    limits = c(min(eeg$time), max(eeg$time))
  ) +
  labs(
    title = "Time-Series Plots of EEG Input Signals",
    subtitle = "Input signals x1-x4 shown separately over time",
    x = "Time (seconds)",
    y = "EEG signal value"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 18),
    axis.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold", size = 12),
    legend.position = "none",
    panel.grid.minor = element_blank()
  )

ggsave(
  filename = file.path(graph_dir, "time_series_inputs_x1_x4.png"),
  plot = p_time_series_inputs,
  width = 10,
  height = 12,
  dpi = 300
)

# Input signals overlaid on one plot
p_time_series_inputs_overlay <- ggplot(
  eeg_inputs_long,
  aes(x = time, y = Value, colour = Signal)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40",
    linewidth = 0.7
  ) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = signal_colours[input_variables]) +
  scale_x_continuous(
    breaks = seq(min(eeg$time), max(eeg$time), by = 0.05),
    limits = c(min(eeg$time), max(eeg$time))
  ) +
  labs(
    title = "Combined Time-Series Plot of EEG Input Signals",
    subtitle = "Comparison of x1, x2, x3 and x4 over time",
    x = "Time (seconds)",
    y = "EEG signal value",
    colour = "Signal"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 18),
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

ggsave(
  filename = file.path(graph_dir, "combined_time_series_x1_x4.png"),
  plot = p_time_series_inputs_overlay,
  width = 11,
  height = 6,
  dpi = 300
)

# Distribution plot for one signal
plot_signal_distribution <- function(data, signal_name, fill_colour) {
  values <- data[[signal_name]]
  mean_value <- mean(values, na.rm = TRUE)
  median_value <- median(values, na.rm = TRUE)
  sd_value <- sd(values, na.rm = TRUE)
  q1 <- as.numeric(quantile(values, 0.25, na.rm = TRUE))
  q3 <- as.numeric(quantile(values, 0.75, na.rm = TRUE))
  iqr_value <- IQR(values, na.rm = TRUE)
  lower_bound <- q1 - 1.5 * iqr_value
  upper_bound <- q3 + 1.5 * iqr_value
  outlier_count <- sum(
    values < lower_bound | values > upper_bound,
    na.rm = TRUE
  )
  
  ggplot(data, aes(x = .data[[signal_name]])) +
    geom_histogram(
      aes(y = after_stat(density)),
      bins = 30,
      fill = fill_colour,
      colour = "white",
      alpha = 0.75
    ) +
    geom_density(colour = "black", linewidth = 1.2) +
    geom_vline(
      xintercept = mean_value,
      colour = "blue",
      linetype = "dotted",
      linewidth = 1
    ) +
    geom_vline(
      xintercept = median_value,
      colour = "red",
      linetype = "dashed",
      linewidth = 1
    ) +
    geom_vline(
      xintercept = c(lower_bound, upper_bound),
      colour = "grey40",
      linetype = "longdash"
    ) +
    labs(
      title = paste("Distribution Plot of", signal_name),
      subtitle = paste0(
        "Mean = ", round(mean_value, 3),
        " | Median = ", round(median_value, 3),
        " | SD = ", round(sd_value, 3),
        " | IQR outliers = ", outlier_count
      ),
      x = paste(signal_name, "EEG signal value"),
      y = "Density",
      caption = paste(
        "Black = density | Blue dotted = mean | Red dashed = median",
        "| Grey dashed = IQR bounds"
      )
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", size = 18),
      axis.title = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
}

# Individual distribution plots
distribution_plots <- setNames(
  lapply(names(signal_colours), function(signal_name) {
    plot_signal_distribution(eeg, signal_name, signal_colours[[signal_name]])
  }),
  names(signal_colours)
)

for (signal_name in names(distribution_plots)) {
  ggsave(
    filename = file.path(graph_dir, paste0("distribution_", signal_name, ".png")),
    plot = distribution_plots[[signal_name]],
    width = 10,
    height = 6,
    dpi = 300
  )
}

# Input distribution plots on one page
p_distribution_x1_x4 <- wrap_plots(
  distribution_plots[input_variables],
  ncol = 1
) +
  plot_annotation(title = "Distribution Plots of EEG Input Signals x1-x4")

ggsave(
  filename = file.path(graph_dir, "distribution_x1_x4_vertical_page.png"),
  plot = p_distribution_x1_x4,
  width = 16,
  height = 24,
  dpi = 300
)

# Superimposed input density curves
eeg_input_distributions <- eeg %>%
  pivot_longer(
    cols = all_of(input_variables),
    names_to = "Signal",
    values_to = "Value"
  )

p_distribution_x1_x4_overlay <- ggplot(
  eeg_input_distributions,
  aes(x = Value, colour = Signal, fill = Signal)
) +
  geom_density(linewidth = 1.3, alpha = 0.25) +
  scale_colour_manual(values = signal_colours[input_variables]) +
  scale_fill_manual(values = signal_colours[input_variables]) +
  labs(
    title = "Superimposed Distribution Plot of EEG Input Signals",
    subtitle = "Density comparison of x1, x2, x3 and x4",
    x = "EEG signal value",
    y = "Density",
    colour = "Signal",
    fill = "Signal"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 18),
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

ggsave(
  filename = file.path(graph_dir, "distribution_x1_x4_superimposed.png"),
  plot = p_distribution_x1_x4_overlay,
  width = 12,
  height = 8,
  dpi = 300
)

# Pearson correlation matrix
correlation_matrix <- cor(
  eeg[, eeg_variables],
  use = "complete.obs",
  method = "pearson"
)

correlation_table <- as.data.frame(round(correlation_matrix, 4))

correlation_plot_data <- as.data.frame(as.table(correlation_matrix))
colnames(correlation_plot_data) <- c("Variable_1", "Variable_2", "Correlation")

p_correlation_heatmap <- ggplot(
  correlation_plot_data,
  aes(x = Variable_1, y = Variable_2, fill = Correlation)
) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(
    aes(label = sprintf("%.3f", Correlation)),
    size = 4.5,
    fontface = "bold"
  ) +
  scale_fill_gradient2(
    low = "#4575b4",
    mid = "white",
    high = "#d73027",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Correlation"
  ) +
  coord_equal() +
  labs(
    title = "Pearson Correlation Heatmap of EEG Signals",
    subtitle = "Correlations between the input and output signals",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 18),
    axis.text = element_text(face = "bold", size = 12),
    panel.grid = element_blank()
  )

ggsave(
  filename = file.path(graph_dir, "correlation_heatmap.png"),
  plot = p_correlation_heatmap,
  width = 9,
  height = 7,
  dpi = 300
)

# Scatter plot for one input against y
plot_input_vs_y <- function(data, input_name, point_colour) {
  correlation_value <- cor(
    data[[input_name]],
    data$y,
    use = "complete.obs",
    method = "pearson"
  )
  
  ggplot(data, aes(x = .data[[input_name]], y = y)) +
    geom_point(colour = point_colour, alpha = 0.65, size = 2.5) +
    geom_smooth(
      method = "lm",
      se = TRUE,
      colour = "black",
      linewidth = 1.1
    ) +
    geom_smooth(
      method = "loess",
      se = FALSE,
      colour = "blue",
      linewidth = 1.2
    ) +
    labs(
      title = paste(input_name, "against y"),
      subtitle = paste0("Pearson correlation = ", round(correlation_value, 3)),
      x = paste(input_name, "input EEG signal"),
      y = "Output EEG signal y",
      caption = "Black = linear regression | Blue = LOESS smooth"
    ) +
    theme_minimal(base_size = 15) +
    theme(
      plot.title = element_text(face = "bold", size = 20),
      axis.title = element_text(face = "bold", size = 14),
      panel.grid.minor = element_blank(),
      plot.caption = element_text(size = 11, hjust = 0)
    )
}

# Individual scatter plots
scatter_plots <- setNames(
  lapply(input_variables, function(signal_name) {
    plot_input_vs_y(eeg, signal_name, signal_colours[[signal_name]])
  }),
  input_variables
)

for (signal_name in names(scatter_plots)) {
  ggsave(
    filename = file.path(graph_dir, paste0("scatter_", signal_name, "_against_y.png")),
    plot = scatter_plots[[signal_name]],
    width = 10,
    height = 7,
    dpi = 300
  )
}

# Scatter plots for x1 and x2
p_scatter_x1_x2 <- wrap_plots(
  scatter_plots$x1,
  scatter_plots$x2,
  ncol = 1
) +
  plot_annotation(
    title = "Scatter Plots of x1 and x2 Against y",
    subtitle = "Linear regression and LOESS smooth curves"
  )

ggsave(
  filename = file.path(graph_dir, "scatter_x1_x2_page.png"),
  plot = p_scatter_x1_x2,
  width = 16,
  height = 18,
  dpi = 300
)

# Scatter plots for x3 and x4
p_scatter_x3_x4 <- wrap_plots(
  scatter_plots$x3,
  scatter_plots$x4,
  ncol = 1
) +
  plot_annotation(
    title = "Scatter Plots of x3 and x4 Against y",
    subtitle = "Linear regression and LOESS smooth curves"
  )

ggsave(
  filename = file.path(graph_dir, "scatter_x3_x4_page.png"),
  plot = p_scatter_x3_x4,
  width = 16,
  height = 18,
  dpi = 300
)

# Candidate model formulas
model_formulas <- list(
  Model_1 = y ~ x4 + I(x1^2) + I(x1^3) + I(x2^4) + I(x1^4),
  Model_2 = y ~ x4 + I(x1^3) + I(x3^4),
  Model_3 = y ~ I(x3^3) + I(x3^4),
  Model_4 = y ~ x2 + I(x1^3) + I(x3^4),
  Model_5 = y ~ x4 + I(x1^2) + I(x1^3) + I(x3^4)
)

# Least-squares fits using lm()
models <- lapply(model_formulas, function(model_formula) {
  lm(model_formula, data = eeg)
})

# Coefficients from lm()
coefficient_table <- bind_rows(lapply(names(models), function(model_name) {
  fit <- models[[model_name]]
  
  data.frame(
    Model = model_name,
    Term = names(coef(fit)),
    Least_Squares_Estimate = as.numeric(coef(fit)),
    row.names = NULL
  )
}))

# Design matrices
design_matrices <- lapply(model_formulas, function(model_formula) {
  model.matrix(model_formula, data = eeg)
})

# Design matrix details
design_matrix_info <- bind_rows(lapply(names(design_matrices), function(model_name) {
  X <- design_matrices[[model_name]]
  
  data.frame(
    Model = model_name,
    Observations = nrow(X),
    Columns = ncol(X),
    Column_Names = paste(colnames(X), collapse = ", "),
    Rank = qr(X)$rank,
    Full_Column_Rank = qr(X)$rank == ncol(X),
    row.names = NULL
  )
}))

# Fitted equations stored as text
format_model_equation <- function(fit) {
  estimates <- coef(fit)
  terms <- names(estimates)
  
  clean_terms <- c(
    `(Intercept)` = "",
    x4 = "x4",
    x2 = "x2",
    `I(x1^2)` = "x1^2",
    `I(x1^3)` = "x1^3",
    `I(x1^4)` = "x1^4",
    `I(x2^4)` = "x2^4",
    `I(x3^3)` = "x3^3",
    `I(x3^4)` = "x3^4"
  )
  
  equation <- sprintf("%.6f", estimates[1])
  
  if (length(estimates) > 1) {
    for (i in 2:length(estimates)) {
      sign_text <- ifelse(estimates[i] >= 0, " + ", " - ")
      equation <- paste0(
        equation,
        sign_text,
        sprintf("%.6f", abs(estimates[i])),
        "*",
        clean_terms[[terms[i]]]
      )
    }
  }
  
  paste0("y_hat = ", equation)
}

fitted_equations <- data.frame(
  Model = names(models),
  Fitted_Equation = sapply(models, format_model_equation),
  row.names = NULL
)

# Direct matrix estimates
direct_coefficients <- bind_rows(lapply(names(design_matrices), function(model_name) {
  X <- design_matrices[[model_name]]
  theta_hat <- solve(t(X) %*% X) %*% t(X) %*% eeg$y
  
  data.frame(
    Model = model_name,
    Term = colnames(X),
    Direct_Matrix_Estimate = as.numeric(theta_hat),
    row.names = NULL
  )
}))

# Compare direct estimates with lm()
comparison_table <- direct_coefficients %>%
  left_join(coefficient_table, by = c("Model", "Term")) %>%
  mutate(
    Absolute_Difference = abs(
      Direct_Matrix_Estimate - Least_Squares_Estimate
    )
  )

# Largest difference for each model
max_difference <- comparison_table %>%
  group_by(Model) %>%
  summarise(
    Maximum_Absolute_Difference = max(Absolute_Difference),
    .groups = "drop"
  )

# Matrix checks
matrix_check <- bind_rows(lapply(names(design_matrices), function(model_name) {
  X <- design_matrices[[model_name]]
  XtX <- t(X) %*% X
  
  inverse_successful <- !is.null(
    tryCatch(
      solve(XtX),
      error = function(e) NULL
    )
  )
  
  data.frame(
    Model = model_name,
    Full_Column_Rank = qr(X)$rank == ncol(X),
    Condition_Number = kappa(XtX),
    Inverse_Calculation_Successful = inverse_successful,
    row.names = NULL
  )
}))

# Main objects grouped for easy access
analysis_results <- list(
  row_check = row_check,
  same_number_of_rows = same_number_of_rows,
  data_type_check = data_type_check,
  quality_table = quality_table,
  summary_table = summary_table,
  iqr_summary = iqr_summary,
  correlation_matrix = correlation_matrix,
  correlation_table = correlation_table,
  model_formulas = model_formulas,
  models = models,
  coefficient_table = coefficient_table,
  design_matrices = design_matrices,
  design_matrix_info = design_matrix_info,
  fitted_equations = fitted_equations,
  direct_coefficients = direct_coefficients,
  comparison_table = comparison_table,
  max_difference = max_difference,
  matrix_check = matrix_check
)

plot_objects <- list(
  time_series_plots = time_series_plots,
  time_series_inputs = p_time_series_inputs,
  time_series_inputs_overlay = p_time_series_inputs_overlay,
  distribution_plots = distribution_plots,
  distribution_inputs = p_distribution_x1_x4,
  distribution_inputs_overlay = p_distribution_x1_x4_overlay,
  correlation_heatmap = p_correlation_heatmap,
  scatter_plots = scatter_plots,
  scatter_x1_x2 = p_scatter_x1_x2,
  scatter_x3_x4 = p_scatter_x3_x4
)

# Section 5: Model comparison and selection

run_section_5 <- function(
    models,
    data,
    graph_dir
) {
  model_levels <- gsub("_", " ", names(models))
  
  # Fitted values and residuals used internally for comparison and plots
  prediction_data <- bind_rows(lapply(names(models), function(model_name) {
    fit <- models[[model_name]]
    
    data.frame(
      Model = gsub("_", " ", model_name),
      Observation = seq_len(nrow(data)),
      time = data$time,
      Actual = data$y,
      Predicted = as.numeric(fitted(fit)),
      Residual = as.numeric(residuals(fit)),
      row.names = NULL
    )
  }))
  
  prediction_data$Model <- factor(
    prediction_data$Model,
    levels = model_levels
  )
  
  # Tasks 2.2-2.4: RSS, residual variance, log-likelihood, AIC and BIC
  calculate_model_metrics <- function(fit, model_name) {
    observed <- model.response(model.frame(fit))
    prediction_errors <- as.numeric(residuals(fit))
    n <- length(prediction_errors)
    k <- length(coef(fit))
    rss <- sum(prediction_errors^2)
    
    # Formula specified in the coursework brief
    residual_variance <- rss / (n - 1)
    
    log_likelihood <-
      -(n / 2) * log(2 * pi) -
      (n / 2) * log(residual_variance) -
      rss / (2 * residual_variance)
    
    aic_value <- 2 * k - 2 * log_likelihood
    bic_value <- k * log(n) - 2 * log_likelihood
    
    rmse_value <- sqrt(mean(prediction_errors^2))
    mae_value <- mean(abs(prediction_errors))
    total_sum_of_squares <- sum((observed - mean(observed))^2)
    r_squared <- 1 - rss / total_sum_of_squares
    
    data.frame(
      Model = gsub("_", " ", model_name),
      Observations = n,
      Parameters = k,
      RSS = rss,
      Residual_Variance = residual_variance,
      Log_Likelihood = log_likelihood,
      AIC = aic_value,
      BIC = bic_value,
      RMSE = rmse_value,
      MAE = mae_value,
      R_Squared = r_squared,
      row.names = NULL
    )
  }
  
  # One full-precision model-comparison table only
  model_comparison <- bind_rows(lapply(names(models), function(model_name) {
    calculate_model_metrics(models[[model_name]], model_name)
  })) %>%
    mutate(
      Model = factor(Model, levels = model_levels),
      RSS_Rank = rank(RSS, ties.method = "min"),
      AIC_Rank = rank(AIC, ties.method = "min"),
      BIC_Rank = rank(BIC, ties.method = "min")
    )
  
  # One full-precision residual-summary table only
  residual_summary <- prediction_data %>%
    group_by(Model) %>%
    summarise(
      Residual_Mean = mean(Residual),
      Residual_SD = sd(Residual),
      Residual_Min = min(Residual),
      Residual_Max = max(Residual),
      .groups = "drop"
    )
  
  best_rss_model <- model_comparison %>%
    slice_min(RSS, n = 1, with_ties = FALSE) %>%
    pull(Model) %>%
    as.character()
  
  best_log_likelihood_model <- model_comparison %>%
    slice_max(Log_Likelihood, n = 1, with_ties = FALSE) %>%
    pull(Model) %>%
    as.character()
  
  best_aic_model <- model_comparison %>%
    slice_min(AIC, n = 1, with_ties = FALSE) %>%
    pull(Model) %>%
    as.character()
  
  best_bic_model <- model_comparison %>%
    slice_min(BIC, n = 1, with_ties = FALSE) %>%
    pull(Model) %>%
    as.character()
  
  # One full-precision model-selection summary table only
  model_selection <- data.frame(
    Criterion = c(
      "Lowest RSS",
      "Highest log-likelihood",
      "Lowest AIC",
      "Lowest BIC"
    ),
    Selected_Model = c(
      best_rss_model,
      best_log_likelihood_model,
      best_aic_model,
      best_bic_model
    ),
    row.names = NULL
  )
  
  selected_model_name <- if (best_aic_model == best_bic_model) {
    best_aic_model
  } else {
    NA_character_
  }
  
  selected_model_key <- if (!is.na(selected_model_name)) {
    gsub(" ", "_", selected_model_name)
  } else {
    NA_character_
  }
  
  # AIC and BIC comparison
  information_criteria_data <- model_comparison %>%
    select(Model, AIC, BIC) %>%
    pivot_longer(
      cols = c(AIC, BIC),
      names_to = "Criterion",
      values_to = "Value"
    )
  
  information_criteria_plot <- ggplot(
    information_criteria_data,
    aes(x = Model, y = Value, shape = Criterion)
  ) +
    geom_hline(
      yintercept = 0,
      colour = "grey65",
      linewidth = 0.6
    ) +
    geom_point(
      position = position_dodge(width = 0.45),
      size = 3.5
    ) +
    geom_text(
      aes(label = sprintf("%.1f", Value)),
      position = position_dodge(width = 0.45),
      vjust = -0.8,
      size = 3.4,
      show.legend = FALSE
    ) +
    labs(
      title = "AIC and BIC Comparison of the Candidate Models",
      subtitle = "Lower values indicate a better balance between fit and complexity",
      x = "Candidate model",
      y = "Information-criterion value",
      shape = "Criterion"
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", size = 18),
      axis.title = element_text(face = "bold"),
      axis.text.x = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      legend.position = "top"
    ) +
    expand_limits(
      y = c(
        min(information_criteria_data$Value) - 50,
        max(information_criteria_data$Value) + 70
      )
    )
  
  ggsave(
    filename = file.path(graph_dir, "section5_aic_bic_comparison.png"),
    plot = information_criteria_plot,
    width = 11,
    height = 7,
    dpi = 300
  )
  
  # Actual-versus-predicted plots
  prediction_limits <- range(
    c(prediction_data$Actual, prediction_data$Predicted),
    finite = TRUE
  )
  
  prediction_padding <- 0.03 * diff(prediction_limits)
  prediction_limits <- prediction_limits + c(
    -prediction_padding,
    prediction_padding
  )
  
  make_actual_predicted_plot <- function(model_label) {
    model_data <- prediction_data %>%
      filter(Model == model_label)
    
    model_metrics <- model_comparison %>%
      filter(Model == model_label)
    
    ggplot(model_data, aes(x = Actual, y = Predicted)) +
      geom_abline(
        intercept = 0,
        slope = 1,
        linetype = "dashed",
        colour = "red",
        linewidth = 0.9
      ) +
      geom_point(alpha = 0.65, size = 2.2) +
      coord_equal(
        xlim = prediction_limits,
        ylim = prediction_limits
      ) +
      labs(
        title = model_label,
        subtitle = paste0(
          "RMSE = ", round(model_metrics$RMSE, 4),
          " | R-squared = ", round(model_metrics$R_Squared, 4)
        ),
        x = "Observed output y",
        y = "Predicted output y-hat"
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold", size = 16),
        axis.title = element_text(face = "bold"),
        panel.grid.minor = element_blank()
      )
  }
  
  actual_predicted_plots <- setNames(
    lapply(model_levels, make_actual_predicted_plot),
    model_levels
  )
  
  actual_predicted_models_1_2 <- wrap_plots(
    actual_predicted_plots[["Model 1"]],
    actual_predicted_plots[["Model 2"]],
    ncol = 2
  ) +
    plot_annotation(
      title = "Actual and Predicted Values: Models 1 and 2",
      subtitle = "The dashed line represents perfect agreement"
    )
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section5_actual_vs_predicted_models_1_2.png"
    ),
    plot = actual_predicted_models_1_2,
    width = 14,
    height = 7,
    dpi = 300
  )
  
  actual_predicted_models_3_4 <- wrap_plots(
    actual_predicted_plots[["Model 3"]],
    actual_predicted_plots[["Model 4"]],
    ncol = 2
  ) +
    plot_annotation(
      title = "Actual and Predicted Values: Models 3 and 4",
      subtitle = "The dashed line represents perfect agreement"
    )
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section5_actual_vs_predicted_models_3_4.png"
    ),
    plot = actual_predicted_models_3_4,
    width = 14,
    height = 7,
    dpi = 300
  )
  
  actual_predicted_model_5 <- actual_predicted_plots[["Model 5"]] +
    labs(title = "Actual and Predicted Values: Model 5")
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section5_actual_vs_predicted_model_5.png"
    ),
    plot = actual_predicted_model_5,
    width = 8,
    height = 7,
    dpi = 300
  )
  
  # Residual distributions required by Task 2.5
  make_residual_distribution_plot <- function(model_label) {
    model_data <- prediction_data %>%
      filter(Model == model_label)
    
    residual_metrics <- residual_summary %>%
      filter(Model == model_label)
    
    ggplot(model_data, aes(x = Residual)) +
      geom_histogram(
        aes(y = after_stat(density)),
        bins = 25,
        fill = "grey70",
        colour = "white"
      ) +
      geom_density(colour = "black", linewidth = 1.05) +
      geom_vline(
        xintercept = 0,
        linetype = "dashed",
        colour = "red",
        linewidth = 0.8
      ) +
      labs(
        title = paste("Residual Distribution of", model_label),
        subtitle = paste0(
          "Mean = ",
          format(
            residual_metrics$Residual_Mean,
            scientific = TRUE,
            digits = 3
          ),
          " | SD = ", round(residual_metrics$Residual_SD, 4)
        ),
        x = "Residual",
        y = "Density"
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold", size = 16),
        axis.title = element_text(face = "bold"),
        panel.grid.minor = element_blank()
      )
  }
  
  residual_distribution_plots <- setNames(
    lapply(model_levels, make_residual_distribution_plot),
    model_levels
  )
  
  residual_distributions_models_1_2 <- wrap_plots(
    residual_distribution_plots[["Model 1"]],
    residual_distribution_plots[["Model 2"]],
    ncol = 2
  ) +
    plot_annotation(
      title = "Residual Distributions: Models 1 and 2",
      subtitle = "Each panel uses its own residual scale"
    )
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section5_residual_distributions_models_1_2.png"
    ),
    plot = residual_distributions_models_1_2,
    width = 14,
    height = 6.5,
    dpi = 300
  )
  
  residual_distributions_models_3_4 <- wrap_plots(
    residual_distribution_plots[["Model 3"]],
    residual_distribution_plots[["Model 4"]],
    ncol = 2
  ) +
    plot_annotation(
      title = "Residual Distributions: Models 3 and 4",
      subtitle = "Each panel uses its own residual scale"
    )
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section5_residual_distributions_models_3_4.png"
    ),
    plot = residual_distributions_models_3_4,
    width = 14,
    height = 6.5,
    dpi = 300
  )
  
  residual_distribution_model_5 <-
    residual_distribution_plots[["Model 5"]]
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section5_residual_distribution_model_5.png"
    ),
    plot = residual_distribution_model_5,
    width = 9,
    height = 6,
    dpi = 300
  )
  
  # Normal Q-Q plots required by Task 2.5
  make_residual_qq_plot <- function(model_label) {
    model_data <- prediction_data %>%
      filter(Model == model_label)
    
    ggplot(model_data, aes(sample = Residual)) +
      stat_qq(alpha = 0.70, size = 2) +
      stat_qq_line(colour = "red", linewidth = 0.9) +
      labs(
        title = paste("Normal Q-Q Plot of", model_label, "Residuals"),
        x = "Theoretical normal quantiles",
        y = "Sample residual quantiles"
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold", size = 16),
        axis.title = element_text(face = "bold"),
        panel.grid.minor = element_blank()
      )
  }
  
  residual_qq_plots <- setNames(
    lapply(model_levels, make_residual_qq_plot),
    model_levels
  )
  
  residual_qq_models_1_2 <- wrap_plots(
    residual_qq_plots[["Model 1"]],
    residual_qq_plots[["Model 2"]],
    ncol = 2
  ) +
    plot_annotation(
      title = "Normal Q-Q Diagnostics: Models 1 and 2",
      subtitle = paste(
        "Closer alignment with the reference line indicates",
        "greater consistency with normality"
      )
    )
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section5_residual_qq_models_1_2.png"
    ),
    plot = residual_qq_models_1_2,
    width = 14,
    height = 6.5,
    dpi = 300
  )
  
  residual_qq_models_3_4 <- wrap_plots(
    residual_qq_plots[["Model 3"]],
    residual_qq_plots[["Model 4"]],
    ncol = 2
  ) +
    plot_annotation(
      title = "Normal Q-Q Diagnostics: Models 3 and 4",
      subtitle = paste(
        "Closer alignment with the reference line indicates",
        "greater consistency with normality"
      )
    )
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section5_residual_qq_models_3_4.png"
    ),
    plot = residual_qq_models_3_4,
    width = 14,
    height = 6.5,
    dpi = 300
  )
  
  residual_qq_model_5 <- residual_qq_plots[["Model 5"]]
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section5_residual_qq_model_5.png"
    ),
    plot = residual_qq_model_5,
    width = 9,
    height = 6,
    dpi = 300
  )
  
  # Validation checks stored as one full-precision table
  checks <- data.frame(
    Check = c(
      "All five candidate models were evaluated",
      "Each model contains 201 fitted values and residuals",
      "Parameter counts include the intercept",
      "All required comparison measures are finite",
      "Residual means are approximately zero",
      "AIC and BIC select the same model"
    ),
    Passed = c(
      nrow(model_comparison) == 5,
      all(table(prediction_data$Model) == nrow(data)),
      all(
        model_comparison$Parameters ==
          sapply(models, function(fit) length(coef(fit)))
      ),
      all(is.finite(as.matrix(
        model_comparison %>%
          select(
            RSS,
            Residual_Variance,
            Log_Likelihood,
            AIC,
            BIC
          )
      ))),
      all(abs(residual_summary$Residual_Mean) < 1e-10),
      best_aic_model == best_bic_model
    ),
    row.names = NULL
  )
  
  list(
    results = list(
      selected_model_name = selected_model_name,
      selected_model_key = selected_model_key,
      tables = list(
        model_comparison = model_comparison,
        residual_summary = residual_summary,
        model_selection = model_selection,
        checks = checks
      )
    ),
    plots = list(
      information_criteria = information_criteria_plot,
      actual_predicted_models_1_2 = actual_predicted_models_1_2,
      actual_predicted_models_3_4 = actual_predicted_models_3_4,
      actual_predicted_model_5 = actual_predicted_model_5,
      residual_distributions_models_1_2 =
        residual_distributions_models_1_2,
      residual_distributions_models_3_4 =
        residual_distributions_models_3_4,
      residual_distribution_model_5 = residual_distribution_model_5,
      residual_qq_models_1_2 = residual_qq_models_1_2,
      residual_qq_models_3_4 = residual_qq_models_3_4,
      residual_qq_model_5 = residual_qq_model_5
    )
  )
}

section5_output <- run_section_5(
  models = models,
  data = eeg,
  graph_dir = graph_dir
)

analysis_results$section5 <- section5_output$results
plot_objects$section5 <- section5_output$plots
rm(section5_output)

# Section 6: Train-test evaluation and prediction intervals

run_section_6 <- function(
    data,
    selected_model_name,
    selected_model_key,
    model_formulas,
    graph_dir,
    seed = 123,
    training_fraction = 0.70
) {
  if (
    is.na(selected_model_name) ||
    is.na(selected_model_key) ||
    !selected_model_key %in% names(model_formulas)
  ) {
    stop("A valid selected model is required before Section 6.")
  }
  
  # Reproducible 70/30 split
  set.seed(seed)
  
  total_observations <- nrow(data)
  training_size <- floor(training_fraction * total_observations)
  
  training_index <- sample(
    seq_len(total_observations),
    size = training_size,
    replace = FALSE
  )
  
  testing_index <- setdiff(
    seq_len(total_observations),
    training_index
  )
  
  training_data <- data[
    training_index,
    ,
    drop = FALSE
  ]
  
  testing_data <- data[
    testing_index,
    ,
    drop = FALSE
  ]
  
  testing_data$Observation <- testing_index
  
  # One full-precision split-summary table only
  split_summary <- data.frame(
    Dataset = c("Training", "Testing", "Complete"),
    Observations = c(
      length(training_index),
      length(testing_index),
      total_observations
    ),
    Percentage = 100 * c(
      length(training_index),
      length(testing_index),
      total_observations
    ) / total_observations,
    row.names = NULL
  )
  
  # One split-assignment table instead of separate stored datasets
  split_assignment <- data.frame(
    Observation = seq_len(total_observations),
    Dataset = ifelse(
      seq_len(total_observations) %in% training_index,
      "Training",
      "Testing"
    ),
    row.names = NULL
  )
  
  # Refit the selected model using training data only
  selected_formula <- model_formulas[[selected_model_key]]
  
  training_model <- lm(
    selected_formula,
    data = training_data,
    model = FALSE,
    x = FALSE,
    y = FALSE
  )
  
  coefficient_matrix <- summary(training_model)$coefficients
  
  # One full-precision coefficient table only
  coefficient_summary <- data.frame(
    Term = rownames(coefficient_matrix),
    Estimate = coefficient_matrix[, "Estimate"],
    Standard_Error = coefficient_matrix[, "Std. Error"],
    row.names = NULL
  )
  
  # Test predictions and 95% prediction intervals
  prediction_matrix <- predict(
    training_model,
    newdata = testing_data,
    interval = "prediction",
    level = 0.95
  )
  
  # One full-precision testing-prediction table only
  prediction_table <- testing_data %>%
    mutate(
      Predicted = as.numeric(prediction_matrix[, "fit"]),
      Lower_95 = as.numeric(prediction_matrix[, "lwr"]),
      Upper_95 = as.numeric(prediction_matrix[, "upr"]),
      Residual = y - Predicted,
      Inside_95_Interval = y >= Lower_95 & y <= Upper_95,
      Interval_Width = Upper_95 - Lower_95
    ) %>%
    arrange(time)
  
  # Test-set performance measures
  test_rss <- sum(prediction_table$Residual^2)
  test_rmse <- sqrt(mean(prediction_table$Residual^2))
  test_mae <- mean(abs(prediction_table$Residual))
  
  test_total_sum_of_squares <- sum(
    (prediction_table$y - mean(prediction_table$y))^2
  )
  
  test_r_squared <- 1 - test_rss / test_total_sum_of_squares
  coverage_count <- sum(prediction_table$Inside_95_Interval)
  coverage_percentage <- 100 * mean(
    prediction_table$Inside_95_Interval
  )
  mean_interval_width <- mean(prediction_table$Interval_Width)
  
  # One full-precision performance table only
  performance_summary <- data.frame(
    Selected_Model = selected_model_name,
    Training_Observations = length(training_index),
    Testing_Observations = length(testing_index),
    Test_RSS = test_rss,
    Test_RMSE = test_rmse,
    Test_MAE = test_mae,
    Test_R_Squared = test_r_squared,
    Coverage_Count = coverage_count,
    Coverage_Total = length(testing_index),
    Coverage_Percentage = coverage_percentage,
    Mean_Interval_Width = mean_interval_width,
    row.names = NULL
  )
  
  # Required Task 2.7 prediction-interval figure
  prediction_interval_plot <- ggplot(
    prediction_table,
    aes(x = time)
  ) +
    geom_errorbar(
      aes(ymin = Lower_95, ymax = Upper_95),
      width = 0.0015,
      colour = "grey45",
      alpha = 0.65
    ) +
    geom_point(
      aes(y = Predicted, colour = "Predicted"),
      size = 2
    ) +
    geom_point(
      aes(y = y, colour = "Observed"),
      size = 2.2
    ) +
    scale_colour_manual(
      values = c(
        Observed = "#de2d26",
        Predicted = "#08519c"
      ),
      name = NULL
    ) +
    labs(
      title = paste0(
        selected_model_name,
        " Test Predictions with 95% Prediction Intervals"
      ),
      subtitle = paste0(
        "RMSE = ", round(test_rmse, 4),
        " | MAE = ", round(test_mae, 4),
        " | Coverage = ",
        coverage_count, "/", length(testing_index),
        " (", round(coverage_percentage, 2), "%)"
      ),
      x = "Time (seconds)",
      y = "Output EEG signal y",
      caption = paste(
        "Vertical error bars show 95% prediction intervals.",
        "Testing observations were not used to estimate the model."
      )
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", size = 18),
      axis.title = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      legend.position = "top"
    )
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section6_test_predictions_error_bars.png"
    ),
    plot = prediction_interval_plot,
    width = 12,
    height = 7,
    dpi = 300
  )
  
  # Supporting observed-versus-predicted figure
  value_limits <- range(
    c(prediction_table$y, prediction_table$Predicted),
    finite = TRUE
  )
  
  value_padding <- 0.03 * diff(value_limits)
  value_limits <- value_limits + c(
    -value_padding,
    value_padding
  )
  
  actual_predicted_plot <- ggplot(
    prediction_table,
    aes(x = y, y = Predicted)
  ) +
    geom_abline(
      intercept = 0,
      slope = 1,
      linetype = "dashed",
      colour = "red",
      linewidth = 0.9
    ) +
    geom_point(alpha = 0.70, size = 2.5) +
    coord_equal(
      xlim = value_limits,
      ylim = value_limits
    ) +
    labs(
      title = paste0(
        "Observed and Predicted Test Values: ",
        selected_model_name
      ),
      subtitle = paste0(
        "Test RMSE = ", round(test_rmse, 4),
        " | Test R-squared = ", round(test_r_squared, 4)
      ),
      x = "Observed test output y",
      y = "Predicted test output y-hat"
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", size = 18),
      axis.title = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section6_test_actual_vs_predicted.png"
    ),
    plot = actual_predicted_plot,
    width = 8,
    height = 7,
    dpi = 300
  )
  
  # One full-precision validation table only
  checks <- data.frame(
    Check = c(
      "The split contains all 201 observations",
      "Training and testing indices do not overlap",
      "The training set contains 140 observations",
      "The testing set contains 61 observations",
      "The model was fitted using training data only",
      "All predictions and interval limits are finite",
      "Every lower interval limit is below its upper limit",
      "Coverage count matches the interval indicator"
    ),
    Passed = c(
      length(training_index) + length(testing_index) ==
        total_observations,
      length(intersect(training_index, testing_index)) == 0,
      length(training_index) == 140,
      length(testing_index) == 61,
      nobs(training_model) == length(training_index),
      all(is.finite(as.matrix(
        prediction_table %>%
          select(Predicted, Lower_95, Upper_95)
      ))),
      all(prediction_table$Lower_95 < prediction_table$Upper_95),
      coverage_count == sum(prediction_table$Inside_95_Interval)
    ),
    row.names = NULL
  )
  
  list(
    results = list(
      selected_model_name = selected_model_name,
      seed = seed,
      training_fraction = training_fraction,
      training_model = training_model,
      tables = list(
        split_summary = split_summary,
        split_assignment = split_assignment,
        coefficients = coefficient_summary,
        predictions = prediction_table,
        performance = performance_summary,
        checks = checks
      )
    ),
    plots = list(
      prediction_intervals = prediction_interval_plot,
      actual_vs_predicted = actual_predicted_plot
    )
  )
}

section6_output <- run_section_6(
  data = eeg,
  selected_model_name =
    analysis_results$section5$selected_model_name,
  selected_model_key =
    analysis_results$section5$selected_model_key,
  model_formulas = model_formulas,
  graph_dir = graph_dir,
  seed = 123,
  training_fraction = 0.70
)

analysis_results$section6 <- section6_output$results
plot_objects$section6 <- section6_output$plots
rm(section6_output)

# Section 7: Rejection Approximate Bayesian Computation

run_section_7 <- function(
    data,
    selected_model_name,
    selected_model_key,
    models,
    model_formulas,
    graph_dir,
    seed = 456,
    simulations = 50000,
    acceptance_rate = 0.01,
    prior_se_multiplier = 3,
    chunk_size = 1000
) {
  if (
    is.na(selected_model_name) ||
    is.na(selected_model_key) ||
    !selected_model_key %in% names(models) ||
    !selected_model_key %in% names(model_formulas)
  ) {
    stop("A valid selected model is required before Section 7.")
  }
  
  if (
    simulations < 100 ||
    acceptance_rate <= 0 ||
    acceptance_rate >= 1 ||
    prior_se_multiplier <= 0 ||
    chunk_size < 1
  ) {
    stop("The ABC control values are not valid.")
  }
  
  selected_fit <- models[[selected_model_key]]
  selected_formula <- model_formulas[[selected_model_key]]
  coefficient_estimates <- coef(selected_fit)
  coefficient_matrix <- summary(selected_fit)$coefficients
  coefficient_standard_errors <- coefficient_matrix[, "Std. Error"]
  
  design_matrix <- model.matrix(
    selected_formula,
    data = data
  )
  
  if (!identical(colnames(design_matrix), names(coefficient_estimates))) {
    stop("The design-matrix columns do not match the coefficient order.")
  }
  
  # Select the two parameters with the largest absolute LS estimates
  selected_terms <- names(
    sort(
      abs(coefficient_estimates),
      decreasing = TRUE
    )
  )[1:2]
  
  fixed_terms <- setdiff(
    names(coefficient_estimates),
    selected_terms
  )
  
  format_parameter_label <- function(term_name) {
    term_labels <- c(
      `(Intercept)` = "Intercept",
      x4 = "x4",
      x2 = "x2",
      `I(x1^2)` = "x1^2",
      `I(x1^3)` = "x1^3",
      `I(x1^4)` = "x1^4",
      `I(x2^4)` = "x2^4",
      `I(x3^3)` = "x3^3",
      `I(x3^4)` = "x3^4"
    )
    
    if (term_name %in% names(term_labels)) {
      unname(term_labels[[term_name]])
    } else {
      term_name
    }
  }
  
  selected_parameter_labels <- vapply(
    selected_terms,
    format_parameter_label,
    character(1)
  )
  
  # Uniform priors centred on the LS estimates and extending +/- 3 SE
  prior_lower <- coefficient_estimates[selected_terms] -
    prior_se_multiplier * coefficient_standard_errors[selected_terms]
  
  prior_upper <- coefficient_estimates[selected_terms] +
    prior_se_multiplier * coefficient_standard_errors[selected_terms]
  
  # One full-precision prior table only
  prior_summary <- data.frame(
    Parameter = selected_parameter_labels,
    R_Term = selected_terms,
    Least_Squares_Estimate =
      as.numeric(coefficient_estimates[selected_terms]),
    Standard_Error =
      as.numeric(coefficient_standard_errors[selected_terms]),
    Prior_Lower = as.numeric(prior_lower),
    Prior_Upper = as.numeric(prior_upper),
    row.names = NULL
  )
  
  # Coefficients not selected for ABC remain fixed at their LS estimates
  fixed_parameter_summary <- data.frame(
    Parameter = vapply(
      fixed_terms,
      format_parameter_label,
      character(1)
    ),
    R_Term = fixed_terms,
    Fixed_Value = as.numeric(coefficient_estimates[fixed_terms]),
    row.names = NULL
  )
  
  # Residual noise is simulated using the selected model residual SD
  residual_standard_deviation <- sd(residuals(selected_fit))
  
  # Draw all candidate parameter pairs from the uniform priors
  set.seed(seed)
  
  prior_draw_matrix <- cbind(
    runif(
      simulations,
      min = prior_lower[1],
      max = prior_upper[1]
    ),
    runif(
      simulations,
      min = prior_lower[2],
      max = prior_upper[2]
    )
  )
  
  colnames(prior_draw_matrix) <- selected_terms
  
  # The fixed contribution is calculated once because these coefficients
  # do not change during the ABC simulations
  if (length(fixed_terms) > 0) {
    fixed_component <- as.numeric(
      design_matrix[, fixed_terms, drop = FALSE] %*%
        coefficient_estimates[fixed_terms]
    )
  } else {
    fixed_component <- rep(0, nrow(data))
  }
  
  observed_output <- data$y
  abc_distances <- numeric(simulations)
  
  # Process simulations in chunks to avoid storing one very large matrix
  chunk_starts <- seq(
    from = 1,
    to = simulations,
    by = chunk_size
  )
  
  for (chunk_start in chunk_starts) {
    chunk_end <- min(
      chunk_start + chunk_size - 1,
      simulations
    )
    
    chunk_index <- chunk_start:chunk_end
    current_size <- length(chunk_index)
    
    simulated_mean <- matrix(
      fixed_component,
      nrow = current_size,
      ncol = nrow(data),
      byrow = TRUE
    ) +
      outer(
        prior_draw_matrix[chunk_index, 1],
        design_matrix[, selected_terms[1]]
      ) +
      outer(
        prior_draw_matrix[chunk_index, 2],
        design_matrix[, selected_terms[2]]
      )
    
    simulated_output <- simulated_mean +
      matrix(
        rnorm(
          current_size * nrow(data),
          mean = 0,
          sd = residual_standard_deviation
        ),
        nrow = current_size,
        ncol = nrow(data)
      )
    
    simulation_errors <- sweep(
      simulated_output,
      MARGIN = 2,
      STATS = observed_output,
      FUN = "-"
    )
    
    abc_distances[chunk_index] <- sqrt(
      rowMeans(simulation_errors^2)
    )
  }
  
  # Rejection ABC: retain the closest 1% of simulations
  accepted_number <- max(
    1,
    floor(simulations * acceptance_rate)
  )
  
  distance_order <- order(abc_distances)
  accepted_index <- distance_order[
    seq_len(accepted_number)
  ]
  
  acceptance_threshold <- max(
    abc_distances[accepted_index]
  )
  
  accepted_parameter_matrix <- prior_draw_matrix[
    accepted_index,
    ,
    drop = FALSE
  ]
  
  # One full-precision table of accepted posterior samples
  accepted_samples <- data.frame(
    Simulation = accepted_index,
    Parameter_1 = accepted_parameter_matrix[, 1],
    Parameter_2 = accepted_parameter_matrix[, 2],
    Distance = abc_distances[accepted_index],
    row.names = NULL
  )
  
  names(accepted_samples)[2:3] <- paste0(
    "Accepted_",
    make.names(selected_parameter_labels)
  )
  
  # One full-precision posterior-summary table only
  posterior_summary <- bind_rows(lapply(seq_along(selected_terms), function(i) {
    posterior_values <- accepted_parameter_matrix[, i]
    posterior_limits <- quantile(
      posterior_values,
      probs = c(0.025, 0.975),
      names = FALSE
    )
    
    data.frame(
      Parameter = selected_parameter_labels[i],
      R_Term = selected_terms[i],
      Least_Squares_Estimate =
        as.numeric(coefficient_estimates[selected_terms[i]]),
      ABC_Mean = mean(posterior_values),
      ABC_Median = median(posterior_values),
      ABC_SD = sd(posterior_values),
      Lower_95 = posterior_limits[1],
      Upper_95 = posterior_limits[2],
      Interval_Includes_Zero =
        posterior_limits[1] <= 0 && posterior_limits[2] >= 0,
      row.names = NULL
    )
  }))
  
  posterior_correlation <- cor(
    accepted_parameter_matrix[, 1],
    accepted_parameter_matrix[, 2]
  )
  
  # One full-precision summary of the ABC run
  abc_run_summary <- data.frame(
    Selected_Model = selected_model_name,
    Simulations = simulations,
    Acceptance_Rate = acceptance_rate,
    Accepted_Simulations = accepted_number,
    Acceptance_Threshold_RMSE = acceptance_threshold,
    Prior_SE_Multiplier = prior_se_multiplier,
    Residual_SD_Used = residual_standard_deviation,
    Posterior_Correlation = posterior_correlation,
    row.names = NULL
  )
  
  # Sensitivity analysis using the same simulation set
  sensitivity_rates <- c(0.005, 0.01, 0.02)
  
  sensitivity_summary <- bind_rows(lapply(sensitivity_rates, function(rate) {
    sensitivity_number <- max(
      1,
      floor(simulations * rate)
    )
    
    sensitivity_index <- distance_order[
      seq_len(sensitivity_number)
    ]
    
    sensitivity_matrix <- prior_draw_matrix[
      sensitivity_index,
      ,
      drop = FALSE
    ]
    
    bind_rows(lapply(seq_along(selected_terms), function(i) {
      sensitivity_values <- sensitivity_matrix[, i]
      sensitivity_limits <- quantile(
        sensitivity_values,
        probs = c(0.025, 0.975),
        names = FALSE
      )
      
      data.frame(
        Acceptance_Rate = rate,
        Accepted_Simulations = sensitivity_number,
        Parameter = selected_parameter_labels[i],
        ABC_Mean = mean(sensitivity_values),
        ABC_Median = median(sensitivity_values),
        ABC_SD = sd(sensitivity_values),
        Lower_95 = sensitivity_limits[1],
        Upper_95 = sensitivity_limits[2],
        row.names = NULL
      )
    }))
  }))
  
  # Data used in the joint posterior plot
  joint_plot_data <- data.frame(
    Parameter_1 = accepted_parameter_matrix[, 1],
    Parameter_2 = accepted_parameter_matrix[, 2],
    row.names = NULL
  )
  
  joint_posterior_plot <- ggplot(
    joint_plot_data,
    aes(x = Parameter_1, y = Parameter_2)
  ) +
    geom_point(
      alpha = 0.35,
      size = 1.7
    ) +
    stat_density_2d(
      linewidth = 0.8
    ) +
    geom_vline(
      xintercept = coefficient_estimates[selected_terms[1]],
      linetype = "dashed",
      colour = "red",
      linewidth = 0.8
    ) +
    geom_hline(
      yintercept = coefficient_estimates[selected_terms[2]],
      linetype = "dashed",
      colour = "red",
      linewidth = 0.8
    ) +
    labs(
      title = paste0(
        "Joint ABC Posterior Distribution: ",
        selected_model_name
      ),
      subtitle = paste0(
        "Closest ", acceptance_rate * 100,
        "% of ", simulations,
        " simulations retained; posterior correlation = ",
        round(posterior_correlation, 3)
      ),
      x = paste0(
        selected_parameter_labels[1],
        " parameter"
      ),
      y = paste0(
        selected_parameter_labels[2],
        " parameter"
      ),
      caption = paste(
        "Dashed lines show the least-squares estimates.",
        "Contours show the concentration of accepted samples."
      )
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", size = 18),
      axis.title = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section7_abc_joint_posterior.png"
    ),
    plot = joint_posterior_plot,
    width = 9,
    height = 7,
    dpi = 300
  )
  
  # Data used in the two marginal posterior panels
  marginal_plot_data <- bind_rows(
    data.frame(
      Parameter = selected_parameter_labels[1],
      Value = accepted_parameter_matrix[, 1]
    ),
    data.frame(
      Parameter = selected_parameter_labels[2],
      Value = accepted_parameter_matrix[, 2]
    )
  )
  
  marginal_reference_data <- posterior_summary %>%
    select(
      Parameter,
      Least_Squares_Estimate,
      ABC_Mean
    ) %>%
    left_join(
      prior_summary %>%
        select(
          Parameter,
          Prior_Lower,
          Prior_Upper
        ),
      by = "Parameter"
    )
  
  marginal_posterior_plot <- ggplot(
    marginal_plot_data,
    aes(x = Value)
  ) +
    geom_histogram(
      aes(y = after_stat(density)),
      bins = 25,
      fill = "grey70",
      colour = "white"
    ) +
    geom_density(
      colour = "black",
      linewidth = 1
    ) +
    geom_vline(
      data = marginal_reference_data,
      aes(xintercept = Least_Squares_Estimate),
      inherit.aes = FALSE,
      linetype = "dashed",
      colour = "red",
      linewidth = 0.9
    ) +
    geom_vline(
      data = marginal_reference_data,
      aes(xintercept = ABC_Mean),
      inherit.aes = FALSE,
      linetype = "dotted",
      colour = "blue",
      linewidth = 0.9
    ) +
    geom_vline(
      data = marginal_reference_data,
      aes(xintercept = Prior_Lower),
      inherit.aes = FALSE,
      linetype = "longdash",
      colour = "grey35",
      linewidth = 0.7
    ) +
    geom_vline(
      data = marginal_reference_data,
      aes(xintercept = Prior_Upper),
      inherit.aes = FALSE,
      linetype = "longdash",
      colour = "grey35",
      linewidth = 0.7
    ) +
    facet_wrap(
      ~Parameter,
      scales = "free_x",
      ncol = 1
    ) +
    labs(
      title = paste0(
        "Marginal ABC Posterior Distributions: ",
        selected_model_name
      ),
      subtitle = paste(
        "Red dashed = least-squares estimate;",
        "blue dotted = ABC mean;",
        "grey dashed = prior bounds"
      ),
      x = "Parameter value",
      y = "Density"
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", size = 18),
      axis.title = element_text(face = "bold"),
      strip.text = element_text(face = "bold", size = 13),
      panel.grid.minor = element_blank()
    )
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section7_abc_marginal_posteriors.png"
    ),
    plot = marginal_posterior_plot,
    width = 9,
    height = 9,
    dpi = 300
  )
  
  # Supporting plot showing the rejection threshold
  distance_plot_data <- data.frame(
    Distance = abc_distances,
    Accepted = seq_len(simulations) %in% accepted_index,
    row.names = NULL
  )
  
  distance_distribution_plot <- ggplot(
    distance_plot_data,
    aes(x = Distance)
  ) +
    geom_histogram(
      bins = 50,
      fill = "grey70",
      colour = "white"
    ) +
    geom_vline(
      xintercept = acceptance_threshold,
      linetype = "dashed",
      colour = "red",
      linewidth = 1
    ) +
    labs(
      title = "Distribution of ABC Simulation Distances",
      subtitle = paste0(
        "The dashed line is the 1% rejection threshold: ",
        round(acceptance_threshold, 4)
      ),
      x = "RMSE distance between simulated and observed output",
      y = "Number of simulations"
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", size = 18),
      axis.title = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
  
  ggsave(
    filename = file.path(
      graph_dir,
      "section7_abc_distance_distribution.png"
    ),
    plot = distance_distribution_plot,
    width = 10,
    height = 6,
    dpi = 300
  )
  
  # Section 7 validation checks
  expected_selected_terms <- names(
    sort(
      abs(coefficient_estimates),
      decreasing = TRUE
    )
  )[1:2]
  
  checks <- data.frame(
    Check = c(
      "Exactly two parameters were selected",
      "The selected parameters have the two largest absolute LS estimates",
      "Each LS estimate lies inside its uniform prior",
      "All non-selected coefficients were fixed at their LS estimates",
      "All 50000 ABC distances are finite",
      "The closest 1 percent of simulations was retained",
      "All accepted parameter values lie inside their priors",
      "The posterior summary contains both selected parameters"
    ),
    Passed = c(
      length(selected_terms) == 2,
      identical(selected_terms, expected_selected_terms),
      all(
        coefficient_estimates[selected_terms] >= prior_lower &
          coefficient_estimates[selected_terms] <= prior_upper
      ),
      all(
        fixed_parameter_summary$Fixed_Value ==
          coefficient_estimates[fixed_terms]
      ),
      length(abc_distances) == simulations &&
        all(is.finite(abc_distances)),
      nrow(accepted_samples) == accepted_number,
      all(
        accepted_parameter_matrix[, 1] >= prior_lower[1] &
          accepted_parameter_matrix[, 1] <= prior_upper[1] &
          accepted_parameter_matrix[, 2] >= prior_lower[2] &
          accepted_parameter_matrix[, 2] <= prior_upper[2]
      ),
      nrow(posterior_summary) == 2
    ),
    row.names = NULL
  )
  
  list(
    results = list(
      selected_model_name = selected_model_name,
      seed = seed,
      simulations = simulations,
      acceptance_rate = acceptance_rate,
      prior_se_multiplier = prior_se_multiplier,
      selected_terms = selected_terms,
      fixed_terms = fixed_terms,
      tables = list(
        prior_summary = prior_summary,
        fixed_parameters = fixed_parameter_summary,
        accepted_samples = accepted_samples,
        posterior_summary = posterior_summary,
        run_summary = abc_run_summary,
        sensitivity_summary = sensitivity_summary,
        checks = checks
      )
    ),
    plots = list(
      joint_posterior = joint_posterior_plot,
      marginal_posteriors = marginal_posterior_plot,
      distance_distribution = distance_distribution_plot
    )
  )
}

section7_output <- run_section_7(
  data = eeg,
  selected_model_name =
    analysis_results$section5$selected_model_name,
  selected_model_key =
    analysis_results$section5$selected_model_key,
  models = models,
  model_formulas = model_formulas,
  graph_dir = graph_dir,
  seed = 456,
  simulations = 50000,
  acceptance_rate = 0.01,
  prior_se_multiplier = 3,
  chunk_size = 1000
)

# Store Section 7 results and plots
analysis_results$section7 <- section7_output$results
plot_objects$section7 <- section7_output$plots

# Remove only the temporary wrapper
rm(section7_output)
