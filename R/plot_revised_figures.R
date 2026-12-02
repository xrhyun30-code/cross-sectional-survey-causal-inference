#!/usr/bin/env Rscript

sim_dir <- Sys.getenv("SIMULATION_OUTPUT_DIR", "output/simulation_agreement")
primary_dir <- Sys.getenv("KNHANES_PRIMARY_OUT", "output/knhanes_primary")
additional_dir <- Sys.getenv("KNHANES_EXTRA_OUT", "output/knhanes_additional")
figure_dir <- Sys.getenv("FIGURE_OUTPUT_DIR", "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

read_result <- function(path) {
  if (!file.exists(path)) stop("Required analysis output not found: ", path)
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

replicates <- read_result(file.path(sim_dir, "primary_replicates.csv"))
thresholds <- read_result(file.path(sim_dir, "primary_agreement_thresholds.csv"))
agreement <- read_result(file.path(sim_dir, "primary_agreement_summary.csv"))
estimates <- read_result(file.path(primary_dir, "estimates.csv"))
ps_models <- read_result(file.path(additional_dir, "KNHANES_PS_models.csv"))
mice <- read_result(file.path(additional_dir, "KNHANES_MICE_pooled.csv"))
sensitivity <- read_result(file.path(primary_dir, "sensitivity_estimates.csv"))

scenario_order <- c(
  "S1", "S2", "S3a_mild", "S3a_moderate", "S3a_strong",
  "S3b", "S3c", "S4", "S5", "S6"
)
scenario_labels <- c(
  S1 = "S1", S2 = "S2", S3a_mild = "S3a mild",
  S3a_moderate = "S3a moderate", S3a_strong = "S3a strong",
  S3b = "S3b", S3c = "S3c", S4 = "S4", S5 = "S5", S6 = "S6"
)
scenario_class <- c(
  S1 = "Measured confounding", S2 = "Measured confounding",
  S3a_mild = "Outcome nonlinearity",
  S3a_moderate = "Outcome nonlinearity",
  S3a_strong = "Outcome nonlinearity",
  S3b = "Dual-model misspecification",
  S3c = "Propensity-score nonlinearity",
  S4 = "Limited positivity",
  S5 = "Unmeasured confounding",
  S6 = "Prior outcome liability"
)
class_colors <- c(
  "Measured confounding" = "#3B6FB6",
  "Outcome nonlinearity" = "#278A75",
  "Dual-model misspecification" = "#D07A22",
  "Propensity-score nonlinearity" = "#7C62A3",
  "Limited positivity" = "#B59A22",
  "Unmeasured confounding" = "#B54A4A",
  "Prior outcome liability" = "#555555"
)

joint <- thresholds[
  thresholds$disagreement_limit_pp == 1 &
    thresholds$high_error_threshold_pp == 5,
]
joint <- joint[match(scenario_order, joint$scenario), ]
agreement <- agreement[match(scenario_order, agreement$scenario), ]

png(file.path(figure_dir, "Figure2.png"), width = 3600, height = 2100, res = 300)
layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE),
       widths = c(1.3, 1), heights = c(4, 1.15))
par(mar = c(5, 5, 3, 1), cex.axis = 0.85, cex.lab = 0.95)
plot(
  replicates$D_primary_pp, replicates$E_primary_pp,
  xlim = c(0, max(replicates$D_primary_pp, na.rm = TRUE)),
  ylim = c(0, max(replicates$E_primary_pp, na.rm = TRUE) * 1.16),
  pch = 16, cex = 0.32,
  col = adjustcolor(class_colors[scenario_class[replicates$scenario]], alpha.f = 0.2),
  xlab = expression("Estimator disagreement, " * D[r] * " (percentage points)"),
  ylab = expression("Maximum absolute error, " * E[r] * " (percentage points)"),
  main = "A. Replicate-level agreement and error"
)
abline(v = 1, h = 5, lty = 2, col = "gray35")
text(2, max(replicates$E_primary_pp, na.rm = TRUE) * 1.12,
     "Reference thresholds: D < 1, E >= 5", adj = c(0, 1), cex = 0.8)

par(mar = c(5, 8, 3, 2), cex.axis = 0.82, cex.lab = 0.95)
y <- rev(seq_along(scenario_order))
p_joint <- joint$prop_low_disagreement_high_error
p_miss <- agreement$prop_all_primary_cis_miss_fpc
plot(
  p_joint, y, xlim = c(0, 1.03), ylim = c(0.4, length(y) + 0.6),
  yaxt = "n", pch = 19, col = "#B54A4A",
  xlab = "Proportion of replicates", ylab = "",
  main = "B. Joint diagnostic rates"
)
axis(2, at = y, labels = scenario_labels[scenario_order], las = 1, cex.axis = 0.8)
points(p_miss, y - 0.18, pch = 17, col = "#3B6FB6")
par(mar = c(0, 5, 0, 1))
plot.new()
legend("topleft", legend = names(class_colors), col = class_colors,
       pch = 16, pt.cex = 0.8, cex = 0.7, ncol = 2, bty = "n")
par(mar = c(0, 1, 0, 1))
plot.new()
legend(
  "topleft",
  legend = c("D < 1 and E >= 5",
             "All three 95% CIs miss the truth"),
  pch = c(19, 17), col = c("#B54A4A", "#3B6FB6"),
  cex = 0.75, bty = "n"
)
dev.off()

primary <- estimates[estimates$analysis == "Primary (untruncated)", ]
primary_labels <- c(
  crude_rd = "Crude",
  standardization_rd = "Standardization",
  ipw_rd = "IPW (survey-weighted PS)",
  aipw_rd = "AIPW (survey-weighted PS)"
)
primary <- primary[match(names(primary_labels), primary$measure), ]
primary$label <- unname(primary_labels[primary$measure])
primary$group <- "Primary complete-case"

truncated <- estimates[
  grepl("winsorized", estimates$analysis),
]
truncated$label <- ifelse(
  truncated$measure == "ipw_rd", "IPW (1st/99th pct)",
  "AIPW (1st/99th pct)"
)
truncated$group <- "Truncated weights"

unweighted <- ps_models[
  ps_models$ps_model == "unweighted" &
    ps_models$estimator %in% c("ipw_rd", "aipw_rd"),
]
unweighted$measure <- unweighted$estimator
unweighted$label <- ifelse(
  unweighted$measure == "ipw_rd", "IPW (unweighted PS)",
  "AIPW (unweighted PS)"
)
unweighted$group <- "Unweighted propensity model"

mice$label <- paste0(
  c(crude_rd = "Crude", standardization_rd = "Standardization",
    ipw_rd = "IPW", aipw_rd = "AIPW")[mice$measure],
  " (multiple imputation)"
)
mice$measure <- paste0("MICE_", mice$measure)
mice$group <- "Multiple imputation"

age_spline <- sensitivity[
  sensitivity$id == "A3" &
    sensitivity$measure %in% c("standardization_rd", "ipw_rd", "aipw_rd"),
]
age_spline$label <- paste0(
  c(standardization_rd = "Standardization", ipw_rd = "IPW", aipw_rd = "AIPW")[
    age_spline$measure
  ],
  " (age spline)"
)
age_spline$group <- "Flexible age model"

plot_rows <- function(data, estimate, lower, upper) {
  data.frame(
    label = data$label, group = data$group,
    estimate = data[[estimate]], lower = data[[lower]], upper = data[[upper]]
  )
}
plot_data <- rbind(
  plot_rows(primary, "est", "lo", "hi"),
  plot_rows(truncated, "est", "lo", "hi"),
  plot_rows(unweighted, "estimate", "lower", "upper"),
  plot_rows(mice, "estimate", "lower", "upper"),
  plot_rows(age_spline, "est", "lo", "hi")
)
plot_data[c("estimate", "lower", "upper")] <-
  plot_data[c("estimate", "lower", "upper")] * 100
plot_colors <- c(
  "Primary complete-case" = "#333333",
  "Truncated weights" = "#B54A4A",
  "Unweighted propensity model" = "#D07A22",
  "Multiple imputation" = "#3B6FB6",
  "Flexible age model" = "#278A75"
)

png(file.path(figure_dir, "Figure3.png"), width = 3200, height = 2200, res = 300)
layout(matrix(c(1, 2), nrow = 1), widths = c(3.4, 2.1))
par(mar = c(5, 12, 3, 1), cex.axis = 0.85, cex.lab = 1)
plot(
  plot_data$estimate, rev(seq_len(nrow(plot_data))),
  xlim = range(c(plot_data$lower, plot_data$upper, 0), finite = TRUE),
  ylim = c(0.4, nrow(plot_data) + 0.6),
  yaxt = "n", xaxt = "n", pch = 19,
  col = plot_colors[plot_data$group],
  xlab = "Prevalence difference (percentage points; 95% CI)",
  ylab = "", main = "KNHANES 2020"
)
axis(1, at = seq(-5, 15, by = 5))
axis(2, at = rev(seq_len(nrow(plot_data))), labels = plot_data$label,
     las = 1, cex.axis = 0.8)
abline(v = 0, lty = 2, col = "gray45")
segments(plot_data$lower, rev(seq_len(nrow(plot_data))),
         plot_data$upper, rev(seq_len(nrow(plot_data))),
         col = plot_colors[plot_data$group], lwd = 1.5)
points(plot_data$estimate, rev(seq_len(nrow(plot_data))),
       pch = 19, col = plot_colors[plot_data$group])
par(mar = c(5, 0, 3, 1))
plot.new()
legend("center", legend = names(plot_colors), col = plot_colors,
       pch = 19, cex = 0.9, bty = "n", title = "Analysis")
dev.off()
