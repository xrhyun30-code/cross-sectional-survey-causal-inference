#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript R/plot_dag.R <output PNG>")

png(args[[1L]], width = 2700, height = 1800, res = 300)
par(mar = c(0, 0, 0, 0))
plot.new()
plot.window(xlim = c(0, 10), ylim = c(0, 6.4), xaxs = "i", yaxs = "i")

edge <- "#364152"
ellipse <- function(cx, cy, rx, ry, fill) {
  theta <- seq(0, 2 * pi, length.out = 200)
  polygon(cx + rx * cos(theta), cy + ry * sin(theta),
          col = fill, border = edge, lwd = 2)
}

# Draw the common-cause arrows outside the nodes, including a lower bypass.
arrows(3.55, 2.85, 4.18, 2.65, length = 0.10, lwd = 1.8, col = "#465467")
lines(c(3.30, 3.65, 7.75), c(2.15, 1.42, 1.42), lwd = 1.8, col = "#465467")
arrows(7.75, 1.42, 7.80, 2.21, length = 0.10, lwd = 1.8, col = "#465467")
arrows(5.35, 4.50, 5.35, 3.23, length = 0.10, lwd = 1.8, col = "#9A6700")
arrows(6.34, 4.68, 7.96, 3.15, length = 0.10, lwd = 1.8, col = "#9A6700")
arrows(6.53, 2.65, 7.37, 2.65, length = 0.10, lwd = 2.2, col = "#176B45")

rect(0.35, 2.15, 3.55, 3.85, col = "#E8F0F7", border = edge, lwd = 2)
ellipse(5.35, 5.10, 1.55, 0.58, "#FFF0D8")
ellipse(5.35, 2.65, 1.18, 0.58, "#E5F4EA")
ellipse(8.55, 2.65, 1.18, 0.58, "#FCE8E6")
text(1.95, 3.00, "Measured covariates\n(age, sex, socioeconomic status,\nsmoking, alcohol use, walking)",
     cex = 0.83, col = "#182230")
text(5.35, 5.10, "Prior adiposity / health liability\n(unmeasured)", cex = 0.86, col = "#182230")
text(5.35, 2.65, "Sleep irregularity\n(A)", cex = 0.95, col = "#182230")
text(8.55, 2.65, "Current obesity\n(Y)", cex = 0.95, col = "#182230")
text(5, 6.05, "Conceptual DAG for the empirical illustration",
     font = 2, cex = 1.05, col = "#182230")
text(5, 0.48,
     "The A → Y arrow is the target direction, not an identified effect in this cross-sectional study.",
     cex = 0.72, col = "#475467")
dev.off()
