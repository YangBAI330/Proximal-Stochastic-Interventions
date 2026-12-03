#!/usr/bin/env Rscript
# Usage: Rscript plot_coverage.R results/YYYY-MM-DD_HH-MM-SS/summary.csv coverage.png [method1,method2,...]
# Draws pointwise Monte Carlo uncertainty, not fitted-estimator confidence bands.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) stop("Supply a summary.csv path and optionally a PNG/PDF output path and comma-separated methods.")
tab <- read.csv(args[1L], stringsAsFactors = FALSE)
out <- if (length(args) >= 2L) args[2L] else "coverage.png"
required <- c("scenario", "delta", "n", "method", "target", "coverage",
              "coverage_mc_lower", "coverage_mc_upper")
if (!all(required %in% names(tab))) stop("Input is not a simulation summary table.")
if (length(args) >= 3L) {
  chosen <- strsplit(args[3L], ",", fixed = TRUE)[[1L]]
  if (any(!chosen %in% tab$method)) stop("Unknown requested plot method.")
  tab <- tab[tab$method %in% chosen, ]
  tab$method <- factor(tab$method, levels = chosen)
  tab <- tab[order(tab$method), ]
  tab$method <- as.character(tab$method)
}
targets <- c("PIIE", "PIDE", "PIE")
methods <- unique(tab$method)
colors <- setNames(grDevices::hcl.colors(length(methods), "Dark 3"), methods)
main_colors <- c(PDML_minimax_RKHS = "#0072B2", Oracle_known_bridges = "#333333",
                 Oracle_DH2020_U = "#009E73", DH2020_proxies = "#E69F00", DH2020_X = "#D55E00")
colors[intersect(names(main_colors), methods)] <- main_colors[intersect(names(main_colors), methods)]
labels <- setNames(gsub("_", " ", methods, fixed = TRUE), methods)
main_labels <- c(PDML_minimax_RKHS = "Proximal RKHS PDML", Oracle_known_bridges = "Known-bridge oracle",
                 Oracle_DH2020_U = "Diaz-Hejazi + U (oracle)",
                 DH2020_proxies = "Diaz-Hejazi + X,Z,W", DH2020_X = "Diaz-Hejazi + X")
labels[intersect(names(main_labels), methods)] <- main_labels[intersect(names(main_labels), methods)]
shapes <- setNames(rep(c(16, 17, 15, 18, 1, 2, 0, 5, 6), length.out = length(methods)), methods)
is_png <- tolower(tools::file_ext(out)) == "png"
if (is_png) {
  if (length(unique(paste(tab$scenario, tab$delta))) != 1L)
    stop("PNG output needs one scenario/delta; use PDF for multiple pages.")
  grDevices::png(out, width = 1800, height = 1050, res = 150)
} else grDevices::pdf(out, width = 12, height = 7, onefile = TRUE)
for (scenario in unique(tab$scenario)) for (delta in unique(tab$delta[tab$scenario == scenario])) {
  z <- tab[tab$scenario == scenario & tab$delta == delta, ]
  layout(matrix(c(1, 2, 3, 4, 4, 4), nrow = 2, byrow = TRUE), heights = c(4, 1.6))
  par(mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))
  ns <- sort(unique(z$n))
  for (target in targets) {
    plot(NA, xlim = c(.6, length(ns) + .4), ylim = c(0, 1.02),
         xaxt = "n", xlab = "Sample size", ylab = "95% CI coverage", main = target)
    axis(1, seq_along(ns), labels = ns)
    abline(h = .95, lty = 2, col = "gray40")
    for (j in seq_along(methods)) {
      q <- z[z$target == target & z$method == methods[j], ]
      q <- q[order(q$n), ]
      if (!nrow(q)) next
      x <- match(q$n, ns) + (j - (length(methods) + 1) / 2) * .045
      arrows(x, q$coverage_mc_lower, x, q$coverage_mc_upper,
             angle = 90, code = 3, length = .045, col = colors[j], lwd = 1.3)
      lines(x, q$coverage, type = "b", col = colors[j], pch = shapes[j], cex = 1, lwd = 1.5)
    }
  }
  note <- if ("same_as_proximal_target" %in% names(z) &&
              any(!z$same_as_proximal_target, na.rm = TRUE))
    " (method-specific causal targets)" else " (common causal targets)"
  mtext(paste0("Scenario: ", scenario, "   delta = ", delta, note), side = 3,
        outer = TRUE, line = .2, font = 2)
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center", legend = labels, col = colors,
         pch = shapes, lty = 1, lwd = 1.5, ncol = 2, cex = 1, bty = "n")
  text(.5, .08, "Bars: 95% Monte Carlo Wilson intervals. Dashed line: nominal 95% coverage.", cex = .85)
}
invisible(dev.off())
cat("Wrote", normalizePath(out), "\n")
