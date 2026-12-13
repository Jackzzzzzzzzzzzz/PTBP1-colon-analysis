# Figure 7K, S2 and S17. Plasma FITC-dextran, 4 h, seven mice per genotype.
# Calibration is conditional on the working range. No animal baseline subtraction.
OUT_DIR <- "results/validation/permeability"
PANEL_LABEL <- ""                  # Add panel letters when assembling the figure.
SHOW_EXACT_P <- FALSE               # FALSE: star annotation, matching the figures.
PLOT_TITLE <- "Intestinal permeability"
DILUTION_FACTOR <- 10
WORKING_MAX_UG_ML <- 0.15
WIDTH_IN <- 3.30
HEIGHT_IN <- 3.35
POINT_SIZE <- 11
COLOURS <- c(WT = "#65C7CD", KO = "#EE9385")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
raw <- data.frame(
  mouse = c(paste0("WT-", 1:7), paste0("KO-", 1:7)),
  genotype = rep(c("WT", "KO"), each = 7),
  rfu_4h = c(40708, 56611, 37053, 39254, 39061, 42470, 46270,
             72902, 55466, 48440, 48109, 45060, 63083, 78206),
  stringsAsFactors = FALSE
)
standards <- data.frame(
  concentration_ug_ml = rep(c(0.6, 0.3, 0.15, 0.075, 0.0375, 0), each = 2),
  replicate = rep(1:2, 6),
  rfu = c(319461, 317644, 178334, 181880, 95067, 94177,
          54330, 53724, 34945, 34232, 16537, 15177)
)
standards$used_in_working_fit <- standards$concentration_ug_ml <= WORKING_MAX_UG_ML
working_fit <- lm(rfu ~ concentration_ug_ml, data = standards,
                  subset = used_in_working_fit)
full_fit <- lm(rfu ~ concentration_ug_ml, data = standards)
slope <- unname(coef(working_fit)[2])
intercept <- unname(coef(working_fit)[1])
stopifnot(slope > 0, !anyNA(raw), !anyDuplicated(raw$mouse),
          all(table(raw$genotype) == 7))

# ---- Four-hour endpoint only -----------------------------------------------
# C4 = dilution * (RFU4 - calibration intercept) / calibration slope.
data_4h <- raw[c("mouse", "genotype", "rfu_4h")]
data_4h$genotype <- factor(data_4h$genotype, levels = c("WT", "KO"))
data_4h$plate_concentration_ug_ml <- (data_4h$rfu_4h - intercept) / slope
data_4h$dilution_factor <- DILUTION_FACTOR
data_4h$concentration_ug_ml <- data_4h$plate_concentration_ug_ml * DILUTION_FACTOR

wt <- data_4h$concentration_ug_ml[data_4h$genotype == "WT"]
ko <- data_4h$concentration_ug_ml[data_4h$genotype == "KO"]
welch <- t.test(ko, wt, alternative = "two.sided", paired = FALSE,
                var.equal = FALSE, conf.level = 0.95)
raw_welch <- t.test(raw$rfu_4h[raw$genotype == "KO"],
                    raw$rfu_4h[raw$genotype == "WT"], var.equal = FALSE)
stopifnot(isTRUE(all.equal(welch$p.value, raw_welch$p.value, tolerance = 1e-10)))

group_summary <- data.frame(
  genotype = c("WT", "KO"), n = c(length(wt), length(ko)),
  mean_ug_ml = c(mean(wt), mean(ko)), sd_ug_ml = c(sd(wt), sd(ko))
)
statistics <- data.frame(
  endpoint_h = 4, baseline_subtracted = FALSE,
  test = "Two-sided unpaired Welch t test", contrast = "KO minus WT",
  difference_ug_ml = mean(ko) - mean(wt),
  CI95_low_ug_ml = unname(welch$conf.int[1]),
  CI95_high_ug_ml = unname(welch$conf.int[2]),
  t = unname(welch$statistic), df = unname(welch$parameter),
  p_unadjusted = welch$p.value
)
calibration_summary <- data.frame(
  fit = c("working_0_to_0.15", "full_range_0_to_0.6"),
  intercept_rfu = c(intercept, unname(coef(full_fit)[1])),
  slope_rfu_per_ug_ml = c(slope, unname(coef(full_fit)[2])),
  R_squared = c(summary(working_fit)$r.squared, summary(full_fit)$r.squared)
)
standards$residual_full_fit_rfu <- residuals(full_fit)
standards$residual_working_fit_rfu <- NA_real_
standards$residual_working_fit_rfu[standards$used_in_working_fit] <- residuals(working_fit)
write_out <- function(x, filename) write.csv(x, file.path(OUT_DIR, filename), row.names = FALSE)

write_out(standards, "standards_and_residuals.csv")
write_out(calibration_summary, "calibration_summary.csv")
write_out(data_4h, "FITC_4h_per_mouse.csv")
write_out(group_summary, "FITC_4h_mean_SD.csv")
write_out(statistics, "FITC_4h_Welch_test.csv")
write_out(data.frame(WT = wt, KO = ko), "FITC_4h_Prism_columns.csv")

# ---- Plot: dots, dashed mean, and solid SD whiskers ---------------------------
significance_label <- function(p) {
  if (p < .0001) "****" else if (p < .001) "***" else if (p < .01) "**" else if (p < .05) "*" else "ns"
}
annotation <- if (SHOW_EXACT_P) sprintf("P = %.4f", welch$p.value) else significance_label(welch$p.value)
offsets <- c(-.075, .025, .090, -.020, .065, -.090, 0)
data_4h$x_plot <- as.integer(data_4h$genotype) + rep(offsets, 2)

draw_dotplot <- function() {
  par(mar = c(3.3, 4.5, 3.5, .65), mgp = c(2.8, .6, 0),
      family = "sans", font.axis = 2, font.lab = 2, font.main = 2,
      cex.axis = 1.04, cex.lab = 1.04, cex.main = 1.05,
      las = 1, tcl = -.22, lwd = 1.0, xaxs = "i", yaxs = "i")
  max_observed <- max(data_4h$concentration_ug_ml,
                      group_summary$mean_ug_ml + group_summary$sd_ug_ml)
  bracket_y <- max(1.29, max_observed + .085)
  label_y <- bracket_y + .05
  y_max <- max(1.5, label_y + .09)
  plot(NA, xlim = c(.55, 2.45), ylim = c(0, y_max), axes = FALSE,
       xlab = "", ylab = "", main = PLOT_TITLE)
  axis(1, at = 1:2, labels = c("WT", "KO"), lwd = 0, lwd.ticks = 1.0)
  ticks <- if (y_max <= 1.5) seq(0, 1.5, .5) else pretty(c(0, y_max), n = 4)
  ticks <- ticks[ticks >= 0 & ticks <= y_max]
  axis(2, at = ticks, labels = sprintf("%.1f", ticks), lwd = 0, lwd.ticks = 1.0)
  segments(.55, 0, 2.45, 0, lwd = 1.0)
  segments(.55, 0, .55, y_max, lwd = 1.0)
  title(ylab = expression(bold("Plasma FITC-dextran (" * mu * "g/mL)")), line = 2.8)
  # Solid vertical SD stem and caps; a dashed horizontal line denotes the mean.
  for (i in 1:2) {
    m <- group_summary$mean_ug_ml[i]
    s <- group_summary$sd_ug_ml[i]
    segments(i, m - s, i, m + s, lwd = 1.0)
    segments(i - .13, m - s, i + .13, m - s, lwd = 1.0)
    segments(i - .13, m + s, i + .13, m + s, lwd = 1.0)
    segments(i - .19, m, i + .19, m, lty = 2, lwd = 1.0)
  }
  points(data_4h$x_plot, data_4h$concentration_ug_ml,
         pch = 16, cex = .82, col = COLOURS[as.character(data_4h$genotype)])
  lines(c(1, 1, 2, 2), c(bracket_y - .05, bracket_y, bracket_y, bracket_y - .05), lwd = 1.0)
  text(1.5, label_y, labels = annotation, font = 2,
       cex = if (SHOW_EXACT_P) .88 else 1.25, adj = c(.5, 0))
  if (nzchar(PANEL_LABEL)) {
    mtext(PANEL_LABEL, side = 3, line = 2.05, adj = -.26, font = 2, cex = 1.35, xpd = NA)
  }
}

file_stem <- "Figure7K_FITC_n7_4h_no_baseline"
pdf_path <- file.path(OUT_DIR, paste0(file_stem, ".pdf"))
pdf(pdf_path, width = WIDTH_IN, height = HEIGHT_IN, pointsize = POINT_SIZE,
    family = "Helvetica", useDingbats = FALSE, paper = "special")
tryCatch(draw_dotplot(), finally = dev.off())
if (capabilities("png")) {
  png(file.path(OUT_DIR, paste0(file_stem, ".png")), width = WIDTH_IN,
      height = HEIGHT_IN, units = "in", res = 600, pointsize = POINT_SIZE)
  tryCatch(draw_dotplot(), finally = dev.off())
}
print(group_summary)
print(statistics)
# Reference values are used only to check the computation after export.
stopifnot(round(statistics$difference_ug_ml, 3) == .298,
          round(statistics$CI95_low_ug_ml, 3) == .060,
          round(statistics$CI95_high_ug_ml, 3) == .536,
          round(statistics$p_unadjusted, 4) == .0195)
