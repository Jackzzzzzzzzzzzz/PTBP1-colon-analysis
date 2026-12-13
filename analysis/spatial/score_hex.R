# Figure 6D and S11D. Base R equivalent of stat_summary_hex with bins=c(100,40).
# The profile calculations use the original scores, independent of this display.
score_hex_bins <- function(df) {
  stopifnot(all(c("proxDist_rect", "serosaLum_rect", "value", "genotype") %in% names(df)),
            !anyNA(df$genotype), setequal(as.character(df$genotype), c("WT", "KO")))
  for (v in df[c("proxDist_rect", "serosaLum_rect", "value")]) {
    if (!is.numeric(v) || any(!is.finite(v)) || any(v < -1e-12 | v > 1+1e-12))
      stop("All unrolled coordinates and scores must lie in [0,1].")
  }
  # Hexagon centers form two staggered rectangular lattices. Select the
  # nearest center after scaling the axes to the requested bin widths.
  x <- 100 * df$proxDist_rect
  y <- 40 * df$serosaLum_rect / sqrt(3)
  x0 <- round(x)
  y0 <- round(y)
  x1 <- floor(x) + .5
  y1 <- floor(y) + .5
  even <- (x-x0)^2 + 3*(y-y0)^2 <= (x-x1)^2 + 3*(y-y1)^2
  i <- 2 * ifelse(even, x0, x1)
  j <- 2 * ifelse(even, y0, y1)
  # The source plot slightly pads the lower bin boundaries below zero,
  # then clips centers to [0,1]. Keep all input spots in unrolled_scores.csv.
  visible <- i > 0 & i <= 200 & j > 0 & j*sqrt(3) <= 80
  if (!all(visible))
    message("Hexagon map omits ", sum(!visible), " spots in boundary bins outside the axes.")
  groups <- data.frame(genotype = factor(df$genotype, c("WT", "KO")), i, j)
  vals <- data.frame(n_spots = rep(1L, nrow(df)), total = df$value)
  bins <- aggregate(vals[visible, ], groups[visible, ], sum)
  bins$proxDist_rect <- bins$i / 200
  bins$serosaLum_rect <- bins$j * sqrt(3) / 80
  bins$mean_score <- bins$total / bins$n_spots
  bins$total <- NULL
  bins[order(bins$genotype, bins$j, bins$i), ]
}

# Interpolate from #F5F5F5 to red in CIELAB, matching scale_fill_gradient.
# Both endpoints are above the linear toe of the Lab transfer function
# in X, Y and Z. A straight line in Lab is therefore also a straight line
# in cube-root XYZ. Use the standard linear sRGB to XYZ matrix (D65).
score_hex_colors <- function(value) {
  xyz <- matrix(c(.4124564, .3575761, .1804375,
                  .2126729, .7151522, .0721750,
                  .0193339, .1191920, .9503041), 3, 3, byrow = TRUE)
  grey <- ((245/255 + .055) / 1.055)^2.4
  endpoints <- rbind(c(grey, grey, grey), c(1, 0, 0))
  roots <- (endpoints %*% t(xyz))^(1/3)
  linear <- ((cbind(1-value, value) %*% roots)^3) %*% t(solve(xyz))
  linear[linear < 0] <- 0
  linear[linear > 1] <- 1
  srgb <- ifelse(linear <= .0031308, 12.92*linear, 1.055*linear^(1/2.4) - .055)
  grDevices::rgb(srgb[,1], srgb[,2], srgb[,3])
}

draw_score_hex <- function(df, state, path) {
  stopifnot(state %in% c("TAC", "Goblet"), grepl("[.]pdf$", path, ignore.case = TRUE))
  bins <- score_hex_bins(df)
  bins$state <- state
  bins$fill <- score_hex_colors(bins$mean_score)
  write.csv(bins, sub("[.]pdf$", ".csv", path, ignore.case = TRUE), row.names = FALSE)

  pdf(path, width = 9.5, height = 5.8, useDingbats = FALSE)
  on.exit(dev.off())
  layout(matrix(c(1,3,2,3), 2, byrow = TRUE), widths = c(7.4,1.2))
  par(oma = c(0,2.1,0,0), las = 1, mgp = c(2,.6,0), tcl = -.25, cex = .92)
  dx <- c(1,1,0,-1,-1,0,NA) / 200
  dy <- c(1,-1,-2,-1,1,2,NA) / (80*sqrt(3))
  for (g in c("WT", "KO")) {
    z <- bins[bins$genotype == g, ]
    par(mar = c(if (g == "KO") 3.4 else 1.2, 3.3, 1.8, .2))
    plot.new()
    plot.window(c(-.012,1.012), c(-.025,1.025), xaxs = "i", yaxs = "i", asp = .25)
    polygon(outer(dx, z$proxDist_rect, "+"), outer(dy, z$serosaLum_rect, "+"),
            col = z$fill, border = NA)
    axis(2, at = seq(0,1,.25), labels = sprintf("%.2f", seq(0,1,.25)), lwd = 0)
    title(main = g, line = .25, cex.main = 1)
    if (g == "KO") {
      axis(1, at = seq(0,1,.1), labels = sprintf("%.1f", seq(0,1,.1)), lwd = 0)
      title(xlab = "Proximal to distal (s)")
    }
  }
  mtext("Serosa to lumen (t)", side = 2, outer = TRUE, las = 0, line = .45)
  par(mar = c(9,1,9,1))
  plot.new()
  plot.window(c(0,1), c(0,1), xaxs = "i", yaxs = "i")
  gradient <- matrix(score_hex_colors(seq(1,0,length.out = 300)), ncol = 1)
  rasterImage(gradient, 0, 0, .26, 1)
  ticks <- seq(0,1,.25)
  axis(4, pos = .26, at = ticks, labels = sprintf("%.2f", ticks), cex.axis = .9, lwd = 0)
  title(main = paste(state, "score"), cex.main = .95, line = 1.2, adj = 0)
  invisible(bins)
}
