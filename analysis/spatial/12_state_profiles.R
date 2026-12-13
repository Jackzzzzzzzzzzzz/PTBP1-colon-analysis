# S11. Mouse-level state projection summaries and score maps.
# Keep the original state names only at the input boundary.
profiles <- function(df, scores, coordinate, axis) {
  b <- cut(df[[coordinate]], seq(0,1,.1), labels = FALSE, include.lowest = TRUE)
  x <- data.frame(sample_id = df$sample_id, genotype = df$genotype, bin = b)
  one <- function(state) {
    a <- aggregate(scores[[state]], x, mean)
    names(a)[4] <- "mouse_mean"
    a$state <- state
    a$axis <- axis
    a
  }
  per_mouse <- do.call(rbind, lapply(names(scores), one))
  groups <- split(per_mouse, interaction(per_mouse$genotype, per_mouse$state, drop = TRUE))
  raw <- lapply(groups, function(g) {
    do.call(rbind, lapply(split(g, g$bin), function(z) {
      y <- z$mouse_mean
      data.frame(genotype = z$genotype[1], state = z$state[1], axis = axis,
                 position = (z$bin[1] - .5)/10, n = length(y),
                 score = mean(y), sem = sd(y)/sqrt(length(y)))
    }))
  })
  smooth <- lapply(raw, function(z) {
    z <- z[order(z$position), ]
    grid <- if (nrow(z) >= 4) seq(min(z$position), max(z$position), length.out = 200) else z$position
    sm <- function(y) {
      if (nrow(z) < 4) return(y)
      fit <- loess(y ~ position, data = z, degree = 2, span = .75)
      as.numeric(predict(fit, newdata = data.frame(position = grid)))
    }
    # The source display gives single-mouse bins zero ribbon width.
    # Retain NA for undefined SEM in the exported statistics.
    se <- ifelse(is.na(z$sem), 0, z$sem)
    lower <- pmax(0, sm(pmax(z$score - se, 0)))
    upper <- pmax(lower, sm(z$score + se))
    data.frame(genotype = z$genotype[1], state = z$state[1], axis = axis,
               position = grid, score = pmax(0, sm(z$score)),
               lower = lower, upper = upper)
  })
  list(mouse = per_mouse, summary = do.call(rbind, raw), smooth = do.call(rbind, smooth))
}

# This route uses the same input checks and normalization as the score export.
# The 18,505-spot fingerprint protects against an incomplete or unrelated map.
read_score_table <- function(path, transfer) {
  tab <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (anyDuplicated(names(tab)) || !all(c("spot_id", "sample_id", transfer$fields) %in% names(tab)) ||
      anyDuplicated(tab$spot_id) || anyNA(tab$spot_id) || anyNA(tab$sample_id))
    stop("Expected unique spot IDs, sample IDs and all eleven prediction columns in ", path)
  rownames(tab) <- tab$spot_id
  ids <- transfer$spot_keys(tab)
  scores <- transfer$normalize(as.matrix(tab[transfer$fields]), ids$spot_id)
  data.frame(sample_id = ids$sample_id, scores, row.names = ids$spot_id, check.names = FALSE)
}

align_scores <- function(df, md, transfer) {
  required <- c("spot", "sample_id", "genotype", "proxDist_rect", "serosaLum_rect")
  if (!all(required %in% names(df)) || anyNA(df[required]) || anyDuplicated(df$spot) ||
      !setequal(df$sample_id, c("WT_713", "WT_699", "WT_698", "KO_685", "KO_709", "KO_697")) ||
      any(df$genotype != sub("_.*", "", df$sample_id)) ||
      any(sub("_[^_]+$", "", df$spot) != df$sample_id))
    stop("Check spot IDs, six sample IDs and genotypes in the unrolled coordinates.")
  coords <- as.matrix(df[c("proxDist_rect", "serosaLum_rect")])
  if (!is.numeric(coords) || any(!is.finite(coords)) || any(coords < 0 | coords > 1))
    stop("Unrolled s and t must lie in [0, 1].")
  if (!all(c("sample_id", transfer$fields) %in% names(md)) ||
      !all(df$spot %in% rownames(md)) ||
      !identical(as.character(md[df$spot, "sample_id"]), as.character(df$sample_id)))
    stop("Prediction columns or assigned spot IDs do not match the state transfer.")
  a <- transfer$normalize(as.matrix(md[df$spot, transfer$fields, drop = FALSE]), df$spot)
  colnames(a) <- transfer$states
  a
}

# Base R rendering for the two-table workflow. Both modes use the same fitted
# curves, mouse-level summaries, colors and spot scores.
draw_profiles <- function(z, selected, colors, path) {
  horizontal <- z$axis[1] == "s"
  pdf(path, width = 9.5, height = 5, useDingbats = FALSE)
  on.exit(dev.off())
  if (horizontal) {
    layout(matrix(c(1,3,2,3), 2, byrow = TRUE), widths = c(4, 1.3))
  } else {
    layout(matrix(1:3, nrow = 1), widths = c(2,2,1.3))
  }
  par(mgp = c(2.2, .6, 0), las = 1, tcl = -.3, cex = .92)
  top <- 1.04 * max(z$upper, z$score)
  if (top == 0) top <- 1
  for (g in c("WT", "KO")) {
    par(mar = c(if (!horizontal || g == "KO") 3.5 else 1.9, 4.2, 2, .5))
    if (horizontal) {
      plot(NA, xlim = c(0,1), ylim = c(0,top), main = g, bty = "l",
           ylab = "Mean score", xlab = if (g == "KO") "Proximal to distal (s)" else "")
    } else {
      plot(NA, xlim = c(0,top), ylim = c(0,1), main = g, bty = "l",
           xlab = "Mean score", ylab = if (g == "WT") "Serosa to lumen (t)" else "")
    }
    for (state in selected) {
      d <- z[z$genotype == g & z$state == state, ]
      pos <- c(d$position, rev(d$position))
      bounds <- c(d$lower, rev(d$upper))
      fill <- adjustcolor(colors[state], alpha.f = .18)
      if (horizontal) polygon(pos, bounds, col = fill, border = NA)
      else polygon(bounds, pos, col = fill, border = NA)
    }
    for (state in selected) {
      d <- z[z$genotype == g & z$state == state, ]
      if (horizontal) lines(d$position, d$score, col = colors[state], lwd = 2)
      else lines(d$score, d$position, col = colors[state], lwd = 2)
    }
  }
  par(mar = rep(0,4))
  plot.new()
  legend("left", selected, col = colors[selected], lwd = 2, bty = "n",
         y.intersp = 1.3, cex = .88)
}

draw_scores <- function(df, state, path) {
  # Interpolate thirteen samples of the Matplotlib magma color map.
  palette <- colorRampPalette(c("#000004", "#100b2d", "#2c115f", "#51127c",
                               "#721f81", "#932b80", "#b73779", "#d8456c",
                               "#f1605d", "#fc8961", "#feb078", "#fed799", "#fcfdbf"))(256)
  pdf(path, width = 9, height = 4.9, useDingbats = FALSE)
  on.exit(dev.off())
  layout(matrix(c(1,3,2,3), 2, byrow = TRUE), widths = c(6,1))
  par(oma = c(0,2.1,0,0), las = 1, mgp = c(2.1,.6,0), tcl = -.3, cex = .92)
  for (g in c("WT", "KO")) {
    z <- df[df$genotype == g, ]
    par(mar = c(if (g == "KO") 3.5 else 1.9, 3.1, 2, .5))
    plot(z$proxDist_rect, z$serosaLum_rect, xlim = c(0,1), ylim = c(0,1),
         pch = 16, cex = .58, col = palette[1 + round(255*z$value)], main = g,
         xlab = if (g == "KO") "Proximal to distal (s)" else "", ylab = "")
  }
  mtext("Serosa to lumen (t)", side = 2, outer = TRUE, las = 0, line = .5)
  par(mar = c(5,1,5,1))
  plot.new()
  plot.window(xlim = c(0,1), ylim = c(0,1))
  rect(0, (0:255)/256, .28, (1:256)/256, col = palette, border = NA)
  axis(4, pos = .28, at = seq(0,1,.2), cex.axis = .85)
  title(main = paste(state, "score"), cex.main = .9, line = .25)
}

run_profiles <- function() {
  transfer <- local({
    .ptbp1_score_api <- TRUE
    source("analysis/spatial/00_recover_scores.R", local = TRUE)$value
  })
  scores_only <- "--scores-only" %in% commandArgs(trailingOnly = TRUE)
  if (scores_only) {
    df <- read.csv("results/spatial/registration_only/unrolled_spots.csv")
    md <- read_score_table("data/spatial/state_scores.tsv", transfer)
    outdir <- "results/spatial/scores_only"
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    output <- function(name) file.path(outdir, name)
    save_table <- function(x, name) write.csv(x, output(name), row.names = FALSE)
  } else {
    source("analysis/spatial/common.R")
    df <- read.csv(output("unrolled_spots.csv"))
    md <- readRDS(output("projected.rds"))[[]]
  }
  a <- align_scores(df, md, transfer)
  states <- list(Stem = a[,"Stem"], TAC = a[,"TACs"], AP = a[,"TrC"],
                 "Mid-MC" = a[,"Mid-MC"], "P-MC" = a[,"IC-P MC"] + a[,"IQ-P MC"],
                 "D-MC" = a[,"IC-D MC"] + a[,"IQ-D MC"],
                 "Krt13+Clu+ D-MC" = a[,"Krt13+Clu+ D-MC"], Goblet = a[,"Goblet"])
  states[["Mature colonocytes"]] <- states[["P-MC"]] + states[["Mid-MC"]] + states[["D-MC"]]
  save_table(data.frame(df, as.data.frame(states, check.names = FALSE), check.names = FALSE),
             "unrolled_scores.csv")
  s <- profiles(df, states, "proxDist_rect", "s")
  t <- profiles(df, states, "serosaLum_rect", "t")
  for (k in names(s))
    save_table(rbind(s[[k]], t[[k]]), paste0("score_bins_",k,".csv"))
  colors <- c("P-MC"="#267ABF", "Mid-MC"="#009875", "D-MC"="#CD683B",
              Stem="#267ABF", TAC="#CD683B", AP="#009875",
              "Krt13+Clu+ D-MC"="#9C479F", Goblet="#C69614", "Mature colonocytes"="#6859A8")
  panel <- function(z, selected, name) {
    z <- z[z$state %in% selected, ]
    if (scores_only)
      return(draw_profiles(z, selected, colors, output(paste0(name, ".pdf"))))
    z$genotype <- factor(z$genotype, c("WT","KO"))
    z$state <- factor(z$state, selected)
    horizontal <- z$axis[1] == "s"
    p <- ggplot(z, aes(position, score, colour = state, fill = state)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), colour = NA, alpha = .18) +
      geom_line(linewidth = .85) +
      scale_color_manual(values = colors) + scale_fill_manual(values = colors) +
      scale_x_continuous(limits = c(0,1), breaks = seq(0,1,.1)) +
      theme_classic() + labs(y = "Mean prediction score", colour = NULL, fill = NULL)
    if (horizontal) p <- p + facet_grid(genotype ~ .) + xlab("Proximal to distal (s)")
    else p <- p + facet_grid(. ~ genotype) + coord_flip() + xlab("Serosa to lumen (t)")
    save_plot(p, name, 8, 4.6)
  }
  long <- c("P-MC","Mid-MC","D-MC")
  deep <- c("Stem","TAC","AP")
  panel(s$smooth, long, "Fig6C_s")
  panel(t$smooth, deep, "Fig6C_t")
  panel(s$smooth, c(long,"Krt13+Clu+ D-MC","Goblet"), "FigS11A_s")
  panel(t$smooth, c(deep,"Mature colonocytes","Krt13+Clu+ D-MC"), "FigS11A_t")
  df$genotype <- factor(df$genotype, c("WT","KO"))
  for (k in c("TAC","Goblet")) {
    df$value <- states[[k]]
    name <- if (k == "TAC") "Fig6D_TAC" else "FigS11D_Goblet"
    if (scores_only) {
      draw_scores(df, k, output(paste0(name, ".pdf")))
      next
    }
    p <- ggplot(df, aes(proxDist_rect, serosaLum_rect, colour = value)) +
      geom_point(size = 1.4) + facet_grid(genotype ~ .) +
      scale_colour_viridis_c(limits = c(0,1), option = "magma") +
      labs(x = "Proximal to distal (s)", y = "Serosa to lumen (t)", colour = paste(k,"score")) +
      theme_bw()
    save_plot(p, name, 8, 4)
  }
}

if (sys.nframe() == 0L) run_profiles()
