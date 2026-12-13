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

# Both the Seurat and standalone routes use these same plots.
# In the depth display, reflect the WT profiles about x = 0. All scores
# and tick labels retain their original nonnegative interpretation.
draw_profiles <- function(z, selected, path) {
  horizontal <- z$axis[1] == "s"
  colors <- c("Mid-MC"="#619CFF", "P-MC"="#00BA38", "D-MC"="#F8766D",
              Stem="#619CFF", TAC="#F8766D", AP="#00BA38", Goblet="#7570B3",
              "Krt13+Clu+ D-MC"="#B79F00", "Mature colonocytes"="#7570B3")
  pdf(path, width = 9.5, height = 5.3, useDingbats = FALSE)
  on.exit(dev.off())
  frame <- if (horizontal) matrix(c(1,3,2,3), 2, byrow = TRUE) else matrix(1:2, nrow = 1)
  layout(frame, widths = c(4, 1.25))
  par(mgp = c(2.25, .62, 0), las = 1, tcl = -.28, cex = .94)
  upper <- max(z$upper, z$score)
  if (!horizontal) {
    limit <- max(if (length(selected) == 3L) .5 else 1, ceiling(upper * 4)/4)
    par(mar = c(4, 4.5, 2.5, .9))
    plot(NA, xlim = c(-limit, limit), ylim = c(0,1), bty = "l", axes = FALSE,
         xlab = "Mean prediction score", ylab = "Serosa to lumen (t)")
    ticks <- seq(-limit,limit,by = if (limit == .5) .1 else .25)
    axis(1, at = ticks, labels = format(round(abs(ticks),2), trim = TRUE))
    axis(2, at = seq(0,1,.1))
    abline(v = 0, col = "grey45")
    mtext(c("WT", "KO"), side = 3, at = c(-.52, .52)*limit, line = .45, font = 2)
  }
  for (g in c("WT","KO")) {
    if (horizontal) {
      par(mar = c(if (g == "KO") 3.7 else 1.9, 4.5, 1.9, .5))
      plot(NA, xlim = c(0,1), ylim = c(0,1.04 * max(.75, upper)), main = g,
           bty = "l", axes = FALSE, ylab = "Mean score",
           xlab = if (g == "KO") "Proximal to distal (s)" else "")
      axis(1, at = seq(0,1,.1), labels = g == "KO")
      axis(2, at = seq(0, max(.75, upper), .25))
    }
    sign <- if (horizontal || g == "KO") 1 else -1
    for (layer in c("ribbon","mean")) for (state in selected) {
      d <- z[z$genotype == g & z$state == state, ]
      if (layer == "ribbon") {
        pos <- c(d$position, rev(d$position))
        bounds <- sign * c(d$lower, rev(d$upper))
        fill <- adjustcolor(colors[state], alpha.f = .16)
        if (horizontal) polygon(pos, bounds, col = fill, border = NA)
        else polygon(bounds, pos, col = fill, border = NA)
      } else {
        if (horizontal) lines(d$position, d$score, col = colors[state], lwd = 2.5)
        else lines(sign * d$score, d$position, col = colors[state], lwd = 2.5)
      }
    }
  }
  par(mar = rep(0,4))
  plot.new()
  legend("left", selected, col = colors[selected], lwd = 2.5, bty = "n",
         title = "Cell state", y.intersp = 1.4, cex = .9)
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
  panel <- function(z, selected, name) {
    z <- z[z$state %in% selected, ]
    draw_profiles(z, selected, output(paste0(name, ".pdf")))
  }
  long <- c("Mid-MC","P-MC","D-MC")
  deep <- c("Stem","TAC","AP")
  panel(s$smooth, long, "Fig6C_s")
  panel(t$smooth, deep, "Fig6C_t")
  panel(s$smooth, c(long,"Krt13+Clu+ D-MC","Goblet"), "FigS11A_s")
  panel(t$smooth, c(deep,"Mature colonocytes","Krt13+Clu+ D-MC"), "FigS11A_t")
  source("analysis/spatial/score_hex.R", local = TRUE)
  for (k in c("TAC","Goblet")) {
    df$value <- states[[k]]
    name <- if (k == "TAC") "Fig6D_TAC" else "FigS11D_Goblet"
    draw_score_hex(df, k, output(paste0(name, ".pdf")))
  }
}

if (sys.nframe() == 0L) run_profiles()
