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

run_profiles <- function() {
  source("analysis/spatial/common.R")
  df <- read.csv(output("unrolled_spots.csv"))
  md <- readRDS(output("projected.rds"))[[]]
  labels <- c("Stem", "TACs", "TrC", "Mid-MC", "IC-P MC", "IQ-P MC", "IC-D MC",
              "IQ-D MC", "Krt13+Clu+ D-MC", "Goblet", "EECs")
  keys <- paste0("prediction.score.", labels)
  stopifnot(!anyDuplicated(df$spot), all(df$spot %in% rownames(md)),
            all(keys %in% names(md)), length(unique(df$sample_id)) == 6L)
  a <- as.matrix(md[df$spot, keys, drop = FALSE])
  colnames(a) <- labels
  a[is.na(a)] <- 0
  if (any(a < 0) || any(!is.finite(a)) || any(rowSums(a) == 0))
    stop("Check state transfer. Invalid or all-zero predictions for assigned spots.")
  a <- a / rowSums(a)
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
    p <- ggplot(df, aes(proxDist_rect, serosaLum_rect, colour = value)) +
      geom_point(size = 1.4) + facet_grid(genotype ~ .) +
      scale_colour_viridis_c(limits = c(0,1), option = "magma") +
      labs(x = "Proximal to distal (s)", y = "Serosa to lumen (t)", colour = paste(k,"score")) +
      theme_bw()
    save_plot(p, if (k == "TAC") "Fig6D_TAC" else "FigS11D_Goblet", 8, 4)
  }
}

if (sys.nframe() == 0L) run_profiles()
