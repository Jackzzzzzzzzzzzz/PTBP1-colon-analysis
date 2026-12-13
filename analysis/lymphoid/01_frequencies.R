# Figures 7C and S13C. Base R only. Run from the repository root.
# C022 is the reviewed Leiden partition used for the manuscript.
out <- "results/lymphoid"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
read_ref <- function(name) read.delim(file.path(
    if (name %in% c("reference", "focus_review")) "data/lymphoid" else "metadata",
    paste0("lymphoid_", name, ".tsv")),
                                     na.strings = c("", "NA"), stringsAsFactors = FALSE)
export <- function(x, file) write.csv(x, file.path(out, file), row.names = FALSE, na = "")
mice <- read_ref("tissue_counts")
f <- read_ref("focus_review")
sp <- read_ref("reference")
sp <- sp[!is.na(sp$focus_id), ]
stopifnot(!anyDuplicated(mice$sample_id), sum(mice$n_tissue_spots) == 27638L,
          !anyDuplicated(f$focus_id), nrow(f) == 93L, nrow(sp) == 934L,
          !anyDuplicated(sp[c("sample_id", "barcode")]), all(sp$cluster %in% 0:9),
          setequal(f$focus_id, sp$focus_id), all(f$sample_id %in% mice$sample_id))
idx <- match(sp$focus_id, f$focus_id)
stopifnot(all(sp$sample_id == f$sample_id[idx]))
f$n_spots <- tabulate(idx, nbins = nrow(f))
f$n_dz <- tabulate(idx[sp$cluster == 0], nbins = nrow(f))
f$genotype <- mice$genotype[match(f$sample_id, mice$sample_id)]
f$broad <- ifelse(f$review_unassigned, "Unassigned", f$base_class)
f$display <- ifelse(f$t_region & f$broad != "Unassigned",
                    paste0(f$broad, " (T-signature high)"), f$broad)
# This conflict screen applies to the focus dot plot and pathways only.
f$eligible_label <- f$broad != "Unassigned" &
  !(f$broad == "Immature ILF" & (f$n_dz > 0 | f$gc_support))
stopifnot(min(f$n_spots) >= 3L, sum(f$review_unassigned) == 3L,
          sum(f$eligible_label) == 66L, sum(grepl("T-signature", f$display)) == 11L)
export(f, "foci.csv")
sp$genotype <- f$genotype[idx]
sp$spot_id <- paste(sp$sample_id, sp$barcode, sep = "_")
sp$broad <- f$broad[idx]
sp$display <- f$display[idx]
export(sp, "focus_spots.csv")
labels <- c("DZ-like", "Non-GC–epithelial mix", "LZ–mantle-like mix",
            "Non-GC–epithelial mix", "Unresolved", "LZ-like",
            "Non-GC–epithelial mix", "GC–T-cell mix", "T-cell–epithelial mix",
            "LZ–mantle-like mix")
sp$compartment <- labels[sp$cluster + 1L]
export(sp, "compartments.csv")

# Broad-mask and structural genes measured in the C022 cohort.
# S14 also excludes markers consulted for annotation.
markers <- read_ref("programs")
exclude <- union(read_ref("weights")$gene, markers$gene[markers$measured])
stopifnot(length(exclude) == 88L)
export(data.frame(gene = exclude), "classifier_genes.csv")

permutation <- function(x, genotype) {
  ko <- genotype == "KO"
  delta <- mean(x[ko]) - mean(x[!ko])
  sums <- combn(x, sum(ko), FUN = sum)
  null <- sums / sum(ko) - (sum(x) - sums) / sum(!ko)
  data.frame(n_WT = sum(!ko), n_KO = sum(ko), WT = mean(x[!ko]), KO = mean(x[ko]),
             KO_minus_WT = delta, assignments = length(null),
             p = mean(abs(null) >= abs(delta) - 1e-12))
}
classes <- c("All lymphoid structures", "Immature ILF", "Mature lymphoid follicles")
measurements <- do.call(rbind, lapply(classes, function(cl) {
  g <- if (cl == classes[1]) f else f[f$broad == cl, ]
  sizes <- split(g$n_spots, factor(g$sample_id, levels = mice$sample_id))
  data.frame(mice, class = cl, foci = lengths(sizes),
             frequency = 1000 * lengths(sizes) / mice$n_tissue_spots,
             size = vapply(sizes, mean, numeric(1)), row.names = NULL)
}))
export(measurements, "focus_by_mouse.csv")
draw_panel <- function(endpoint, file, axis_label) {
  pdf(file.path(out, file), width = 8.6, height = 3.7, useDingbats = FALSE)
  on.exit(dev.off())
  par(mar = c(4, 11, 1, 4.6), las = 1)
  xmax <- max(measurements[[endpoint]], na.rm = TRUE) * 1.1
  plot(NA, xlim = c(0, xmax), ylim = c(.4, 3.85), yaxt = "n",
       xlab = axis_label, ylab = "", bty = "n")
  axis(2, 3:1, classes, tick = FALSE, cex.axis = .87)
  cols <- c(WT = "#1979B3", KO = "#C75421")
  legend("topright", names(cols), col = cols, pch = 16, bty = "n", horiz = TRUE)
  do.call(rbind, lapply(seq_along(classes), function(i) {
    z <- measurements[measurements$class == classes[i] & is.finite(measurements[[endpoint]]), ]
    test <- permutation(z[[endpoint]], z$genotype)
    y <- 4 - i
    abline(h = y, col = "grey91")
    for (group in names(cols)) {
      v <- z[[endpoint]][z$genotype == group]
      y0 <- y + if (group == "WT") .15 else -.15
      points(v, y0 + seq(-.08, .08, length.out = length(v)), col = cols[group], pch = 16)
      segments(mean(v) - sd(v), y0, mean(v) + sd(v), y0, col = cols[group], lwd = 2, xpd = TRUE)
      points(mean(v), y0, pch = 23, cex = 1.5, bg = cols[group], col = "black")
    }
    text(xmax, y, sprintf("p = %.3f", test$p), adj = 0, xpd = TRUE, cex = .85)
    data.frame(class = classes[i], endpoint = endpoint, test)
  }))
}
stats <- rbind(draw_panel("frequency", "Fig7C.pdf", "Foci per 1,000 tissue spots"),
               draw_panel("size", "FigS13C.pdf", "Mean spots per focus"))
export(stats, "permutation_tests.csv")
print(stats)
