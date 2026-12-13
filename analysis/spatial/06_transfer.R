# S11. Project onto the whole epithelial subset, including boundary spots.
source("analysis/spatial/common.R")
ep <- readRDS(output("epithelium_all.rds"))
DefaultAssay(ep) <- "SCT"
transfer <- local({
  .ptbp1_score_api <- TRUE
  source("analysis/spatial/00_recover_scores.R", local = TRUE)$value
})
states <- transfer$states
archive <- file.path(indir, "state_scores.tsv")
if (file.exists(archive)) {
  score_table <- read.delim(archive, check.names = FALSE, stringsAsFactors = FALSE)
  cols <- transfer$fields
  if (anyDuplicated(names(score_table)) ||
      !all(c("spot_id", "sample_id", cols) %in% names(score_table)) ||
      anyDuplicated(score_table$spot_id) || !setequal(score_table$spot_id, colnames(ep)))
    stop("Imported scores must cover all epithelial spot IDs and all eleven IEC states.")
  score_table <- score_table[match(colnames(ep), score_table$spot_id), ]
  stopifnot(all(score_table$sample_id == ep$sample_id))
  scores <- as.matrix(score_table[, cols, drop = FALSE])
  rownames(scores) <- colnames(ep)
  scores <- transfer$normalize(scores, colnames(ep))
  message("Using imported state scores from ", archive)
} else {
  ref <- readRDS("results/scrna_seq/iec.rds")
  result <- transfer$project(ref, ep)
  scores <- result$scores
  message("Recomputed state scores using ", result$source)
}
# Keep punctuation in state labels across SeuratObject versions.
md <- ep[[]]
md[colnames(scores)] <- as.data.frame(scores, check.names = FALSE)
ep@meta.data <- md
stopifnot(all(colnames(scores) %in% names(ep[[]])))
ep$predicted.celltype <- states[max.col(scores, ties.method = "first")]
saveRDS(ep, output("projected.rds"), compress = FALSE)
save_table(data.frame(spot_id = rownames(scores), scores, check.names = FALSE),
           "state_scores.csv")

# S11B-C. Equal weight per mouse, independent two-sided Welch test.
plot_sections(ep, "prediction.score.Goblet", "FigS11B_Goblet")
df <- aggregate(prediction.score.Goblet ~ sample_id + genotype, ep[[]], mean)
names(df)[3] <- "score"
df$genotype <- factor(df$genotype, c("WT", "KO"))
stopifnot(nrow(df) == 15, !anyDuplicated(df$sample_id))
tt <- t.test(score ~ genotype, df, alternative = "two.sided", var.equal = FALSE)
save_table(df, "FigS11C_Goblet_by_mouse.csv")
writeLines(capture.output(tt), output("FigS11C_Welch.txt"))
mean_sd <- function(y) data.frame(y = mean(y), ymin = mean(y) - sd(y), ymax = mean(y) + sd(y))
p <- ggplot(df, aes(genotype, score, fill = genotype)) +
  stat_summary(fun = mean, geom = "col", width = .65) +
  stat_summary(fun.data = mean_sd, geom = "errorbar", width = .15) +
  geom_point(position = position_jitter(width = .08, height = 0, seed = 2025)) +
  scale_fill_manual(values = gt_colors) + theme_classic() +
  theme(legend.position = "none") +
  labs(x = NULL, y = "Mean goblet / SP prediction score",
       title = sprintf("Welch's test, p = %.3g", tt$p.value))
save_plot(p, "FigS11C_Goblet", 4, 4.5)
