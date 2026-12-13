# S11. Project onto the whole epithelial subset, including boundary spots.
source("analysis/spatial/common.R")
ep <- readRDS(output("epithelium_all.rds"))
DefaultAssay(ep) <- "SCT"
states <- c("Stem", "TACs", "TrC", "Mid-MC", "IC-P MC", "IQ-P MC", "IC-D MC",
            "IQ-D MC", "Krt13+Clu+ D-MC", "Goblet", "EECs")
archive <- file.path(indir, "state_scores.tsv")
if (file.exists(archive)) {
  score_table <- read.delim(archive, check.names = FALSE)
  cols <- paste0("prediction.score.", states)
  if (!all(c("spot_id", "sample_id", cols) %in% names(score_table)) ||
      anyDuplicated(score_table$spot_id) || !setequal(score_table$spot_id, colnames(ep)))
    stop("Archived scores must cover all epithelial spot IDs and all eleven IEC states.")
  score_table <- score_table[match(colnames(ep), score_table$spot_id), ]
  stopifnot(all(score_table$sample_id == ep$sample_id))
  scores <- as.matrix(score_table[, cols])
  rownames(scores) <- colnames(ep)
  message("Using archived reference scores from ", archive)
} else {
  ref <- readRDS("results/scrna_seq/iec.rds")
  DefaultAssay(ref) <- "SCT"
  stopifnot(setequal(unique(as.character(ref$celltype)), states),
            ncol(Embeddings(ref, "pca")) >= 30)
  # Stable keys ensure punctuation in labels survives assay conversion.
  key <- sprintf("state%02d", seq_along(states))
  ref$transfer_state <- key[match(as.character(ref$celltype), states)]
  anchors <- FindTransferAnchors(reference = ref, query = ep, normalization.method = "SCT",
                                 reference.reduction = "pca", dims = 1:30,
                                 recompute.residuals = FALSE)
  mapped <- MapQuery(anchorset = anchors, query = ep, reference = ref,
                     refdata = list(celltype = "transfer_state"), reference.reduction = "pca")
  scores <- SeuratObject::LayerData(mapped, assay = "prediction.score.celltype", layer = "data")
  stopifnot(all(key %in% rownames(scores)), setequal(colnames(scores), colnames(ep)))
  scores <- t(as.matrix(scores[key, colnames(ep), drop = FALSE]))
}
stopifnot(is.numeric(scores))
scores[is.na(scores)] <- 0
stopifnot(all(is.finite(scores)), all(scores >= 0), all(rowSums(scores) > 0))
scores <- scores / rowSums(scores)
colnames(scores) <- paste0("prediction.score.", states)
# Keep punctuation in state labels across SeuratObject versions.
ep@meta.data <- cbind(ep[[]], as.data.frame(scores, check.names = FALSE))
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
