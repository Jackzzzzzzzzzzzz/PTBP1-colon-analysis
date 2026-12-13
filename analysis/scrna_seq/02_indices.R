# S7. Transcriptomic position and maturation, independent of the spatial data.
source("analysis/scrna_seq/common.R")
suppressPackageStartupMessages(library(mclust))
iec <- readRDS(out("iec.rds"))
expr <- GetAssayData(iec, assay = "SCT", layer = "data")
programs <- list(Stem = c("Lgr5", "Olfm4", "Ascl2", "Smoc2"),
                 TAC = c("Mki67", "Top2a", "Tpx2", "Ube2c"),
                 AP = c("Mki67", "Pcna", "Car1", "Slc26a3"),
                 Mature = c("Car1", "Slc26a3", "Aqp8", "Krt20"))
prox <- c("Car1", "Hmgcs2", "Mettl7b", "Fabp2")
distal <- c("Slc26a3", "B4galt1", "Ly6g", "Prdx6", "Tgm3", "Eno3", "Car4")
missing_genes <- setdiff(c(unlist(programs), prox, distal), rownames(expr))
if (length(missing_genes)) stop("Missing S7 markers: ", paste(missing_genes, collapse = ", "))

# Ranks are defined within cell. Limit the size of the dense matrix.
score_cells <- function(idx) {
  ranks <- singscore::rankGenes(as.matrix(expr[, idx, drop = FALSE]))
  region <- singscore::simpleScore(ranks, upSet = prox, downSet = distal, centerScore = TRUE)
  scores <- lapply(programs, function(g) {
    singscore::simpleScore(ranks, upSet = g, centerScore = TRUE)$TotalScore
  })
  data.frame(cell = colnames(expr)[idx], region = region$TotalScore, scores)
}
starts <- seq(1L, ncol(expr), by = 256L)
sc <- bind_rows(lapply(starts, function(i) score_cells(i:min(i + 255L, ncol(expr)))))
stopifnot(identical(sc$cell, colnames(iec)))
weights <- exp(1.5 * scale(sc[, names(programs)]))
weights <- weights / rowSums(weights)
sc$crypt <- as.numeric(weights %*% (0:3)) - 1.5
meta <- iec[[]]
df <- data.frame(sc, sample = meta$orig.ident, state = meta$state,
                 genotype = meta$genotype, Embeddings(iec, "umap")[, 1:2])
names(df)[(ncol(df)-1):ncol(df)] <- c("UMAP1", "UMAP2")
# The original regional plots center at the midpoint of the two fitted means.
df$region_raw <- df$region
mc <- df$state %in% mature
mixture <- mclust::Mclust(df$region_raw[mc], G = 2, verbose = FALSE)
stopifnot(length(mixture$parameters$mean) == 2L)
midpoint <- mean(mixture$parameters$mean)
csv(data.frame(model = mixture$modelName, mean1 = mixture$parameters$mean[1],
               mean2 = mixture$parameters$mean[2], midpoint), "regional_mixture")
df$region <- ifelse(mc, df$region_raw - midpoint, NA_real_)
# The Figure 2J source script uses crypt_axis_vis, standardized within lineage.
df$crypt_z <- NA_real_
in_lineage <- df$state %in% lineage
df$crypt_z[in_lineage] <- as.numeric(scale(df$crypt[in_lineage]))
csv(df, "cell_indices")
regional <- filter(df, state %in% mature)
absorptive <- filter(df, state %in% lineage)
regional$state <- factor(regional$state, levels = mature)
absorptive$state <- factor(absorptive$state, levels = lineage)

fit_index <- function(data, value, label) {
  med <- data |>
    group_by(sample, state) |>
    summarise(n_cells = n(), index = median(.data[[value]]), .groups = "drop") |>
    filter(n_cells >= 10)
  csv(med, paste0(label, "_medians"))
  model <- lmerTest::lmer(index ~ state + (1 | sample), data = med, REML = TRUE)
  em <- emmeans::emmeans(model, ~ state, lmer.df = "satterthwaite")
  pairs <- emmeans::contrast(em, method = "pairwise", adjust = "tukey")
  csv(as.data.frame(pairs), paste0(label, "_Tukey"))
  groups <- as.data.frame(multcomp::cld(em, adjust = "tukey", Letters = letters, sort = FALSE))
  csv(groups, paste0(label, "_means"))
  groups
}
regional_letters <- fit_index(regional, "region", "regional")
crypt_letters <- fit_index(absorptive, "crypt", "crypt")
violin <- function(data, value, title, letters_df, trim = FALSE) {
  bounds <- if (trim) quantile(data[[value]], c(0.02, 0.98)) else range(data[[value]])
  ggplot(data, aes(state, .data[[value]])) +
    geom_violin(aes(fill = state), alpha = 0.55, show.legend = FALSE) +
    geom_jitter(width = 0.14, height = 0, alpha = 0.2, size = 0.35) +
    geom_text(data = letters_df, aes(x = state, label = trimws(.group)),
              y = bounds[2], inherit.aes = FALSE, fontface = "bold") +
    coord_cartesian(ylim = bounds) + geom_hline(yintercept = 0, linetype = 3) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1)) + labs(x = NULL, y = title)
}
panel("2F_regional", violin(regional, "region", "Proximal-distal index", regional_letters))
panel("S2C_crypt", violin(absorptive, "crypt_z", "Crypt-depth index (z-score)", crypt_letters, TRUE))
panel("S2D_regional_genotype", ggplot(regional, aes(genotype, region, fill = genotype)) +
        geom_violin() + geom_jitter(width = 0.13, height = 0, alpha = 0.2, size = 0.35) +
        scale_fill_manual(values = colors_gt) + guides(fill = "none") +
        labs(x = NULL, y = "Proximal-distal index"), 5, 5)
projection <- function(data, field, label) {
  ggplot(data, aes(UMAP1, UMAP2, color = .data[[field]])) +
    geom_point(size = 0.5) + coord_equal() +
    scale_color_gradient2(low = "#2166AC", high = "#B2182B", midpoint = 0) +
    labs(color = label)
}
panel("2G_regional", projection(regional, "region", "Proximal-distal"))
panel("2G_crypt", projection(absorptive, "crypt", "Crypt depth"))

prog <- df |>
  filter(state %in% c("Stem", "TAC")) |>
  group_by(sample, genotype) |>
  summarise(n_cells = n(), fraction = mean(crypt_z > 0),
            raw_fraction = mean(crypt > 0), .groups = "drop")
stopifnot(setequal(prog$sample, samples))
welch <- t.test(fraction ~ genotype, data = prog, var.equal = FALSE)
csv(prog, "progenitor_fractions")
raw_welch <- t.test(raw_fraction ~ genotype, data = prog, var.equal = FALSE)
csv(data.frame(field = c("fraction", "raw_fraction"),
               t = c(welch$statistic, raw_welch$statistic),
               df = c(welch$parameter, raw_welch$parameter),
               p = c(welch$p.value, raw_welch$p.value)), "progenitor_Welch")
panel("2J_progenitors", ggplot(prog, aes(genotype, fraction, fill = genotype)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.6) +
        geom_jitter(width = 0.06, height = 0, size = 2.5) +
        scale_fill_manual(values = colors_gt) + guides(fill = "none") +
        labs(x = NULL, y = "Fraction with standardized crypt depth > 0",
             subtitle = sprintf("Welch p = %.3g", welch$p.value)), 5, 5)

# Learn a joint WT/KO graph. The root is the most frequently assigned
# principal node among Stem cells, as in the original trajectory script.
set.seed(2025)
if (!requireNamespace("monocle3", quietly = TRUE)) stop("Install monocle3 before trajectory inference.")
cds <- SeuratWrappers::as.cell_data_set(iec, assay = "SCT")
cds <- monocle3::reduce_dimension(cds, umap.n_neighbors = 7L, umap.min_dist = 0.10)
cds <- monocle3::cluster_cells(cds)
cds <- monocle3::learn_graph(cds)
nearest <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
stem_cells <- df$cell[df$state == "Stem"]
idx <- as.integer(names(which.max(table(nearest[stem_cells, 1]))))
root <- igraph::V(monocle3::principal_graph(cds)[["UMAP"]])$name[idx]
cds <- monocle3::order_cells(cds, root_pr_nodes = root)
pt <- monocle3::pseudotime(cds)
absorptive$pseudotime <- as.numeric(pt[absorptive$cell])
csv(absorptive, "absorptive_trajectory")
keep <- filter(absorptive, is.finite(pseudotime))
test <- cor.test(keep$pseudotime, keep$crypt, method = "spearman", exact = FALSE)
csv(data.frame(root = root, n = nrow(keep), disconnected = nrow(absorptive) - nrow(keep),
               rho = test$estimate, p = test$p.value), "trajectory_Spearman")
panel("2H_trajectory", monocle3::plot_cells(cds, color_cells_by = "pseudotime",
       label_cell_groups = FALSE, label_leaves = FALSE, label_branch_points = FALSE))
xy <- SingleCellExperiment::reducedDim(cds, "UMAP")[keep$cell, , drop = FALSE]
keep$trajectory_1 <- xy[, 1]
keep$trajectory_2 <- xy[, 2]
panel("2H_absorptive", ggplot(keep, aes(trajectory_1, trajectory_2, color = pseudotime)) +
        geom_point(size = 0.55) + scale_color_viridis_c() + coord_equal() +
        labs(x = "UMAP 1", y = "UMAP 2"))
panel("2I_concordance", ggplot(keep, aes(pseudotime, crypt)) +
        geom_point(aes(color = state), size = 0.5, alpha = 0.6) +
        geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "black") +
        labs(x = "Monocle3 pseudotime", y = "Crypt-depth index",
             subtitle = sprintf("Spearman rho = %.2f, p = %s", test$estimate,
                                format.pval(test$p.value, digits = 2))))
