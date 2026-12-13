# S12. One signed network across six mice, with mouse-specific spatial bins.
source("analysis/spatial/common.R")
suppressPackageStartupMessages({
  library(Matrix)
  library(splines)
  library(WGCNA)
})
set.seed(2026)
obj <- readRDS(output("unrolled.rds"))
md <- obj[[]]
stopifnot(setequal(md$sample_id, manifest$sample_id[manifest$unroll]))
counts <- GetAssayData(obj, assay = "Spatial", layer = "counts")
stopifnot(identical(rownames(md), colnames(counts)))
# Use common breaks spanning the pooled observed range on each axis.
bins <- function(x, n) cut(x, seq(min(x), max(x), length.out = n + 1),
                           include.lowest = TRUE, labels = FALSE)
md$prox_bin <- bins(md$proxDist_rect, 5L)
md$lum_bin <- bins(md$serosaLum_rect, 3L)
md$bin <- paste(md$sample_id, md$prox_bin, md$lum_bin, sep = "_")
freq <- table(md$bin)
save_table(data.frame(bin = names(freq), n_spots = as.vector(freq)), "network_bin_sizes.csv")
md <- md[md$bin %in% names(freq)[freq >= 5L], ]
groups <- factor(md$bin)
design <- sparse.model.matrix(~0 + groups)
colnames(design) <- levels(groups)
pb <- as.matrix(counts[, rownames(md), drop = FALSE] %*% design)
rm(obj, counts)
b <- do.call(rbind, lapply(split(md, groups), function(z) {
  data.frame(bin = z$bin[1], sample_id = z$sample_id[1], genotype = z$genotype[1],
             prox_bin = z$prox_bin[1], lum_bin = z$lum_bin[1], n_spots = nrow(z),
             s = mean(z$proxDist_rect), t = mean(z$serosaLum_rect))
}))
stopifnot(identical(b$bin, colnames(pb)))
b$genotype <- factor(b$genotype, levels = c("WT","KO"))
y <- edgeR::DGEList(counts = pb)
keep <- edgeR::filterByExpr(y, group = b$genotype, min.count = 5)
y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
x <- t(edgeR::cpm(y, log = TRUE, prior.count = 1))
g <- goodSamplesGenes(x)
x <- x[g$goodSamples, g$goodGenes, drop = FALSE]
b <- b[g$goodSamples, ]
stopifnot(setequal(b$sample_id, manifest$sample_id[manifest$unroll]),
          identical(rownames(x), b$bin))
powers <- c(1:10, seq(12, 24, 2))
fit <- pickSoftThreshold(x, powerVector = powers, networkType = "signed",
                         corFnc = bicor, corOptions = list(maxPOutliers = .05))$fitIndices
save_table(fit, "network_powers.csv")
i <- which(fit$SFT.R.sq >= .8)[1]
if (is.na(i)) i <- which.max(fit$SFT.R.sq)
if (!length(i)) stop("No valid soft-threshold power.")
power <- fit$Power[i]
net <- blockwiseModules(x, power = power, networkType = "signed",
                        corType = "bicor", maxPOutliers = .05, TOMType = "signed",
                        minModuleSize = 30, mergeCutHeight = .25, numericLabels = TRUE,
                        pamRespectsDendro = FALSE, maxBlockSize = ncol(x) + 100,
                        saveTOMs = FALSE)
colors <- setNames(labels2colors(net$colors), colnames(x))
save_table(data.frame(gene = names(colors), module = colors), "network_modules.csv")
pdf(output("Fig6F_dendrogram.pdf"), width = 12, height = 7)
plotDendroAndColors(net$dendrograms[[1]], colors[net$blockGenes[[1]]],
                    groupLabels = "Module colors", dendroLabels = FALSE, hang = .03,
                    addGuide = TRUE, guideHang = .05, main = "WGCNA co-expression modules")
dev.off()

me <- orderMEs(moduleEigengenes(x, colors = colors)$eigengenes)
b$weight <- b$n_spots / ave(b$n_spots, b$sample_id, FUN = mean)
b$sample_id <- factor(b$sample_id)
save_table(cbind(b, me), "network_eigengenes.csv")
saveRDS(list(logCPM = x, bins = b, modules = colors, eigengenes = me, power = power,
             dendrograms = net$dendrograms), output("network.rds"))

test_module <- function(k) {
  d <- b
  d$response <- me[[k]]
  model <- function(f) lmerTest::lmer(f, data = d, weights = weight, REML = FALSE)
  full <- model(response ~ ns(s,3)*genotype + ns(t,3)*genotype + (1 | sample_id))
  no_s <- model(response ~ ns(s,3) + ns(t,3)*genotype + (1 | sample_id))
  no_t <- model(response ~ ns(s,3)*genotype + ns(t,3) + (1 | sample_id))
  lrt <- function(reduced) anova(reduced, full)[["Pr(>Chisq)"]][2]
  data.frame(module = sub("^ME", "", k), p_s = lrt(no_s), p_t = lrt(no_t),
             singular = lme4::isSingular(full))
}
keys <- setdiff(colnames(me), c("MEgrey", "MEgray"))
if (!length(keys)) stop("No non-gray modules to test.")
tests <- do.call(rbind, lapply(keys, test_module))
tests$q_s <- p.adjust(tests$p_s, "BH")
tests$q_t <- p.adjust(tests$p_t, "BH")
save_table(tests, "network_interactions.csv")
# Colors can change after preprocessing or package changes. Report actual tests,
# and include each additional significant s-axis module in the displays.
wanted <- c("brown","yellow")
significant <- tests$module[which(tests$q_s < .05)]
if (!setequal(significant, wanted))
  warning("Recalculated significant modules differ from Figure 6G. Inspect network_interactions.csv.")
selected <- union(intersect(wanted, tests$module), significant)
if (!length(selected)) selected <- tests$module

# Z-score each gene across all mouse bins before collapsing the t direction.
genes <- names(colors)[colors %in% selected]
z <- scale(x[,genes,drop = FALSE])
profiles <- do.call(rbind, lapply(split(seq_len(nrow(b)), list(b$genotype, b$prox_bin),
                                        drop = TRUE), function(i) {
  data.frame(module = colors[genes], gene = genes, genotype = b$genotype[i[1]],
             prox_bin = b$prox_bin[i[1]], s = mean(b$s[i]),
             expression = colMeans(z[i,,drop = FALSE]), row.names = NULL)
}))
save_table(profiles, "network_gene_profiles.csv")
averages <- aggregate(expression ~ module + genotype + prox_bin + s, profiles, mean)
names_q <- setNames(paste0(tests$module, "   q = ", signif(tests$q_s, 3),
                           ifelse(tests$q_s < .05, " *", "")), tests$module)
p <- ggplot(profiles, aes(s, expression, color = genotype)) +
  geom_line(aes(group = interaction(gene, genotype)), linewidth = .25, alpha = .15) +
  geom_line(data = averages, linewidth = 1.2) +
  facet_wrap(~module, scales = "free_y", ncol = 1, labeller = as_labeller(names_q)) +
  scale_color_manual(values = gt_colors) +
  labs(x = "Proximal to distal (s)", y = "Relative expression (z-scored logCPM)", color = NULL) +
  theme_classic()
save_plot(p, "Fig6G_expression", 7, 3 * length(selected))

# The GO universe comprises all network genes with mapped mouse Entrez IDs.
db <- org.Mm.eg.db::org.Mm.eg.db
ids <- clusterProfiler::bitr(colnames(x), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = db)
go <- lapply(selected, function(m) {
  ent <- unique(ids$ENTREZID[ids$SYMBOL %in% names(colors)[colors == m]])
  if (length(ent) < 10L) return(NULL)
  en <- clusterProfiler::enrichGO(gene = ent, universe = unique(ids$ENTREZID),
                                   OrgDb = db, keyType = "ENTREZID", ont = "BP",
                                   pAdjustMethod = "BH", pvalueCutoff = 1,
                                   qvalueCutoff = 1, readable = TRUE)
  if (is.null(en) || !nrow(as.data.frame(en))) return(NULL)
  data.frame(module = m, as.data.frame(en), row.names = NULL)
})
go <- do.call(rbind, go)
if (is.null(go)) {
  warning("No GO terms returned for selected modules.")
} else {
  save_table(go, "network_GO_BP.csv")
  top <- do.call(rbind, lapply(split(go, go$module), function(tab) {
    tab <- tab[which(tab$p.adjust < .05), ]
    head(tab[order(tab$p.adjust), ], 10)
  }))
  if (nrow(top)) {
    top$log_fdr <- -log10(pmax(top$p.adjust, .Machine$double.xmin))
    p <- ggplot(top, aes(log_fdr, reorder(Description, log_fdr), size = Count, color = log_fdr)) +
      geom_point() + facet_wrap(~module, scales = "free_y", ncol = 1) +
      scale_y_discrete(labels = function(v) vapply(v, function(q) paste(strwrap(q, 45), collapse = "\n"), "")) +
      scale_color_viridis_c() + theme_classic() +
      labs(x = "-log10(FDR)", y = NULL, color = "-log10(FDR)", size = "Gene count")
    save_plot(p, "Fig6H_GO", 9, 4.6 * length(unique(top$module)))
  } else warning("No module GO biological processes pass FDR < 0.05.")
}
