# S10. Spot-level KO minus WT comparisons. Each call uses the same SCT model.
source("analysis/spatial/common.R")
ep <- readRDS(output("epithelium_all.rds"))
md <- ep[[]]
domain <- as.character(md$Spatial_Epithelium_Cluster)
stopifnot(length(domain) == nrow(md))
contrasts <- c("IEC", names(domain_colors))
de <- tests <- list()
markers <- list()
for (label in contrasts) {
  index <- if (label == "IEC") seq_len(nrow(md)) else which(domain == label)
  a <- rownames(md)[index][md$genotype[index] == "KO"]
  b <- rownames(md)[index][md$genotype[index] == "WT"]
  stopifnot(length(a) > 2, length(b) > 2)
  z <- FindMarkers(ep, ident.1 = a, ident.2 = b, assay = "SCT", min.pct = .25,
                   logfc.threshold = 0, test.use = "wilcox", verbose = FALSE)
  z$gene <- rownames(z)
  z$comparison <- label
  z <- z[order(-abs(z$avg_log2FC)), ]
  keep <- is.finite(z$p_val_adj) & z$p_val_adj <= .05 & abs(z$avg_log2FC) >= .5
  z$DEG <- ifelse(keep, "Yes", "No")
  save_table(z, paste0("tested_", gsub(" ", "_", label), ".csv"))
  tests[[label]] <- z
  de[[label]] <- z[keep, , drop = FALSE]
  if (label != "IEC") {
    m <- FindMarkers(ep, ident.1 = rownames(md)[index],
                     ident.2 = rownames(md)[which(!is.na(domain) & domain != label)],
                     assay = "SCT", min.pct = .25, logfc.threshold = .5,
                     only.pos = TRUE, test.use = "wilcox", verbose = FALSE)
    m$gene <- rownames(m)
    m$comparison <- label
    markers[[label]] <- m[which(m$p_val_adj <= .05 & m$avg_log2FC >= .5), , drop = FALSE]
  }
}
save_table(de$IEC, "DEG_IEC.csv")
save_table(do.call(rbind, tests[-1]), "TableS6_domain_tests.csv")
save_table(do.call(rbind, de[-1]), "TableS6_domain_DEGs.csv")
save_table(do.call(rbind, markers), "domain_markers.csv")
summary_df <- data.frame(comparison = contrasts,
                         tested = sapply(tests, nrow),
                         higher_in_KO = sapply(de, function(z) sum(z$avg_log2FC > 0)),
                         lower_in_KO = sapply(de, function(z) sum(z$avg_log2FC < 0)),
                         total = sapply(de, nrow))
# Table S6 and Figure 5D provide checks, never filters or fitting targets.
expected <- c(IEC = 250, "Proximal Crypt Base" = 125, "Proximal Crypt Top" = 336,
              "Middle Crypt Base" = 501, "Middle Crypt Top" = 449,
              "Distal Crypt Base" = 165, "Distal Crypt Top" = 889)
summary_df$reported <- expected[summary_df$comparison]
save_table(summary_df, "DEG_counts.csv")
if (any(summary_df$total != summary_df$reported))
  warning("DEG counts differ from the manuscript. Inspect DEG_counts.csv and domain assignments.")
# S9E deliberately reverses the KO vs WT sign for display only.
z <- head(de$IEC, 50)
p <- ggplot(z, aes(-avg_log2FC, reorder(gene, -avg_log2FC), fill = avg_log2FC < 0)) +
  geom_col() + scale_fill_manual(values = c("TRUE" = "#F8766D", "FALSE" = "#00BFC4"),
                                 labels = c("FALSE" = "Higher in KO", "TRUE" = "Lower in KO")) +
  labs(y = NULL, x = "Displayed log2 fold change (WT vs KO)", fill = NULL) +
  theme_classic(base_size = 11)
save_plot(p, "FigS9E_pooled_DEGs", 7, 10)
