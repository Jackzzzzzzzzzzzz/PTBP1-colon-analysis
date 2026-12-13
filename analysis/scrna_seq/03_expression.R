# S8. Cell-level KO vs WT tests. Distinguish Table S2 from the Methods cutoff.
source("analysis/scrna_seq/common.R")
source("analysis/scrna_seq/gsea_panels.R")
db <- org.Mm.eg.db::org.Mm.eg.db
iec <- readRDS(out("iec.rds"))
meta <- iec[[]]
pool <- c("WT-PMC" = "P_MC", "KO-PMC" = "P_MC", "WT-DMC" = "D_MC",
          "KO-DMC" = "D_MC", "Krt13+Clu+ D-MC" = "Krt13_Clu", "Mid-MC" = "Mid_MC",
          "Goblet + SP" = "Goblet_SP")
meta$group <- as.character(meta$state)
mapped <- meta$group %in% names(pool)
meta$group[mapped] <- unname(pool[meta$group[mapped]])
contrast <- c("IEC", "Stem", "TAC", "AP", "P_MC", "Mid_MC", "D_MC", "Krt13_Clu_state", "Goblet_SP")
expected <- c(IEC = 403, Stem = 264, TAC = 207, AP = 845, P_MC = 868, Mid_MC = 254,
              D_MC = 2504, Krt13_Clu_state = 1991, Goblet_SP = 190, Krt13_Clu = NA_integer_)
test_pair <- function(label) {
  reference <- if (label == "Krt13_Clu") "D_MC" else label
  ko <- meta$genotype == "KO" & (label == "IEC" | meta$group == label)
  wt <- meta$genotype == "WT" & (reference == "IEC" | meta$group == reference)
  # New_SC_Colonocyte_Subtypes.R uses a state-level comparison for Figure 3A.
  # Keep the genotype comparison from SC_GSEA_Analysis.R separately for GSEA.
  if (label == "Krt13_Clu_state") {
    ko <- meta$state == "Krt13+Clu+ D-MC"
    wt <- meta$state == "WT-DMC"
  }
  stopifnot(sum(ko) >= 3L, sum(wt) >= 3L)
  # Pass cell names explicitly so subset comparisons retain the original SCT correction.
  de <- FindMarkers(iec, assay = "SCT", ident.1 = rownames(meta)[ko],
                    ident.2 = rownames(meta)[wt], recorrect_umi = FALSE,
                    min.pct = 0.25, logfc.threshold = 0, test.use = "wilcox",
                    verbose = FALSE)
  de$gene <- rownames(de)
  de$comparison <- label
  de <- de[order(-abs(de$avg_log2FC)), ]
  csv(de, paste0("tested_", label))
  de
}
comparisons <- c(contrast, "Krt13_Clu")
tests <- setNames(lapply(comparisons, test_pair), comparisons)
select_de <- function(tbl, cutoff) {
  filter(tbl, is.finite(p_val_adj), p_val_adj < 0.05, abs(avg_log2FC) > cutoff)
}
all_counts <- bind_rows(lapply(comparisons, function(label) {
  de <- tests[[label]]
  half <- select_de(de, 0.5)
  one <- select_de(de, 1)
  used <- half
  csv(used, paste0("DEG_", label))
  csv(one, paste0("alternate_DEG_", label))
  data.frame(comparison = label, reported = unname(expected[label]), abs_gt_0.5 = nrow(half),
             abs_gt_1 = nrow(one), used_cutoff = 0.5,
             Up = sum(used$avg_log2FC > 0), Down = sum(used$avg_log2FC < 0))
}))
csv(all_counts, "DEG_threshold_audit")
if (any(all_counts$reported != all_counts$Up + all_counts$Down, na.rm = TRUE)) {
  warning("Recomputed DEG counts differ from the manuscript. See DEG_threshold_audit.csv.")
}
bars <- tidyr::pivot_longer(filter(all_counts, comparison %in% contrast[-1]), c(Up, Down))
bars$comparison <- factor(bars$comparison, levels = rev(contrast[-1]),
                          labels = rev(c("Stem", "TAC", "AP", "P-MC", "Mid-MC", "D-MC",
                                         "Krt13+Clu+ D-MC*", "Goblet + SP")))
panel("3A_DEG", ggplot(bars, aes(comparison, value, fill = name)) + geom_col() +
        coord_flip() + scale_fill_manual(values = c(Up = "#CF594A", Down = "#277993")) +
        labs(x = NULL, y = "Number of DEGs", fill = "Direction",
             caption = "KO vs WT except *all Krt13+Clu+ D-MC vs all WT-DMC cells, regardless of genotype."))

# Ancestor-inclusive annotations and a union of gene symbols for Table S2.
pooled <- select_de(tests$IEC, 0.5)
go <- AnnotationDbi::select(db, keys = c("GO:0006952", "GO:0006955"),
                            columns = "SYMBOL", keytype = "GOALL")
# Resolve aliases only when a symbol is absent and the alias maps uniquely.
standard <- AnnotationDbi::keys(db, keytype = "SYMBOL")
pooled$mapped_symbol <- ifelse(pooled$gene %in% standard, pooled$gene, NA_character_)
aliases <- intersect(pooled$gene[is.na(pooled$mapped_symbol)],
                     AnnotationDbi::keys(db, keytype = "ALIAS"))
if (length(aliases)) {
  alias_map <- AnnotationDbi::mapIds(db, aliases, column = "SYMBOL", keytype = "ALIAS",
                                    multiVals = "asNA")
  unresolved <- is.na(pooled$mapped_symbol)
  pooled$mapped_symbol[unresolved] <- alias_map[pooled$gene[unresolved]]
}
pooled$defense <- !is.na(pooled$mapped_symbol) &
  pooled$mapped_symbol %in% go$SYMBOL[go$GOALL == "GO:0006952"]
pooled$immune <- !is.na(pooled$mapped_symbol) &
  pooled$mapped_symbol %in% go$SYMBOL[go$GOALL == "GO:0006955"]
pooled$either <- pooled$defense | pooled$immune
csv(pooled, "S2_annotated")
csv(bind_rows(lapply(c(0.5, 1), function(cutoff) {
  p <- select_de(pooled, cutoff)
  data.frame(abs_log2FC_gt = cutoff, genes = nrow(p), either = sum(p$either),
             lower_in_KO = sum(p$either & p$avg_log2FC < 0))
})), "S2_threshold_audit")
top <- head(pooled, 50)
panel("S4A_top50", ggplot(top, aes(reorder(gene, -avg_log2FC), -avg_log2FC,
                                    fill = avg_log2FC > 0)) +
        geom_col() + coord_flip() + scale_fill_manual(values = c("#E37B6B", "#289896")) +
        guides(fill = "none") + labs(x = NULL, y = "Reversed log2(KO / WT)"), 7, 10)

# Use the gene-wise Seurat Bonferroni values from each subpopulation test.
comp <- c("P_MC", "Mid_MC", "D_MC")
reg <- bind_rows(tests[comp]) |>
  filter(gene %in% c("Reg3b", "Reg3g"))
csv(reg, "Reg3_tests")
for (gene_id in c("Reg3b", "Reg3g")) {
  y <- GetAssayData(iec, assay = "SCT", layer = "data")[gene_id, rownames(meta)]
  dat <- data.frame(group = factor(meta$group, levels = comp),
                    genotype = meta$genotype, expression = as.numeric(y))
  dat <- filter(dat, !is.na(group))
  stars <- filter(reg, gene == gene_id, p_val_adj < 0.05)
  plot <- ggplot(dat, aes(group, expression, fill = genotype)) +
    geom_violin(scale = "width", position = position_dodge(width = 0.9)) +
    geom_text(data = stars, aes(x = comparison), y = max(dat$expression) * 1.05,
              label = "*", inherit.aes = FALSE) +
    scale_fill_manual(values = colors_gt) + scale_x_discrete(labels = c("P-MC", "Mid-MC", "D-MC")) +
    labs(x = NULL, y = paste(gene_id, "SCT expression"))
  panel(if (gene_id == "Reg3b") "3C_Reg3b" else "S4B_Reg3g", plot)
}

# Rank all genes passing the detection threshold, before DEG filtering.
run_gsea <- function(label) {
  tbl <- tests[[label]]
  tbl$entrez <- unname(AnnotationDbi::mapIds(db, keys = tbl$gene, column = "ENTREZID",
                                            keytype = "SYMBOL", multiVals = "first"))
  # Keep the largest absolute effect per Entrez ID in the sorted table.
  tbl <- filter(tbl, !is.na(entrez), is.finite(avg_log2FC)) |>
    distinct(entrez, .keep_all = TRUE)
  ranked <- sort(setNames(tbl$avg_log2FC, tbl$entrez), decreasing = TRUE)
  set.seed(2025)
  result <- clusterProfiler::gseGO(geneList = ranked, OrgDb = db, keyType = "ENTREZID",
                                   ont = "BP", minGSSize = 10, maxGSSize = 500, exponent = 1,
                                   eps = 0, pAdjustMethod = "BH", pvalueCutoff = 1,
                                   seed = TRUE, by = "fgsea", verbose = FALSE)
  go <- as.data.frame(result)
  csv(go, paste0("GSEA_", label))
  if (!nrow(go)) return(invisible(NULL))
  display <- display_terms[[label]]
  view <- filter(go, p.adjust < 0.05, Description %in% display)
  if (!nrow(view)) {
    warning("No significant manuscript terms for ", label, ". Check the full GSEA results.")
    return(invisible(NULL))
  }
  view$Count <- lengths(strsplit(view$core_enrichment, "/", fixed = TRUE))
  view$GeneRatio <- view$Count / view$setSize
  view$Description <- factor(view$Description, levels = rev(display))
  view$Direction <- ifelse(view$NES > 0, "Activated", "Suppressed")
  name <- if (label == "IEC") "3B_GSEA" else paste0("S3_GSEA_", label)
  panel(name, ggplot(view, aes(GeneRatio, Description, size = Count, color = p.adjust)) +
          geom_point() + facet_grid(. ~ Direction) + scale_color_viridis_c(direction = -1) +
          scale_y_discrete(labels = function(x) vapply(x, function(s)
            paste(strwrap(s, width = 40), collapse = "\n"), character(1))) +
          labs(title = label, y = NULL, x = "Leading-edge fraction", color = "BH FDR"),
        11, max(5, nrow(view) * 0.6))
}
for (label in names(display_terms)) run_gsea(label)
