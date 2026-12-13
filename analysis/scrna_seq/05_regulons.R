# S8. Match AUC to IECs by barcode before genotype and state summaries.
source("analysis/scrna_seq/common.R")
iec <- readRDS(out("iec.rds"))
aucs <- read.csv(out("regulon_auc.csv"), row.names = 1, check.names = FALSE)
targets <- read.csv(out("regulon_targets.csv"))
matches <- intersect(colnames(iec), rownames(aucs))
csv(data.frame(IEC = ncol(iec), loom = nrow(aucs), matched = length(matches)),
    "scenic_barcode_audit")
if (!length(matches)) stop("No matching IEC barcodes in the loom file.")
if (length(matches) < ncol(iec)) warning("Some IECs are unmatched. Inspect scenic_barcode_audit.csv.")
sub <- subset(iec, cells = matches)
auc <- t(as.matrix(aucs[colnames(sub), , drop = FALSE]))
stopifnot(identical(colnames(auc), colnames(sub)), all(is.finite(auc)), all(auc >= 0))
sub[["TF"]] <- SeuratObject::CreateAssay5Object(data = auc)
saveRDS(sub[["TF"]], out("regulon_assay.rds"))
ko <- sub$genotype == "KO"
stopifnot(sum(ko) > 1, sum(!ko) > 1)

# Welch comparisons on the original AUC scale (no exponentiation, no p adjustment).
summarize_regulon <- function(x) {
  m1 <- mean(x[ko])
  m0 <- mean(x[!ko])
  p <- tryCatch(t.test(x[ko], x[!ko])$p.value, error = function(e) NA_real_)
  c(KO = m1, WT = m0, ln_ratio = log((m1 + 0.01) / (m0 + 0.01)), p = p)
}
de <- as.data.frame(t(apply(auc, 1, summarize_regulon)))
de$regulon <- rownames(de)
de$signed_log10p <- sign(de$ln_ratio) * pmin(325, -log10(de$p))
csv(de, "regulon_Welch")
if (!any(is.finite(de$p) & is.finite(de$ln_ratio))) stop("No finite AUC comparisons.")
by_sign <- list(KO = arrange(filter(de, is.finite(p), ln_ratio > 0), desc(ln_ratio)),
                WT = arrange(filter(de, is.finite(p), ln_ratio < 0), ln_ratio))
top_n_reg <- function(n) bind_rows(lapply(by_sign, head, n), .id = "higher")
water <- top_n_reg(10)
panel("3F_regulons", ggplot(water, aes(reorder(regulon, -ln_ratio), ln_ratio, fill = signed_log10p)) +
        geom_col() + scale_fill_gradient2(low = "#3068A0", high = "#AE3437") +
        theme(axis.text.x = element_text(angle = 55, hjust = 1)) +
        labs(x = NULL, y = "ln[(KO mean AUC + 0.01) / (WT mean AUC + 0.01)]", fill = "Signed -log10(p)"), 10, 6)

# The pathway and heatmap scripts used FindMarkers on the TF data layer.
# Reproduce its Seurat v5 avg_log2FC ranking, separately from the waterfall.
seurat_mean <- function(x) log2((rowSums(expm1(x)) + 1) / ncol(x))
effect <- seurat_mean(auc[, ko, drop = FALSE]) - seurat_mean(auc[, !ko, drop = FALSE])
ranked <- data.frame(regulon = rownames(auc), avg_log2FC = effect)
selected <- bind_rows(KO = head(arrange(filter(ranked, avg_log2FC > 0), desc(avg_log2FC)), 50),
                      WT = head(arrange(filter(ranked, avg_log2FC < 0), avg_log2FC), 50),
                      .id = "higher")
csv(selected, "selected_regulons")
if (any(!selected$regulon %in% targets$regulon)) stop("Regulons with no target annotation.")
# Retain the subtype-genotype combinations shown in the submitted S5 heatmap.
ann <- expand.grid(genotype = c("WT", "KO"), state = states[c(1:4, 7:9, 5:6, 10:11)], stringsAsFactors = FALSE)
rownames(ann) <- paste(ann$state, ann$genotype, sep = "_")
group <- paste(sub$state, sub$genotype, sep = "_")
ann <- ann[rownames(ann) %in% group, , drop = FALSE]
mat <- sapply(rownames(ann), function(g) rowMeans(auc[, group == g, drop = FALSE]))
csv(data.frame(regulon = rownames(mat), mat, check.names = FALSE), "regulon_group_means")
z <- t(scale(t(mat[selected$regulon, , drop = FALSE])))
z[!is.finite(z)] <- 0
# Standardize over all observed groups before restricting the display.
keep <- !(ann$genotype == "KO" & ann$state %in% c("WT-PMC", "WT-DMC")) &
        !(ann$genotype == "WT" & ann$state %in% c("KO-PMC", "KO-DMC", "Krt13+Clu+ D-MC"))
ann <- ann[keep, , drop = FALSE]
z <- z[, keep, drop = FALSE]
pheatmap::pheatmap(z, cluster_cols = FALSE, annotation_col = ann,
                   color = colorRampPalette(c("#24529D", "#FFFFFF", "#B72038"))(101),
                   breaks = seq(-max(abs(z)), max(abs(z)), length.out = 102), border_color = NA,
                   fontsize_row = 7, filename = out("S5_regulons.pdf"), width = 11, height = 15)

# A frozen local export can replace the online msigdbr Hallmark query.
gmt <- input("hallmark_mouse.csv")
terms <- if (file.exists(gmt)) read.csv(gmt) else
  msigdbr::msigdbr(species = "Mus musculus", collection = "H")
terms <- distinct(terms, gs_name, gene_symbol)
csv(terms, "hallmark_mouse")
ora <- function(direction) {
  regs <- selected$regulon[selected$higher == direction]
  genes <- unique(targets$gene[targets$regulon %in% regs])
  res <- clusterProfiler::enricher(gene = genes, universe = unique(targets$gene),
      TERM2GENE = terms, pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500,
      pvalueCutoff = 1, qvalueCutoff = 1)
  if (is.null(res)) return(NULL)
  as.data.frame(res)
}
hall <- bind_rows(lapply(setNames(c("KO", "WT"), c("KO", "WT")), ora), .id = "higher")
csv(hall, "regulon_Hallmark")
# Panel 3G shows selected terms. Keep the full statistics in the CSV.
show_ko <- c("EPITHELIAL_MESENCHYMAL_TRANSITION","TGF_BETA_SIGNALING","PROTEIN_SECRETION",
             "WNT_BETA_CATENIN_SIGNALING","MITOTIC_SPINDLE","HEDGEHOG_SIGNALING")
show_wt <- c("IL6_JAK_STAT3_SIGNALING","INTERFERON_GAMMA_RESPONSE","INTERFERON_ALPHA_RESPONSE",
             "INFLAMMATORY_RESPONSE","TNFA_SIGNALING_VIA_NFKB","COMPLEMENT","IL2_STAT5_SIGNALING")
sig <- if (nrow(hall)) filter(hall, p.adjust < 0.05,
    (higher == "KO" & ID %in% paste0("HALLMARK_", show_ko)) |
    (higher == "WT" & ID %in% paste0("HALLMARK_", show_wt))) else hall
if (nrow(sig)) {
  sig$ratio <- vapply(strsplit(sig$GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]),
                      numeric(1))
  sig$term <- gsub("_", " ", sub("^HALLMARK_", "", sig$Description))
  panel("3G_Hallmark", ggplot(sig, aes(higher, term, color = -log10(p.adjust), size = ratio)) +
          geom_point() + scale_color_viridis_c() +
          labs(x = "Higher regulon activity", y = NULL, size = "Gene ratio", color = "-log10(FDR)"),
        10, max(5, length(unique(sig$term)) * 0.36))
} else warning("No display Hallmark terms reached BH FDR < 0.05.")
