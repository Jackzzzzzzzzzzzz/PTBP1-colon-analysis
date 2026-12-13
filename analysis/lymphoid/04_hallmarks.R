# S14. Mouse-level Wilcoxon tests and classifier-excluded Hallmark GSEA.
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
out <- "results/lymphoid"
export <- function(d, stem) write.csv(d, file.path(out, paste0(stem, ".csv")), row.names = FALSE)
x <- readRDS(file.path(out, "focus_profiles.rds"))
sp <- x$spots
f <- x$foci
stopifnot(identical(colnames(x$counts), sp$spot_id))
mice <- read.delim("metadata/lymphoid_tissue_counts.tsv")
# Exclude all genes used to assign labels, including inspection panels
# that do not appear in the compact dot plots.
c022_annotation_panels <- function() list(
  B_GC_DZ_LZ=c("Ms4a1","Cd79a","Cd79b","Cd19","Bcl6","S1pr2","Gcsam",
    "Aicda","Mef2b","Mybl1","Cxcr4","Ccnd3","Mki67","Top2a",
    "Cd83","Cd86","Cd40","Gpr183"),
  T_FDC_APC=c("Cd3d","Cd3e","Cd3g","Cd2","Lat","Lck","Cd4","Cd8a",
    "Cd8b1","Cxcl13","Cr2","Mfge8","Cd74","H2-Ab1","Lyz2","Itgax"),
  NonGC_epithelium=c("Ms4a1","Cd79a","Fcer2a","Cd38","Sell","Klf2",
    "Jchain","Mzb1","Epcam","Krt8","Krt18","Krt19","Krt20","Lypd8","Cldn4"))

classifier <- read.csv(file.path(out, "classifier_genes.csv"))$gene
exclude <- intersect(rownames(x$counts), union(classifier, unlist(c022_annotation_panels())))
export(data.frame(gene = exclude), "S14_exclusions")
if (length(exclude) != 116L) warning("Expected 116 measured classifier/annotation genes.")

# The manuscript run used MSigDB Hallmark genes mapped to mouse symbols.
cache <- "data/lymphoid/hallmark.rds"
if (file.exists(cache)) {
  sets <- readRDS(cache)
} else {
  g <- msigdbr::msigdbr(species = "Mus musculus", collection = "H")
  sets <- lapply(split(g$gene_symbol, g$gs_name), unique)
}
stopifnot(is.list(sets), length(sets) == 50L, !anyDuplicated(names(sets)),
          all(startsWith(names(sets), "HALLMARK_")))
saveRDS(sets, file.path(out, "Hallmark_mouse_gene_sets_used.rds"))

# Sum raw spot counts for every mouse. An absent class never contributes
# an artificial zero-expression observation.
compare <- function(labels, cl, i) {
  ids <- which(labels == cl)
  groups <- split(ids, factor(sp$sample_id[ids], levels = mice$sample_id))
  pb <- vapply(groups, function(j) as.numeric(Matrix::rowSums(x$counts[, j, drop = FALSE])),
               numeric(nrow(x$counts)))
  rownames(pb) <- rownames(x$counts)
  qc <- data.frame(class = cl, mice[c("sample_id", "genotype")], spots = lengths(groups),
                   counts = colSums(pb), row.names = mice$sample_id)
  qc$included <- qc$spots >= 2L & qc$counts >= 1000L
  meta <- qc[qc$included, c("sample_id", "genotype")]
  pb <- pb[, rownames(meta), drop = FALSE]
  wt <- meta$genotype == "WT"
  ko <- meta$genotype == "KO"
  if (min(sum(wt), sum(ko)) < 3L) stop("Insufficient mouse replication in ", cl)
  message(cl, "  WT ", sum(wt), "  KO ", sum(ko))
  cpm <- sweep(pb, 2L, colSums(pb) / 1e6, "/")
  detected <- function(j) rowSums(cpm[, j, drop = FALSE] >= 1) >= max(2, ceiling(.3 * sum(j)))
  keep <- rowSums(pb) >= 10 & (detected(wt) | detected(ko))
  if (sum(keep) < 200L) stop("Insufficient genes in ", cl)
  # Retained genes define the library size for LogNormalize.
  obj <- CreateSeuratObject(counts = pb[keep, , drop = FALSE], assay = "Spatial", meta.data = meta)
  obj <- NormalizeData(obj, scale.factor = 1e6, verbose = FALSE)
  Idents(obj) <- "genotype"
  z <- FindMarkers(obj, assay = "Spatial", ident.1 = "KO", ident.2 = "WT",
                   test.use = "wilcox", logfc.threshold = 0, min.pct = 0, min.diff.pct = -Inf,
                   min.cells.feature = 1L, min.cells.group = 3L, random.seed = 2026, verbose = FALSE)
  d <- data.frame(class = cl, gene = rownames(z), log2FC = z$avg_log2FC, p = z$p_val)
  d$FDR <- p.adjust(d$p, "BH")
  d$excluded <- d$gene %in% exclude
  d$score <- sign(d$log2FC) * qnorm(pmax(d$p, .Machine$double.xmin) / 2, lower.tail = FALSE) +
    1e-8 * d$log2FC
  r <- subset(d, !excluded & is.finite(score))
  r <- r[order(-abs(r$score), r$gene), ]
  r <- r[!duplicated(r$gene), ]
  ranks <- sort(setNames(r$score, r$gene), decreasing = TRUE)
  if (length(ranks) < 1000L) stop("Insufficient ranked genes in ", cl)
  set.seed(2026L + i)
  gsea <- as.data.frame(fgsea::fgseaMultilevel(pathways = sets, stats = ranks, minSize = 15L,
                                               maxSize = 500L, scoreType = "std", nproc = 1L))
  gsea$leadingEdge <- vapply(gsea$leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))
  gsea$class <- cl
  list(qc = qc, DE = d, GSEA = gsea)
}
focus <- ifelse(f$eligible_label[match(sp$focus_id, f$focus_id)], sp$broad, NA_character_)
zones <- sp$compartment
run_family <- function(labels) {
  classes <- unique(labels[!is.na(labels)])
  lapply(seq_along(classes), function(i) compare(labels, classes[i], i))
}
results <- c(run_family(focus), run_family(zones))
combine <- function(key) do.call(rbind, lapply(results, "[[", key))
qc <- combine("qc")
gsea <- combine("GSEA")
export(qc, "mouse_pseudobulk_QC")
export(combine("DE"), "mouse_DE")
export(gsea, "Hallmark")
# Restrict displays only after fgsea has corrected over all tested sets.
heatmap_panel <- function(classes, pathways, file, width, height) {
  n <- with(subset(qc, included), table(class, genotype))
  axis <- setNames(paste0(gsub(" ", "\n", classes), "\nn=", n[classes, "WT"], "/",
                          n[classes, "KO"]), classes)
  grid <- expand.grid(class = classes, pathway = pathways, stringsAsFactors = FALSE)
  d <- merge(grid, gsea, by = c("class", "pathway"), all.x = TRUE)
  d$class <- factor(d$class, levels = classes)
  d$pathway <- factor(d$pathway, levels = rev(pathways))
  p <- ggplot(d, aes(class, pathway)) + geom_tile(aes(fill = NES), color = "white") +
    geom_point(data = subset(d, is.finite(NES) & padj <= .05), size = 1.5) +
    geom_text(data = subset(d, !is.finite(NES)), label = "NA", size = 2.7) +
    scale_fill_gradient2(low = "#2166AC", high = "#B2182B", na.value = "grey85") +
    scale_x_discrete(labels = axis) +
    scale_y_discrete(labels = function(s) gsub("_", " ", sub("^HALLMARK_", "", s))) +
    labs(x = NULL, y = NULL, caption = "n = WT/KO. Black dots indicate Hallmark FDR <= 0.05.") +
    theme_minimal(base_size = 10) + theme(panel.grid = element_blank(), legend.position = "bottom")
  ggsave(file.path(out, paste0(file, ".pdf")), p, width = width, height = height,
         device = "pdf", useDingbats = FALSE, encoding = "WinAnsi.enc")
}
selected <- paste0("HALLMARK_", c("EPITHELIAL_MESENCHYMAL_TRANSITION", "ANGIOGENESIS",
  "TGF_BETA_SIGNALING", "TNFA_SIGNALING_VIA_NFKB", "IL6_JAK_STAT3_SIGNALING",
  "INFLAMMATORY_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "E2F_TARGETS", "G2M_CHECKPOINT",
  "MITOTIC_SPINDLE", "OXIDATIVE_PHOSPHORYLATION"))
heatmap_panel(c("LZ-like", "DZ-like"), selected, "Fig7F", 7.2, 5.3)
heatmap_panel(unique(na.omit(focus)), sort(names(sets)), "FigS14", 7.5, 12)
heatmap_panel(unique(zones), sort(names(sets)), "FigS15", 13.5, 12)
