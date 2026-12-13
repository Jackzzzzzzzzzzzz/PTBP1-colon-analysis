# Figures 4C-E and S8, Tables S3-S4. Requires 01_preprocess.R.
source("analysis/scrna_seq/20_junction_functions.R")
dir.create(sc_out, recursive = TRUE, showWarnings = FALSE)

all_cells <- readRDS("results/scrna_seq/all_cells.rds")
iec <- readRDS("results/scrna_seq/iec.rds")
stopifnot(all(colnames(iec) %in% colnames(all_cells)), !anyNA(iec$state))
md <- data.frame(cell.id = colnames(all_cells), sampleID = as.character(all_cells$orig.ident),
                 genotype = as.character(all_cells$genotype),
                 state = as.character(iec$state[match(colnames(all_cells), colnames(iec))]))
xy <- Embeddings(all_cells, "umap")[md$cell.id, 1:2, drop = FALSE]
rm(iec, all_cells)
m <- make_marvel(md, xy)
write.csv(md, file.path(sc_out, "cell_order.csv"), row.names = FALSE)

# Save only the subset required for validation, before MARVEL downsampling.
keep <- m$sj.metadata$gene_short_name.start %in% c("Ptbp1", "Hnrnpa1")
exons <- m$gtf[m$gtf$V3 == "exon" & grepl('gene_name "(Ptbp1|Hnrnpa1)"', m$gtf$V9), ]
saveRDS(list(metadata = md, sj = m$sj.count.matrix[keep, , drop = FALSE],
             symbols = m$sj.metadata$gene_short_name.start[keep],
             hn = as.numeric(m$gene.count.matrix["Hnrnpa1", ]), exons = exons),
        file.path(sc_out, "validation.rds"))
m$gtf <- NULL

# All annotated IECs (including EECs) contribute to the pooled test.
# Only the eight reported contrasts are used in panels E and F.
p_mc <- c("WT-PMC", "KO-PMC")
d_mc <- c("WT-DMC", "KO-DMC")
groups <- list(IEC = unique(na.omit(md$state)), Stem = "Stem", TAC = "TAC", AP = "AP",
               "P-MC" = p_mc, "Mid-MC" = "Mid-MC", "D-MC" = d_mc,
               "Krt13+Clu+ D-MC" = "Krt13+Clu+ D-MC", "Goblet + SP" = "Goblet + SP")
tests <- lapply(names(groups), function(label) {
  wt_group <- if (label == "Krt13+Clu+ D-MC") d_mc else groups[[label]]
  wt <- md$cell.id[md$genotype == "WT" & md$state %in% wt_group]
  ko <- md$cell.id[md$genotype == "KO" & md$state %in% groups[[label]]]
  compare_sj(m, wt, ko, label)
})
# Report discrepancies without modifying calls.
ref <- setNames(c(41, 260, 321, 67, 143, 59, 42, 198, 82), c("IEC", states))
result <- save_sj(tests, sc_out, ref)
rm(m, tests)

pooled <- filter(result$tests, comparison == "IEC") |> arrange(dsj)
lab <- filter(pooled, dsj, gene_short_name %in% c("Mt1", "Aldoa", "Hnrnpa1", "Prdx1",
                                                 "Mvb12a", "Map2k2", "Agr2")) |>
  group_by(gene_short_name, direction) |>
  mutate(label = ifelse(n() == 1, gene_short_name, paste0(gene_short_name, " x ", n()))) |>
  slice_max(abs(delta), n = 1, with_ties = FALSE) |> ungroup()
p <- ggplot(pooled, aes(mean.expr.gene.norm.g1.g2, delta, color = direction)) +
  geom_hline(yintercept = c(-5, 5), linetype = 2, color = "grey60") +
  geom_point(size = 1.4, alpha = 0.8) +
  ggrepel::geom_text_repel(data = lab, aes(label = label), seed = 1, max.overlaps = Inf) +
  scale_color_manual(values = direction_colors) +
  labs(x = "Mean log2(CP10K + 1)", y = "KO - WT junction usage (percentage points)", color = NULL) +
  theme_classic()
ggsave(file.path(sc_out, "4C_IEC.pdf"), p, width = 8, height = 5)

totals <- filter(result$summary, comparison != "IEC")
sub <- filter(result$tests, dsj, comparison != "IEC")
p <- ggplot(sub, aes(comparison, fill = direction)) +
  geom_bar() +
  geom_text(data = totals, aes(comparison, total, label = total), inherit.aes = FALSE, hjust = -0.3) +
  scale_x_discrete(limits = rev(states)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = direction_colors) + coord_flip() +
  labs(x = NULL, y = "Differential splice junctions", fill = "KO vs WT") + theme_classic()
ggsave(file.path(sc_out, "4E_subtypes.pdf"), p, width = 8, height = 5)

# Display terms from the submitted panels only if returned by the current GO run.
# Export the complete enriched set in GO_BP.csv regardless of display choices.
terms <- list(
  IEC = c("cytoplasmic translation", "ribonucleoprotein complex biogenesis", "ERBB signaling pathway",
          "cellular response to reactive oxygen species", "regulation of stress-activated MAPK cascade",
          "positive regulation of cell cycle G1/S phase transition", "detoxification"),
  Stem = c("NADP metabolic process", "oxidative phosphorylation", "cytoplasmic translation",
           "intrinsic apoptotic signaling pathway in response to oxidative stress", "ATP metabolic process",
           "epithelial cell migration", "cellular response to oxygen levels", "positive regulation of DNA metabolic process",
           "response to oxidative stress", "regulation of response to wounding", "RNA splicing",
           "regulation of translation", "response to hypoxia"),
  TAC = c("cytoplasmic translation", "regulation of stress-activated MAPK cascade",
          "ribonucleoprotein complex biogenesis", "positive regulation of wound healing", "ATP metabolic process",
          "positive regulation of mitotic cell cycle phase transition", "intrinsic apoptotic signaling pathway",
          "response to oxidative stress", "mitotic nuclear division", "regulation of DNA repair"),
  AP = c("antigen processing and presentation of exogenous antigen", "cellular senescence",
         "mRNA splicing, via spliceosome", "protein-RNA complex organization", "regulation of translation",
         "mitotic cell cycle phase transition"),
  "Mid-MC" = c("cytoplasmic translation", "positive regulation of intrinsic apoptotic signaling pathway",
               "regulation of epithelial cell migration", "ATP metabolic process",
               "positive regulation of cell cycle phase transition", "ERBB signaling pathway",
               "regulation of response to wounding", "negative regulation of immune response",
               "ribonucleoprotein complex biogenesis", "defense response to bacterium",
               "response to oxidative stress", "regulation of cell growth"),
  "P-MC" = c("antigen processing and presentation of exogenous peptide antigen via MHC class II",
             "cytoplasmic translation", "NADP metabolic process", "cellular senescence",
             "regulation of stress-activated MAPK cascade", "exit from mitosis",
             "intrinsic apoptotic signaling pathway in response to oxidative stress",
             "ribonucleoprotein complex biogenesis", "ATP metabolic process", "response to oxidative stress",
             "RNA splicing", "response to virus"),
  "D-MC" = c("negative regulation of cellular response to oxidative stress",
             "negative regulation of response to endoplasmic reticulum stress",
             "cell cycle G2/M phase transition", "ATP metabolic process", "ribose phosphate metabolic process",
             "calcium ion homeostasis"),
  "Krt13+Clu+ D-MC" = c("NADP metabolic process", "cytoplasmic translation", "antigen processing and presentation",
                        "ATP metabolic process", "ERBB signaling pathway", "response to reactive oxygen species",
                        "regulation of apoptotic signaling pathway", "response to oxidative stress",
                        "regulation of actin cytoskeleton organization", "wound healing")
)
for (label in names(terms)) {
  selected <- terms[[label]]
  df <- filter(result$go, comparison == label, Description %in% selected)
  if (!nrow(df)) {
    warning("No submitted GO terms found in the enrichment result for ", label)
    next
  }
  df$term <- vapply(df$Description, function(x) paste(strwrap(x, 39), collapse = "\n"), character(1))
  p <- ggplot(df, aes(enrichment, reorder(term, enrichment), size = Count,
                      colour = -log10(pmax(p.adjust, .Machine$double.xmin)))) +
    geom_point() + scale_size(range = c(3, 8)) + scale_color_viridis_c() +
    labs(title = label, x = "Fold enrichment", y = NULL, colour = "-log10(BH p)", size = "Genes") +
    theme_bw()
  fname <- if (label == "IEC") "4D_GO.pdf" else paste0("S8_GO_", make.names(label), ".pdf")
  ggsave(file.path(sc_out, fname), p, width = 8, height = 2 + nrow(df) * 0.59)
}

# If available, compare coordinates and concordance classes with S3/S4.
workbook <- "data/Supplement_Tables.xlsx"
if (file.exists(workbook)) {
  pooled_ref <- as.data.frame(readxl::read_xlsx(workbook, sheet = "S3 Junctions", skip = 4))
  subtype_ref <- as.data.frame(readxl::read_xlsx(workbook, sheet = "S4 Junctions", skip = 4))
  fields <- c("coord.intron", "gene_short_name", "cor.complete")
  colnames(pooled_ref) <- fields
  pooled_ref$comparison <- "IEC"
  colnames(subtype_ref) <- c("population", fields)
  original <- c("Stem cells", "Transit-amplifying cells", "Transitional colonocytes",
                "Proximal mature colonocytes", "Mid-mature colonocytes",
                "Distal mature colonocytes", "Krt13\u207aClu\u207a distal mature colonocytes",
                "Goblet cells")
  subtype_ref$comparison <- states[match(subtype_ref$population, original)]
  stopifnot(!anyNA(subtype_ref$comparison))
  audit_sj(filter(result$tests, dsj), bind_rows(pooled_ref, subtype_ref), sc_out)
}
