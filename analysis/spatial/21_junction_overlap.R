# Figures 5D, 5E (DSJ genes) and S9F. Requires both MARVEL analyses and
# spatial pooled differential expression and GO GSEA.
source("analysis/scrna_seq/20_junction_functions.R")
sc <- read.csv(file.path(sc_out, "DSJ.csv")) |> filter(comparison == "IEC")
st <- read.csv(file.path(st_out, "DSJ.csv"))
deg <- read.csv("results/spatial/DEG_IEC.csv")
stopifnot("avg_log2FC" %in% names(deg), !anyDuplicated(st$coord.intron))
measure <- data.frame(test = rep(c("DEG", "DSJ"), c(nrow(deg), nrow(st))),
                      direction = c(ifelse(deg$avg_log2FC > 0, "Up", "Down"), st$direction))
summary <- count(measure, test, direction, name = "count")
write.csv(summary, file.path(st_out, "5D_counts.csv"), row.names = FALSE)
p <- ggplot(summary, aes(test, count, fill = direction)) +
  geom_col(width = 0.68) +
  geom_text(aes(label = count), position = position_stack(vjust = 0.5), color = "white") +
  scale_fill_manual(values = direction_colors) + labs(x = NULL, y = "Count", fill = "KO vs WT") +
  theme_classic()
ggsave(file.path(st_out, "5D_epithelium.pdf"), p, width = 5, height = 4)

# Figure 5E uses gene-level overlap, irrespective of the individual intron.
a <- unique(sc$gene_short_name)
b <- unique(st$gene_short_name)
genes <- sort(union(a, b))
sets <- data.frame(gene = genes, scRNA = genes %in% a, Visium = genes %in% b)
write.csv(sets, file.path(st_out, "5E_DSJs_by_gene.csv"), row.names = FALSE)
shared <- length(intersect(a, b))
if (shared != 9L) warning("Cross-platform overlap differs from the nine reported genes")
overlap <- data.frame(x = c(-1.05, 0, 1.05),
                      n = c(length(a) - shared, shared, length(b) - shared))
theta <- seq(0, 2 * pi, length.out = 320)
circles <- bind_rows(data.frame(x = cos(theta) - 0.55, y = sin(theta), set = "scRNA-seq"),
                     data.frame(x = cos(theta) + 0.55, y = sin(theta), set = "Visium"))
p <- ggplot(circles, aes(x, y, fill = set)) +
  geom_polygon(alpha = 0.45, color = "black") + coord_equal() +
  geom_text(data = overlap, aes(x = x, y = 0, label = n), inherit.aes = FALSE, size = 5) +
  scale_fill_manual(values = c("scRNA-seq" = "#00BFC4", Visium = "#F8766D")) +
  theme_void() + theme(legend.position = "bottom") + labs(title = "DSJ-associated genes", fill = NULL)
ggsave(file.path(st_out, "5E_DSJ_overlap.pdf"), p, width = 5, height = 4)

# Selected GO BP rows from S9F. SJ tests are unsigned overrepresentation.
terms <- c("positive regulation of cell migration", "regulation of cell differentiation",
           "lipid metabolic process", "DNA repair", "regulation of cell population proliferation",
           "digestion", "DNA damage response", "regeneration", "response to bacterium",
           "mitotic cell cycle phase transition", "ATP metabolic process", "RNA splicing",
           "regulation of cell growth", "regulation of translation",
           "antimicrobial humoral immune response mediated by antimicrobial peptide",
           "regulation of protein catabolic process", "response to oxidative stress",
           "antigen processing and presentation of exogenous antigen",
           "negative regulation of T cell activation", "intrinsic apoptotic signaling pathway")
ora <- read.csv(file.path(st_out, "GO_BP.csv"))
# The pooled GSEA export retains all terms, whereas the S9F input
# in ST_All_Sample_Crypt.R used a BH-adjusted cutoff of 0.05.
gsea <- read.csv("results/spatial/GO_IEC.csv") |> filter(p.adjust <= 0.05)
combined <- bind_rows(
  transmute(ora, method = "SJ", Description, FDR = p.adjust, NES = NA_real_),
  transmute(gsea, method = "GSEA", Description, FDR = p.adjust, NES = NES)
) |> filter(Description %in% terms, is.finite(FDR)) |>
  mutate(term = factor(Description, levels = rev(terms)), method = factor(method, c("SJ", "GSEA")),
         significance = -log10(pmax(FDR, .Machine$double.xmin)))
if (!setequal(as.character(combined$method), c("SJ", "GSEA")))
  stop("Missing selected terms for one or both analyses. Check the pooled GO tables.")
write.csv(combined, file.path(st_out, "S9F_GO.csv"), row.names = FALSE)
p <- ggplot(combined, aes(method, term, size = significance, fill = NES)) +
  geom_point(shape = 21, colour = "grey20") +
  scale_fill_gradient2(low = "#3B82F6", mid = "white", high = "#EF4444",
                       midpoint = 0, na.value = "white") +
  scale_size_continuous(range = c(2, 9)) +
  scale_y_discrete(labels = function(x) vapply(x, function(z) paste(strwrap(z, 44), collapse = "\n"),
                                              character(1))) +
  labs(x = NULL, y = NULL, size = "-log10(FDR)") + theme_bw()
ggsave(file.path(st_out, "S9F_GO.pdf"), p, width = 8, height = 10)
