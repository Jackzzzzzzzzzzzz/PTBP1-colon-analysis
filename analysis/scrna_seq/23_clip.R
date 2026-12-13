# Figure 4F and Table S5. --submitted uses S4 calls in place of 21_marvel.R output.
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && !identical(args, "--submitted")) stop("Usage: 23_clip.R [--submitted]")
submitted <- length(args) == 1L
out <- "results/scrna_seq/splicing"
clipfile <- "data/scrna_seq/POSTAR3_CLIPdb_module_RBP_binding_sites_sub_info-2.csv"
key <- function(x) toupper(trimws(x))
labels <- c("Stem", "TAC", "AP", "P-MC", "Mid-MC", "D-MC", "Krt13+Clu+ D-MC", "Goblet + SP")
if (submitted) {
  workbook <- "data/Supplement_Tables.xlsx"
  out <- file.path(out, "submitted")
  x <- as.data.frame(readxl::read_xlsx(workbook, sheet = "S4 Junctions", skip = 4))
  stopifnot(ncol(x) == 4L)
  lookup <- setNames(labels, c("Stem cells", "Transit-amplifying cells", "Transitional colonocytes",
                               "Proximal mature colonocytes", "Mid-mature colonocytes",
                               "Distal mature colonocytes", "Krt13\u207aClu\u207a distal mature colonocytes",
                               "Goblet cells"))
  colnames(x) <- c("population", "coord.intron", "gene_short_name", "cor.complete")
  x$comparison <- unname(lookup[x$population])
} else {
  x <- read.csv(file.path(out, "DSJ.csv"), check.names = FALSE)
  x <- filter(x, comparison != "IEC")
}
stopifnot(all(x$comparison %in% labels), !anyDuplicated(x[c("comparison", "coord.intron")]))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

raw <- read.csv(clipfile, check.names = FALSE)
protocol_col <- grep("^Protocol", names(raw), value = TRUE)
stopifnot(length(protocol_col) == 1L, all(c("Target gene symbol", "Target gene ID",
                                      "Binding site records") %in% names(raw)))
# Preserve transcript-specific records at identical loci.
ref <- raw |>
  transmute(symbol = key(.data[["Target gene symbol"]]), ensembl = .data[["Target gene ID"]],
            protocol = .data[[protocol_col]], records = as.numeric(.data[["Binding site records"]])) |>
  filter(!is.na(symbol), nzchar(symbol)) |>
  group_by(symbol) |>
  summarise(ensembl = paste(unique(ensembl), collapse = ","),
            protocol = paste(unique(protocol), collapse = "; "), records = sum(records), .groups = "drop")
stopifnot(!anyNA(ref$records))
hits <- x |> mutate(symbol = key(gene_short_name)) |> inner_join(ref, by = "symbol")
if (!nrow(hits)) stop("No overlaps. Check mouse gene symbols and input database.")
if (any(hits$protocol != "HITS-CLIP,Piranha_0.01"))
  warning("The matched protocol set differs from the submitted figure.")
genes <- hits |> group_by(gene_short_name, ensembl, records) |>
  summarise(populations = paste(unique(comparison), collapse = ", "),
            comparisons = n_distinct(comparison), junctions = n_distinct(coord.intron),
            calls = n(), .groups = "drop")
write.csv(hits, file.path(out, "S5_junction_calls.csv"), row.names = FALSE)
write.csv(genes, file.path(out, "S5_candidate_genes.csv"), row.names = FALSE)
message(nrow(ref), " CLIP genes, ", nrow(genes), " overlap genes, ", nrow(hits),
        " calls at ", n_distinct(hits$coord.intron), " unique junctions.")
if (submitted) {
  s5 <- readxl::read_xlsx(workbook, sheet = "S5 Candidate genes", skip = 4)
  i <- match(genes$gene_short_name, s5[["Gene symbol"]])
  stopifnot(nrow(s5) == nrow(genes), !anyNA(i),
            all(genes$comparisons == s5[["Comparisons"]][i]),
            all(genes$junctions == s5[["Distinct junctions"]][i]),
            all(genes$calls == s5[["Junction calls"]][i]),
            all(genes$records == s5[["CLIP records"]][i]))
}

functions <- list(
  "RNA processing" = c("Srrm2", "Raly", "Taf15"),
  "Proteasome" = c("Psma3", "Psmb1"),
  "Mitochondria\nand metabolism" = c("Cox4i1", "Fh1", "Eno3", "Glrx3"),
  "Epithelial\nproliferation" = c("Tcf7l2", "Kras", "Rala"),
  "Cytoskeleton\nand morphology" = c("Arpc1b", "Capg", "Tes", "Cd47"),
  "Other" = c("Parm1", "Tmem134")
)
# Additional hits from a rerun remain visible in a separate group.
ordered <- unlist(functions, use.names = FALSE)
group <- setNames(rep(names(functions), lengths(functions)), ordered)
extra <- setdiff(genes$gene_short_name, ordered)
dots <- hits |>
  count(comparison, gene_short_name, records, name = "junctions") |>
  mutate(category = factor(coalesce(unname(group[gene_short_name]), "Unclassified"),
                           levels = c(names(functions), "Unclassified")),
         gene = factor(gene_short_name, levels = rev(c(ordered, extra))),
         state = factor(comparison, levels = labels))
p <- ggplot(dots, aes(state, gene, size = junctions, fill = records)) +
  geom_point(shape = 21, color = "black", stroke = 0.3) +
  scale_size(range = c(3, 8), breaks = sort(unique(dots$junctions))) +
  scale_fill_gradient(low = "#FEE8C8", high = "#D95F02", trans = "sqrt") +
  scale_x_discrete(drop = FALSE) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = NULL, y = NULL, size = "DSJs", fill = "CLIP records") +
  theme_bw(base_size = 11) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0),
        axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle = 40, hjust = 1))
ggsave(file.path(out, "4F_CLIP.pdf"), p, width = 8, height = max(7, nrow(genes) * 0.36 + 2))
