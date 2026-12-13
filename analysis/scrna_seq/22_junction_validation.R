# Figure 4B and Figure S7. These are mouse-level comparisons, independent
# of the cell-level permutation tests used in the MARVEL panel.
source("analysis/scrna_seq/20_junction_functions.R")
v <- readRDS(file.path(sc_out, "validation.rds"))
md <- v$metadata
stopifnot(identical(md$cell.id, colnames(v$sj)), length(v$hn) == nrow(md))
md$genotype <- factor(md$genotype, levels = c("WT", "KO"))
md$compartment <- ifelse(is.na(md$state), "Non-IEC", "IEC")
export <- function(d, name) write.csv(d, file.path(sc_out, paste0(name, ".csv")), row.names = FALSE)
panel <- function(p, name, w, h) {
  ggsave(file.path(sc_out, paste0(name, ".pdf")), p, width = w, height = h, bg = "white")
}
flox <- c(79858752L, 79860194L)
nmd <- c("chr15:103244029:103246345", "chr15:103246422:103246544")

# Map genomic intervals directly from GENCODE vM25, keeping both gene
# models and the measured junctions on the same mm10 coordinate system.
gtf_attr <- function(s, name) {
  pattern <- paste0('.*(?:^|;[[:space:]]*)', name, ' "([^"]+)".*')
  result <- sub(pattern, "\\1", s, perl = TRUE)
  ifelse(result == s, NA_character_, result)
}
ex <- v$exons
models <- data.frame(gene = gtf_attr(ex$V9, "gene_name"),
                     tx = gtf_attr(ex$V9, "transcript_id"),
                     label = gtf_attr(ex$V9, "transcript_name"),
                     type = gtf_attr(ex$V9, "transcript_type"),
                     chr = ex$V1, start = ex$V4, end = ex$V5)
models$label <- coalesce(models$label, models$tx)
stopifnot(!anyNA(models$tx), all(c("Ptbp1", "Hnrnpa1") %in% models$gene))
models <- models |> group_by(tx) |> arrange(start, .by_group = TRUE) |>
  mutate(junction = ifelse(!is.na(lead(start)),
                           paste(chr, end + 1L, lead(start) - 1L, sep = ":"), NA_character_)) |>
  ungroup()
export(models, "S7_exons_and_introns")
tracks <- function(gene, file) {
  d <- filter(models, .data$gene == .env$gene)
  if (gene == "Ptbp1") {
    d$class <- ifelse(d$start <= flox[2] & d$end >= flox[1], "Floxed interval", "Outside")
    palette <- c("Floxed interval" = "grey65", Outside = "black")
  } else {
    d <- filter(d, type %in% c("protein_coding", "nonsense_mediated_decay"))
    d$class <- ifelse(d$type == "protein_coding", "Protein coding", "NMD")
    palette <- c("Protein coding" = "#3B536F", NMD = "#BB5825")
  }
  d$y <- as.integer(factor(d$label))
  lines <- d |> group_by(y) |> summarise(a = min(start), b = max(end), .groups = "drop")
  p <- ggplot(d) +
    geom_segment(data = lines, aes(x = a, xend = b, y = y, yend = y), color = "grey45") +
    geom_rect(aes(xmin = start, xmax = end, ymin = y - 0.28, ymax = y + 0.28, fill = class)) +
    scale_fill_manual(values = palette) +
    scale_y_continuous(breaks = lines$y, labels = levels(factor(d$label))) +
    scale_x_continuous(labels = function(z) format(z, scientific = FALSE, trim = TRUE)) +
    theme_classic() + theme(legend.position = "bottom") +
    labs(x = paste("mm10", unique(d$chr), "(bp)"), y = NULL, fill = NULL, title = gene)
  if (gene == "Ptbp1") {
    p <- p + geom_vline(xintercept = flox, linetype = 2, color = "grey50")
  } else {
    p <- p + geom_vline(xintercept = c(103244029, 103246345), linetype = 2, color = "#BB5825") +
      labs(subtitle = "Dashed lines mark chr15:103244029-103246345")
  }
  panel(p, file, 10, 2 + nrow(lines) * 0.31)
}
tracks("Ptbp1", "4B_transcripts")
tracks("Hnrnpa1", "S7B_transcripts")

# As in the per-sample script, require at least one splice boundary in
# the floxed region. An intron that skips the entire interval does not qualify.
ids <- rownames(v$sj)[v$symbols == "Ptbp1"]
coords <- do.call(rbind, strsplit(ids, ":", fixed = TRUE))
a <- as.numeric(coords[, 2])
b <- as.numeric(coords[, 3])
selected <- coords[, 1] == "chr10" & (between(a, flox[1], flox[2]) | between(b, flox[1], flox[2]))
ids <- ids[selected][order(a[selected], b[selected])]
if (!length(ids)) stop("No Ptbp1 junctions have a splice boundary in the floxed region")
if (length(ids) != 8L) warning("The original S7A displayed eight Ptbp1 junctions")
sj <- bind_rows(lapply(split(seq_len(nrow(md)), interaction(md$sampleID, md$compartment, drop = TRUE)),
                       function(i) {
  data.frame(sampleID = md$sampleID[i[1]], genotype = md$genotype[i[1]],
             compartment = md$compartment[i[1]], n_cells = length(i), coord = ids,
             value = as.numeric(Matrix::rowMeans(v$sj[ids, i, drop = FALSE])))
}))
sj$coord <- factor(sj$coord, levels = ids)
export(sj, "S7A_mouse_junction_counts")
sj_welch <- function(x, group) {
  wt <- x[group == "WT"]
  ko <- x[group == "KO"]
  if (min(length(wt), length(ko)) < 2 || (sd(wt) == 0 && sd(ko) == 0)) return(NA_real_)
  t.test(wt, ko, alternative = "greater", var.equal = FALSE)$p.value
}
sj_stats <- sj |> group_by(compartment, coord) |>
  summarise(p_WT_greater = sj_welch(value, genotype), .groups = "drop")
export(sj_stats, "S7A_Welch")
s <- sj |> group_by(compartment, coord, genotype) |>
  summarise(avg = mean(value), sem = sd(value) / sqrt(n()), .groups = "drop")
marks <- s |> group_by(compartment, coord) |>
  summarise(height = max(avg + sem), .groups = "drop") |>
  left_join(sj_stats, by = c("compartment", "coord")) |> filter(p_WT_greater < 0.05)
dodge <- position_dodge(width = 0.8)
panel(ggplot(s, aes(coord, avg, fill = genotype)) +
        geom_col(position = dodge, width = 0.7) +
        geom_errorbar(aes(ymin = avg - sem, ymax = avg + sem), position = dodge, width = 0.25) +
        geom_text(data = marks, aes(coord, height), label = "*", vjust = -0.2,
                  inherit.aes = FALSE, size = 5) +
        scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
        facet_wrap(~compartment) + scale_fill_manual(values = mouse_colors) +
        labs(x = "Ptbp1 intron (mm10)", y = "Mean counts per cell (+/- SEM)", fill = NULL) +
        theme_classic() + theme(axis.text.x = element_text(angle = 55, hjust = 1)),
      "S7A_junctions", 13, 6)
total <- sj |> filter(compartment == "IEC") |> group_by(sampleID, genotype) |>
  summarise(value = sum(value), .groups = "drop")
export(total, "4B_mouse_counts")
total_p <- sj_welch(total$value, total$genotype)
export(data.frame(p_WT_greater = total_p), "4B_Welch")

mouse_plot <- function(d, ylab) {
  ggplot(d, aes(genotype, value, fill = genotype)) +
    stat_summary(fun = mean, geom = "col", width = 0.68) +
    stat_summary(fun.data = function(x) {
      data.frame(y = mean(x), ymin = mean(x) - sd(x), ymax = mean(x) + sd(x))
    }, geom = "errorbar", width = 0.2) +
    geom_point(position = position_jitter(width = 0.09, height = 0, seed = 1)) +
    scale_fill_manual(values = mouse_colors) + labs(x = NULL, y = ylab) +
    theme_classic() + theme(legend.position = "none")
}
panel(mouse_plot(total, "Floxed-region junction counts per IEC (+/- SD)") +
        labs(subtitle = paste("One-sided Welch p =", signif(total_p, 3))), "4B_floxed", 4, 4)

# Compare each state to itself, including Krt13+Clu+ D-MC (S9).
if (!all(nmd %in% rownames(v$sj)[v$symbols == "Hnrnpa1"])) stop("Missing Hnrnpa1 NMD junction")
md$sj <- as.numeric(Matrix::colSums(v$sj[nmd, , drop = FALSE]))
md$hn <- v$hn
absorptive <- c("Stem", "TAC", "AP", "Mid-MC", "WT-PMC", "KO-PMC",
                "WT-DMC", "KO-DMC", "Krt13+Clu+ D-MC")
hn <- md |> filter(state %in% absorptive) |>
  mutate(state = factor(state, levels = absorptive)) |> group_by(state, sampleID, genotype) |>
  summarise(junction = sum(sj), gene = sum(hn), n_cells = n(),
            value = 1e4 * (junction + 1) / (gene + 1), .groups = "drop")
export(hn, "S7C_mouse_ratios")
w <- hn |> group_by(state) |> group_modify(function(d, key) {
  ko <- d$value[d$genotype == "KO"]
  wt <- d$value[d$genotype == "WT"]
  p <- if (min(length(ko), length(wt)) >= 2L) {
    wilcox.test(ko, wt, alternative = "greater", exact = FALSE)$p.value
  } else NA_real_
  data.frame(n_KO = length(ko), n_WT = length(wt), p_KO_greater = p)
})
export(w, "S7C_Wilcoxon")
marks <- hn |> group_by(state, genotype) |>
  summarise(height = max(max(value), mean(value) + sd(value), na.rm = TRUE), .groups = "drop") |>
  group_by(state) |> summarise(height = max(height), .groups = "drop") |>
  left_join(w, by = "state") |> filter(p_KO_greater < 0.05)
panel(mouse_plot(hn, "NMD junctions per 10,000 Hnrnpa1 counts (+/- SD)") +
        geom_text(data = marks, aes(x = 1.5, y = height), label = "*", vjust = -0.2,
                  inherit.aes = FALSE, size = 5) +
        scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
        facet_wrap(~state, ncol = 5), "S7C_Hnrnpa1", 12, 7)
