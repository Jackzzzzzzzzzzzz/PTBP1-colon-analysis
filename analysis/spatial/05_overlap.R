# Figure 5E-F. Parts of the network are manually annotated in ST_Cytoscape.R.
# The membership table retains every tested DEG, including unclassified genes.
out <- "results/spatial"
get_genes <- function(file) {
  x <- read.csv(file)
  stopifnot("gene" %in% names(x), !anyNA(x$gene), !anyDuplicated(x$gene))
  as.character(x$gene)
}
a <- get_genes("results/scrna_seq/DEG_IEC.csv")
b <- get_genes(file.path(out, "DEG_IEC.csv"))
shared <- intersect(a, b)
if (length(shared) != 44) warning("The submitted figure reported 44 shared DEGs.")
genes <- union(a, b)
membership <- data.frame(gene = genes, scRNA = genes %in% a, Visium = genes %in% b)
shared_pathway_map <- list(
  "Retinoid / xenobiotic metabolic process" = c(
    "Cyp2c55", "Ces1f", "Slc51b", "Nr1h4", "Gpt", "Pck1", "Fabp2"
  ),

  "Response to type II interferon" = c(
    "Stat1", "Gbp2", "Iigp1", "H2-Q7", "H2-Q2", "Ifit1bl1",
    "Ly6c1", "Apol10a", "Sectm1b"
  ),
  "Antimicrobial humoral immune response" = c(
    "Reg3b", "Reg3g", "Retnlb", "Wfdc2", "Wfdc17", "Guca2a", "Guca2b"
  ),

  "Epithelial stress / Inflammatory response" = c(
    "Casp4", "Il1rn", "Saa1", "Cebpb", "Hk2", "Pmepa1", "Mt1", "Mt2"
  ),

  "Differentiated colonocyte function" = c(
    "Clca4b", "Car4", "Sycn", "Klk1", "Prss30"
  )
)
iec_priority <- c(
  "Ciita", "H2-Aa", "H2-Ab1", "H2-Eb1", "Cd74",
  "Nos2", "Duox2", "Duoxa2", "Tnf", "Socs3",
  "Igtp", "Ifit2", "Psmb8", "Tap1"
)
st_priority <- c(
  "Ang4", "Dmbt1", "Hmgcs2", "Aldh1a1", "Car1",
  "Clca1", "Itln1", "Fabp6", "Slc51a", "Prap1",
  "Reg4", "Cxcl14", "C3", "Ccl5"
)

classes <- stack(shared_pathway_map)
membership$group <- as.character(classes$ind[match(genes, classes$values)])
membership$group[!(membership$scRNA & membership$Visium)] <- NA_character_
write.csv(membership, file.path(out, "DEG_membership.csv"), row.names = FALSE)

pdf(file.path(out, "Fig5E_DEG_overlap.pdf"), 6, 4, useDingbats = FALSE)
par(mar = c(1, 1, 1, 1))
plot(NA, xlim = c(-1.65, 1.65), ylim = c(-1.1, 1.4), asp = 1, axes = FALSE, ann = FALSE)
symbols(c(-.55, .55), c(0, 0), circles = c(1, 1), inches = FALSE, add = TRUE,
        bg = c("#00BFC480", "#F8766D80"))
text(c(-.85, .85), 1.2, c("scRNA-seq IEC", "Visium epithelium"))
text(c(-1, 0, 1), 0, c(length(setdiff(a, b)), length(shared), length(setdiff(b, a))), cex = 1.4)
dev.off()

# Representative single-platform genes flank shared, functionally grouped genes.
representatives <- function(x, priority) head(unique(c(intersect(priority, x), x)), 14)
genes_a <- representatives(setdiff(a, b), iec_priority)
genes_b <- representatives(setdiff(b, a), st_priority)
pal <- c("#B24040", "#548235", "#1F4E79", "#7030A0", "#997309")
pdf(file.path(out, "Fig5F_DEG_network.pdf"), 11, 9, useDingbats = FALSE)
par(mar = c(.3, .3, 1, .3))
plot(NA, xlim = c(-5, 5), ylim = c(0, 11), axes = FALSE, ann = FALSE)
for (s in c(-1, 1)) {
  gs <- if (s == -1) genes_a else genes_b
  ys <- seq(1, 10, length.out = length(gs))
  if (length(gs)) {
    segments(2.9*s, 5.5, 4*s, ys, col = "#BABABA")
    points(rep(4*s, length(ys)), ys, pch = 21, bg = "#DFE2E6", cex = 1.5)
    text(4*s, ys, gs, pos = if (s == -1) 2 else 4, cex = .85)
  }
}
for (k in seq_along(shared_pathway_map)) {
  gs <- intersect(shared_pathway_map[[k]], shared)
  if (!length(gs)) next
  h <- 9.2 - 2.05 * (k - 1)
  xs <- rep(seq(-1.35, 1.35, length.out = 3), length.out = length(gs))
  ys <- h + .46 - floor((seq_along(gs) - 1)/3) * .46
  for (s in c(-1, 1)) segments(2.9*s, 5.5, xs, ys, col = adjustcolor(pal[k], .24))
  rect(-2.05, h - .72, 2.05, h + 1.04, border = pal[k], lty = 3, col = "#FFFFFFE5")
  text(0, h + .82, names(shared_pathway_map)[k], font = 2, col = pal[k], cex = .9)
  text(xs, ys, gs, cex = .85)
}
points(c(-2.9, 2.9), c(5.5, 5.5), pch = 21, bg = c("#00BFC4", "#F8766D"), cex = 8)
text(c(-2.9, 2.9), 5.5, c("scRNA\nIEC", "Visium"), font = 2, cex = .87)
dev.off()
