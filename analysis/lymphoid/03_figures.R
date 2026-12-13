# Figures 7A/B/D/E and S13A/B/D. UMAP coordinates are for display only.
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
out <- "results/lymphoid"
save_plot <- function(p, file, width, height) {
  ggsave(file.path(out, paste0(file, ".pdf")), p, width = width, height = height,
         device = "pdf", useDingbats = FALSE, encoding = "WinAnsi.enc")
}
x <- readRDS(file.path(out, "focus_profiles.rds"))
sp <- x$spots
f <- x$foci
focus_cols <- c("Immature ILF" = "#4DB8E8", "Mature lymphoid follicles" = "#00A651",
                "Immature ILF (T-signature high)" = "#E0B3FF",
                "Mature lymphoid follicles (T-signature high)" = "#E69F00",
                "Unassigned" = "#777777")
zone_cols <- c("DZ-like" = "#E6194B", "LZ-like" = "#0057D9",
               "LZ–mantle-like mix" = "#009E49", "GC–T-cell mix" = "#7200A8",
               "T-cell–epithelial mix" = "#FF8C00", "Non-GC–epithelial mix" = "#00BFC4",
               "Unresolved" = "#757575")
stopifnot(identical(colnames(x$counts), sp$spot_id), all(f$display %in% names(focus_cols)),
          all(sp$compartment %in% names(zone_cols)))
umap_panel <- function(m, id, label, colors, name, size) {
  d <- data.frame(id, label, UMAP1 = m[, 1], UMAP2 = m[, 2])
  write.csv(d, file.path(out, paste0(name, ".csv")), row.names = FALSE)
  p <- ggplot(d, aes(UMAP1, UMAP2, fill = label)) +
    geom_point(shape = 21, stroke = .18, size = size) +
    scale_fill_manual(values = colors, breaks = names(colors), name = NULL) +
    theme_classic() + theme(legend.position = "bottom") +
    guides(fill = guide_legend(ncol = 2, override.aes = list(size = 3)))
  save_plot(p, name, 7.2, 6.5)
}
set.seed(2026)
u <- uwot::umap(scale(x$features), n_neighbors = 5L, min_dist = .1, metric = "cosine",
                n_epochs = 500L, init = "pca", init_sdev = 1e-4, scale = FALSE,
                pca = NULL, nn_method = "annoy", n_threads = 1L, n_sgd_threads = 1L,
                fast_sgd = FALSE, verbose = FALSE)
umap_panel(u, f$focus_id, f$display, focus_cols, "Fig7A", 3.6)
dr <- RunUMAP(x$pcs, assay = "ScoreSpace", umap.method = "uwot", metric = "euclidean",
              n.neighbors = 25L, min.dist = .25, seed.use = 2026, verbose = FALSE)
umap_panel(Embeddings(dr), sp$spot_id, sp$compartment, zone_cols, "Fig7D", 1.7)

# S13A starts from counts pooled per physical focus. S13D uses a mean
# of normalized spots. Both give each contributing mouse equal weight.
markers <- function(panel, by_focus) {
  genes <- intersect(unlist(panel, use.names = FALSE), rownames(x$counts))
  counts <- as.matrix(x$counts[genes, , drop = FALSE])
  total <- Matrix::colSums(x$counts)
  if (by_focus) {
    label <- sp$display
    keep <- sp$focus_id %in% f$focus_id[f$eligible_label]
    groups <- split(which(keep), sp$focus_id[keep])
  } else {
    label <- sp$compartment
    groups <- split(seq_len(nrow(sp)), interaction(sp$sample_id, label, drop = TRUE))
    groups <- groups[lengths(groups) >= 2L]
  }
  profiles <- do.call(rbind, lapply(groups, function(i) {
    raw <- counts[, i, drop = FALSE]
    cp <- if (by_focus) rowSums(raw) / sum(total[i]) else rowMeans(sweep(raw, 2, total[i], "/"))
    data.frame(mouse = sp$sample_id[i[1]], class = label[i[1]], gene = genes,
               cp10k = 1e4 * cp, pct = 100 * rowMeans(raw > 0))
  }))
  mice <- aggregate(cbind(cp10k, pct) ~ mouse + class + gene, profiles, mean)
  d <- aggregate(cbind(cp10k, pct) ~ class + gene, mice, mean)
  d$value <- log1p(d$cp10k)
  if (!by_focus) d$value <- ave(d$value, d$gene, FUN = function(y)
    if (sd(y) > 0) as.numeric(scale(y)) else rep(0, length(y)))
  d$gene <- factor(d$gene, levels = genes)
  d$panel <- factor(rep(names(panel), lengths(panel))[match(d$gene, unlist(panel))],
                    levels = names(panel))
  d$class <- factor(d$class, levels = rev(if (by_focus) names(focus_cols) else names(zone_cols)))
  d
}
focus_panel <- list("B-cell" = "Ms4a1", FDC = "Cr2", GC = c("Gcsam", "Aicda"),
                    "T-cell" = c("Cd3d", "Cd3e", "Cd3g"))
zone_panel <- list("B-cell" = c("Ms4a1","Cd79a","Cd79b"), GC = c("Gcsam","Aicda","Bcl6"),
                   DZ = c("Cxcr4","Ccnd3","Mybl1"), Cycling = c("Mki67","Top2a"),
                   LZ = c("Cd83","Cd86","Cd40"), "Non-GC B" = c("Fcer2a","Cd38","Klf2"),
                   "T-cell" = c("Cd3d","Cd3e","Cd3g"), FDC = c("Cxcl13","Cr2","Mfge8"),
                   Epithelium = c("Epcam","Krt8","Krt19"))
dots <- function(d, name, width, height, scale_color) {
  write.csv(d, file.path(out, paste0(name, ".csv")), row.names = FALSE)
  p <- ggplot(d, aes(gene, class, color = value, size = pct)) +
    geom_point() + scale_color + scale_size_area("Detected spots (%)", max_size = 9, limits = c(0, 100)) +
    facet_grid(~ panel, scales = "free_x", space = "free_x") + labs(x = NULL, y = NULL) +
    theme_bw() + theme(axis.text.x = element_text(angle = 60, hjust = 1, face = "italic"))
  save_plot(p, name, width, height)
}
dots(markers(focus_panel, TRUE), "FigS13A", 10, 4.2, scale_color_viridis_c("log1p mean CP10K"))
dots(markers(zone_panel, FALSE), "FigS13D", 15, 5.3,
     scale_color_gradient2("Scaled log1p mean CP10K", low = "#2166AC", high = "#B2182B"))

# All 15 sections, including representative views. Draw only spot maps
# when matched Space Ranger frames and H&E are unavailable.
st <- readRDS("results/spatial/tissue.rds")
idx <- match(colnames(st), sp$spot_id)
st$focus_label <- ifelse(is.na(idx), "Other tissue", sp$display[idx])
st$zone_label <- ifelse(is.na(idx), "Other tissue", sp$compartment[idx])
dir.create(file.path(out, "sections"), showWarnings = FALSE)
for (mouse in unique(st$sample_id)) {
  m <- st[[]][st$sample_id == mouse, , drop = FALSE]
  path <- file.path("data/spatial", mouse, "outs/spatial/tissue_lowres_image.png")
  use_image <- file.exists(path) && all(is.finite(m$pxl_col_in_fullres)) &&
               "pxl_col_in_fullres" %in% names(m)
  if (use_image) img <- png::readPNG(path)
  for (key in c("focus_label", "zone_label")) {
    palette <- if (key == "focus_label") focus_cols else zone_cols
    tag <- if (key == "focus_label") "Fig7B_S13B" else "Fig7E"
    m$label <- m[[key]]
    p <- ggplot(m, aes(x_lowres, -y_lowres)) + coord_equal() + theme_void()
    if (use_image) {
      p <- p + annotation_raster(img, 0, dim(img)[2], -dim(img)[1], 0) +
        expand_limits(x = c(0, dim(img)[2]), y = c(-dim(img)[1], 0))
    } else {
      p <- p + geom_point(size = 1.1, colour = "grey90")
    }
    p <- p + geom_point(data = subset(m, label != "Other tissue"),
                        aes(fill = label), size = 1.8, shape = 21, stroke = .15) +
      scale_fill_manual(values = palette, breaks = names(palette)) + labs(title = mouse, fill = NULL)
    save_plot(p, file.path("sections", paste0(tag, "_", mouse)), 9, 6)
  }
}
