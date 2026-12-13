# Shared by the Visium scripts. Run all entry points from the repository root.
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})
set.seed(2025)
options(future.globals.maxSize = 10 * 1024^3)
indir <- "data/spatial"
outdir <- "results/spatial"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
output <- function(name) file.path(outdir, name)
save_table <- function(x, name) write.csv(x, output(name), row.names = FALSE)
save_plot <- function(plot, name, width = 8, height = 5) {
  ggsave(output(paste0(name, ".pdf")), plot, width = width, height = height,
         units = "in", useDingbats = FALSE)
}
manifest <- read.delim("metadata/visium.tsv", stringsAsFactors = FALSE)
stopifnot(nrow(manifest) == 15, !anyDuplicated(manifest$sample_id),
          all(table(factor(manifest$genotype, c("WT", "KO"))) == c(8, 7)),
          !"KO_691" %in% manifest$sample_id)
# Match original concatenation order for stochastic steps.
manifest <- manifest[order(as.integer(sub("slice", "", manifest$image))), ]
samples <- manifest$sample_id
gt_colors <- c(WT = "#00BFC4", KO = "#F8766D")
tissue_colors <- c(Epithelium = "#F8766D", Muscularis = "#7CAE00",
                   LP = "#00BFC4", "Lymphoid structures" = "#C77CFF")
domain_colors <- c("Distal Crypt Top" = "#F8766D", "Middle Crypt Top" = "#B79F00",
                   "Proximal Crypt Top" = "#00BA38", "Distal Crypt Base" = "#00BFC4",
                   "Middle Crypt Base" = "#619CFF", "Proximal Crypt Base" = "#F564E3")
cluster_spots <- function(object, resolution) {
  object <- SCTransform(object, assay = "Spatial", variable.features.n = 3000,
                        seed.use = 2025, verbose = FALSE)
  object <- RunPCA(object, features = VariableFeatures(object), npcs = 50,
                   seed.use = 42, verbose = FALSE)
  object <- FindNeighbors(object, dims = 1:25, verbose = FALSE)
  object <- FindClusters(object, algorithm = 4, resolution = resolution,
                         random.seed = 2025, verbose = FALSE)
  RunUMAP(object, dims = 1:25, seed.use = 42, verbose = FALSE)
}

# Index the original maps from 1. Some Leiden wrappers start numbering at 0.
map_clusters <- function(ids, labels, name) {
  keys <- as.character(ids)
  override <- file.path(indir, paste0(name, "_map.tsv"))
  if (file.exists(override)) {
    m <- read.delim(override, na.strings = c("NA", ""))
    stopifnot(!anyDuplicated(m$cluster), all(is.na(m$label) | m$label %in% labels))
    labels <- setNames(m$label, m$cluster)
  } else {
    if ("0" %in% keys) keys <- as.character(as.integer(keys) + 1L)
    names(labels) <- seq_along(labels)
  }
  if (!setequal(unique(keys), names(labels))) {
    stop("The new clusters differ from the submitted map. Review results/spatial/",
         name, "_markers.csv and supply ", override, " with cluster and label columns.")
  }
  unname(labels[keys])
}
# Include zeros in per-mouse proportions. Propeller uses sample_id as replicate.
composition <- function(meta, column, prefix) {
  groups <- droplevels(factor(meta[[column]]))
  stopifnot(!anyNA(groups), setequal(unique(meta$sample_id), samples))
  tab <- table(sample_id = meta$sample_id, annotation = groups)
  df <- as.data.frame(prop.table(tab, 1), responseName = "proportion")
  df$genotype <- factor(manifest$genotype[match(df$sample_id, samples)], c("WT", "KO"))
  fit <- speckle::propeller(clusters = groups, sample = meta$sample_id,
                             group = factor(meta$genotype, c("WT", "KO")))
  save_table(df, paste0(prefix, "_proportions.csv"))
  save_table(data.frame(annotation = rownames(fit), fit), paste0(prefix, "_propeller.csv"))
  stats <- aggregate(proportion ~ genotype + annotation, df, mean)
  stats$sd <- aggregate(proportion ~ genotype + annotation, df, sd)$proportion
  marks <- aggregate(I(proportion + sd) ~ annotation, stats, max)
  names(marks)[2] <- "height"
  marks$fdr <- fit$FDR[match(as.character(marks$annotation), rownames(fit))]
  stars <- marks[which(marks$fdr < .05), , drop = FALSE]
  p <- ggplot(stats, aes(annotation, proportion, fill = genotype)) +
    geom_col(position = position_dodge(.8), width = .74) +
    geom_errorbar(aes(ymin = pmax(0, proportion - sd), ymax = proportion + sd),
                  position = position_dodge(.8), width = .22) +
    geom_text(data = stars, aes(x = annotation, y = height), label = "*",
              size = 6, vjust = -.1, inherit.aes = FALSE) +
    scale_y_continuous(labels = scales::label_percent(), expand = expansion(c(0, .12))) +
    scale_fill_manual(values = gt_colors) + theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
    labs(x = NULL, y = "Spot proportion per mouse (mean ± SD)", fill = NULL)
  save_plot(p, prefix)
}

# For archived counts without images retain the layout as a scatterplot.
plot_sections <- function(object, column, prefix, palette = NULL) {
  md <- object[[]]
  pdf(output(paste0(prefix, ".pdf")), width = 8, height = 6, useDingbats = FALSE)
  on.exit(dev.off())
  for (id in samples) {
    z <- md[md$sample_id == id, , drop = FALSE]
    z$value <- z[[column]]
    p <- ggplot()
    img <- file.path(indir, id, "outs", "spatial", "tissue_lowres_image.png")
    if (file.exists(img) && all(is.finite(z$pxl_col_in_fullres))) {
      raster <- png::readPNG(img, native = TRUE)
      p <- p + annotation_raster(raster, 0, ncol(raster), -nrow(raster), 0) +
        expand_limits(x = c(0, ncol(raster)), y = c(-nrow(raster), 0))
    }
    p <- p + geom_point(data = z, aes(x_lowres, -y_lowres, color = value),
                        size = 1.45, alpha = .9) +
      coord_fixed(expand = FALSE) + theme_void() +
      labs(title = id, color = if (is.null(palette)) "Score" else NULL)
    if (is.null(palette)) {
      p <- p + scale_color_viridis_c(limits = c(0, 1))
    } else {
      p <- p + scale_color_manual(values = palette, drop = FALSE)
    }
    print(p)
  }
}
