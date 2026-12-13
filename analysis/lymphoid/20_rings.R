# S16, Figure S16 and Figure 7J. Rebuild each graph separately.
archived <- "--archived" %in% commandArgs(TRUE)
if (!archived) suppressPackageStartupMessages(library(Matrix))
source("analysis/lymphoid/ring_methods.R")
root <- "data/lymphoid"
out <- if (archived) "results/lymphoid/replay" else "results/lymphoid/rings"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
roster <- read.delim("metadata/visium.tsv")
ref <- read.delim("metadata/ring_counts.tsv")
foci <- read.csv("results/lymphoid/focus_spots.csv")
delta <- read.delim("data/lymphoid/ring_mask_delta.tsv")
# The archived input for 7H-I differs from the reviewed C022 partition for 7A-G.
# Restore set membership by barcode. No expression or statistical outcome is used.
seeds <- foci$spot_id
stopifnot(all(delta$spot_id[delta$action == "exclude"] %in% seeds),
          !any(delta$spot_id[delta$action == "include"] %in% seeds))
seeds <- union(setdiff(seeds, delta$spot_id[delta$action == "exclude"]),
               delta$spot_id[delta$action == "include"])
stopifnot(length(seeds) == 918L)
use_counts <- "--counts" %in% commandArgs(TRUE)
if (archived || use_counts) {
  xy <- read.delim(file.path(root, "tissue_xy.tsv"))
  xy$x_lowres <- xy$original_coord_x
  xy$y_lowres <- xy$original_coord_y
  if (!archived) ct <- readRDS("data/spatial/counts.rds")
} else {
  suppressPackageStartupMessages(library(Seurat))
  st <- readRDS("results/spatial/tissue.rds")
  DefaultAssay(st) <- "Spatial"
  if (inherits(st[["Spatial"]], "Assay5")) st <- JoinLayers(st, assay = "Spatial")
  ct <- LayerData(st, assay = "Spatial", layer = "counts")
  md <- st[[]]
  xy <- data.frame(cell = rownames(md), sample_id = md$sample_id, image = md$image,
                   original_coord_x = md$x_original, original_coord_y = md$y_original,
                   x_lowres = md$x_lowres, y_lowres = md$y_lowres)
}
if (!archived) {
  stopifnot(!anyDuplicated(rownames(ct)), !anyDuplicated(colnames(ct)),
            setequal(xy$cell, colnames(ct)))
  xy$library_size <- Matrix::colSums(ct)[xy$cell]
  xy$S100a9 <- as.numeric(ct["S100a9",xy$cell])
}
stopifnot(nrow(xy) == 27638L, !anyDuplicated(xy$cell), all(seeds %in% xy$cell),
          !anyNA(xy$sample_id), all(c("S100a9","library_size") %in% names(xy)),
          all(xy$library_size > 0))
xy$expression <- log1p(1e4 * xy$S100a9 / xy$library_size)
# Use original within-slide order for the random labeling in the Kmark test.
maps <- lapply(roster$sample_id, function(id) {
  co <- xy[xy$sample_id == id, ]
  co <- co[order(co$cell,method = "radix"), ]
  co$coord_x <- co$original_coord_x
  co$coord_y <- co$original_coord_y
  graph <- spa_edges(co)
  co$x <- co$coord_x/graph$pitch
  co$y <- co$coord_y/graph$pitch
  co$ring <- unname(spa_hops(co$cell, graph$edges, seeds, seeds, 3L))
  inner <- co$cell[co$ring %in% 1:3]
  edges <- sum(graph$edges$cell1 %in% inner & graph$edges$cell2 %in% inner)
  expected <- ref[ref$sample_id == id, ]
  if (length(inner) < 20 || edges < 10 || nrow(expected) != 1 ||
      length(inner) != expected$n_spots || edges != expected$n_edges ||
      sum(co$ring == 0) != expected$n_seed_spots)
    stop("Ring membership or edge totals differ from the reference for ", id,
         ". Inspect coordinates, tissue filtering and barcode matching.")
  co
})
xy <- do.call(rbind,maps)
ring <- xy[xy$ring %in% 1:3, ]
stopifnot(nrow(ring) == 3979L)
if (!archived) saveRDS(list(counts = ct[,ring$cell,drop=FALSE], coordinates = ring),
        file.path(out,"domain.rds"))
write.csv(xy,file.path(out,"ring_membership.csv"),row.names = FALSE)
z <- xy[xy$sample_id == "WT_713", ]
pdf(file.path(out,"FigS16.pdf"), width = 6, height = 6)
par(mar = c(0,0,2,0))
pal <- c("#B4293E","#2166AC","#67A9CF","#C9E1EE","grey85")
plot(z$x, -z$y, asp = 1, axes = FALSE, xlab = "", ylab = "", pch = 16, cex = .68,
     col = pal[match(z$ring,c(0:3,Inf))], main = "WT 713")
legend("bottomleft",c("Focus","Ring 1","Ring 2","Ring 3","Other tissue"),
       col = pal, pch = 16, bty = "n", cex = .7)
dev.off()
ids <- c("WT_713", "KO_709")
z <- xy[xy$sample_id %in% ids, ]
limit <- max(z$expression)
stopifnot(is.finite(limit), limit > 0)
cols <- colorRampPalette(c("#CCD2DA", "#599CBA", "#174F92", "#712274", "#BA2544"))(100)
pdf(file.path(out, "Fig7J.pdf"), width = 11, height = 6)
layout(matrix(1:3, 1), widths = c(5,5,1))
for (id in ids) {
  w <- z[z$sample_id == id, ]
  par(mar = c(1, .2, 3, .2))
  img <- file.path("data/spatial", id, "outs/spatial/tissue_lowres_image.png")
  plot(w$x_lowres, -w$y_lowres, asp = 1, axes = FALSE, xlab = "", ylab = "",
       type = "n", main = paste("S100a9  | ", gsub("_", " ", id)))
  if (file.exists(img) && requireNamespace("png", quietly = TRUE)) {
    im <- png::readPNG(img)
    rasterImage(im, 0, -dim(im)[1], dim(im)[2], 0)
    if (id == ids[1]) file.copy(img, file.path(out, "FigS16_HE.png"), overwrite = TRUE)
  }
  points(w$x_lowres, -w$y_lowres, pch = 16, cex = .96,
         col = cols[1 + floor(99 * w$expression / limit)])
}
par(mar = c(8,0,8,3))
plot.new()
plot.window(c(0,1), c(0,limit), yaxs = "i")
rect(0.4, (0:99)*limit/100, 1, (1:100)*limit/100, col = cols, border = NA)
axis(4, las = 1, cex.axis = .8)
mtext("log1p per 10k", side = 3, cex = .7)
dev.off()
