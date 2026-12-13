# S11. Map epithelial spots to manually ordered serosa-to-lumen transects.
# Figure 6B provides evidence for the original transect order. Revised exports
# add interleaved fractional IDs and extra lines at either end.
original_n <- c(WT_713 = 681, WT_699 = 435, WT_698 = 1259,
                KO_685 = 296, KO_709 = 424, KO_697 = 383)

read_axes <- function(id, folder, revision = "manuscript") {
  csv <- file.path(folder, paste0(id, ".csv"))
  zip <- file.path(folder, paste0(id, ".zip"))
  if (file.exists(csv)) {
    a <- read.csv(csv)
    if ("image_name" %in% names(a) && length(unique(a$image_name)) != 1L)
      stop("Expected one section in ", csv)
  } else if (file.exists(zip)) {
    # Archive order may differ from anatomical order. Require explicit labels.
    files <- utils::unzip(zip, list = TRUE)$Name
    if (!all(grepl("^AXIS_-?[0-9]+([.][0-9]+)?_B[12][.]roi$", files)))
      stop("Expected AXIS_<order>_B1.roi or AXIS_<order>_B2.roi in ", zip,
           ". Export an ordered CSV in Fiji for unlabeled ROIs.")
    roi <- RImageJROI::read.ijzip(zip)
    stopifnot(length(roi) == length(files))
    a <- do.call(rbind, lapply(seq_along(roi), function(i) {
      r <- roi[[i]]
      if (!identical(r$strType, "line")) stop("Expected a line ROI: ", files[i])
      b <- if (grepl("_B1[.]roi$", files[i])) 1L else 2L
      data.frame(crypt_id = as.numeric(strsplit(files[i], "_")[[1]][2]),
                 x_base = r$coords[b, 1], y_base = r$coords[b, 2],
                 x_lumen = r$coords[3-b, 1], y_lumen = r$coords[3-b, 2])
    }))
  } else stop("Missing transects for ", id, " in ", folder)
  fields <- c("crypt_id", "x_base", "y_base", "x_lumen", "y_lumen")
  if (!all(fields %in% names(a))) stop("Missing columns in transects for ", id)
  a <- a[order(a$crypt_id), fields, drop = FALSE]
  if (!all(vapply(a, is.numeric, logical(1))) || any(!is.finite(as.matrix(a))) ||
      anyDuplicated(a$crypt_id) || anyDuplicated(a[, -1]) || nrow(a) < 2L ||
      any(a$x_base == a$x_lumen & a$y_base == a$y_lumen))
    stop("Invalid, duplicate or degenerate transects for ", id)
  if (revision == "manuscript") {
    keep <- match(seq_len(original_n[[id]]), a$crypt_id)
    if (anyNA(keep)) stop("Missing original IDs for ", id, ". See UNROLLING.md.")
    a <- a[keep, ]
  } else if (revision != "all") stop("Use TRANSECT_SET=manuscript or all.")
  distance <- c(0, cumsum(sqrt(diff(a$x_base)^2 + diff(a$y_base)^2)))
  if (!max(distance)) stop("Serosal path has zero length for ", id)
  a$s <- distance / max(distance)
  a
}

project_spots <- function(a, x, y, radius) {
  stopifnot(length(x) == length(y), all(is.finite(c(x,y))),
            length(radius) == 1L, is.finite(radius), radius > 0)
  d <- rep(Inf, length(x))
  j <- rep(NA_integer_, length(x))
  depth <- rep(NA_real_, length(x))
  for (i in seq_len(nrow(a))) {
    dx <- a$x_lumen[i] - a$x_base[i]
    dy <- a$y_lumen[i] - a$y_base[i]
    vx <- x - a$x_base[i]
    vy <- y - a$y_base[i]
    t <- (vx * dx + vy * dy) / (dx^2 + dy^2)
    dist <- sqrt((vx - t * dx)^2 + (vy - t * dy)^2)
    # Strict improvement preserves the first transect in a tie.
    keep <- t >= 0 & t <= 1 & dist <= 1.2 * radius & dist < d
    j[keep] <- i
    d[keep] <- dist[keep]
    depth[keep] <- t[keep]
  }
  d[is.na(j)] <- NA_real_
  data.frame(column_id = a$crypt_id[j], proxDist_rect = a$s[j],
             serosaLum_rect = depth, dist_line_rect = d)
}

spot_geometry <- function(id, z, folder) {
  path <- file.path(folder, id, "outs", "spatial")
  pos <- file.path(path, "tissue_positions.csv")
  sf <- file.path(path, "scalefactors_json.json")
  if (file.exists(pos) && file.exists(sf)) {
    p <- read.csv(pos)
    p <- p[p$in_tissue == 1, ]
    key <- paste0(id, "_", p$barcode)
    i <- match(rownames(z), key)
    if (anyDuplicated(key) || anyNA(i)) stop("Barcode mismatch in ", id)
    scale <- jsonlite::fromJSON(sf)
    s <- scale$tissue_hires_scalef
    list(x = p$pxl_col_in_fullres[i] * s, y = p$pxl_row_in_fullres[i] * s,
         radius = scale$spot_diameter_fullres * s / 2, scale = s,
         source = "Space Ranger")
  } else if (file.exists(file.path(folder, "visium_geometry.tsv"))) {
    g <- read.delim(file.path(folder, "visium_geometry.tsv"))
    g <- g[g$sample_id == id, , drop = FALSE]
    scale <- unique(g$tissue_hires_scalef)
    diameter <- unique(g$spot_diameter_fullres)
    if (!nrow(g) || anyDuplicated(g$spot_id) || !all(g$spot_id %in% rownames(z)) ||
        length(scale) != 1L || length(diameter) != 1L ||
        any(!is.finite(c(scale, diameter))) || scale <= 0 || diameter <= 0)
      stop("Check Seurat geometry and spot IDs in ", id)
    coords <- as.matrix(g[, c("pxl_col_in_fullres", "pxl_row_in_fullres")])
    rownames(coords) <- g$spot_id
    if (!all(is.finite(coords))) stop("Invalid Seurat coordinates in ", id)
    # The domain-only object lacks mixed spots. Only extend the scale to those
    # spots if every shared position matches the full-resolution checkpoint.
    if (all(c("x_original", "y_original") %in% names(z))) {
      xy <- as.matrix(z[, c("x_original", "y_original")])
      if (!all(is.finite(xy)) || max(abs(xy[g$spot_id, , drop = FALSE] - coords)) > 1e-4)
        stop("Seurat geometry differs from archived positions in ", id)
    } else if (nrow(g) < nrow(z)) stop("Missing coordinates for mixed spots in ", id)
    if (nrow(g) == nrow(z)) xy <- coords[match(rownames(z), g$spot_id), , drop = FALSE]
    list(x = xy[,1] * scale, y = xy[,2] * scale, radius = diameter * scale / 2,
         scale = scale, source = "Seurat image")
  } else {
    # Original per-section Seurat parameters also apply to the archived table.
    # All 18,505 shared full-resolution positions were verified by spot ID.
    if (!all(c("x_original","y_original") %in% names(z)))
      stop("Missing Space Ranger geometry for ", id, ". See UNROLLING.md.")
    xy <- as.matrix(z[, c("x_original", "y_original")])
    h <- read.delim("metadata/he_registration.tsv")
    h <- h[h$sample_id == id, ]
    s <- h$tissue_hires_scalef
    diameter <- h$spot_diameter_fullres
    stopifnot(nrow(h) == 1L, length(s) == 1L, length(diameter) == 1L,
              all(is.finite(c(xy, s, diameter))), s > 0, diameter > 0)
    list(x = xy[,1] * s, y = xy[,2] * s, radius = diameter * s / 2,
         scale = s, source = "archived Seurat scale")
  }
}

plot_registration <- function(id, a, g, assigned, folder, destination) {
  image <- file.path(folder, id, "outs", "spatial", "tissue_hires_image.png")
  if (!file.exists(image)) image <- file.path(folder, "he", paste0(id, ".png"))
  x <- c(a$x_base, rev(a$x_lumen))
  y <- c(a$y_base, rev(a$y_lumen))
  pdf(destination, width = 10, height = 5, useDingbats = FALSE)
  on.exit(dev.off())
  par(mfrow = c(1, 2), mar = c(1,1,3,1))
  plot(range(x), rev(range(y)), type = "n", asp = 1, axes = FALSE,
       xlab = "", ylab = "", main = paste(id, "transects"))
  if (file.exists(image) && requireNamespace("png", quietly = TRUE)) {
    im <- png::readPNG(image, native = TRUE)
    if (min(x) < 0 || max(x) >= ncol(im) || min(y) < 0 || max(y) >= nrow(im))
      stop("Transect outside the supplied H&E image for ", id)
    # Fiji measures y downwards, so the reversed plot places row 1 at the top.
    rasterImage(im, 0, nrow(im), ncol(im), 0)
  } else if (file.exists(image)) {
    warning("Install png to include the H&E underlay for ", id)
  }
  segments(a$x_base, a$y_base, a$x_lumen, a$y_lumen, col = "#EFA300C0", lwd = .5)
  # Do not draw a continuous mask through large gaps in the annotation.
  # These breaks apply only to the display. The calculation of s is unchanged.
  gap <- pmax(sqrt(diff(a$x_base)^2 + diff(a$y_base)^2),
              sqrt(diff(a$x_lumen)^2 + diff(a$y_lumen)^2))
  runs <- split(a, cumsum(c(TRUE, gap > max(12 * g$radius, 4 * median(gap)))))
  for (r in runs) {
    lines(r$x_base, r$y_base, col = "#176780")
    lines(r$x_lumen, r$y_lumen, col = "#C34654")
  }
  plot(range(x), rev(range(y)), type = "n", asp = 1, axes = FALSE,
       xlab = "", ylab = "", main = paste("Assignments /", g$source))
  for (r in runs) if (nrow(r) > 1L)
    polygon(c(r$x_base, rev(r$x_lumen)), c(r$y_base, rev(r$y_lumen)),
            col = "#DAE8EC", border = NA)
  points(g$x, g$y, pch = 16, cex = .26, col = ifelse(assigned, "#176780", "#C8C8C8"))
}

read_saved <- function(path, md, ids) {
  x <- read.delim(path)
  cols <- c("spot_id", "sample_id", "proxDist_rect", "serosaLum_rect")
  if (!all(cols %in% names(x)) || anyDuplicated(x$spot_id) ||
      !setequal(x$spot_id, rownames(md)))
    stop("Saved unrolling must cover every pooled epithelial spot exactly once.")
  x <- x[match(rownames(md), x$spot_id), ]
  rownames(x) <- x$spot_id
  used <- !is.na(x$proxDist_rect)
  st <- as.matrix(x[used, c("proxDist_rect", "serosaLum_rect")])
  if (any(x$sample_id != as.character(md$sample_id)) ||
      any(used != !is.na(x$serosaLum_rect)) || !setequal(x$sample_id[used], ids) ||
      !is.numeric(st) || any(!is.finite(st)) || any(st < 0 | st > 1))
    stop("Check mouse identities and assigned s,t in original_unrolling.tsv.")
  # A saved coordinate pair need not include its old transect ID or distance.
  for (field in c("column_id", "dist_line_rect"))
    if (!field %in% names(x)) x[[field]] <- NA_real_
  x
}

# Replay Figure 6B without loading Seurat. Names and symbols follow the figure.
draw_domain_map <- function(df, palette, destination) {
  shapes <- setNames(c(16, 17, 15, 18, 8, 3), names(original_n))
  d <- df[df$domain %in% names(palette), ]
  stopifnot(setequal(unique(d$sample_id), names(shapes)))
  pdf(destination, width = 10, height = 5.3, useDingbats = FALSE)
  on.exit(dev.off())
  layout(matrix(c(1, 3, 2, 3), nrow = 2L, byrow = TRUE),
         widths = c(4, 1.35), heights = c(1, 1.2))
  par(oma = c(.2, 2.1, .5, .2), las = 1, mgp = c(2.1, .55, 0), tcl = -.3)
  for (group in c("WT", "KO")) {
    z <- d[d$genotype == group, ]
    z <- z[order(match(z$sample_id, names(shapes))), ]
    par(mar = c(if (group == "KO") 3.4 else .8, 3.1, 2, .6))
    plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
    abline(h = seq(0, 1, .25), v = seq(0, 1, .1), col = "#E6E9EE", lwd = .6)
    axis(2, at = seq(0, 1, .25), cex.axis = .82)
    if (group == "KO") {
      axis(1, at = seq(0, 1, .1), cex.axis = .82)
      mtext("Proximal to distal (s)", side = 1, line = 2)
    }
    points(z$proxDist_rect, z$serosaLum_rect, pch = shapes[z$sample_id],
           col = grDevices::adjustcolor(palette[z$domain], alpha.f = .9), cex = .56)
    box(col = "#52616B")
    title(main = group, line = .5, cex.main = 1.05)
  }
  mtext("Serosa to lumen (t)", side = 2, outer = TRUE, las = 0, line = .5)
  par(mar = c(0,0,0,0))
  plot.new()
  legend("topleft", inset = c(0,.04), title = "Mouse", legend = names(shapes),
         pch = shapes, col = "#263741", bty = "n", cex = .88, y.intersp = 1.2)
  legend("bottomleft", inset = c(0,.04), title = "Epithelial domain", legend = names(palette),
         pch = 16, col = palette, bty = "n", cex = .88, y.intersp = 1.2)
}

run_unroll <- function() {
  geometry_only <- "--coordinates-only" %in% commandArgs(trailingOnly = TRUE)
  if (geometry_only) {
    # Small, independently runnable check of the archived registration.
    indir <- "data/spatial"
    outdir <- "results/spatial/registration_only"
    manifest <- read.delim("metadata/visium.tsv")
    xy <- read.delim("data/lymphoid/tissue_xy.tsv")
    labels <- read.delim(file.path(indir, "tissue_labels.tsv"))
    stopifnot(!anyDuplicated(xy$cell), !anyDuplicated(labels$spot_id),
              setequal(xy$cell, labels$spot_id))
    is_epi <- labels$ST_Main_Tissue[match(xy$cell, labels$spot_id)] == "Epithelium"
    md <- data.frame(sample_id = xy$sample_id, row.names = xy$cell,
                     x_original = xy$original_coord_x, y_original = xy$original_coord_y,
                     genotype = manifest$genotype[match(xy$sample_id, manifest$sample_id)],
                     Spatial_Epithelium_Cluster = NA_character_)[is_epi, ]
    domain_colors <- c("Proximal Crypt Top" = "#00BA38", "Proximal Crypt Base" = "#F564E3",
                       "Middle Crypt Top" = "#B79F00", "Middle Crypt Base" = "#619CFF",
                       "Distal Crypt Top" = "#F8766D", "Distal Crypt Base" = "#00BFC4")
    domains_path <- file.path(indir, "domains_by_spot.tsv")
    if (file.exists(domains_path)) {
      ann <- read.delim(domains_path)
      need <- c("spot_id", "sample_id", "Spatial_Epithelium_Cluster")
      if (!all(need %in% names(ann)) || anyDuplicated(ann$spot_id) ||
          !all(ann$spot_id %in% rownames(md)) ||
          any(ann$sample_id != md[ann$spot_id, "sample_id"]) ||
          !setequal(na.omit(ann$Spatial_Epithelium_Cluster), names(domain_colors)))
        stop("Check the epithelial IDs, samples and six domain labels in domains_by_spot.tsv.")
      md$Spatial_Epithelium_Cluster <- ann$Spatial_Epithelium_Cluster[match(rownames(md), ann$spot_id)]
    }
    save_table <- function(x, name) write.csv(x, file.path(outdir, name), row.names = FALSE)
  } else {
    source("analysis/spatial/common.R")
    obj <- readRDS(output("epithelium_all.rds"))
    md <- obj[[]]
    if (!"Spatial_Epithelium_Cluster" %in% names(md))
      stop("Complete epithelial annotation in 02_domains.R before unrolling.")
  }
  ids <- names(original_n)
  stopifnot(setequal(manifest$sample_id[manifest$unroll], ids))
  revset <- Sys.getenv("TRANSECT_SET", "manuscript")
  saved_path <- file.path(indir, "original_unrolling.tsv")
  saved <- if (revset == "manuscript" && file.exists(saved_path))
    read_saved(saved_path, md, ids) else NULL
  plots <- file.path(outdir, "registration")
  dir.create(plots, showWarnings = FALSE, recursive = TRUE)
  qc <- list()
  maps <- list()
  for (id in ids) {
    z <- md[md$sample_id == id, , drop = FALSE]
    if (!nrow(z)) stop("No epithelial spots in ", id)
    a <- read_axes(id, file.path(indir, "transects"), revset)
    g <- spot_geometry(id, z, indir)
    m <- project_spots(a, g$x, g$y, g$radius)
    recomputed <- !is.na(m$proxDist_rect)
    common <- divergent <- NA_integer_
    if (!is.null(saved)) {
      original <- saved[rownames(z), names(m), drop = FALSE]
      common <- sum(recomputed & !is.na(original$proxDist_rect))
      delta <- sqrt((original$proxDist_rect - m$proxDist_rect)^2 +
                    (original$serosaLum_rect - m$serosaLum_rect)^2)
      divergent <- sum(delta > .001, na.rm = TRUE)
      save_table(data.frame(spot = rownames(z), original,
                            recomputed_s = m$proxDist_rect, recomputed_t = m$serosaLum_rect,
                            recomputed_column = m$column_id, displacement = delta),
                 paste0("registration/", id, "_comparison.csv"))
      m <- original
    }
    ok <- !is.na(m$proxDist_rect)
    if (!any(ok)) stop("No assigned spots in ", id, ". Check the image and axes.")
    plot_registration(id, a, g, ok, indir, file.path(plots, paste0(id, ".pdf")))
    domain <- as.character(z$Spatial_Epithelium_Cluster)
    maps[[id]] <- data.frame(spot = rownames(z), sample_id = id, genotype = z$genotype,
                             domain = domain, m, x = g$x, y = g$y)
    qc[[id]] <- data.frame(sample_id = id, revision = revset, n_axes = nrow(a),
                           source = g$source, scale = g$scale, radius = g$radius,
                           coordinates = if (is.null(saved)) "recomputed" else "saved",
                           epithelial = nrow(z), assigned = sum(ok),
                           with_domain = if (all(is.na(domain))) NA_integer_ else
                             sum(ok & domain %in% names(domain_colors)),
                           recomputed = sum(recomputed), shared = common,
                           displacement_gt_0.001 = divergent)
  }
  df <- do.call(rbind, maps)
  save_table(do.call(rbind, qc), "unroll_qc.csv")
  df <- df[!is.na(df$proxDist_rect), ]
  save_table(df, "unrolled_spots.csv")
  if (geometry_only) {
    if (file.exists(domains_path))
      draw_domain_map(df, domain_colors, file.path(outdir, "Fig6B_domains.pdf"))
    return(invisible(df))
  }
  cols <- c("column_id", "proxDist_rect", "serosaLum_rect", "dist_line_rect")
  rownames(df) <- df$spot
  sub <- subset(obj, cells = df$spot)
  sub <- SeuratObject::AddMetaData(sub, df[colnames(sub), cols])
  saveRDS(sub, output("unrolled.rds"))
  # Only panel 6B requires one of the six domain labels.
  df <- df[df$domain %in% names(domain_colors), ]
  if (!nrow(df)) stop("No domain labels for Figure 6B.")
  df$sample_id <- factor(df$sample_id, levels = ids)
  df$genotype <- factor(df$genotype, levels = c("WT", "KO"))
  p <- ggplot(df, aes(proxDist_rect, serosaLum_rect, color = domain, shape = sample_id)) +
    geom_point(size = 1.3, alpha = .9) + facet_grid(genotype ~ .) +
    scale_shape_manual(values = setNames(c(16,17,15,18,8,3), ids)) +
    scale_color_manual(values = domain_colors) + theme_bw() +
    labs(x = "Proximal to distal (s)", y = "Serosa to lumen (t)", shape = "Mouse", color = "Domain")
  save_plot(p, "Fig6B_domains", 10, 5)
}

if (sys.nframe() == 0L) run_unroll()
