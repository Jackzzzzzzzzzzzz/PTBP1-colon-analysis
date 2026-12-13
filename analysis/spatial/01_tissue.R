# S10. Whole tissue, eight WT and seven KO mice.
source("analysis/spatial/common.R")
suppressPackageStartupMessages(library(Matrix))
base <- file.path(indir, samples, "outs")
h5 <- file.path(base, "filtered_feature_bc_matrix.h5")
archive <- file.path(indir, "counts.rds")
xyfile <- "data/lymphoid/tissue_xy.tsv"
label_file <- file.path(indir, "tissue_labels.tsv")
gene_file <- file.path(indir, "gene_biotypes.tsv")
labels <- c("Epithelium_1", "Muscularis_1", paste0("Epithelium_", 2:5),
            "Muscularis_2", "Epithelium_6", "Epithelium_7", "LP",
            "Lymphoid structures", "Muscularis_3", "Muscularis_4",
            "Epithelium_8", "Epithelium_9")

# Concatenate before normalization. One merged layer gives one SCT model.
if (all(file.exists(h5))) {
  mat <- lapply(seq_along(samples), function(k) {
    x <- Read10X_h5(h5[k], use.names = TRUE, unique.features = TRUE)
    if (is.list(x)) x <- x[["Gene Expression"]]
    stopifnot(inherits(x, "sparseMatrix"))
    colnames(x) <- paste(samples[k], colnames(x), sep = "_")
    x
  })
  if (!all(vapply(mat, function(x) identical(rownames(x), rownames(mat[[1]])), logical(1))))
    stop("Use the same mm10-2020-A reference for all Space Ranger libraries.")
  if (file.exists(gene_file)) {
    genes <- read.delim(gene_file)
    stopifnot(all(c("gene", "gene_biotype") %in% names(genes)))
    keep <- genes$gene[genes$gene_biotype == "protein_coding"]
  } else if (file.exists("data/lymphoid/genes.txt")) {
    keep <- readLines("data/lymphoid/genes.txt")
  } else stop("Provide data/spatial/gene_biotypes.tsv (gene, gene_biotype) or the archived gene list.")
  keep <- intersect(rownames(mat[[1]]), keep[!grepl("^Rp[sl]", keep)])
  if (length(keep) < 3000) stop("Too few protein-coding genes matched the spatial symbols.")
  counts <- do.call(cbind, lapply(mat, function(x) x[keep, , drop = FALSE]))
  rm(mat)
  source_type <- "Space Ranger"
} else if (file.exists(archive)) {
  counts <- readRDS(archive)
  stopifnot(inherits(counts, "sparseMatrix"), !is.null(rownames(counts)),
            !is.null(colnames(counts)), !anyDuplicated(rownames(counts)))
  source_type <- "Archived filtered counts"
} else {
  stop("No archived counts.rds. Missing Space Ranger H5 files:\n",
       paste(h5[!file.exists(h5)], collapse = "\n"))
}
message("Visium input: ", source_type)
ids <- colnames(counts)
stopifnot(!anyDuplicated(ids), all(Matrix::colSums(counts) > 0))
md <- data.frame(spot_id = ids, row.names = ids, sample_id = sub("_[^_]+$", "", ids),
                 barcode = sub("^[^_]+_[^_]+_", "", ids))
md$genotype <- manifest$genotype[match(md$sample_id, samples)]
md$orig.ident <- md$genotype
md$image <- manifest$image[match(md$sample_id, samples)]
expected <- read.delim("metadata/lymphoid_tissue_counts.tsv")
stopifnot(setequal(samples, unique(md$sample_id)),
          all(table(factor(md$sample_id, expected$sample_id)) == expected$n_tissue_spots))

for (key in c("array_row", "array_col", "pxl_col_in_fullres", "pxl_row_in_fullres",
              "x_lowres", "y_lowres", "x_original", "y_original")) md[[key]] <- NA_real_
if (file.exists(xyfile)) {
  xy <- read.delim(xyfile)
  stopifnot(!anyDuplicated(xy$cell), setequal(xy$cell, ids))
  md$x_original <- xy$original_coord_x[match(ids, xy$cell)]
  md$y_original <- xy$original_coord_y[match(ids, xy$cell)]
  md$x_lowres <- md$x_original
  md$y_lowres <- md$y_original
}
for (k in seq_along(samples)) {
  folder <- file.path(base[k], "spatial")
  pos <- file.path(folder, "tissue_positions.csv")
  scales <- file.path(folder, "scalefactors_json.json")
  if (!all(file.exists(c(pos, scales)))) next
  tpos <- read.csv(pos)
  tpos <- tpos[tpos$in_tissue == 1L, ]
  key <- which(md$sample_id == samples[k])
  i <- match(md$barcode[key], tpos$barcode)
  stopifnot(!anyNA(i), !anyDuplicated(i))
  cols <- c("array_row", "array_col", "pxl_col_in_fullres", "pxl_row_in_fullres")
  md[key, cols] <- tpos[i, cols]
  scale <- jsonlite::fromJSON(scales)$tissue_lowres_scalef
  md$x_original[key] <- md$pxl_col_in_fullres[key]
  md$y_original[key] <- md$pxl_row_in_fullres[key]
  md$x_lowres[key] <- md$x_original[key] * scale
  md$y_lowres[key] <- md$y_original[key] * scale
}
if (anyNA(md$x_lowres) || anyNA(md$y_lowres))
  stop("Supply spatial/tissue_positions.csv and scalefactors_json.json for each library, or tissue_xy.tsv.")
obj <- CreateSeuratObject(counts, assay = "Spatial", meta.data = md, project = "Visium")
rm(counts)
obj <- cluster_spots(obj, .8)
obj$refit_cluster <- as.character(obj$seurat_clusters)
markers <- FindAllMarkers(obj, assay = "SCT", only.pos = TRUE, min.pct = .25,
                          logfc.threshold = .5, verbose = FALSE)
save_table(markers, "tissue_markers.csv")
save_table(data.frame(spot_id = ids, cluster = obj$refit_cluster), "tissue_clusters.csv")

# Keep the refit distinct from the original, reviewed spot labels.
if (file.exists(label_file)) {
  ref <- read.delim(label_file)
  stopifnot(!anyDuplicated(ref$spot_id), setequal(ref$spot_id, ids))
  ref <- ref[match(ids, ref$spot_id), ]
  ann <- ref$ST_Cluster_Annotation
  stopifnot(all(ann %in% labels), identical(ref$ST_Main_Tissue, sub("_[0-9]+$", "", ann)))
  save_table(as.data.frame(table(refit = obj$refit_cluster, original = ann)),
             "tissue_refit_concordance.csv")
  obj$seurat_clusters <- factor(match(ann, labels), levels = seq_along(labels))
} else {
  ann <- map_clusters(obj$refit_cluster, labels, "tissue")
  warning("Using the original cluster numbering. Verify tissue_markers.csv and S9B before interpretation.")
}
obj$ST_Cluster_Annotation <- ann
obj$ST_Main_Tissue <- factor(sub("_[0-9]+$", "", ann), levels = names(tissue_colors))
stopifnot(!anyNA(obj$ST_Main_Tissue))
obj$orig.ident <- obj$genotype
Idents(obj) <- "seurat_clusters"
saveRDS(obj, output("tissue.rds"), compress = FALSE)
save_table(obj[[]], "tissue.csv")
writeLines(c(source_type, capture.output(sessionInfo())), output("tissue_session.txt"))

marker_sets <- list(Epithelium = c("Epcam", "Vil1", "Krt8"),
                    Muscularis = c("Actg2", "Tagln", "Cnn1", "Myh11"),
                    LP = c("Ptprc", "C1qa", "Col1a1"), LS = c("Cd19", "Ms4a1", "Cxcl13"))
marker_sets <- lapply(marker_sets, intersect, y = rownames(obj[["SCT"]]))
stopifnot(all(lengths(marker_sets) > 0))
save_plot(DimPlot(obj, reduction = "umap", group.by = "ST_Main_Tissue",
                  cols = tissue_colors), "Fig5B_tissue")
save_plot(DimPlot(obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE),
          "FigS9A_clusters")
save_plot(DotPlot(obj, features = marker_sets, group.by = "ST_Main_Tissue") +
            RotatedAxis() + labs(x = NULL, y = NULL), "FigS9B_markers", 10, 4)
plot_sections(obj, "ST_Main_Tissue", "Fig5C_S9C_sections", tissue_colors)
composition(obj[[]], "ST_Main_Tissue", "FigS9D_tissue")
