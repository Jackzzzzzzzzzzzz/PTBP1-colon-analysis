# S6 and S17. STARsolo filtered gene matrices to annotated IECs.
source("analysis/scrna_seq/00_import_iec_annotations.R")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && !identical(args, "--archived-iec")) {
  stop("Usage: Rscript analysis/scrna_seq/01_preprocess.R [--archived-iec]")
}
restart_iec <- identical(args, "--archived-iec")

read_mouse <- function(id) {
  path <- input(id, "Gene", "filtered")
  if (!dir.exists(path)) stop("Missing STARsolo directory: ", path)
  # Seurat expects genes.tsv for uncompressed v2 input or features.tsv.gz for v3.
  # Stage a consistent uncompressed copy, preserving the originals.
  stage <- tempfile()
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE))
  for (target in c("barcodes.tsv", "genes.tsv", "matrix.mtx")) {
    names_in <- if (target == "genes.tsv") c("features.tsv", "genes.tsv") else target
    paths <- file.path(path, c(names_in, paste0(names_in, ".gz")))
    found <- paths[file.exists(paths)]
    if (length(found) != 1L) stop("Expected one ", target, " or equivalent in ", path)
    dest <- file.path(stage, target)
    if (endsWith(found, ".gz")) {
      R.utils::gunzip(found, destname = dest, remove = FALSE)
    } else if (!file.copy(found, dest)) stop("Unable to stage ", found)
  }
  counts <- Read10X(stage, strip.suffix = TRUE)
  if (is.list(counts)) counts <- counts[["Gene Expression"]]
  if (anyDuplicated(colnames(counts))) stop("Duplicate barcodes in ", id)
  CreateSeuratObject(counts, project = id, min.cells = 3, min.features = 200)
}

cluster <- function(obj, prefix) {
  DefaultAssay(obj) <- "RNA"
  obj <- SCTransform(obj, vars.to.regress = "percent.mt", variable.features.n = 3000,
                     seed.use = 2025, verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 50, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = 1:30, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.8, algorithm = 4, random.seed = 2025,
                      verbose = FALSE)
  obj <- RunUMAP(obj, dims = 1:30, return.model = TRUE, verbose = FALSE)
  obj <- PrepSCTFindMarkers(obj)
  markers <- FindAllMarkers(obj, assay = "SCT", only.pos = TRUE, min.pct = 0.25,
                            verbose = FALSE)
  if (!nrow(markers)) stop("No markers recovered for ", prefix, ". Check SCT models.")
  csv(markers, paste0(prefix, "_cluster_markers"))
  csv(data.frame(cell = colnames(obj), cluster = obj$seurat_clusters),
      paste0(prefix, "_cluster_assignments"))
  obj
}

if (restart_iec) {
  # Keep the original cell order, SCT model, PCA and UMAP.
  iec <- load_original_iec()
  if (!all(c("RNA", "SCT") %in% Assays(iec)) ||
      !all(c("pca", "umap") %in% Reductions(iec)) ||
      ncol(Embeddings(iec, "pca")) < 30L ||
      !"counts" %in% Layers(iec[["RNA"]]) ||
      !"data" %in% Layers(iec[["SCT"]])) {
    stop("The original RNA counts, SCT data, PCA and UMAP are required for this restart.")
  }
  DefaultAssay(iec) <- "SCT"
  labels <- as.character(iec$state)
  archived <- TRUE
  message("Resuming from the archived IEC subset. Whole-tissue QC and clustering are skipped.")
} else {
  mice <- lapply(samples, read_mouse)
  all_cells <- merge(mice[[1]], y = mice[-1], add.cell.ids = samples, project = "Colon")
  rm(mice)
  all_cells <- RenameCells(all_cells, new.names = paste0(sub("^[^_]+_", "", colnames(all_cells)),
                                                         "_", all_cells$orig.ident))
  all_cells$genotype <- factor(substr(as.character(all_cells$orig.ident), 1, 2),
                               levels = c("WT", "KO"))
  all_cells[["percent.mt"]] <- PercentageFeatureSet(all_cells, pattern = "^mt-")
  qc <- all_cells[[]]
  if (!any(qc$percent.mt > 0)) stop("Check mm10 symbols in the second feature column.")
  qc$sample <- factor(qc$orig.ident, levels = samples)
  qc$keep <- with(qc, nFeature_RNA > 500 & nFeature_RNA < 10000 & percent.mt < 20)
  csv(data.frame(cell = rownames(qc), qc), "QC")
  long <- tidyr::pivot_longer(qc, c(nFeature_RNA, nCount_RNA, percent.mt))
  panel("S2A_QC", ggplot(long, aes(sample, value, fill = sample)) + geom_violin() +
          facet_wrap(~name, scales = "free_y") + guides(fill = "none") +
          labs(x = NULL, y = NULL), 11, 4)
  for (measure in c("nFeature_RNA", "percent.mt")) {
    panel(paste0("S2B_", measure),
          ggplot(qc, aes(nCount_RNA, .data[[measure]], color = sample)) +
            geom_point(size = 0.25, alpha = 0.6) +
            ggtitle(sprintf("Pearson r = %.3f", cor(qc$nCount_RNA, qc[[measure]]))))
  }

  all_cells <- subset(all_cells, cells = rownames(qc)[qc$keep])
  all_cells <- cluster(all_cells, "all")
  saveRDS(all_cells, out("all_cells.rds"))
  panel("2A_clusters", DimPlot(all_cells, label = TRUE, group.by = "seurat_clusters"))
  panel("2A_epithelial", FeaturePlot(all_cells, features = c("Epcam", "Vil1", "Cdh1"),
                                     ncol = 3), 14, 5)

  # The original Leiden IDs are specific to this run. An archived barcode-level
  # annotation can replace both cluster lookups if the graph changes.
  archived <- file.exists(input("iec_annotations.csv"))
  if (archived) {
    key <- read.csv(input("iec_annotations.csv"), stringsAsFactors = FALSE)
    stopifnot(all(c("cell", "state") %in% names(key)), !anyDuplicated(key$cell),
              all(key$cell %in% colnames(all_cells)), setequal(key$state, states))
    selected <- key$cell
  } else {
    if (!setequal(as.character(all_cells$seurat_clusters), as.character(1:14))) {
      stop("Whole-tissue clusters differ. Review all_cluster_markers.csv and supply iec_annotations.csv.")
    }
    selected <- colnames(all_cells)[all_cells$seurat_clusters %in% c(1:5, 7:9, 12, 14)]
  }
  iec <- subset(all_cells, cells = selected)
  rm(all_cells)
  # Fit a single reference SCT model to the combined IEC counts.
  DefaultAssay(iec) <- "RNA"
  iec[["SCT"]] <- NULL
  if (length(Layers(iec[["RNA"]], search = "counts")) > 1L) {
    iec[["RNA"]] <- JoinLayers(iec[["RNA"]], layers = "counts", new = "counts")
  }
  iec <- NormalizeData(iec, normalization.method = "LogNormalize", scale.factor = 1e4)
  iec <- cluster(iec, "iec")
  if (archived) {
    labels <- key$state[match(colnames(iec), key$cell)]
  } else {
    lookup <- c("Goblet + SP", "TAC", "Mid-MC", "KO-PMC", "AP", "WT-PMC", "Stem",
                "KO-DMC", "Mid-MC", "WT-DMC", "WT-DMC", "Krt13+Clu+ D-MC", "EEC")
    names(lookup) <- as.character(seq_along(lookup))
    if (!setequal(as.character(iec$seurat_clusters), names(lookup))) {
      stop("IEC clusters differ. Review iec_cluster_markers.csv and provide iec_annotations.csv.")
    }
    labels <- unname(lookup[as.character(iec$seurat_clusters)])
  }
}
iec$state <- factor(labels, levels = states)
iec$celltype <- factor(celltypes[as.integer(iec$state)], levels = celltypes)
Idents(iec) <- "celltype"
csv(data.frame(cell = colnames(iec), iec[[]]), "iec_metadata")
# Do not silently reuse a numbered cluster map after a change in cluster identities.
expected <- expected_states
observed <- as.integer(table(iec$state))
csv(data.frame(state = states, expected, observed), "state_count_check")
if (!archived && (any(observed != expected) ||
                  any(as.integer(table(iec$genotype)) != expected_genotypes))) {
  stop("The reference cluster map fails the original count check. Review markers and supply iec_annotations.csv.")
}
write.table(iec_display(iec[[]], Embeddings(iec, "umap")), out("iec_display.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(iec, out("iec.rds"))
panel("2B_IEC", DimPlot(iec, group.by = "state"))
features <- c("Lgr5", "Mki67", "Car1", "Hmgcs2", "Slc26a3", "Tgm3", "Nos2",
              "Duox2", "Ciita", "Krt13", "Clu", "Atoh1", "Muc2", "Clca1", "Chga", "Chgb")
panel("2C_markers", DotPlot(iec, features = features, group.by = "state") +
        scale_y_discrete(limits = rev(states)) + RotatedAxis() + labs(x = NULL, y = NULL), 11, 6)

# Include absent subtypes as zero within each mouse.
meta <- iec[[]]
proportions <- as.data.frame(prop.table(table(sample = factor(meta$orig.ident, levels = samples),
                                               state = meta$state), 1), responseName = "proportion")
proportions$genotype <- factor(substr(as.character(proportions$sample), 1, 2), c("WT", "KO"))
csv(proportions, "state_proportions")
tests <- speckle::propeller(clusters = meta$state, sample = meta$orig.ident,
                           group = meta$genotype)
csv(data.frame(state = rownames(tests), tests), "propeller")
bar <- proportions |>
  group_by(state, genotype) |>
  summarise(avg = mean(proportion), sd = sd(proportion), .groups = "drop")
stars <- bar |>
  group_by(state) |>
  summarise(position = max(avg + sd) + 0.01, .groups = "drop") |>
  filter(state %in% rownames(tests)[which(tests$FDR < 0.05)])
dodge <- position_dodge(width = 0.8)
panel("2D_proportions", ggplot(bar, aes(state, avg, fill = genotype)) +
        geom_col(position = dodge, width = 0.7) +
        geom_errorbar(aes(ymin = avg - sd, ymax = avg + sd), width = 0.2, position = dodge) +
        geom_text(data = stars, aes(x = state, y = position), label = "*", inherit.aes = FALSE) +
        scale_fill_manual(values = colors_gt) + coord_flip() +
        labs(x = NULL, y = "Fraction of IECs (mean +/- SD)", caption = "* Propeller FDR < 0.05"), 8, 6)

# A portable representation for a fresh pySCENIC run.
x <- LayerData(iec, assay = "RNA", layer = "counts")
stopifnot(setequal(colnames(x), colnames(iec)))
Matrix::writeMM(x, out("iec_counts.mtx"))
writeLines(rownames(x), out("iec_genes.txt"))
writeLines(colnames(x), out("iec_cells.txt"))
