# Optional, explicit import of the archived IEC subtype labels before step 01.
source("analysis/scrna_seq/common.R")

annotation_key <- function(meta) {
  fields <- c("orig.ident", "genotype", "celltype")
  if (!all(fields %in% names(meta)) || anyNA(meta[, fields, drop = FALSE])) {
    stop("Expected complete orig.ident, genotype and celltype metadata.")
  }
  mouse <- as.character(meta$orig.ident)
  genotype <- as.character(meta$genotype)
  if (!setequal(mouse, samples) || any(substr(mouse, 1, 2) != genotype)) {
    stop("Expected WT1-WT3 and KO1-KO3 with matching WT/KO genotypes.")
  }
  ids <- rownames(meta)
  if (!all(grepl("^[ACGT]+(-1)?_(WT|KO)[123]$", ids)) ||
      any(sub("^.*_", "", ids) != mouse)) {
    stop("Expected BARCODE_mouse names consistent with orig.ident.")
  }
  # Read10X(strip.suffix = TRUE) in step 01 strips a terminal -1.
  cell <- sub("-1_", "_", ids, fixed = TRUE)
  if (anyDuplicated(cell)) stop("Duplicate cell IDs after barcode normalization.")

  # Archived celltype abbreviations precede the exploratory P MC/D MC merge.
  original <- as.character(meta$celltype)
  # The second archived version uses en dashes in the four regional states.
  published <- sub("^(WT|KO)-", "\\1\u2013", states)
  if (setequal(original, published)) original <- celltypes[match(original, published)]
  if (!setequal(original, celltypes)) {
    stop("Expected the 11 unmerged celltype labels. Unexpected: ",
         paste(setdiff(original, celltypes), collapse = ", "), ". Missing: ",
         paste(setdiff(celltypes, original), collapse = ", "))
  }
  state <- states[match(original, celltypes)]
  counts <- as.integer(table(factor(state, levels = states)))
  by_genotype <- as.integer(table(factor(genotype, levels = names(expected_genotypes))))
  if (any(counts != expected_states) || any(by_genotype != expected_genotypes)) {
    stop("Counts differ from the original IEC reference. Observed counts in README state order: ",
         paste(counts, collapse = ", "), ". WT and KO: ", paste(by_genotype, collapse = ", "),
         ". Review the archived object before supplying a manual override.")
  }
  data.frame(cell, state, stringsAsFactors = FALSE)
}


load_original_iec <- function() {
  path <- input("SC_Chen_IEC_Subset_JZ_Reanalyzed.rds")
  if (!file.exists(path)) stop("Missing archived IEC object: ", path)
  object <- readRDS(path)
  if (!inherits(object, "Seurat")) stop("Expected a Seurat object in ", path)
  meta <- object[[]]
  if (!identical(rownames(meta), colnames(object))) stop("Cell and metadata IDs disagree.")
  key <- annotation_key(meta)
  if (!identical(key$cell, colnames(object))) object <- RenameCells(object, new.names = key$cell)
  object$state <- factor(key$state, levels = states)
  object$celltype <- factor(celltypes[as.integer(object$state)], levels = celltypes)
  object$genotype <- factor(object$genotype, levels = c("WT", "KO"))
  object
}

iec_display <- function(meta, umap) {
  required <- c("orig.ident", "genotype", "seurat_clusters", "celltype", "state")
  qc <- c("nCount_RNA", "nFeature_RNA", "percent.mt")
  stopifnot(identical(rownames(umap), rownames(meta)), ncol(umap) == 2L,
            all(is.finite(umap)), all(c(required, qc) %in% names(meta)))
  data.frame(cell = rownames(meta), meta[, required], UMAP_1 = umap[, 1],
             UMAP_2 = umap[, 2], meta[, qc])
}

import_annotations <- function() {
  object <- load_original_iec()
  key <- data.frame(cell = colnames(object), state = as.character(object$state))
  display <- iec_display(object[[]], Embeddings(object, "umap"))
  dest <- c(input("iec_annotations.csv"), input("iec_display.tsv"))
  tmp <- vapply(dest, function(path) tempfile(tmpdir = dirname(path)), character(1))
  on.exit(unlink(tmp))
  write.csv(key, tmp[1], row.names = FALSE)
  write.table(display, tmp[2], sep = "\t", row.names = FALSE, quote = FALSE)
  read <- list(read.csv, read.delim)
  for (i in which(file.exists(dest))) {
    if (!isTRUE(all.equal(read[[i]](tmp[i]), read[[i]](dest[i]))))
      stop("Existing file differs. Preserve and review: ", dest[i])
  }
  for (i in which(!file.exists(dest))) {
    if (!file.rename(tmp[i], dest[i])) stop("Cannot write ", dest[i])
  }
  message("Verified ", nrow(key), " labels and original UMAP coordinates in ", input())
}
if (sys.nframe() == 0L) import_annotations()
