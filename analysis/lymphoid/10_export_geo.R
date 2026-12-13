# Optional adapter called by 10_reference.py for the GSE245188 companion object.
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, file.exists(args[1]), dir.exists(args[2]))

# The extra gzip wrapper used by GEO can contain an already compressed RData file.
unwrap <- function(path, dest) {
  source_file <- gzfile(path, "rb")
  on.exit(close(source_file))
  target_file <- file(dest, "wb")
  on.exit(close(target_file), add = TRUE)
  repeat {
    bytes <- readBin(source_file, "raw", n = 2^20)
    if (length(bytes) == 0L) break
    writeBin(bytes, target_file)
  }
  dest
}

data_env <- new.env(parent = emptyenv())
input <- args[1]
if (grepl("[.]gz$", input)) {
  input <- unwrap(input, file.path(args[2], "geo.RData"))
}
load(input, envir = data_env)
obj <- data_env$Chen_ScRNA_mm_Colon
if (!inherits(obj, "Seurat")) stop("Expected the Chen_ScRNA_mm_Colon object in GSE245188")
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
if (!all(dim(counts) == c(23930L, 10795L))) {
  stop("GEO RNA counts differ from the original reference dimensions. Check the original H5AD export.")
}
meta <- obj[[]][colnames(counts), , drop = FALSE]
stopifnot(identical(rownames(meta), colnames(counts)), length(unique(meta$orig.ident)) == 6L)
writeMM(counts, file.path(args[2], "genes_by_cells.mtx"))
writeLines(rownames(counts), file.path(args[2], "genes.txt"))
write.csv(data.frame(cell_id = rownames(meta), sample_id = meta$orig.ident),
          file.path(args[2], "cells.csv"), row.names = FALSE)
