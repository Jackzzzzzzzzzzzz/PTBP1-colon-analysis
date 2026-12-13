# Optional portable copy of the archived IEC data layer. Run from the project root.
source("analysis/scrna_seq/00_import_iec_annotations.R")
import_annotations()
obj <- load_original_iec()
sct <- GetAssayData(obj, assay = "SCT", layer = "data")
stopifnot(identical(colnames(sct), colnames(obj)),
          !anyDuplicated(rownames(sct)), all(dim(sct) == c(21690L, 5955L)))
dest <- input(c("iec_sct.mtx", "iec_sct_genes.txt", "iec_sct_cells.txt", "iec_sct.npz"))
if (any(file.exists(dest))) stop("Move existing matrix exports aside before replacing them.")
Matrix::writeMM(sct, dest[1])
writeLines(rownames(sct), dest[2])
writeLines(colnames(sct), dest[3])
message("Run the SciPy conversion in SCRNA_REPLAY.md to create iec_sct.npz.")
