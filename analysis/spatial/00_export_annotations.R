# Standalone on macOS. Open this file in RStudio and click Source.
# Or run Rscript 00_export_annotations.R "/path/to/folder/with/RDS/files"
# Reads one Seurat object at a time. Does not modify it or upload anything.
local({
  if (!requireNamespace("Seurat", quietly = TRUE) || utils::packageVersion("Seurat") < "5.0.0")
    stop("Install Seurat 5 or later before sourcing this script.")
  mice <- c("WT_678", "WT_686", "WT_693", "WT_696", "WT_698", "WT_699", "WT_700", "WT_713",
            "KO_679", "KO_684", "KO_685", "KO_692", "KO_697", "KO_709", "KO_711")
  states <- c("Stem", "TACs", "TrC", "Mid-MC", "IC-P MC", "IQ-P MC", "IC-D MC",
              "IQ-D MC", "Krt13+Clu+ D-MC", "Goblet", "EECs")
  domains <- c("Distal Crypt Top", "Middle Crypt Top", "Proximal Crypt Top",
               "Distal Crypt Base", "Middle Crypt Base", "Proximal Crypt Base")

  spot_keys <- function(md) {
    ids <- rownames(md)
    # Accept original prefixed IDs or bare 10x barcodes with explicit sample IDs.
    if (all(grepl("^[ACGT]+-[0-9]+$", ids)) && "sample_id" %in% names(md))
      ids <- paste(md$sample_id, ids, sep = "_")
    sample <- sub("_[^_]+$", "", ids)
    if (anyDuplicated(ids) || !all(grepl("^(WT|KO)_[0-9]+_[ACGT]+-[0-9]+$", ids)) ||
        !all(sample %in% mice)) stop("Unexpected or duplicated Visium spot IDs.")
    if ("sample_id" %in% names(md) && !identical(sample, as.character(md$sample_id)))
      stop("Spot prefixes disagree with sample_id.")
    data.frame(spot_id = ids, sample_id = sample, stringsAsFactors = FALSE)
  }

  get_domains <- function(md, keys) {
    lab <- as.character(md[["Spatial_Epithelium_Cluster"]])
    if (!length(lab)) stop("No Spatial_Epithelium_Cluster column.")
    if (!setequal(lab[!is.na(lab)], domains) || !setequal(keys$sample_id[!is.na(lab)], mice))
      stop("Expected the six annotated domains and all 15 mice.")
    data.frame(keys, Spatial_Epithelium_Cluster = lab)
  }

  # Accept only a complete, unambiguous set of originals or manuscript labels.
  # Their order matches analysis/scrna_seq/common.R. Exclude prediction.score.max.
  score_indices <- function(labels) {
    manuscript <- c("Stem", "TAC", "AP", "Mid-MC", "WT-PMC", "KO-PMC", "WT-DMC",
                    "KO-DMC", "Krt13+Clu+ D-MC", "Goblet + SP", "EEC")
    labels <- gsub("\u2013", "-", labels, fixed = TRUE)
    for (scheme in list(states, manuscript)) {
      index <- vapply(scheme, function(state) {
        hits <- which(labels %in% c(state, make.names(state)))
        if (length(hits) == 1L) hits else NA_integer_
      }, integer(1))
      if (!anyNA(index)) return(index)
    }
    NA_integer_
  }
  get_scores <- function(obj, md, keys) {
    if (nrow(keys) != 18505 || !setequal(keys$sample_id, mice))
      stop("Only the full 18,505-spot epithelial set can provide pooled scores.")
    fields <- grep("^prediction[.]score[.]", names(md), value = TRUE)
    index <- score_indices(sub("^prediction[.]score[.]", "", fields))
    if (!anyNA(index)) {
      mat <- as.matrix(md[, fields[index], drop = FALSE])
    } else if ("prediction.score.celltype" %in% SeuratObject::Assays(obj)) {
      x <- SeuratObject::LayerData(obj, assay = "prediction.score.celltype", layer = "data")
      index <- score_indices(rownames(x))
      if (anyNA(index) || !setequal(colnames(x), rownames(md)))
        stop("Unrecognized score assay labels or spot IDs.")
      mat <- t(as.matrix(x[index, rownames(md), drop = FALSE]))
    } else stop("Eleven IEC scores unavailable. Step 06 can refit the projection.")
    if (!is.numeric(mat)) stop("The scores must be numeric.")
    mat[is.na(mat)] <- 0
    if (any(!is.finite(mat)) || any(mat < 0) || any(rowSums(mat) <= 0))
      stop("Invalid or empty prediction scores.")
    colnames(mat) <- paste0("prediction.score.", states)
    data.frame(keys, mat, check.names = FALSE)
  }

  get_unrolling <- function(md, keys) {
    pair <- c("proxDist_rect", "serosaLum_rect")
    ids <- c("WT_713", "WT_699", "WT_698", "KO_685", "KO_709", "KO_697")
    used <- !is.na(md$proxDist_rect)
    st <- as.matrix(md[used, pair, drop = FALSE])
    if (nrow(keys) != 18505 || !setequal(keys$sample_id, mice) ||
        any(used != !is.na(md$serosaLum_rect)) || !setequal(keys$sample_id[used], ids) ||
        !is.numeric(st) || any(!is.finite(st)) || any(st < 0 | st > 1))
      stop("Incomplete or invalid transect coordinates. Step 11 can recompute them.")
    extra <- intersect(c("column_id", "dist_line_rect"), names(md))
    fields <- c(pair, extra[vapply(md[extra], is.numeric, logical(1))])
    data.frame(keys, md[fields])
  }

  get_geometry <- function(obj, md, keys) {
    if (!setequal(keys$sample_id, mice)) stop("Image geometry requires all 15 mice.")
    parts <- lapply(SeuratObject::Images(obj), function(nm) {
      im <- obj[[nm]]
      if (!inherits(im, c("VisiumV1", "VisiumV2"))) return(NULL)
      pos <- SeuratObject::GetTissueCoordinates(im, scale = NULL)
      if (all(c("x", "y") %in% names(pos))) {
        x <- pos$x
        y <- pos$y
      } else if (all(c("imagecol", "imagerow") %in% names(pos))) {
        x <- pos$imagecol
        y <- pos$imagerow
      } else stop("No full-resolution coordinates for ", nm)
      sf <- Seurat::ScaleFactors(im)
      scale <- sf[["hires"]]
      size <- sf[["spot"]]
      if (length(scale) != 1 || length(size) != 1 || !all(is.finite(c(x,y,scale,size))) ||
          scale <= 0 || size <= 0) stop("Missing image scales or coordinates in ", nm)
      index <- match(rownames(pos), rownames(md))
      use <- !is.na(index)
      if (!any(use)) return(NULL)
      rows <- keys[index[use], , drop = FALSE]
      if (length(unique(rows$sample_id)) != 1L) stop("Mixed samples in ", nm)
      data.frame(rows, pxl_col_in_fullres = x[use], pxl_row_in_fullres = y[use],
                 tissue_hires_scalef = scale, spot_diameter_fullres = size)
    })
    geom <- do.call(rbind, parts)
    if (is.null(geom) || anyDuplicated(geom$spot_id) || !setequal(geom$spot_id, keys$spot_id))
      stop("Could not verify image positions for every spot in this object.")
    geom
  }

  export_one <- function(path, save_tsv) {
    obj <- readRDS(path)
    if (!inherits(obj, "Seurat")) stop("Expected a Seurat object.")
    md <- obj[[]]
    if (!identical(rownames(md), colnames(obj))) stop("Metadata and matrix keys disagree.")
    keys <- spot_keys(md)
    message(basename(path), " — ", nrow(keys), " spots, ", length(unique(keys$sample_id)), " mice.")
    if (basename(path) == "ST_Epithelium_annotated.rds") {
      save_tsv("domains_by_spot.tsv", get_domains(md, keys))
    } else {
      save_tsv("epithelial_spots.tsv", keys)
      save_tsv("state_scores.tsv", get_scores(obj, md, keys))
      if (all(c("proxDist_rect", "serosaLum_rect") %in% names(md)))
        save_tsv("original_unrolling.tsv", get_unrolling(md, keys))
    }
    if (basename(path) != "ST_Crypts.rds" || nrow(keys) == 18505)
      save_tsv("visium_geometry.tsv", get_geometry(obj, md, keys))
    if (basename(path) == "ST_Epithelium_annotated.rds" && "umap" %in% SeuratObject::Reductions(obj)) {
      xy <- SeuratObject::Embeddings(obj, "umap")
      if (all(rownames(md) %in% rownames(xy)) && ncol(xy) >= 2L) {
        xy <- xy[rownames(md), 1:2, drop = FALSE]
        save_tsv("domain_umap.tsv", data.frame(keys, UMAP1 = xy[,1], UMAP2 = xy[,2]))
      }
    }
    invisible(NULL)
  }

  run_export <- function(input) {
    input <- normalizePath(path.expand(input), mustWork = TRUE)
    if (!dir.exists(input)) stop("Expected a folder containing the RDS files.")
    desktop <- path.expand("~/Desktop")
    prefix <- paste0("PTBP1_spots_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_")
    out <- NULL
    for (target in unique(c(desktop, input))) {
      if (!dir.exists(target)) next
      candidate <- tempfile(prefix, tmpdir = target)
      if (!dir.create(candidate, showWarnings = FALSE)) next
      out <- candidate
      break
    }
    if (is.null(out)) stop("Cannot create an output folder on the Desktop or in ", input)
    message("Export folder: ", out)
    # Delay evaluating each export until inside tryCatch so one missing assay
    # does not prevent extraction of labels, coordinates or other objects.
    save_tsv <- function(name, value) {
      file <- file.path(out, name)
      if (file.exists(file)) return(invisible(NULL))
      tryCatch({
        data <- value
        write.table(data, file, sep = "\t", quote = FALSE, row.names = FALSE)
        message("Saved ", name, " (", nrow(data), " rows)")
      }, error = function(e) {
        if (file.exists(file)) unlink(file)
        message("Skipped ", name, " — ", conditionMessage(e))
      })
    }
    for (name in c("ST_Crypts.rds", "ST_Epithelium_annotated.rds")) {
      path <- file.path(input, name)
      if (!file.exists(path)) {
        message("Missing optional file: ", path)
        next
      }
      tryCatch(export_one(path, save_tsv),
               error = function(e) message("Skipped ", name, " — ", conditionMessage(e)))
      gc()
    }
    files <- list.files(out, pattern = "[.]tsv$", full.names = TRUE)
    if (!length(files)) stop("No tables exported. Check the folder and file names above.")
    zip <- paste0(out, ".zip")
    if (nzchar(Sys.which("zip")) && !file.exists(zip)) {
      ok <- tryCatch(utils::zip(zip, files, flags = "-q -j") == 0L &&
                       setequal(utils::unzip(zip, list = TRUE)$Name, basename(files)),
                     error = function(e) FALSE)
      if (isTRUE(ok)) return(message("ZIP ready: ", zip))
    }
    message("Compress this folder in Finder: ", out)
  }

  input <- path.expand("~/rds._file")
  if (!interactive() && length(commandArgs(trailingOnly = TRUE)))
    input <- commandArgs(trailingOnly = TRUE)[1]
  run_export(input)
})
