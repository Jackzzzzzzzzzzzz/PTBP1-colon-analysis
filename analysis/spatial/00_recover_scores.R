# Open in RStudio and click Source. A fresh session helps if memory is limited.
# By default the two Seurat files are in ~/rds._file. Choose a missing file
# in the file picker. Neither input is saved or changed.
# Terminal: Rscript 00_recover_scores.R /folder/with/both/files [/path/to/reference.rds]
local({
  states <- c("Stem", "TACs", "TrC", "Mid-MC", "IC-P MC", "IQ-P MC", "IC-D MC",
              "IQ-D MC", "Krt13+Clu+ D-MC", "Goblet", "EECs")
  manuscript <- c("Stem", "TAC", "AP", "Mid-MC", "WT-PMC", "KO-PMC", "WT-DMC",
                  "KO-DMC", "Krt13+Clu+ D-MC", "Goblet + SP", "EEC")
  # Temporary transfer labels avoid Seurat/R punctuation conversions.
  key <- sprintf("state%02d", seq_along(states))
  fields <- paste0("prediction.score.", states)
  fail <- function(...) stop(..., call. = FALSE)

  # Fingerprints cover the sorted original identifiers, independent of row order.
  # ASCII bytes, LF separators, no terminal newline.
  fingerprint <- function(ids) {
    path <- tempfile()
    on.exit(unlink(path))
    writeBin(charToRaw(paste(sort(ids, method = "radix"), collapse = "\n")), path)
    unname(tools::md5sum(path))
  }
  spot_keys <- function(md) {
    ids <- rownames(md)
    if (all(grepl("^[ACGT]+-[0-9]+$", ids)) && "sample_id" %in% names(md))
      ids <- paste(md$sample_id, ids, sep = "_")
    mouse <- sub("_[^_]+$", "", ids)
    if ("sample_id" %in% names(md) && !identical(mouse, as.character(md$sample_id)))
      fail("Spatial barcode prefixes disagree with sample_id. Check the selected object.")
    if (length(ids) != 18505L || anyDuplicated(ids) || length(unique(mouse)) != 15L ||
        fingerprint(ids) != "6ca31721c13cc0848f39c0f95214010c")
      fail("Expected the original 18,505 epithelial spots from 15 mice. Found ",
           length(ids), " rows. Please select the complete ST_Crypts.rds including boundary spots.")
    data.frame(spot_id = ids, sample_id = mouse, stringsAsFactors = FALSE)
  }
  reference_labels <- function(meta, original = FALSE) {
    labels <- gsub("\u2013", "-", as.character(meta[["celltype"]]), fixed = TRUE)
    scheme <- if (setequal(labels, states)) states else manuscript
    if (anyNA(labels) || !setequal(labels, scheme))
      fail("The reference needs all 11 unmerged IEC labels in celltype. ",
           "Choose SC_Chen_IEC_Subset_JZ_Reanalyzed.rds, without TF in its name.")
    index <- match(labels, scheme)
    if (original) {
      cells <- sub("-1_", "_", rownames(meta), fixed = TRUE)
      if (length(cells) != 5955L || anyDuplicated(cells) ||
          fingerprint(paste(cells, states[index], sep = "\t")) != "dafc0a1c0b4806642f54f0ea80c97d82")
        fail("The reference does not match the 5,955 reviewed IEC barcodes and labels. ",
             "Choose the full IEC subset, without TF in the name.")
    }
    setNames(key[index], rownames(meta))
  }
  score_order <- function(labels, temporary = FALSE) {
    labels <- gsub("\u2013", "-", labels, fixed = TRUE)
    schemes <- if (temporary) list(key) else list(states, manuscript)
    for (scheme in schemes) {
      idx <- vapply(scheme, function(z) {
        found <- which(labels %in% c(z, make.names(z)))
        if (length(found) == 1L) found else NA_integer_
      }, integer(1))
      if (!anyNA(idx) && !anyDuplicated(idx)) return(idx)
    }
    NULL
  }
  normalize <- function(mat, ids) {
    if (!is.numeric(mat) || ncol(mat) != length(states) ||
        anyDuplicated(rownames(mat)) || !setequal(rownames(mat), ids))
      fail("Scores must have eleven numeric columns and one row per spatial spot.")
    mat <- mat[ids, , drop = FALSE]
    mat[is.na(mat)] <- 0
    sums <- rowSums(mat)
    if (any(!is.finite(mat)) || any(mat < 0) || any(!is.finite(sums)) || any(sums <= 0))
      fail("One or more spots have invalid or empty score vectors.")
    mat <- mat / sums
    colnames(mat) <- fields
    mat
  }
  from_metadata <- function(md, ids, temporary = FALSE) {
    cols <- grep("^prediction[.]score[.]", names(md))
    labels <- sub("^prediction[.]score[.](celltype[.])?", "", names(md)[cols])
    idx <- score_order(labels, temporary)
    if (is.null(idx)) return(NULL)
    normalize(as.matrix(md[, cols[idx], drop = FALSE]), ids)
  }
  from_assay <- function(x, ids, temporary = FALSE) {
    idx <- score_order(rownames(x), temporary)
    if (is.null(idx)) return(NULL)
    normalize(t(as.matrix(x[idx, , drop = FALSE])), ids)
  }
  attempt <- function(value, label) {
    tryCatch(value, error = function(e) {
      message(label, " could not be used: ", conditionMessage(e))
      NULL
    })
  }
  stored <- function(obj, temporary = FALSE, assay_only = FALSE) {
    ids <- colnames(obj)
    if (!assay_only) {
      mat <- attempt(from_metadata(obj[[]], ids, temporary), "Prediction metadata")
      if (!is.null(mat)) return(list(scores = mat, source = "metadata"))
    }
    # MapQuery normally stores a class-by-spot assay, not eleven metadata columns.
    for (nm in intersect(c("prediction.score.celltype", "prediction.score.CellType",
                           "prediction.score.cell_type"), SeuratObject::Assays(obj))) {
      mat <- attempt({
        layer <- SeuratObject::LayerData(obj, assay = nm, layer = "data")
        from_assay(layer, ids, temporary)
      }, nm)
      if (!is.null(mat)) return(list(scores = mat, source = nm))
    }
    NULL
  }

  # ST_Paired_Points_scRNA_Seq_Integration.R first used MapQuery. If its
  # metadata lacked the individual scores, the plotted columns came from
  # TransferData using the same anchors. No projected UMAP is required.
  project <- function(ref, query, original = FALSE) {
    if (!all(vapply(list(ref, query), function(x) "SCT" %in% SeuratObject::Assays(x), logical(1))))
      fail("Both Seurat objects need the original SCT assay.")
    if (!"pca" %in% SeuratObject::Reductions(ref) ||
        ncol(SeuratObject::Embeddings(ref, "pca")) < 30L)
      fail("The IEC reference must have at least 30 saved principal components.")
    if (!identical(rownames(ref[[]]), colnames(ref)))
      fail("The reference metadata and cell identifiers disagree.")
    labels <- reference_labels(ref[[]], original)
    SeuratObject::DefaultAssay(ref) <- "SCT"
    SeuratObject::DefaultAssay(query) <- "SCT"
    ref$ptbp1_transfer_state <- labels
    message("Finding SCT transfer anchors using the first 30 reference PCs. This may take several minutes.")
    anchors <- Seurat::FindTransferAnchors(
      reference = ref, query = query, normalization.method = "SCT",
      reference.reduction = "pca", dims = 1:30, recompute.residuals = FALSE)
    mapped <- attempt(Seurat::MapQuery(
      anchorset = anchors, query = query, reference = ref,
      refdata = list(celltype = "ptbp1_transfer_state"), reference.reduction = "pca"), "MapQuery")
    ids <- colnames(query)
    if (!is.null(mapped)) {
      mat <- attempt(from_metadata(mapped[[]], ids, TRUE), "MapQuery metadata")
      if (!is.null(mat)) return(list(scores = mat, source = "MapQuery metadata"))
    }
    message("Getting individual prediction columns from TransferData using the same anchors.")
    mat <- attempt({
      predicted <- Seurat::TransferData(anchorset = anchors, refdata = labels, dims = 1:30)
      from_metadata(predicted, ids, TRUE)
    }, "TransferData")
    if (!is.null(mat)) return(list(scores = mat, source = "TransferData"))
    if (!is.null(mapped)) {
      out <- stored(mapped, temporary = TRUE, assay_only = TRUE)
      if (!is.null(out)) {
        out$scores <- normalize(out$scores, ids)
        out$source <- paste("MapQuery", out$source)
        return(out)
      }
    }
    fail("Seurat returned no complete 11-state score matrix. Please share the messages above.")
  }

  choose <- function(path, description) {
    if (!file.exists(path) && interactive()) {
      message("Please select ", description, ".")
      path <- file.choose()
    }
    if (!file.exists(path) || dir.exists(path)) fail("Could not find ", description, " at ", path)
    message("Opening ", path)
    obj <- readRDS(path)
    if (!inherits(obj, "Seurat")) fail("Expected a Seurat object in ", path)
    obj
  }
  write_export <- function(tab, folder, origin) {
    prefix <- paste0("PTBP1_scores_", origin, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_")
    out <- NULL
    for (base in unique(c(path.expand("~/Desktop"), folder, path.expand("~")))) {
      if (!dir.exists(base)) next
      candidate <- tempfile(prefix, tmpdir = base)
      if (!file.exists(paste0(candidate, ".zip")) && dir.create(candidate, showWarnings = FALSE)) {
        out <- candidate
        break
      }
    }
    if (is.null(out)) fail("Could not create an output folder. Check write access to the Desktop.")
    file <- file.path(out, "state_scores.tsv")
    write.table(tab, file, sep = "\t", row.names = FALSE, quote = FALSE)
    saved <- read.delim(file, check.names = FALSE, stringsAsFactors = FALSE)
    if (!identical(names(saved), c("spot_id", "sample_id", fields)) ||
        !identical(saved$spot_id, tab$spot_id) || !identical(saved$sample_id, tab$sample_id) ||
        !isTRUE(all.equal(as.matrix(saved[fields]), as.matrix(tab[fields]), check.attributes = FALSE)) ||
        any(abs(rowSums(saved[fields]) - 1) > 1e-8)) fail("The written score file did not pass verification.")
    archive <- paste0(out, ".zip")
    zip_ok <- attempt({
      if (nzchar(Sys.which("zip"))) {
        status <- utils::zip(archive, file, flags = "-q -j")
        if (status != 0L) fail("System zip returned status ", status)
      } else if (requireNamespace("zip", quietly = TRUE)) {
        zip::zipr(archive, files = file, include_directories = FALSE)
      } else fail("ZIP utility unavailable.")
      info <- utils::unzip(archive, list = TRUE)
      identical(info$Name, "state_scores.tsv") && info$Length == file.size(file)
    }, "ZIP archive")
    if (isTRUE(zip_ok)) {
      message("Ready to share: ", archive)
    } else {
      message("The table is verified. Share this TSV directly or compress its folder in Finder: ", file)
    }
    invisible(NULL)
  }
  run <- function() {
    # Restore user settings and RNG state even when Seurat stops during mapping.
    seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      if (!is.null(seed)) assign(".Random.seed", seed, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    }, add = TRUE)
    if (!requireNamespace("Seurat", quietly = TRUE) || utils::packageVersion("Seurat") < "5.0.0")
      fail("Please run this script in an R installation with Seurat 5 or newer.")
    args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
    folder <- path.expand(if (length(args)) args[1] else "~/rds._file")
    crypt_path <- file.path(folder, "ST_Crypts.rds")
    if (!file.exists(crypt_path) && interactive()) {
      message("Please select ST_Crypts.rds.")
      crypt_path <- file.choose()
      folder <- dirname(crypt_path)
    }
    query <- choose(crypt_path, "ST_Crypts.rds")
    md <- query[[]]
    if (!identical(rownames(md), colnames(query))) fail("Spatial metadata and matrix spot IDs disagree.")
    keys <- spot_keys(md)
    message("Verified all 18,505 epithelial spots from 15 mice. Checking for saved scores.")
    result <- stored(query)
    origin <- "saved"
    if (is.null(result)) {
      origin <- "recomputed"
      message("No complete saved scores. Recomputing from the archived IEC reference.")
      path <- if (length(args) >= 2L) path.expand(args[2]) else
        file.path(folder, "SC_Chen_IEC_Subset_JZ_Reanalyzed.rds")
      ref <- choose(path, "SC_Chen_IEC_Subset_JZ_Reanalyzed.rds")
      old <- options(future.globals.maxSize = max(10 * 1024^3, getOption("future.globals.maxSize", 0)))
      on.exit(options(old), add = TRUE)
      set.seed(2025)
      query <- SeuratObject::UpdateSeuratObject(query)
      if (!identical(colnames(query), rownames(md))) fail("Updating the query changed spatial barcodes.")
      result <- project(ref, query, original = TRUE)
    }
    message("Verified 11 scores per spot, ", origin, " using ", result$source, ".")
    tab <- data.frame(keys, result$scores[rownames(md), , drop = FALSE], check.names = FALSE)
    write_export(tab, folder, origin)
  }

  # Step 06 imports the same mapping code without opening files or dialogs.
  if (isTRUE(get0(".ptbp1_score_api", ifnotfound = FALSE))) {
    list(states = states, fields = fields, project = project, normalize = normalize,
         spot_keys = spot_keys, reference_labels = reference_labels, stored = stored,
         from_metadata = from_metadata, from_assay = from_assay, write_export = write_export)
  } else {
    tryCatch(run(), error = function(e) {
      fail("Score export stopped. ", conditionMessage(e),
           "\nYour original RDS files are unchanged. Please copy the console message if you need help.")
    })
  }
})
