# Shared STARsolo and MARVEL helpers. See SPLICING.md for entry points.
suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
  library(ggplot2)
  library(dplyr)
})

gtf_path <- "data/scrna_seq/gencode.vM25.annotation.gtf"
sc_out <- "results/scrna_seq/splicing"
st_out <- "results/spatial/splicing"
states <- c("Stem", "TAC", "AP", "P-MC", "Mid-MC", "D-MC", "Krt13+Clu+ D-MC", "Goblet + SP")
direction_colors <- c(Up = "#D55E00", Down = "#0072B2", Other = "#BBBBBB")
mouse_colors <- c(WT = "#00BFC4", KO = "#F8766D")

# SJ features.tsv often links to SJ.out.tab. Preserve the link target.
mex_file <- function(dir, stem) {
  paths <- file.path(dir, c(stem, paste0(stem, ".gz")))
  found <- paths[file.exists(paths)]
  if (!length(found)) stop("Missing STARsolo input: ", paths[1], " or .gz")
  found[1]
}

read_mex <- function(dir, barcodes, ids, sj) {
  bc <- sub("-1$", "", readLines(mex_file(dir, "barcodes.tsv"), warn = FALSE))
  if (anyDuplicated(bc)) stop("Duplicate barcodes in ", dir)
  pos <- match(barcodes, bc)
  if (anyNA(pos)) stop(sum(is.na(pos)), " unmatched Seurat barcodes in ", dir,
                       ", including ", barcodes[which(is.na(pos))[1]])
  feature <- if (!sj && !any(file.exists(file.path(dir, c("features.tsv", "features.tsv.gz")))))
    "genes.tsv" else "features.tsv"
  feat <- data.table::fread(mex_file(dir, feature), header = FALSE,
                            sep = "\t", quote = "", data.table = FALSE)
  if (sj) {
    if (ncol(feat) < 3) stop("Expected SJ chromosome, start and end in ", dir)
    seqid <- sub("^chr", "", feat[[1]])
    keys <- paste0("chr", seqid, ":", feat[[2]], ":", feat[[3]])
    if (!is.numeric(feat[[2]]) || !is.numeric(feat[[3]]) || anyNA(feat[, 1:3]))
      stop("Invalid STARsolo SJ coordinates in ", dir)
    validation <- keys[(seqid == "10" & feat[[2]] <= 79860194L & feat[[3]] >= 79858752L) |
      keys %in% c("chr15:103244029:103246345", "chr15:103246422:103246544")]
  } else {
    if (ncol(feat) < 2) stop("Expected gene ID and symbol in ", dir)
    keys <- as.character(feat[[2]])
  }
  if (anyNA(keys) || any(!nzchar(keys))) stop("Empty feature in ", dir)
  con <- gzfile(mex_file(dir, "matrix.mtx"), "rt")
  on.exit(close(con))
  x <- as(Matrix::readMM(con), "CsparseMatrix")
  if (nrow(x) != length(keys) || ncol(x) != length(bc)) stop("MEX dimension mismatch: ", dir)
  x <- x[, pos, drop = FALSE]
  if (anyDuplicated(keys)) {
    # MARVEL uses one row per coordinate or per gene symbol.
    distinct_keys <- unique(keys)
    collapse <- sparseMatrix(i = match(keys, distinct_keys), j = seq_along(keys),
                             x = 1, dims = c(length(distinct_keys), length(keys)))
    x <- collapse %*% x
    keys <- distinct_keys
  }
  dimnames(x) <- list(keys, ids)
  # Keep zero-count junctions in the two validation intervals when present
  # in the original raw row catalog, even if all QC-passing cells are zero.
  keep <- Matrix::rowSums(x) > 0
  if (sj) keep <- keep | keys %in% validation
  x[keep, , drop = FALSE]
}

# Union the nonempty rows by name without allocating a dense matrix.
bind_sparse <- function(parts, ids) {
  features <- unique(unlist(lapply(parts, rownames), use.names = FALSE))
  blocks <- lapply(parts, function(x) {
    map <- sparseMatrix(i = match(rownames(x), features), j = seq_len(nrow(x)), x = 1,
                        dims = c(length(features), nrow(x)), dimnames = list(features, NULL))
    map %*% x
  })
  do.call(cbind, unname(blocks))[, ids, drop = FALSE]
}

make_marvel <- function(md, xy, spatial = FALSE) {
  if (!file.exists(gtf_path)) stop("Missing GENCODE annotation: ", gtf_path)
  if (as.character(packageVersion("MARVEL")) != "2.0.5")
    warning("These parameters and result fields were checked against MARVEL 2.0.5")
  stopifnot(!anyDuplicated(md$cell.id), identical(md$cell.id, rownames(xy)),
            all(md$genotype %in% c("WT", "KO")), all(!is.na(md$sampleID)))
  base <- if (spatial) "data/spatial/starsolo" else "data/scrna_seq"
  genes <- sjs <- list()
  for (s in unique(md$sampleID)) {
    ids <- md$cell.id[md$sampleID == s]
    prefix <- paste0(s, "_")
    suffix <- paste0("_", s)
    bc <- if (spatial) {
      stopifnot(all(startsWith(ids, prefix)))
      substring(ids, nchar(prefix) + 1L)
    } else {
      stopifnot(all(endsWith(ids, suffix)))
      substr(ids, 1, nchar(ids) - nchar(suffix))
    }
    bc <- sub("-1$", "", bc)
    if (anyDuplicated(bc)) stop("Barcode collision in ", s)
    message("Matching ", length(bc), " barcodes in ", s)
    genes[[s]] <- read_mex(file.path(base, s, "Gene", if (spatial) "raw" else "filtered"),
                           bc, ids, sj = FALSE)
    sjs[[s]] <- read_mex(file.path(base, s, "SJ", "raw"), bc, ids, sj = TRUE)
  }
  gene <- bind_sparse(genes, md$cell.id)
  sj <- bind_sparse(sjs, md$cell.id)
  rm(genes, sjs)
  libs <- Matrix::colSums(gene)
  if (any(libs <= 0)) stop("Matched cells or spots with no gene counts")
  # CP10K before protein-coding/SJ filters, as in the original normalized inputs.
  norm <- gene %*% Diagonal(x = 1e4 / libs)
  gf <- data.frame(gene_short_name = rownames(gene))
  sf <- data.frame(coord.intron = rownames(sj))
  pca <- data.frame(cell.id = md$cell.id, x = xy[, 1], y = xy[, 2])
  header <- readLines(gtf_path, n = 100L, warn = FALSE)
  first <- which(!grepl("^#|^$", header))[1L]
  if (is.na(first)) stop("Cannot find the first GENCODE feature")
  gtf <- data.table::fread(gtf_path, header = FALSE, sep = "\t", skip = first - 1L,
                            quote = "", data.table = FALSE)
  if (ncol(gtf) != 9L || !all(c("exon", "gene") %in% gtf$V3))
    stop("Expected nine-column GENCODE GTF including exon and gene features")
  m <- MARVEL::CreateMarvelObject.10x(
    gene.norm.matrix = norm, gene.norm.pheno = md, gene.norm.feature = gf,
    gene.count.matrix = gene, gene.count.pheno = md, gene.count.feature = gf,
    sj.count.matrix = sj, sj.count.pheno = md, sj.count.feature = sf, pca = pca, gtf = gtf
  )
  m <- MARVEL::AnnotateGenes.10x(m)
  m <- MARVEL::AnnotateSJ.10x(m)
  m <- MARVEL::ValidateSJ.10x(m, keep.novel.sj = FALSE)
  m <- MARVEL::FilterGenes.10x(m, gene.type = "protein_coding")
  m <- MARVEL::CheckAlignment.10x(m)
  stopifnot(identical(m$sample.metadata$cell.id, md$cell.id),
            identical(colnames(m$sj.count.matrix), md$cell.id),
            identical(colnames(m$gene.count.matrix), md$cell.id),
            identical(colnames(m$gene.norm.matrix), md$cell.id),
            identical(m$sj.metadata$coord.intron, rownames(m$sj.count.matrix)))
  m
}

classify_junctions <- function(d, label, spatial = FALSE) {
  # MARVEL reports PSI to two decimals. Round the subtraction before
  # comparing exactly five percentage points under the two different rules.
  d$delta <- round(d$psi.g2 - d$psi.g1, 2)
  d$comparison <- label
  pass <- if (spatial) abs(d$delta) > 5 else abs(d$delta) >= 5
  d$dsj <- is.finite(d$pval) & d$pval < 0.05 & is.finite(d$delta) & pass
  d$direction <- ifelse(!d$dsj, "Other", ifelse(d$delta > 0, "Up", "Down"))
  d
}

compare_sj <- function(m, wt, ko, label, spatial = FALSE) {
  message(label, " before any downsampling: WT ", length(wt), ", KO ", length(ko))
  stopifnot(length(wt) > 1L, length(ko) > 1L, !length(intersect(wt, ko)))
  ans <- MARVEL::CompareValues.SJ.10x(
    MarvelObject = m, cell.group.g1 = wt, cell.group.g2 = ko,
    min.pct.cells.genes = if (spatial) 5 else 10, min.pct.cells.sj = 5,
    min.gene.norm = 1, seed = 1, n.iterations = 100, downsample = !spatial,
    show.progress = FALSE
  )
  d <- ans$DE$SJ$Table
  if (is.null(d) || !nrow(d)) stop("No eligible junctions for ", label)
  d <- classify_junctions(d, label, spatial)
  d$cor.complete <- NA_character_
  if (any(d$dsj)) {
    # Apply the exact DSJ membership determined above before adding the
    # descriptive gene/SJ concordance classes. Match by key after MARVEL joins.
    ans <- MARVEL::CompareValues.Genes.10x(ans, show.progress = FALSE)
    de <- ans$DE$SJ$Table
    ans$DE$SJ$Table <- de[de$coord.intron %in% d$coord.intron[d$dsj], , drop = FALSE]
    ans <- MARVEL::IsoSwitch.10x(ans, pval.sj = 0.05, delta.sj = 0, min.gene.norm = 1,
                                pval.adj.gene = 0.05, log2fc.gene = 0.5)
    classes <- ans$SJ.Gene.Cor$Data
    d$cor.complete <- classes$cor.complete[match(d$coord.intron, classes$coord.intron)]
  }
  d
}

# Use MARVEL's mouse GO BP approach on the explicit S9/S10 gene sets.
# Guard empty results before simplify(), including small subtype comparisons.
sj_go <- function(d) {
  genes <- unique(d$gene_short_name[d$dsj])
  if (length(genes) < 10L) return(NULL)
  ids <- AnnotationDbi::select(org.Mm.eg.db::org.Mm.eg.db, keys = genes,
                               columns = "ENTREZID", keytype = "SYMBOL")
  ego <- clusterProfiler::enrichGO(unique(na.omit(ids$ENTREZID)),
      OrgDb = org.Mm.eg.db::org.Mm.eg.db, ont = "BP", readable = TRUE,
      pAdjustMethod = "BH", pvalueCutoff = 0.10)
  if (is.null(ego) || !nrow(as.data.frame(ego))) return(NULL)
  go <- as.data.frame(clusterProfiler::simplify(ego, cutoff = 0.7, by = "p.adjust",
                                               select_fun = min))
  ratio <- function(x) as.numeric(sub("/.*", "", x)) / as.numeric(sub(".*/", "", x))
  go$enrichment <- ratio(go$GeneRatio) / ratio(go$BgRatio)
  go$comparison <- unique(d$comparison)
  go
}

save_sj <- function(tests, out, expected) {
  d <- bind_rows(tests)
  write.csv(d, file.path(out, "tested_junctions.csv"), row.names = FALSE)
  write.csv(d[d$dsj, ], file.path(out, "DSJ.csv"), row.names = FALSE)
  summary <- d |>
    group_by(comparison) |>
    summarise(Up = sum(direction == "Up"), Down = sum(direction == "Down"),
              total = sum(dsj), genes = n_distinct(gene_short_name[dsj]), .groups = "drop")
  summary$reported_total <- unname(expected[summary$comparison])
  write.csv(summary, file.path(out, "DSJ_counts.csv"), row.names = FALSE)
  if (any(summary$total != summary$reported_total))
    warning("DSJ counts differ from the paper. Review DSJ_counts.csv and barcode order.")
  go <- bind_rows(lapply(tests, sj_go))
  if (!nrow(go)) stop("No enriched terms in any comparison. See the exported junction tables.")
  write.csv(go, file.path(out, "GO_BP.csv"), row.names = FALSE)
  list(tests = d, summary = summary, go = go)
}

# Report missing, additional and reclassified junctions independently
# of the significance flags. One coordinate may recur across comparisons.
audit_sj <- function(calls, reference, output) {
  keys <- c("comparison", "coord.intron", "gene_short_name")
  stopifnot(!anyDuplicated(calls[keys]), !anyDuplicated(reference[keys]))
  cols <- c(keys, "cor.complete")
  audit <- full_join(transform(reference[cols], reported = TRUE),
                     transform(calls[cols], recomputed = TRUE),
                     by = keys, suffix = c("_reference", "_analysis"))
  audit$status <- with(audit, case_when(
    is.na(recomputed) ~ "reference only", is.na(reported) ~ "analysis only",
    is.na(cor.complete_analysis) | cor.complete_reference != cor.complete_analysis ~ "class changed",
    TRUE ~ "matched"))
  write.csv(audit, file.path(output, "junction_audit.csv"), row.names = FALSE)
  if (any(audit$status != "matched"))
    warning("Differences from the archived junction calls detected. See junction_audit.csv.")
}
