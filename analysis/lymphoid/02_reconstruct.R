# S13. Refit the LP-versus-LS signature and reconstruct focus evidence.
# Numeric cluster IDs and reviewed focus labels are keyed to the original
# partition. A refit is checked against it, never silently relabeled.
suppressPackageStartupMessages(library(Seurat))
set.seed(2026)
out <- "results/lymphoid"
write_result <- function(x, file) write.csv(x, file.path(out, file), row.names = FALSE)
ref <- function(s) read.delim(file.path(
    if (s %in% c("reference", "focus_review")) "data/lymphoid" else "metadata",
    paste0("lymphoid_", s, ".tsv")),
                              na.strings = c("", "NA"))
sp <- read.csv(file.path(out, "compartments.csv"))
f <- read.csv(file.path(out, "foci.csv"))
mice <- ref("tissue_counts")
d <- ref("reference")
d$spot_id <- paste(d$sample_id, d$barcode, sep = "_")
st <- readRDS("results/spatial/tissue.rds")
DefaultAssay(st) <- "Spatial"
if (inherits(st[["Spatial"]], "Assay5")) st <- JoinLayers(st, assay = "Spatial")
stopifnot(all(d$spot_id %in% colnames(st)), ncol(st) == sum(mice$n_tissue_spots),
          all(table(factor(st$sample_id, levels = mice$sample_id)) == mice$n_tissue_spots),
          identical(as.character(st[[]][d$spot_id, "sample_id"]), d$sample_id))
# Retain the original manual LP/LS annotation for training, independent
# of cluster numbering after re-running the whole-tissue workflow.
lp <- subset(st, cells = d$spot_id)
lp <- NormalizeData(lp, scale.factor = 10000, verbose = FALSE)
Idents(lp) <- factor(d$tissue[match(colnames(lp), d$spot_id)])
x <- LayerData(lp, assay = "Spatial", layer = "data")[, d$spot_id, drop = FALSE]
counts <- LayerData(lp, assay = "Spatial", layer = "counts")[, d$spot_id, drop = FALSE]
gene_z <- function(expr, mouse) {
  z <- as.matrix(expr)
  for (ix in split(seq_along(mouse), mouse)) {
    block <- z[, ix, drop = FALSE]
    denom <- apply(block, 1L, sd)
    denom[!is.finite(denom) | denom == 0] <- 1
    z[, ix] <- (block - rowMeans(block)) / denom
  }
  pmax(pmin(z, 5), -5)
}

# Pooled Wilcoxon screen with independent per-mouse direction checks.
LITERATURE_PRIORITY <- c(
  Cxcl13 = 2.50,
  Cr2 = 2.50,
  Fcer2a = 2.20,
  Cxcr5 = 2.00,
  Ms4a1 = 2.00,
  Cd79a = 2.00,
  Cd79b = 1.90,
  Cd19 = 1.90,
  Cd22 = 1.80,
  Bank1 = 1.70,
  Cd180 = 1.70,
  Fcrl1 = 1.70,
  Tnfrsf13c = 1.70,
  Pax5 = 1.50,
  Ebf1 = 1.50,
  Cd37 = 1.40
)

# General immune, inflammatory, technical, T-cell, and myeloid genes are not
# allowed to define the lymphoid-structure score even if a pooled spot-level
# test calls them significant. They are insufficiently specific relative to LP.
GENERAL_FEATURE_EXCLUDE <- c(
  "Ptprc", "Ptprcap", "Cd52", "Coro1a", "Lcp1", "Fyb", "Hcst",
  "B2m", "Ptpn6", "Rac2", "Il16", "Actb", "Gapdh", "Malat1",
  "Cd3d", "Cd3e", "Cd3g", "Cd247", "Trbc1", "Trbc2",
  "Lyz2", "Tyrobp", "Fcer1g", "Ctss", "Csf1r", "Adgre1",
  "C1qa", "C1qb", "C1qc", "Lst1", "Aif1", "Cd68", "Spi1",
  "S100a8", "S100a9", "Rorc", "Il7r", "Kit", "Cd74",
  "Mki67", "Top2a", "Ube2c", "Tubb5", "Stmn1"
)

GENERAL_FEATURE_REGEX <- paste(
  c(
    "^mt-", "^Rpl", "^Rps", "^Hsp", "^Hist", "^Gm[0-9]",
    "^H2-", "^Igh", "^Igk", "^Igl", "^Tmsb",
    "^Fos$", "^Jun$", "^Jund$", "^Nkg", "^Gimap",
    "^Ifit", "^Isg", "^Oas", "^Mx[12]$"
  ),
  collapse = "|"
)
is_ls <- d$tissue == "LS"
by_mouse <- split(seq_len(nrow(d)), d$sample_id)
informative <- Filter(function(i) sum(is_ls[i]) >= 5L && sum(!is_ls[i]) >= 15L, by_mouse)
if (length(informative) < 4L) stop("Insufficient informative LP/LS samples.")
de <- FindMarkers(lp, ident.1 = "LS", ident.2 = "LP", test.use = "wilcox",
                  min.pct = .02, logfc.threshold = 0, random.seed = 2026, verbose = FALSE)
de$gene <- rownames(de)
de <- subset(de, avg_log2FC > 0 & pct.1 >= .02)
de <- head(de[order(-de$avg_log2FC), ], 1000)
delta <- vapply(informative, function(i) {
  Matrix::rowMeans(x[de$gene, i[is_ls[i]], drop = FALSE]) -
    Matrix::rowMeans(x[de$gene, i[!is_ls[i]], drop = FALSE])
}, numeric(nrow(de)))
de$consistency <- rowMeans(delta > 0)
de$median_delta <- apply(delta, 1L, median)
de$detection <- de$pct.1 - de$pct.2
general <- tolower(de$gene) %in% tolower(GENERAL_FEATURE_EXCLUDE) |
  grepl(GENERAL_FEATURE_REGEX, de$gene, ignore.case = TRUE, perl = TRUE)
de <- subset(de, !general & avg_log2FC >= .35 & detection >= .10 & pct.1 >= .15 &
               p_val_adj <= .01 & consistency >= .70 & median_delta > 0)
de$priority <- LITERATURE_PRIORITY[match(tolower(de$gene), tolower(names(LITERATURE_PRIORITY)))]
de$priority[is.na(de$priority)] <- 1
de$score <- with(de, avg_log2FC * sqrt(detection) * consistency * priority)
de <- head(de[order(de$priority <= 1, -de$score), ], 60L)
de <- de[order(-de$score), ]
de$w <- pmin(4, pmax(.5, de$score / median(de$score)))
de$w <- de$w / sum(de$w)
if (nrow(de) < 12L) stop("Fewer than 12 genes passed the initial LP/LS screen.")
write_result(de, "refit_signature.csv")
sig <- ref("weights")
if (!setequal(sig$gene, de$gene) ||
    any(abs(sig$normalized_score_weight - de$w[match(sig$gene, de$gene)]) > 1e-7))
  warning("Refit genes or weights differ from the archived 60-gene signature.")
# Reproduce the reported score with archived weights even if gene ranks shift.
raw <- drop(crossprod(sig$normalized_score_weight, gene_z(x[sig$gene, ], d$sample_id)))
direct <- Matrix::colSums(counts[sig$gene[sig$literature_prioritized], ] > 0) > 0

# Measure native pitch over the full section before subsetting LP/LS spots.
adj <- matrix(FALSE, nrow(d), nrow(d), dimnames = list(d$spot_id, d$spot_id))
for (cells in split(colnames(st), st$sample_id)) {
  xy <- as.matrix(st[[]][cells, c("x_lowres", "y_lowres")])
  ids <- intersect(cells, d$spot_id)
  pitch <- median(RANN::nn2(xy, k = 2L)$nn.dists[, 2])
  adj[ids, ids] <- as.matrix(dist(xy[ids, , drop = FALSE])) <= 1.25 * pitch
}
stopifnot(all(diag(adj)))
d$score <- .65 * raw + .35 * apply(adj, 1L, function(row) median(raw[row]))
grid <- unique(quantile(d$score, seq(0, 1, length.out = 401L), names = FALSE))
audit <- do.call(rbind, lapply(grid, function(t) {
  pred <- d$score >= t
  sens <- mean(vapply(by_mouse, function(i) mean(pred[i[is_ls[i]]]), numeric(1)), na.rm = TRUE)
  spec <- mean(vapply(by_mouse, function(i) mean(!pred[i[!is_ls[i]]]), numeric(1)), na.rm = TRUE)
  mcc <- if (length(unique(pred)) > 1L) cor(as.numeric(pred), as.numeric(is_ls)) else 0
  data.frame(cutoff = t, accuracy = (sens + spec)/2, mcc, sens, spec)
}))
audit <- subset(audit, spec >= .90)
audit <- audit[with(audit, order(-accuracy, -mcc, -sens, -spec, cutoff)), ]
write_result(audit, "threshold_candidates.csv")
if (!nrow(audit)) stop("No threshold reached mean LP specificity of 0.90.")
cutoff <- audit$cutoff[1]
strong <- max(cutoff, unname(quantile(d$score[!is_ls], .975)))
if (abs(cutoff + .0437857384223831) > 1e-7 || abs(strong - .249320073042294) > 1e-7)
  warning("Thresholds differ from the archived fit. Check the signature and LP input.")
positive <- d$score >= cutoff
components <- function(a) {
  g <- igraph::graph_from_adjacency_matrix(a * 1L, mode = "undirected", diag = FALSE)
  igraph::components(g)$membership
}
group <- components(adj[positive, positive])
accepted <- Filter(function(i) length(i) >= 3L && any(direct[i] | d$score[i] >= strong),
                   split(which(positive), group))
d$refit_component <- NA_integer_
for (k in seq_along(accepted)) d$refit_component[accepted[[k]]] <- k
write_result(d, "mask_comparison.csv")
cross <- table(d$refit_component, d$focus_id)
if (!identical(is.na(d$refit_component), is.na(d$focus_id)) ||
    any(rowSums(cross > 0) != 1L) || any(colSums(cross > 0) != 1L))
  warning("Broad membership differs. Reviewed barcode annotations retained. Inspect mask_comparison.csv.")

# Score the retained spots. Give each mouse the same total weight.
ix <- match(sp$spot_id, d$spot_id)
counts <- counts[, ix]
x <- x[, ix]
adj <- adj[ix, ix] & outer(sp$focus_id, sp$focus_id, "==")
program <- subset(ref("programs"), measured & program != "Mantle_nonGC_B")
z <- gene_z(x[program$gene, ], sp$sample_id)
w <- 1 / as.numeric(table(sp$sample_id)[sp$sample_id])
w <- w / sum(w)
score <- detection <- matrix(0, nrow(sp), length(unique(program$program)),
                              dimnames = list(sp$spot_id, unique(program$program)))
for (p in colnames(score)) {
  a <- program[program$program == p, ]
  value <- drop(crossprod(a$evidence_weight / sum(a$evidence_weight), z[a$gene, , drop = FALSE]))
  centered <- value - sum(value * w)
  score[, p] <- centered / sqrt(sum(w * centered^2))
  hits <- counts[a$gene, , drop = FALSE] > 0
  detection[, p] <- Matrix::colSums(hits) >= ifelse(p == "HEV", 1L, 2L) &
    Matrix::colSums(hits[a$anchor_marker, , drop = FALSE]) >=
      ifelse(p %in% c("FDC_network", "Ccl19_Ccl21_stroma"), 2L, 1L)
}
stopifnot(all(is.finite(score)))
smooth <- (adj %*% score[, c("B_follicle", "GC_identity", "DZ", "LZ")]) / rowSums(adj)
pcs <- prcomp(smooth, center = TRUE, scale. = FALSE)$x
write_result(data.frame(spot_id = sp$spot_id, smooth, pcs), "score_pca.csv")
FOCUS_PROTOTYPES <- rbind(
  "Cryptopatch" = c(
    ILC3 = 0.80, CP_core = 0.70, B = 0.05, B_weak = 0.05,
    FDC = 0.00, T = 0.05, Tzone = 0.10, HEV = 0.05,
    GC = 0.00, DZ = 0.00, LZ = 0.00,
    BT_zonation = 0.00, Multi_BFDC = 0.00
  ),
  "Developing SILT" = c(
    ILC3 = 0.60, CP_core = 0.20, B = 0.20, B_weak = 0.45,
    FDC = 0.05, T = 0.10, Tzone = 0.15, HEV = 0.10,
    GC = 0.00, DZ = 0.00, LZ = 0.00,
    BT_zonation = 0.00, Multi_BFDC = 0.00
  ),
  "SILT" = c(
    ILC3 = 0.15, CP_core = 0.00, B = 0.65, B_weak = 0.75,
    FDC = 0.50, T = 0.10, Tzone = 0.15, HEV = 0.15,
    GC = 0.15, DZ = 0.08, LZ = 0.08,
    BT_zonation = 0.10, Multi_BFDC = 0.00
  )
)

FOCUS_FEATURE_WEIGHTS <- c(
  ILC3 = 1.50,
  CP_core = 2.00,
  B = 1.50,
  B_weak = 1.00,
  FDC = 2.00,
  T = 1.00,
  Tzone = 0.75,
  HEV = 0.40,
  GC = 1.50,
  DZ = 0.75,
  LZ = 0.75,
  BT_zonation = 2.00,
  Multi_BFDC = 1.00
)

# Paths stay inside one physical focus, including intervening mixed spots.
focus_evidence <- function(id) {
  i <- which(sp$focus_id == id)
  g <- igraph::graph_from_adjacency_matrix(1L * adj[i, i], mode = "undirected", diag = FALSE)
  hops <- igraph::distances(g)
  island <- function(active, radius = 1L, required = active) {
    k <- which(active)
    if (length(k) < 2L) return(list(n = 0L, largest = integer()))
    groups <- split(k, components(hops[k, k] <= radius))
    groups <- Filter(function(j) length(j) >= 2L && any(required[j]), groups)
    list(n = length(groups), largest = if (length(groups)) groups[[which.max(lengths(groups))]] else integer())
  }
  distance <- function(a, b) if (length(a) && length(b)) min(hops[a, b]) else Inf
  support <- function(p, z) detection[i, p] > 0 & score[i, p] >= z
  ilc <- support("ILC3_LTi", .15)
  cp <- support("ILC3_LTi", .75) & score[i, "B_follicle"] < .15 & score[i, "FDC_network"] < .15
  b <- support("B_follicle", .5)
  weak <- support("B_follicle", .15)
  fdc <- support("FDC_network", .5)
  tcell <- support("T_cell", .5)
  stroma <- support("Ccl19_Ccl21_stroma", .15)
  hev <- support("HEV", .5)
  gc <- support("B_follicle", 0) & support("GC_identity", .10)
  relaxed <- support("B_follicle", -.15) & support("GC_identity", -.05)
  dz <- support("DZ", .10)
  lz <- support("LZ", .10)
  bfdc <- island(b | fdc)
  bp <- island((b | fdc) & score[i, "T_cell"] < .5)$largest
  tp <- tcell & score[i, "B_follicle"] < .5 & score[i, "FDC_network"] < .5
  t2 <- island(tp, 2L)$largest
  t3 <- island(tcell, 3L, tp)$largest
  h <- distance(t2, bp)
  topology <- mean(c(length(bp) >= 2L, length(t2) >= 2L, h >= 1 & h <= 2,
                     distance(t2, which(stroma)) <= 1))
  frac <- c(ILC3 = mean(ilc), CP_core = mean(cp), B = mean(b), B_weak = mean(weak),
            FDC = mean(fdc), T = mean(tcell), Tzone = mean(stroma), HEV = mean(hev),
            GC = mean(gc), DZ = mean(dz), LZ = mean(lz))
  feat <- c(frac, BT_zonation = topology, Multi_BFDC = min(1, bfdc$n / 2))
  stopifnot(identical(names(feat), colnames(FOCUS_PROTOTYPES)))
  gc_values <- score[i, "GC_identity"]
  q90 <- unname(quantile(gc_values, .90))
  gc_support <- (quantile(gc_values, .75) >= .15 && any(gc)) ||
    (any(relaxed) && ((q90 >= .35 && sum(relaxed) >= 2) || max(gc_values) >= .75))
  n_programs <- sum(vapply(list(ilc, weak, fdc, tcell, stroma, hev), any, logical(1)))
  mature <- any(b) && any(fdc) && bfdc$n >= 1L
  early <- (any(cp) && !any(weak | fdc | tcell)) || (any(ilc) && any(weak) && !any(fdc))
  margin <- NA_real_
  if (mature) {
    # Mature SILTs and organized colonic patches have a common reporting class.
    call <- "Mature lymphoid follicles"
  } else if (early) {
    call <- "Immature ILF"
  } else {
    allowed <- if (any(fdc) && any(weak)) c("Developing SILT", "SILT") else
      c("Cryptopatch", "Developing SILT")
    distances <- apply(FOCUS_PROTOTYPES[allowed, ], 1, function(proto)
      weighted.mean((feat - proto)^2, FOCUS_FEATURE_WEIGHTS))
    margin <- diff(range(distances)) / max(max(distances), .Machine$double.eps)
    call <- if (margin < .25) "Unassigned" else if (allowed[which.min(distances)] == "SILT")
      "Mature lymphoid follicles" else "Immature ILF"
  }
  if (n_programs < 2L) call <- "Unassigned"
  features <- c(frac, T_island = length(t3) / length(i),
                T_predominant = sum(tp[t3]) / length(i), Multi_BFDC = min(1, bfdc$n/2),
                BT_topology = topology, GC_q90 = q90, GC_max = max(gc_values))
  data.frame(focus_id = id, t(features), refit_class = call, refit_gc = gc_support,
             n_programs, margin, check.names = FALSE)
}
evidence <- do.call(rbind, lapply(f$focus_id, focus_evidence))
evidence$same_class <- evidence$refit_class == f$base_class
evidence$same_gc <- evidence$refit_gc == f$gc_support
write_result(evidence, "focus_evidence.csv")
if (!all(evidence$same_class & evidence$same_gc))
  warning("Check refit versus archived calls in focus_evidence.csv.")
stopifnot(all(rowsum(matrix(Matrix::colSums(counts), ncol = 1L), sp$focus_id) >= 1000L))
saveRDS(list(counts = counts, scores = smooth, pcs = pcs,
             features = as.matrix(evidence[, 2:18]), foci = f, spots = sp),
        file.path(out, "focus_profiles.rds"))

# Original C022 native igraph fit. Numerical IDs may permute between builds.
fc <- getS3method("FindClusters", "default", envir = asNamespace("Seurat"))
if (all(c("leiden_method", "leiden_objective_function") %in% names(formals(fc))) &&
    "igraph" %in% eval(formals(fc)$leiden_method, envir = baseenv())) {
  set.seed(2026)
  snn <- FindNeighbors(pcs[, 1:2], k.param = 20, nn.method = "rann", nn.eps = 0,
                       prune.SNN = 1 / 15, compute.SNN = TRUE, verbose = FALSE)$snn
  if (!inherits(snn, "Graph")) snn <- SeuratObject::as.Graph(snn)
  fit <- FindClusters(snn, algorithm = 4, resolution = .8, n.start = 20L, n.iter = 10,
                      random.seed = 2026, group.singletons = TRUE, leiden_method = "igraph",
                      leiden_objective_function = "modularity", verbose = FALSE)
  labels <- fit[sp$spot_id, 1]
  stopifnot(!anyNA(labels))
  write_result(data.frame(spot_id = sp$spot_id, cluster = sp$cluster, refit = labels),
               "leiden_comparison.csv")
  tab <- table(labels, sp$cluster)
  if (any(rowSums(tab > 0) != 1L) || any(colSums(tab > 0) != 1L))
    warning("Leiden refit differs from the reviewed partition. Check leiden_comparison.csv.")
} else {
  warning("For the optional native Leiden refit, use Seurat 5.4.0. Retained reviewed assignments.")
}
