# S10. Refit SCT on all epithelial spots before resolving the six domains.
source("analysis/spatial/common.R")
whole <- readRDS(output("tissue.rds"))
md <- whole[[]]
ids <- rownames(md)[md$ST_Main_Tissue == "Epithelium"]
if (length(ids) != 18505) warning("The original whole-tissue annotation had 18,505 epithelial spots.")
# Avoid carrying over the whole-tissue SCT model, graphs and dimensional reductions.
ep <- CreateSeuratObject(SeuratObject::LayerData(whole, assay = "Spatial", layer = "counts")[, ids],
                         assay = "Spatial", meta.data = md[ids, ], project = "IEC")
rm(whole)
ep$orig.ident <- ep$genotype
ep$tissue_cluster <- ep$seurat_clusters
ep <- cluster_spots(ep, .6)
markers <- FindAllMarkers(ep, assay = "SCT", only.pos = TRUE, min.pct = .25,
                          logfc.threshold = .5, verbose = FALSE)
save_table(markers, "domains_markers.csv")
save_table(data.frame(spot_id = ids, cluster = ep$seurat_clusters), "domains_clusters.csv")
# Original clusters 8 and 10 are mixed boundary spots. They remain available
# for pooled expression, splice-junction analysis and reference mapping.
domain <- c("Proximal Crypt Top", "Middle Crypt Top", "Distal Crypt Top",
            "Middle Crypt Base", "Distal Crypt Base", "Proximal Crypt Base",
            "Distal Crypt Base", NA, "Distal Crypt Base", NA)
read_domain_labels <- function(folder, spots, allowed) {
  tsv <- file.path(folder, "domains_by_spot.tsv")
  rds <- file.path(folder, "ST_Epithelium_annotated.rds")
  field <- "Spatial_Epithelium_Cluster"
  if (file.exists(tsv)) {
    ref <- read.delim(tsv, na.strings = c("", "NA"), check.names = FALSE)
    if (!"spot_id" %in% names(ref)) stop("Missing spot_id in ", tsv)
    if (!field %in% names(ref) && "domain" %in% names(ref)) field <- "domain"
    key <- ref$spot_id
    origin <- basename(tsv)
  } else if (file.exists(rds)) {
    original <- readRDS(rds)
    if (!inherits(original, "Seurat")) stop("Expected a Seurat object in ", rds)
    ref <- original[[]]
    key <- rownames(ref)
    if (!identical(key, colnames(original))) stop("Inconsistent Seurat spot IDs in ", rds)
    origin <- basename(rds)
  } else return(NULL)
  if (!field %in% names(ref)) stop("Missing ", field, " in ", origin)
  if (anyNA(key) || anyDuplicated(key) || !all(key %in% spots))
    stop(origin, " requires unique full spot IDs matching the epithelial subset.")
  mouse <- sub("_[^_]+$", "", key)
  if ("sample_id" %in% names(ref) && !identical(as.character(ref$sample_id), mouse))
    stop("Sample IDs disagree with spot prefixes in ", origin)
  lab <- as.character(ref[[field]])
  if (!setequal(unique(lab[!is.na(lab)]), allowed))
    stop("Expected exactly the six original domain names in ", origin)
  # The annotated object omits excluded boundary spots. Never assign those
  # spots using refit cluster numbers or the order of the supplied rows.
  label <- lab[match(spots, key)]
  if (!setequal(mouse[!is.na(lab)], sub("_[^_]+$", "", spots)))
    stop("The annotation must cover every retained mouse in ", origin)
  message(origin, " matched ", sum(!is.na(label)), " spots. Excluded ", sum(is.na(label)), ".")
  list(label = label, source = origin)
}
reviewed <- read_domain_labels(indir, colnames(ep), names(domain_colors))
if (is.null(reviewed)) {
  reviewed <- list(label = map_clusters(ep$seurat_clusters, domain, "domains"),
                   source = "refit cluster map")
}
ep$Spatial_Epithelium_Cluster <- factor(reviewed$label, levels = names(domain_colors))
save_table(data.frame(spot_id = colnames(ep), domain = reviewed$label, source = reviewed$source),
           "domain_assignments.csv")
ep$Crypt_Region <- sub(" Crypt .*", "", ep$Spatial_Epithelium_Cluster)
ep$Crypt_Position <- sub(".* Crypt ", "", ep$Spatial_Epithelium_Cluster)
if (!all(table(ep$Spatial_Epithelium_Cluster) > 0)) stop("One or more epithelial domains are absent.")
saveRDS(ep, output("epithelium_all.rds"), compress = FALSE)
ep <- subset(ep, cells = colnames(ep)[!is.na(ep$Spatial_Epithelium_Cluster)])
saveRDS(ep, output("epithelium.rds"), compress = FALSE)
save_table(ep[[]], "epithelium.csv")
save_plot(DimPlot(ep, reduction = "umap", group.by = "Spatial_Epithelium_Cluster",
                  cols = domain_colors), "Fig5G_domains")
plot_sections(ep, "Spatial_Epithelium_Cluster", "Fig5I_domains", domain_colors)
composition(ep[[]], "Spatial_Epithelium_Cluster", "Fig5H_domains")

# Assess both axes independently. These diagnostics do not alter the assignment.
panels <- list(proximal = c("Car1", "Hmgcs2", "Mettl7b", "Fabp2"),
               distal = c("Slc26a3", "B4galt1", "Ly6g", "Prdx6", "Tgm3", "Eno3", "Car4"),
               base = c("Lgr5", "Olfm4", "Ascl2", "Smoc2", "Mki67", "Top2a"))
x <- SeuratObject::LayerData(ep, assay = "SCT", layer = "data")
diag <- sapply(panels, function(g) {
  g <- intersect(g, rownames(x))
  if (!length(g)) stop("No matching genes for a domain marker panel")
  by_domain <- tapply(Matrix::colMeans(x[g, , drop = FALSE]), ep$Spatial_Epithelium_Cluster, mean)
  as.vector(by_domain)
})
rownames(diag) <- levels(ep$Spatial_Epithelium_Cluster)
save_table(data.frame(domain = rownames(diag), diag), "domain_diagnostics.csv")
for (k in names(panels)) {
  aim <- switch(k, proximal = "Proximal", distal = "Distal", base = "Base")
  other <- switch(k, proximal = "Distal", distal = "Proximal", base = "Top")
  if (mean(diag[grepl(aim, rownames(diag)), k]) <= mean(diag[grepl(other, rownames(diag)), k]))
    warning("Inspect the ", k, " marker panel and domains_markers.csv before interpreting the domains.")
}
