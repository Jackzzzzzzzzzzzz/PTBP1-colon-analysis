# S10. All epithelial spots before the six-domain restriction.
source("analysis/scrna_seq/20_junction_functions.R")
dir.create(st_out, recursive = TRUE, showWarnings = FALSE)
ep <- readRDS("results/spatial/epithelium_all.rds")
md <- data.frame(cell.id = colnames(ep), sampleID = as.character(ep$sample_id),
                 genotype = as.character(ep$genotype))
samples <- read.delim("metadata/visium.tsv")
stopifnot(setequal(md$sampleID, samples$sample_id),
          all(md$genotype == samples$genotype[match(md$sampleID, samples$sample_id)]))
xy <- Embeddings(ep, "umap")[md$cell.id, 1:2, drop = FALSE]
rm(ep)
m <- make_marvel(md, xy, spatial = TRUE)
write.csv(md, file.path(st_out, "spot_order.csv"), row.names = FALSE)
m$gtf <- NULL
d <- compare_sj(m, md$cell.id[md$genotype == "WT"], md$cell.id[md$genotype == "KO"],
                "Epithelium", spatial = TRUE)
rm(m)
result <- save_sj(list(d), st_out, c(Epithelium = 77L))
if (result$summary$Up != 0L) warning("All reported spatial DSJs were lower in KO")
reference <- read.delim("metadata/spatial_dsj_reference.tsv")
reference$comparison <- "Epithelium"
audit_sj(d[d$dsj, ], reference, st_out)
