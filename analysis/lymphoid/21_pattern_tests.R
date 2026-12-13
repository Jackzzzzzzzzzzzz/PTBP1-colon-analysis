# S16. Keep the full gene family, including classifier genes, until BH correction.
suppressPackageStartupMessages(library(Matrix))
source("analysis/lymphoid/ring_methods.R")
out <- "results/lymphoid/rings"
input <- readRDS(file.path(out,"domain.rds"))
roster <- read.delim("metadata/visium.tsv")
cfg <- list(seed=20260928L, min_spots=20L, min_edges=10L, neighbor_multiplier=1.25,
            min_detected_spots=3L, min_total_counts=10L, moran_engine="analytic",
            moran_alternative="greater", sparkx_adjust_library_size=TRUE, spark_cores=1L,
            ripley_radii=seq(0,3.1,by=.1), ripley_permutations=9999L,
            ripley_alternative="two.sided", gene_chunk_size=128L,
            cores=as.integer(Sys.getenv("PTBP1_CORES", "1")), fdr_cutoff=.05)
stopifnot(is.finite(cfg$cores), cfg$cores >= 1)
run_mouse <- function(id) {
  message("Testing ",id)
  co <- subset(input$coordinates,sample_id==id)
  ct <- input$counts[,co$cell,drop=FALSE]
  stopifnot(identical(colnames(ct),co$cell), length(unique(co$image))==1)
  lib <- Matrix::colSums(ct)
  stopifnot(all(lib > 0))
  ct <- ct[!grepl("^mt-",rownames(ct),ignore.case=TRUE),,drop=FALSE]
  ex <- ct %*% Matrix::Diagonal(x=1e4/as.numeric(lib))
  dimnames(ex) <- dimnames(ct)
  ex@x <- log1p(ex@x)
  xy <- co[c("x","y")]
  cfg$job_key <- id
  total_ok <- Matrix::rowSums(ct) >= cfg$min_total_counts
  km <- spa_ripley_image(ex[total_ok,,drop=FALSE],xy,cfg,co$image[1],"all_ls_surrounding",out)
  write.csv(km$validation,file.path(out,paste0(id,"_validation.csv")),row.names=FALSE)
  methods <- list(Moran_I=spa_moran_image(ex,ct,xy,cfg),
                  SPARK_X=spa_spark_image(ct,xy,lib,cfg), Ripley_Kmark=km$results)
  do.call(rbind,lapply(names(methods),function(method) {
    x <- methods[[method]]
    errors <- grepl("test_error|nonfinite_p|model_not_tested",x$status)
    if (any(errors)) stop(id," ",method," ",x$status[which(errors)[1]])
    if (!any(is.finite(x$p_spatial))) stop("No testable genes for ",id," ",method)
    data.frame(method=method,gene=rownames(ct),sample_id=id,
               genotype=roster$genotype[match(id,roster$sample_id)],
               p_spatial=x$p_spatial[match(rownames(ct),x$gene)])
  }))
}
tests <- do.call(rbind,lapply(roster$sample_id,run_mouse))
saveRDS(tests,file.path(out,"ring_tests.rds"))
