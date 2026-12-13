# Run with Rscript environments/packages.R [check|install|list]
# Install into a dedicated R 4.4 library. Never install packages during analysis.
cran <- c("Matrix", "Seurat", "SeuratObject", "R.utils", "RANN", "RImageJROI",
          "Rcpp", "WGCNA", "GET", "data.table", "digest", "dplyr", "emmeans",
          "ggplot2", "ggrepel", "hdf5r", "igraph", "jsonlite", "leidenbase",
          "lme4", "lmerTest", "mclust", "msigdbr", "multcomp", "multcompView",
          "pheatmap", "png", "readxl", "scales", "spatstat.explore",
          "spatstat.geom", "spdep", "statmod", "tidyr", "uwot")
bioc <- c("AnnotationDbi", "GO.db", "SingleCellExperiment", "clusterProfiler",
          "edgeR", "fgsea", "glmGamPoi", "org.Mm.eg.db", "singscore", "speckle")
remote <- c(monocle3 = "cole-trapnell-lab/monocle3",
            SeuratWrappers = "satijalab/seurat-wrappers",
            MARVEL = "wenweixiong/MARVEL@1c6a64bbf97682a236ba9340edfaf9eade98780e",
            SPARK = "xzhoulab/SPARK")
packages <- c(cran, bioc, names(remote))
args <- commandArgs(TRUE)
mode <- if (length(args)) args[1] else "check"
if (!mode %in% c("install", "list", "check")) stop("Choose install, list or check.")
missing_pkgs <- function(x) setdiff(x, rownames(installed.packages()))
if (mode == "install") {
  if (getRversion() < "4.4" || getRversion() >= "4.5")
    stop("Use R 4.4 for the Bioconductor 3.20 installer. See environments/README.md.")
  options(repos = c(CRAN = "https://cloud.r-project.org"))
  bootstrap <- missing_pkgs(c("BiocManager", "remotes"))
  if (length(bootstrap)) install.packages(bootstrap)
  BiocManager::install(version = "3.20", ask = FALSE, update = FALSE)
  options(repos = BiocManager::repositories())
  need <- missing_pkgs(c(cran, bioc))
  if (length(need)) BiocManager::install(need, ask = FALSE, update = FALSE)
  for (pkg in missing_pkgs(names(remote))) {
    remotes::install_github(remote[[pkg]], upgrade = "never", build_vignettes = FALSE)
  }
}
installed <- installed.packages()
v <- installed[match(packages, rownames(installed)), "Version"]
print(data.frame(package = packages, version = unname(v)), row.names = FALSE)
if (mode != "list") {
  absent <- packages[is.na(v)]
  if (length(absent)) stop("Missing packages for the full workflow: ", paste(absent, collapse = ", "))
  if (packageVersion("Seurat") < "5.3.0" || packageVersion("msigdbr") < "10.0.0")
    stop("Expected Seurat >= 5.3.0 and msigdbr >= 10.")
}
