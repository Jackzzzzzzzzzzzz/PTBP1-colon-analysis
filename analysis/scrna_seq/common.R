# Shared definitions for S6-S8. Call scripts from the project root.
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})
set.seed(2025)
options(future.globals.maxSize = 8 * 1024^3)
theme_set(theme_classic(base_size = 12))
input <- function(...) file.path("data", "scrna_seq", ...)
out <- function(...) file.path("results", "scrna_seq", ...)
dir.create(out(), recursive = TRUE, showWarnings = FALSE)
csv <- function(x, name) write.csv(x, out(paste0(name, ".csv")), row.names = FALSE)
panel <- function(name, plot, w = 8, h = 5) {
  ggsave(out(paste0(name, ".pdf")), plot, width = w, height = h, device = "pdf",
         useDingbats = FALSE, bg = "white")
}
samples <- c(paste0("WT", 1:3), paste0("KO", 1:3))
colors_gt <- c(WT = "#20868F", KO = "#D2674F")
# Retain the labels used by the original spatial transfer and junction scripts.
celltypes <- c("Stem", "TACs", "TrC", "Mid-MC", "IC-P MC", "IQ-P MC", "IC-D MC",
               "IQ-D MC", "Krt13+Clu+ D-MC", "Goblet", "EECs")
states <- c("Stem", "TAC", "AP", "Mid-MC", "WT-PMC", "KO-PMC", "WT-DMC",
            "KO-DMC", "Krt13+Clu+ D-MC", "Goblet + SP", "EEC")
expected_states <- c(479, 692, 590, 1061, 589, 635, 480, 423, 136, 813, 57)
expected_genotypes <- c(WT = 2609, KO = 3346)
mature <- c("WT-PMC", "KO-PMC", "Mid-MC", "WT-DMC", "KO-DMC")
lineage <- states[1:9]
