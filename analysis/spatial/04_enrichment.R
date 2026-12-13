# S10. Rank all detection-eligible genes before selecting pathways to display.
source("analysis/spatial/common.R")
suppressPackageStartupMessages(library(org.Mm.eg.db))
# Display selections in ST_Epithelium_GSEA.R. Never used to restrict testing.
selected_go_terms <- list(

  "Proximal Crypt Base" = c(
    "mitotic cell cycle phase transition",
    "response to cholesterol",
    "positive regulation of epithelial cell migration",
    "stem cell proliferation",
    "regulation of lipid transport",
    "regulation of response to oxidative stress",
    "antimicrobial humoral immune response mediated by antimicrobial peptide",
    "cell-cell junction organization",
    "intestinal epithelial cell development",
    "stress-activated MAPK cascade"
  ),

  "Proximal Crypt Top" = c(
    "morphogenesis of an epithelium",
    "epithelial to mesenchymal transition",
    "RNA splicing",
    "response to metal ion",
    "apoptotic cell clearance",
    "activation of innate immune response",
    "tyrosine phosphorylation of STAT protein",
    "fatty acid beta-oxidation",
    "antimicrobial humoral immune response mediated by antimicrobial peptide",
    "antigen processing and presentation"
  ),

  "Middle Crypt Base" = c(
    "antimicrobial humoral immune response mediated by antimicrobial peptide",
    "regulation of oxidative phosphorylation",
    "digestion",
    "intestinal epithelial cell development",
    "regulation of p38MAPK cascade",
    "apoptotic cell clearance",
    "DNA replication",
    "mitotic cell cycle phase transition",
    "DNA repair",
    "mesenchymal cell proliferation"
  ),

  "Middle Crypt Top" = c(
    "RNA splicing",
    "translation",
    "DNA repair",
    "apoptotic cell clearance",
    "fatty acid biosynthetic process",
    "interferon-mediated signaling pathway",
    "antimicrobial humoral immune response mediated by antimicrobial peptide",
    "defense response to bacterium",
    "antiviral innate immune response",
    "digestion"
  ),

  "Distal Crypt Base" = c(
    "mitotic cell cycle",
    "DNA repair",
    "regulation of cell population proliferation",
    "DNA replication",
    "RNA splicing",
    "antimicrobial humoral immune response mediated by antimicrobial peptide",
    "bile acid metabolic process",
    "ATP biosynthetic process",
    "digestive tract development",
    "intestinal epithelial cell differentiation"
  ),

  "Distal Crypt Top" = c(
    "RNA splicing",
    "mitotic cell cycle",
    "translation",
    "DNA repair",
    "DNA replication",
    "bile acid metabolic process",
    "primary alcohol metabolic process",
    "inorganic anion transport",
    "ATP biosynthetic process",
    "fatty acid metabolic process"
  )
)

local_gmt <- file.path(indir, "hallmark_mouse.gmt")
if (file.exists(local_gmt)) {
  hall <- clusterProfiler::read.gmt(local_gmt)
} else {
  if ("collection" %in% names(formals(msigdbr::msigdbr))) {
    hall <- msigdbr::msigdbr(species = "Mus musculus", collection = "H")
  } else {
    hall <- msigdbr::msigdbr(species = "Mus musculus", category = "H")
  }
  hall <- unique(hall[, c("gs_name", "gene_symbol")])
}
save_table(hall, "Hallmark_gene_sets.csv")
for (label in c("IEC", names(domain_colors))) {
  slug <- gsub(" ", "_", label)
  de <- read.csv(output(paste0("tested_", slug, ".csv")))
  de <- de[is.finite(de$avg_log2FC), ]
  rank <- sort(setNames(de$avg_log2FC, de$gene), decreasing = TRUE)
  if (label == "IEC") {
    ids <- AnnotationDbi::mapIds(org.Mm.eg.db, keys = de$gene, keytype = "SYMBOL",
                                 column = "ENTREZID", multiVals = "first")
    mapped <- data.frame(ENTREZID = unname(ids[de$gene]), avg_log2FC = de$avg_log2FC)
  } else {
    ids <- clusterProfiler::bitr(de$gene, fromType = "SYMBOL", toType = "ENTREZID",
                                 OrgDb = org.Mm.eg.db)
    mapped <- merge(de, ids, by.x = "gene", by.y = "SYMBOL")
  }
  mapped <- mapped[!is.na(mapped$ENTREZID), ]
  mapped <- mapped[order(-abs(mapped$avg_log2FC)), ]
  mapped <- mapped[!duplicated(mapped$ENTREZID), ]
  entrez <- sort(setNames(mapped$avg_log2FC, mapped$ENTREZID), decreasing = TRUE)
  set.seed(2025)
  go <- clusterProfiler::gseGO(geneList = entrez, OrgDb = org.Mm.eg.db,
                               ont = "BP", keyType = "ENTREZID", minGSSize = 10,
                               maxGSSize = 500, pvalueCutoff = 1, pAdjustMethod = "BH",
                               eps = if (label == "IEC") 0 else 1e-10, verbose = FALSE)
  z <- as.data.frame(go)
  save_table(z, paste0("GO_", slug, ".csv"))
  if (label == "IEC") next
  hm <- clusterProfiler::GSEA(rank, TERM2GENE = hall, minGSSize = 10, maxGSSize = 500,
                             pvalueCutoff = 1, pAdjustMethod = "BH", verbose = FALSE)
  save_table(as.data.frame(hm), paste0("Hallmark_", slug, ".csv"))
  select <- selected_go_terms[[label]]
  z <- z[tolower(z$Description) %in% tolower(select), ]
  if (nrow(z) < length(select)) warning("Some selected GO terms unavailable for ", label)
  if (!nrow(z)) next
  z$Count <- lengths(strsplit(z$core_enrichment, "/", fixed = TRUE))
  z$GeneRatio <- z$Count / z$setSize
  z$direction <- ifelse(z$NES > 0, "activated", "suppressed")
  save_table(z, paste0("selected_GO_", slug, ".csv"))
  p <- ggplot(z, aes(GeneRatio, reorder(Description, GeneRatio), size = Count,
                     color = p.adjust)) +
    geom_point() + facet_grid(. ~ direction) + scale_color_gradient(low = "#BB3224", high = "#31529B") +
    scale_y_discrete(labels = scales::label_wrap(38)) + theme_bw(base_size = 11) +
    labs(title = paste(label, "GO biological processes, KO vs WT"),
         x = "Leading-edge fraction", y = NULL, color = "BH adjusted p")
  prefix <- if (label == "Distal Crypt Base") "Fig5J_" else "FigS10_"
  save_plot(p, paste0(prefix, slug), 10, 6.5)
}
writeLines(capture.output(sessionInfo()), output("gsea_session.txt"))
