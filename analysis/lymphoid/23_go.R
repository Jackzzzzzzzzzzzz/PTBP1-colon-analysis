# Figure 7I. Use the eligible universe for each test.
archived <- "--archived" %in% commandArgs(TRUE)
out <- if (archived) "results/lymphoid/replay" else "results/lymphoid/rings"
g <- read.csv(file.path(out,"tested_genes.csv"))
methods <- c("SPARK_X","Moran_I","Ripley_Kmark")
spa_gene_map <- function(genes) {
  genes <- unique(as.character(genes)); db <- getExportedValue("org.Mm.eg.db", "org.Mm.eg.db")
  sym_keys <- AnnotationDbi::keys(db, keytype = "SYMBOL")
  mapping <- data.frame(gene = genes, SYMBOL = NA_character_, mapping_status = "unmapped", mapping_source = NA_character_, stringsAsFactors = FALSE)
  direct <- genes %in% sym_keys; mapping$SYMBOL[direct] <- genes[direct]; mapping$mapping_status[direct] <- "mapped"; mapping$mapping_source[direct] <- "SYMBOL"
  for (type in c("ENSEMBL", "ENTREZID", "ALIAS")) {
    missing <- which(is.na(mapping$SYMBOL) & mapping$mapping_status != "ambiguous")
    if (!length(missing)) break
    k <- if (type == "ENSEMBL") sub("\\.[0-9]+$", "", mapping$gene[missing]) else mapping$gene[missing]
    valid <- intersect(k, AnnotationDbi::keys(db, keytype = type)); if (!length(valid)) next
    tab <- suppressMessages(AnnotationDbi::select(db, keys = valid, keytype = type, columns = "SYMBOL"))
    groups <- split(tab$SYMBOL, tab[[type]])
    for (j in seq_along(missing)) {
      hit <- unique(stats::na.omit(groups[[k[j]]])); idx <- missing[j]
      if (length(hit) == 1L) { mapping$SYMBOL[idx] <- hit; mapping$mapping_status[idx] <- "mapped"; mapping$mapping_source[idx] <- type }
      else if (length(hit) > 1L) { mapping$mapping_status[idx] <- "ambiguous"; mapping$mapping_source[idx] <- type }
    }
  }
  mapping
}
spa_enrich <- function(hits, universe, reference, cfg) {
  annotated <- unique(reference$gene); universe <- intersect(unique(universe), annotated); hits <- intersect(unique(hits), universe)
  if (length(hits) < spa_or(cfg$pathway_min_genes, 3L)) return(list(results = data.frame(), status = "too_few_mapped_hits", hits = hits, universe = universe))
  terms <- split(reference$gene, reference$term); terms <- lapply(terms, function(x) intersect(unique(x), universe))
  sizes <- lengths(terms); terms <- terms[sizes >= spa_or(cfg$pathway_min_size, 10L) & sizes <= spa_or(cfg$pathway_max_size, 500L)]
  if (!length(terms)) return(list(results = data.frame(), status = "no_terms_within_size_limits", hits = hits, universe = universe))
  N <- length(universe); n <- length(hits)
  result <- do.call(rbind,lapply(names(terms), function(term) {
    bg <- terms[[term]]; hg <- intersect(hits, bg); M <- length(bg); k <- length(hg)
    data.frame(term = term, description = reference$description[match(term, reference$term)], overlap_genes = paste(sort(hg), collapse = ";"), overlap_count = k, pathway_background_count = M, selected_gene_count = n, universe_count = N, fold_enrichment = if (M > 0) (k / n) / (M / N) else NA_real_, p_value = stats::phyper(k - 1, M, N - M, n, lower.tail = FALSE), stringsAsFactors = FALSE)
  }))
  result$q_BH <- stats::p.adjust(result$p_value, "BH")
  result <- result[order(result$q_BH, result$p_value, -result$overlap_count), , drop = FALSE]
  list(results = result, status = "completed", hits = hits, universe = universe)
}
spa_or <- function(x,default) if(is.null(x)) default else x
go_counts <- function(z) {
  db <- org.Mm.eg.db::org.Mm.eg.db
  map <- spa_gene_map(z$gene)
  a <- suppressMessages(AnnotationDbi::select(db,keys=unique(na.omit(map$SYMBOL)),
          keytype="SYMBOL",columns=c("GOALL","ONTOLOGYALL")))
  a <- unique(subset(a,!is.na(GOALL) & ONTOLOGYALL=="BP",select=c(SYMBOL,GOALL)))
  terms <- suppressMessages(AnnotationDbi::select(GO.db::GO.db,keys=unique(a$GOALL),keytype="GOID",columns="TERM"))
  ref <- data.frame(term=a$GOALL,description=terms$TERM[match(a$GOALL,terms$GOID)],gene=a$SYMBOL)
  res <- spa_enrich(map$SYMBOL[z$p_fisher<.05],map$SYMBOL,ref,list())
  if (res$status!="completed") stop(res$status)
  data.frame(selection=z$method[1],res$results)
}
if (archived) {
  go <- read.csv("data/lymphoid/ring_go.csv")
  if (!all(as.integer(table(factor(g$method[g$p_fisher<.05],levels=methods)))==c(94,153,94)))
    stop("Archived GO margins require the original three method lists")
  go$p_value <- with(go,phyper(overlap_count-1, pathway_background_count,
         universe_count-pathway_background_count, selected_gene_count, lower.tail=FALSE))
  go$q_BH <- ave(go$p_value,go$selection,FUN=function(x) p.adjust(x,"BH"))
} else {
  go <- do.call(rbind,lapply(methods,function(m) go_counts(g[g$method==m,])))
}
go$gene_ratio <- go$overlap_count/go$selected_gene_count
write.csv(go,file.path(out,"GO_BP.csv"),row.names=FALSE)
display <- c("GO:0009617","GO:0042742","GO:0042832","GO:0001562","GO:0002443","GO:0006959")
panel <- subset(go,term %in% display)
pal <- colorRampPalette(c("#477AB6","#F7ECCE","#C03B31"))(101)
pdf(file.path(out,"Fig7I.pdf"),width=8,height=4.6)
par(mar=c(5,14,2,6))
plot.new()
plot.window(xlim=c(.5,3.5),ylim=c(.4,6.6))
axis(1,1:3,c("SPARK-X","Moran's I","Ripley's K"),tick=FALSE)
axis(2,6:1,panel$description[match(display,panel$term)],las=1,tick=FALSE,cex.axis=.87)
abline(h=1:6,v=1:3,col="grey93")
symbols(match(panel$selection,methods),7-match(panel$term,display),
        circles=sqrt(panel$gene_ratio),inches=.21,add=TRUE,fg="#414A58",
        bg=ifelse(panel$q_BH>=.05,"white",pal[1+round(pmin(-log10(panel$q_BH),3.5)*100/3.5)]))
legend(3.53,6.5,legend=c("q >= .05","0","1","2","3+"),title="-log10(q)",
       pch=21,pt.bg=c("white",pal[c(1,30,58,90)]),xpd=NA,bty="n",cex=.8)
mtext("Area represents the fraction of selected genes in the term",side=1,line=3,cex=.8)
dev.off()
