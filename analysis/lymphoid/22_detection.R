# Figure 7H. Start from per-gene, per-mouse spatial p-values.
archived <- "--archived" %in% commandArgs(TRUE)
out <- if (archived) "results/lymphoid/replay" else "results/lymphoid/rings"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
input <- if (archived) "data/lymphoid" else out
tests <- readRDS(file.path(input,"ring_tests.rds"))
roster <- read.delim("metadata/visium.tsv")
exclude <- readLines("metadata/ring_exclusions.txt")
methods <- c("SPARK_X","Moran_I","Ripley_Kmark")
stopifnot(length(exclude)==88, setequal(tests$method,methods),
          setequal(tests$sample_id,roster$sample_id),
          all(tests$genotype == roster$genotype[match(tests$sample_id,roster$sample_id)]),
          all(is.na(tests$p_spatial) | (tests$p_spatial>=0 & tests$p_spatial<=1)))
compare <- function(method) {
  z <- tests[tests$method==method,]
  genes <- unique(z$gene)
  i <- match(z$gene, genes)
  j <- match(z$sample_id, roster$sample_id)
  stopifnot(!anyNA(i), !anyDuplicated(i+length(genes)*(j-1L)))
  det <- matrix(NA,nrow=length(genes),ncol=nrow(roster),dimnames=list(genes,roster$sample_id))
  # Include classifiers in BH, remove them only for the across-genotype comparison.
  for (k in seq_len(ncol(det))) {
    use <- j==k & is.finite(z$p_spatial)
    det[i[use],k] <- p.adjust(z$p_spatial[use],"BH") < .05
  }
  det <- det[!genes %in% exclude,,drop=FALSE]
  wt <- det[,roster$genotype=="WT",drop=FALSE]
  ko <- det[,roster$genotype=="KO",drop=FALSE]
  g <- data.frame(gene=rownames(det),method=method,n_WT=rowSums(!is.na(wt)),
                  k_WT=rowSums(wt,na.rm=TRUE),n_KO=rowSums(!is.na(ko)),
                  k_KO=rowSums(ko,na.rm=TRUE))
  g <- subset(g,n_WT>=3 & n_KO>=3)
  if (!nrow(g)) stop("No eligible genes for ",method)
  # A small number of distinct 2 x 2 tables occur repeatedly across genes.
  key <- with(g,paste(n_WT,k_WT,n_KO,k_KO))
  first <- which(!duplicated(key))
  p <- vapply(first,function(i) {
    tab <- with(g[i,], matrix(c(k_WT,n_WT-k_WT,k_KO,n_KO-k_KO),2))
    if (any(colSums(tab)==0)) 1 else fisher.test(tab,alternative="two.sided",conf.int=FALSE)$p.value
  },numeric(1))
  g$p_fisher <- p[match(key,key[first])]
  g$delta_detection <- with(g,k_KO/n_KO - k_WT/n_WT)
  g
}
g <- do.call(rbind,lapply(methods,compare))
write.csv(g,file.path(out,"tested_genes.csv"),row.names=FALSE)
hit <- subset(g,p_fisher < .05)
sets <- lapply(methods,function(m) hit$gene[hit$method==m])
genes <- sort(unique(hit$gene))
overlap <- data.frame(gene=genes)
for (j in 1:3) overlap[[methods[j]]] <- genes %in% sets[[j]]
overlap$n_methods <- rowSums(overlap[methods])
write.csv(overlap,file.path(out,"Fig7H_overlap.csv"),row.names=FALSE)
write.csv(subset(g,gene=="S100a9"),file.path(out,"S100a9.csv"),row.names=FALSE)
print(table(g$method,g$p_fisher<.05))
print(table(overlap$n_methods))
if (!all(table(g$method)==10789) || !all(lengths(sets)==c(94,153,94)) ||
    sum(overlap$n_methods>=2)!=47)
  warning("Detection counts differ from Figure 7H. Inspect the inputs and test versions.")
pdf(file.path(out,"Fig7H.pdf"),width=6,height=5)
par(mar=rep(0,4))
plot.new()
plot.window(xlim=c(-2,2),ylim=c(-1.82,1.8),asp=1)
cx <- c(-.63,.63,0)
cy <- c(.42,.42,-.61)
cols <- c("#55A8AA","#DB805C","#8060A6")
for (i in 1:3) symbols(cx[i],cy[i],circles=1,inches=FALSE,add=TRUE,
                        bg=adjustcolor(cols[i],alpha.f=.30),fg=cols[i])
text(c(-.98,.98,0),c(1.57,1.57,-1.73),
     paste0(c("SPARK-X","Moran's I","Ripley's K")," (",lengths(sets),")"),font=2)
patterns <- as.matrix(overlap[methods]) %*% c(1,2,4)
text(c(-1,1,0,0,-.52,.52,0),c(.56,.56,.8,-1,-.23,-.23,.08),tabulate(patterns,7),cex=1.2)
dev.off()
