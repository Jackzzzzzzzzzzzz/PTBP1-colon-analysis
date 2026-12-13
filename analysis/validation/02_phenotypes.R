#!/usr/bin/env Rscript
# Reconstruct mouse endpoints from the exported measurements in README.md.
# Base R. Each input file can be processed independently.
indir <- "data/validation"
out <- "results/validation/phenotypes"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
groups <- c("WT", "KO")
pal <- c("#127C94", "#CF5143")
regions <- c("proximal", "distal")
set.seed(174)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
open_plot <- function(name) {
  pdf(file.path(out, paste0(name, ".pdf")), width = 4, height = 4, useDingbats = FALSE)
  par(mar = c(4, 4.6, 3, 1), las = 1, bty = "l", cex.main = 1)
}
specs <- list(
  growth = c("week", "weight_g"),
  colon = c("length_cm", "weight_g"),
  crypt_length = c("region", "crypt_id", "length_um"),
  crypt_width = c("crypt_id", "width_um"),
  density = c("field_id", "crypts_per_mm"),
  goblet = c("crypt_id", "goblet_cells"),
  ptbp1 = c("field_id", "nucleus_id", "intensity"),
  qpcr = c("Reg3b", "Reg3g", "Rpl7a", "Actb", "Tbp"),
  reg3b = c("region", "crypt_id", "signal", "dapi_area"),
  reg3g = c("crypt_id", "signal", "dapi_area"),
  stat3 = c("pstat3", "actin_p", "stat3", "actin_total"),
  ki67 = c("crypt_id", "positive", "total")
)
read_assay <- function(name) {
  cols <- c("mouse_id", "genotype", specs[[name]])
  x <- read.csv(file.path(indir, paste0(name, ".csv")), colClasses = "character",
                strip.white = TRUE, check.names = FALSE)
  if (!all(cols %in% names(x)) || anyDuplicated(names(x)) || !nrow(x))
    stop(name, " requires columns ", paste(cols, collapse = ", "))
  x <- x[cols]
  if (anyNA(x) || any(x == "") || !all(x$genotype %in% groups))
    stop(name, " has missing values or unexpected genotypes")
  if (anyDuplicated(unique(x[c("mouse_id","genotype")])$mouse_id))
    stop(name, " has inconsistent genotypes for the same mouse")
  keys <- grep("_id$|^region$|^week$", cols, value = TRUE)
  if (anyDuplicated(x[keys])) stop(name, " contains duplicate measurement IDs")
  if ("region" %in% cols && !all(x$region %in% regions)) stop(name, " has unexpected regions")
  for (k in setdiff(cols, c(keys, "genotype"))) {
    x[[k]] <- as.numeric(x[[k]])
    if (any(!is.finite(x[[k]]) | x[[k]] < 0)) stop(name, " has invalid ", k)
  }
  x$genotype <- factor(x$genotype, levels = groups)
  x
}
check_n <- function(x, n, name) {
  if (any(table(unique(x[c("mouse_id","genotype")])$genotype) != n))
    stop(name, " requires WT/KO mouse counts ", paste(n, collapse = "/"), ". Check cohort IDs.")
}
compare <- function(x, values, name, label, n, rank_test = FALSE) {
  check_n(x, n, name)
  if (any(!is.finite(values))) stop(name, " has a non-finite value. Check denominators.")
  m <- aggregate(list(value = values), x[c("mouse_id", "genotype")], mean)
  m$n_measurements <- as.integer(table(x$mouse_id)[m$mouse_id])
  v <- split(m$value, m$genotype)
  mu <- vapply(v, mean, 0)
  s <- vapply(v, sd, 0)
  if (rank_test) {
    exact <- !anyDuplicated(m$value)
    if (!exact && nrow(m) <= 18) {
      # The STAT3 ratios include two tied zeros. Permute ranks conditional on ties.
      scores <- rank(c(v$KO, v$WT))
      k <- length(v$KO)
      observed <- sum(scores[seq_len(k)])
      center <- k * mean(scores)
      sums <- combn(scores, k, FUN = sum)
      test <- list(statistic = observed - k * (k + 1) / 2,
                   p.value = mean(abs(sums - center) >= abs(observed - center)))
      method <- "Mann-Whitney U (exact, tied ranks)"
    } else {
      test <- wilcox.test(v$KO, v$WT, exact = exact, alternative = "two.sided")
      method <- if (exact) "Mann-Whitney U (exact)" else "Mann-Whitney U (normal, continuity corrected)"
    }
  } else {
    test <- t.test(v$KO, v$WT, var.equal = FALSE)
    method <- "Welch t"
  }
  if (!is.finite(test$p.value)) stop(name, " has an undefined test")
  save_table(m, paste0(name, "_mice"))
  save_table(data.frame(method, n_WT = length(v$WT), n_KO = length(v$KO), mean_WT = mu[1], mean_KO = mu[2],
                        sd_WT = s[1], sd_KO = s[2], KO_minus_WT = diff(mu),
                        statistic = test$statistic, p_two_sided = test$p.value), paste0(name, "_test"))
  open_plot(name)
  on.exit(dev.off())
  plot(1:2, mu, type = "n", xlim = c(.5, 2.5), ylim = range(0, m$value, mu+s, mu-s),
       xaxt = "n", xlab = "", ylab = label, main = gsub("_", " ", name))
  axis(1, 1:2, groups, tick = FALSE)
  for (j in 1:2) points(j + runif(n[j], -.18, .18), v[[j]], pch = 16, col = pal[j])
  segments(1:2, mu-s, 1:2, mu+s)
  for (k in c(-1, 1)) segments((1:2)-.09, mu+k*s, (1:2)+.09, mu+k*s)
  segments((1:2)-.24, mu, (1:2)+.24, mu, lty = 2, lwd = 2)
  mtext(paste("Two-sided p =", format.pval(test$p.value, digits = 3)), cex = .8)
}

# Complete repeated measures allow an analytic REML fit for a random intercept.
# Removing genotype-by-week means gives independent between-mouse and
# within-mouse residual subspaces, each with a single variance eigenvalue.
growth <- function(x) {
  check_n(x, c(23, 26), "1B")
  weeks <- as.character(3:6)
  if (!setequal(weeks, x$week) || any(table(x$mouse_id, x$week) != 1))
    stop("1B requires one record per mouse at each of weeks 3 to 6")
  y <- as.matrix(xtabs(weight_g ~ mouse_id + week, x))
  g <- x$genotype[match(rownames(y), x$mouse_id)]
  mu <- sapply(groups, function(a) colMeans(y[g == a, ]))
  sem <- sapply(groups, function(a) apply(y[g == a, ], 2, sd) / sqrt(sum(g == a)))
  e <- y - t(mu[, as.character(g)])
  k <- ncol(y)
  df_b <- nrow(y) - 2
  df_w <- df_b * (k - 1)
  b <- k * sum(rowMeans(e)^2) / df_b
  w <- sum((e - rowMeans(e))^2) / df_w
  if (b < w) b <- w <- (b + (k-1)*w) / k  # zero random intercept variance
  if (w <= 0) stop("No within-mouse residual variation in growth data")
  delta <- mu[, "KO"] - mu[, "WT"]
  # Type III mixed-model tests with the Greenhouse-Geisser correction.
  z <- crossprod(e - rowMeans(e))
  eps <- sum(diag(z))^2 / ((k-1)*sum(z*z))
  neff <- 1 / sum(1 / as.numeric(table(g)))
  f <- c(4 * neff * var(rowMeans(mu)) / w, k * neff * mean(delta)^2 / b, neff * var(delta) / w)
  df1 <- c(eps*(k-1), 1, eps*(k-1))
  df2 <- df1 * df_b
  save_table(data.frame(term = c("Age", "Genotype", "Age x Genotype"), F = f, df1, df2,
                        p = pf(f, df1, df2, lower.tail = FALSE)), "1B_model")
  # Prism's within-week contrasts use a separate variance and df at each age.
  se <- sqrt(rowSums(sem^2))
  df <- se^4 / rowSums(sweep(sem^4, 2, as.numeric(table(g)) - 1, "/"))
  p <- 2 * pt(-abs(delta/se), df)
  adj <- -expm1(k * log1p(-p))
  save_table(data.frame(week = weeks, n_WT = sum(g == "WT"), n_KO = sum(g == "KO"),
                        WT = mu[,1], KO = mu[,2], SEM_WT = sem[,1],
                        SEM_KO = sem[,2], mouse_variance = (b-w)/k, residual_variance = w,
                        KO_minus_WT = delta, SE = se, df, p_raw = p, p_sidak = adj), "1B_growth")
  open_plot("1B_growth")
  on.exit(dev.off())
  ymax <- max(mu + sem)
  matplot(3:6, mu, type = "o", lty = 1, col = pal, pch = 16, xaxt = "n",
          xlab = "Age (weeks)", ylab = "Body weight (g)", ylim = range(0, 1.12*ymax, mu-sem))
  axis(1, 3:6)
  for (j in 1:2) {
    segments(3:6, mu[,j]-sem[,j], 3:6, mu[,j]+sem[,j], col = pal[j])
    for (k in c(-1,1)) {
      ycap <- mu[,j] + k*sem[,j]
      segments((3:6)-.06, ycap, (3:6)+.06, ycap, col = pal[j])
    }
  }
  stars <- ifelse(adj < .0001, "****", ifelse(adj < .001, "***",
                 ifelse(adj < .01, "**", ifelse(adj < .05, "*", ""))))
  text(3:6, apply(mu+sem, 1, max) + .05*ymax, stars, xpd = TRUE)
  legend("bottomright", groups, col = pal, pch = 16, bty = "n")
}

nuclei <- function(x) {
  check_n(x, c(1,1), "1K")
  v <- split(x$intensity, x$genotype)
  save_table(data.frame(genotype = groups, fields = sapply(split(x$field_id, x$genotype),
                     function(z) length(unique(z))), nuclei = lengths(v), mean = sapply(v, mean),
                     median = sapply(v, median)), "1K_descriptive")
  open_plot("1K_PTBP1")
  on.exit(dev.off())
  boxplot(v, outline = FALSE, ylim = range(x$intensity), ylab = "PTBP1 intensity per nucleus",
          main = "Descriptive only, one mouse per group")
  for (j in 1:2) {
    points(j + runif(length(v[[j]]), -.18, .18), v[[j]], pch = 16,
           cex = .35, col = adjustcolor(pal[j], alpha.f = .35))
    points(j, mean(v[[j]]), pch = 23, bg = "white")
  }
}

run_assay <- function(name) {
  x <- read_assay(name)
  if (name == "growth") growth(x)
  if (name == "colon") {
    compare(x, x$length_cm, "1D_colon_length", "Colon length (cm)", c(23,26))
    compare(x, x$weight_g, "1E_colon_weight", "Colon weight (g)", c(23,26))
  }
  if ("region" %in% names(x)) {
    if (any(table(x$mouse_id, factor(x$region, levels = regions)) == 0))
      stop(name, " requires both regions for each mouse")
    for (r in regions) {
      z <- x[x$region == r, ]
      if (name == "crypt_length")
        compare(z, z$length_um, paste0("1G_", r), "Crypt length (micrometers)", c(10,11))
      if (name == "reg3b") {
        if (any(table(z$mouse_id) != 5)) stop("Expected five REG3B crypts per mouse and region")
        compare(z, z$signal/z$dapi_area, paste0("3E_", r), "REG3B signal / DAPI area", c(6,5), TRUE)
      }
    }
  }
  if (name == "crypt_width") compare(x, x$width_um, "1I_width", "Crypt width (micrometers)", c(5,5))
  if (name == "density") compare(x, x$crypts_per_mm, "1I_density", "Crypts per mm", c(5,5))
  if (name == "goblet") {
    if (any(x$goblet_cells %% 1 != 0)) stop("Supply individual goblet-cell counts per crypt")
    compare(x, x$goblet_cells, "1J_goblet", "Goblet cells per crypt", c(10,10))
  }
  if (name == "ptbp1") nuclei(x)
  if (name == "qpcr") {
    ctrl <- exp(rowMeans(log(as.matrix(x[c("Rpl7a", "Actb", "Tbp")]))))
    compare(x, x$Reg3b/ctrl, "3D_Reg3b", "Reg3b relative abundance", c(26,30), TRUE)
    compare(x, x$Reg3g/ctrl, "S4C_Reg3g", "Reg3g relative abundance", c(26,30), TRUE)
  }
  if (name == "reg3g") {
    if (any(table(x$mouse_id) != 5)) stop("Expected five REG3G crypts per mouse")
    compare(x, x$signal/x$dapi_area, "S4D_REG3G", "REG3G signal / DAPI area", c(4,4), TRUE)
  }
  if (name == "stat3") {
    if (any(x$actin_total == 0)) stop("Invalid total STAT3 loading control")
    ratio <- (x$pstat3/x$actin_p) / (x$stat3/x$actin_total)
    compare(x, ratio, "3I_STAT3", "Normalized pSTAT3 / total STAT3", c(4,4), TRUE)
  }
  if (name == "ki67") {
    if (any(x$positive > x$total | x$positive %% 1 != 0 | x$total %% 1 != 0))
      stop("Check Ki-67 nucleus counts")
    compare(x, 100*x$positive/x$total, "6E_Ki67", "Ki-67 positive epithelial cells (%)", c(3,3))
  }
}
present <- file.exists(file.path(indir, paste0(names(specs), ".csv")))
if (any(!present)) message("Missing assays skipped: ", paste(names(specs)[!present], collapse = ", "))
if (!any(present)) stop("No phenotype inputs found. See analysis/validation/README.md.")
for (a in names(specs)[present]) {
  message("Processing ", a)
  run_assay(a)
}
