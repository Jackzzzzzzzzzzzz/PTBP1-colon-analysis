# Per-mouse spatial tests adapted from ST_spatial_pattern_comparison.R.
spa_seed <- function(seed, key) {
  z <- utf8ToInt(paste(key, collapse = "|")); h <- as.double(seed)
  for (v in z) h <- (h * 131 + v) %% 2147483646
  as.integer(h + 1)
}
spa_bh <- function(p) { z <- rep(NA_real_, length(p)); k <- is.finite(p); z[k] <- p.adjust(p[k], "BH"); z }
spa_moran_image <- function(log_expression, counts, xy, cfg) {
  genes <- rownames(counts); n <- ncol(counts)
  out <- data.frame(gene = genes, p_spatial = NA_real_, statistic = NA_real_,
    status = "insufficient_graph", n_spots = n, n_detected_spots = 0L,
    mean_expression = NA_real_, n_edges = 0L, warning = "", stringsAsFactors = FALSE)
  if (n < cfg$min_spots) return(out)
  nb <- suppressWarnings(spdep::dnearneigh(as.matrix(xy), d1 = 0, d2 = cfg$neighbor_multiplier))
  keep <- spdep::card(nb) > 0
  if (sum(keep) < cfg$min_spots) return(out)
  if (any(!keep)) {
    xy <- xy[keep, , drop = FALSE]; counts <- counts[, keep, drop = FALSE]
    log_expression <- log_expression[, keep, drop = FALSE]
    nb <- suppressWarnings(spdep::dnearneigh(as.matrix(xy), 0, cfg$neighbor_multiplier))
  }
  n <- ncol(counts); ne <- sum(spdep::card(nb)) / 2
  out$n_spots <- n; out$n_edges <- ne
  if (ne < cfg$min_edges) return(out)
  lw <- spdep::nb2listw(nb, style = "B", zero.policy = FALSE)
  out$n_detected_spots <- as.integer(Matrix::rowSums(counts > 0))
  out$mean_expression <- as.numeric(Matrix::rowMeans(log_expression))
  elig <- out$n_detected_spots >= cfg$min_detected_spots & Matrix::rowSums(counts) >= cfg$min_total_counts
  out$status <- "insufficient_expression"
  for (i in which(elig)) {
    y <- as.numeric(log_expression[i, ])
    if (!is.finite(var(y)) || var(y) <= .Machine$double.eps) { out$status[i] <- "constant_expression"; next }
    set.seed(spa_seed(cfg$seed, c(cfg$job_key, "Moran", genes[i])))
    warn <- character()
    fit <- tryCatch(withCallingHandlers({
      if (cfg$moran_engine == "analytic") spdep::moran.test(y, lw,
        randomisation = TRUE, alternative = cfg$moran_alternative, zero.policy = FALSE)
      else spdep::moran.mc(y, lw, nsim = cfg$moran_permutations,
        alternative = cfg$moran_alternative, zero.policy = FALSE)
    }, warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }), error = identity)
    out$warning[i] <- paste(unique(warn), collapse = "; ")
    if (inherits(fit, "error")) { out$status[i] <- paste0("test_error: ", conditionMessage(fit)); next }
    out$p_spatial[i] <- fit$p.value
    out$statistic[i] <- if (cfg$moran_engine == "analytic") unname(fit$estimate[1]) else unname(fit$statistic)
    if (!is.finite(out$p_spatial[i])) { out$status[i] <- "nonfinite_p"; next }
    # A greater test defines POSITIVE autocorrelation; force nonpositive I to P=1
    # BEFORE BH so a negative value can never become a positive detection.
    if (cfg$moran_alternative == "greater" && out$statistic[i] <= 0) out$p_spatial[i] <- 1
    out$status[i] <- "tested"
  }
  out
}

spa_spark_image <- function(counts, xy, full_library_sizes, cfg) {
  genes <- rownames(counts); n <- ncol(counts)
  out <- data.frame(gene = genes, p_spatial = NA_real_, statistic = NA_real_,
    status = "insufficient_spots", n_spots = n,
    n_detected_spots = as.integer(Matrix::rowSums(counts > 0)), stringsAsFactors = FALSE)
  if (n < cfg$min_spots) return(out)
  total <- Matrix::rowSums(counts)
  eligible <- out$n_detected_spots >= cfg$min_detected_spots & total >= cfg$min_total_counts
  v <- as.numeric(Matrix::rowMeans(counts^2) - Matrix::rowMeans(counts)^2)
  eligible <- eligible & is.finite(v) & v > .Machine$double.eps
  out$status <- "insufficient_expression_or_constant"
  if (sum(eligible) < 1L) return(out)
  ct <- counts[eligible, , drop = FALSE]
  xy <- as.matrix(xy); rownames(xy) <- colnames(ct)
  fit <- tryCatch({
      covariate <- NULL
      if (isTRUE(cfg$sparkx_adjust_library_size) && stats::sd(log1p(full_library_sizes)) > 1e-8)
        covariate <- cbind(Intercept = 1, log_library_size = as.numeric(scale(log1p(full_library_sizes))))
      if (!is.null(covariate)) rownames(covariate) <- colnames(ct)
      z <- SPARK::sparkx(count_in = ct, locus_in = xy, X_in = covariate,
        numCores = cfg$spark_cores, option = "mixture", verbose = FALSE)
      data.frame(gene = rownames(z$res_mtest), p_spatial = z$res_mtest$combinedPval)
  }, error = identity)
  if (inherits(fit, "error")) {
    out$status[eligible] <- paste0("test_error: ", conditionMessage(fit)); return(out)
  }
  if (anyDuplicated(fit$gene) || !all(fit$gene %in% genes)) stop("SPARK returned incompatible gene IDs.")
  k <- match(out$gene, fit$gene); ok <- eligible & !is.na(k)
  out$p_spatial[ok] <- fit$p_spatial[k[ok]]
  valid <- is.finite(out$p_spatial) & out$p_spatial >= 0 & out$p_spatial <= 1
  out$status[eligible] <- "model_not_tested"
  out$status[valid] <- "tested"
  out$p_spatial[!valid] <- NA_real_
  out
}
spa_edges <- function(co, multiplier = 1.25) {
  n <- nrow(co); empty <- data.frame(cell1 = character(), cell2 = character())
  if (n < 2L) return(list(edges = empty, pitch = NA_real_))
  xy <- as.matrix(co[, c("coord_x", "coord_y")])
  if (anyDuplicated(data.frame(xy))) stop("Duplicate spatial coordinates in image ", co$image[[1L]])
  if (!requireNamespace("RANN", quietly = TRUE)) {
    # A base R alternative for the Visium hexagonal grid (at most six neighbors).
    d <- as.matrix(dist(xy))
    diag(d) <- Inf
    pitch <- median(apply(d, 1, min))
    ix <- which(d <= pitch * multiplier & upper.tri(d), arr.ind = TRUE)
    return(list(edges = data.frame(cell1 = co$cell[ix[, 1]], cell2 = co$cell[ix[, 2]]),
                pitch = pitch))
  }
  nn <- RANN::nn2(xy, k = min(7L, n))
  pitch <- stats::median(nn$nn.dists[, 2L])
  if (!is.finite(pitch) || pitch <= 0) stop("Cannot determine positive spot pitch.")
  source <- rep(seq_len(n), each = ncol(nn$nn.idx) - 1L)
  target <- as.vector(t(nn$nn.idx[, -1L, drop = FALSE]))
  d <- as.vector(t(nn$nn.dists[, -1L, drop = FALSE]))
  keep <- source != target & d <= pitch * multiplier & d > 0
  a <- pmin(source[keep], target[keep]); b <- pmax(source[keep], target[keep])
  z <- unique(data.frame(cell1 = co$cell[a], cell2 = co$cell[b]))
  list(edges = z, pitch = pitch)
}
spa_hops <- function(cells, edges, seeds, interiors, max_hops) {
  seeds <- intersect(seeds, cells); distance <- stats::setNames(rep(Inf, length(cells)), cells)
  if (!length(seeds)) return(distance)
  allowed <- setdiff(cells, setdiff(interiors, seeds))
  ee <- edges[edges$cell1 %in% allowed & edges$cell2 %in% allowed, , drop = FALSE]
  adj <- split(c(as.character(ee$cell2), as.character(ee$cell1)), c(as.character(ee$cell1), as.character(ee$cell2)))
  distance[seeds] <- 0; frontier <- seeds
  for (h in seq_len(max_hops)) {
    nxt <- setdiff(unique(unlist(adj[frontier], use.names = FALSE)), names(distance)[is.finite(distance)])
    if (!length(nxt)) break
    distance[nxt] <- h; frontier <- nxt
  }
  distance
}
spa_ripley_cpp_environment <- new.env(parent = baseenv())

spa_ripley_compile <- function() {
  if (exists("spa_kmark_mc_cpp", envir = spa_ripley_cpp_environment, inherits = FALSE))
    return(invisible(TRUE))
  if (!requireNamespace("Rcpp", quietly = TRUE))
    stop("Ripley requires Rcpp and an R C++ toolchain. Install Rcpp and R development tools.")
  Rcpp::cppFunction(env = spa_ripley_cpp_environment, code = '
  Rcpp::NumericMatrix spa_kmark_mc_cpp(
      Rcpp::NumericVector y, Rcpp::IntegerVector ii,
      Rcpp::IntegerVector jj, Rcpp::IntegerVector bins,
      Rcpp::NumericVector weights, int nr, int B, double area) {
    int n = y.size(), ne = ii.size();
    Rcpp::NumericMatrix ans(nr, B + 1);
    std::vector<double> v(n);
    double total = 0.0;
    for (int k = 0; k < n; ++k) { v[k] = y[k]; total += y[k]; }
    if (total <= 0.0) Rcpp::stop("Positive total marks required");
    double factor = area / (total * total);
    for (int b = 0; b <= B; ++b) {
      if ((b % 100) == 0) Rcpp::checkUserInterrupt();
      if (b > 0) {
        for (int k = n - 1; k > 0; --k) {
          int j = (int) std::floor(R::unif_rand() * (k + 1));
          std::swap(v[k], v[j]);
        }
      }
      for (int e = 0; e < ne; ++e)
        ans(bins[e] - 1, b) += weights[e] * v[ii[e] - 1] * v[jj[e] - 1];
      double acc = 0.0;
      for (int r = 0; r < nr; ++r) { acc += ans(r,b); ans(r,b) = factor * acc; }
    }
    return ans;
  }')
  invisible(TRUE)
}

spa_ripley_seed <- function(seed, text) {
  v <- utf8ToInt(paste(text, collapse = "|"))
  h <- as.double(seed)
  for (z in v) h <- (h * 131 + z) %% 2147483646
  as.integer(h + 1)
}

spa_ripley_geometry <- function(xy, cfg, image_id, domain) {
  r <- cfg$ripley_radii
  if (is.null(r)) r <- seq(0, 3.01, length.out = 64L)
  r <- as.numeric(r)
  if (length(r) < 3L || any(!is.finite(r)) || r[1L] != 0 || any(diff(r) <= 0))
    stop("ripley_radii must start at 0 and be strictly increasing, finite distances in pitches.")
  xy <- as.matrix(xy[, c("x", "y"), drop = FALSE])
  if (ncol(xy) != 2L || any(!is.finite(xy)) || anyDuplicated(as.data.frame(xy)))
    stop("Ripley coordinates must be finite and unique within an image/domain.")
  supplied <- NULL
  if (!is.null(cfg$ripley_windows)) {
    supplied <- cfg$ripley_windows[[paste(image_id, domain, sep = "|")]]
    if (is.null(supplied)) supplied <- cfg$ripley_windows[[image_id]]
  }
  if (is.null(supplied)) {
    W <- spatstat.geom::owin(xrange = range(xy[,1]) + c(-0.5,0.5),
                            yrange = range(xy[,2]) + c(-0.5,0.5))
    window_source <- "bounding_rectangle_padding_0.5_pitch_conditional_mark_null"
  } else {
    W <- spatstat.geom::as.owin(supplied)
    window_source <- "user_supplied_observation_window"
  }
  if (!all(spatstat.geom::inside.owin(xy[,1], xy[,2], W)))
    stop("The supplied Ripley observation window excludes analyzed spots.")
  X <- spatstat.geom::ppp(xy[,1], xy[,2], window = W, checkdup = FALSE)
  pairs <- spatstat.geom::closepairs(X, rmax = max(r), twice = TRUE, what = "all")
  # Kmark/Kinhom use histogram breaks c(-first_step, r), right-closed bins.
  bin <- .bincode(pairs$d, breaks = c(-r[2L], r), right = TRUE, include.lowest = TRUE)
  ok <- is.finite(pairs$d) & pairs$i != pairs$j & !is.na(bin)
  ii <- pairs$i[ok]; jj <- pairs$j[ok]; bin <- bin[ok]
  ww <- if (length(ii)) spatstat.explore::edge.Trans(
    dx = xy[jj,1] - xy[ii,1], dy = xy[jj,2] - xy[ii,2], W = W, paired = TRUE) else numeric()
  if (any(!is.finite(ww) | ww <= 0)) stop("Invalid translation-edge weights.")
  min_pairs <- if (is.null(cfg$ripley_min_pairs)) 10L else cfg$ripley_min_pairs
  cumulative_pairs <- cumsum(tabulate(bin, nbins = length(r))) / 2
  diameter <- spatstat.geom::diameter.owin(W)
  # Same upper validity bound imposed by Kinhom; exclude distance zero and
  # unsupported distances using geometry alone, before observing gene marks.
  use <- r > 0 & r < diameter / 2 & cumulative_pairs >= min_pairs
  list(X = X, window = W, r = r, i = as.integer(ii), j = as.integer(jj),
       bin = as.integer(bin), weight = as.numeric(ww), use = use,
       n_pairs = cumulative_pairs, area = spatstat.geom::area.owin(W),
       window_source = window_source, diameter = diameter)
}

spa_ripley_cached_curves <- function(y, geometry, B = 0L) {
  spa_ripley_cpp_environment$spa_kmark_mc_cpp(
    as.numeric(y), geometry$i, geometry$j, geometry$bin,
    geometry$weight, length(geometry$r), as.integer(B), geometry$area)
}

spa_ripley_validate <- function(log_expression, geometry, eligible, cfg, image_id, domain) {
  seeds <- unique(c(which(eligible)[seq_len(min(3L, sum(eligible)))], integer()))
  if (!length(seeds)) return(data.frame())
  out <- list()
  for (g in seeds) {
    y0 <- as.numeric(log_expression[g,])
    for (permuted in c(FALSE, TRUE)) {
      y <- y0
      if (permuted) {
        set.seed(spa_ripley_seed(if (is.null(cfg$seed)) 20260928L else cfg$seed,
                               c("Kmark_validation", image_id, domain, rownames(log_expression)[g])))
        y <- sample(y, length(y), replace = FALSE)
      }
      X <- spatstat.geom::`marks<-`(geometry$X, value = y)
      reference <- spatstat.explore::Kmark(X, r = geometry$r,
        correction = "translate", normalise = TRUE, returnL = FALSE)[["trans"]]
      cached <- as.numeric(spa_ripley_cached_curves(y, geometry, 0L))
      good <- geometry$use & is.finite(reference) & is.finite(cached)
      if (!all(good[geometry$use]))
        stop("Kmark reference has nonfinite tested radii: ", image_id, "/", domain)
      err <- max(abs(reference[good] - cached[good]))
      tol <- 1e-7 * max(1, max(abs(reference[good])))
      out[[length(out)+1L]] <- data.frame(image_id = image_id, domain = domain,
        gene = rownames(log_expression)[g], permuted_marks = permuted,
        max_absolute_error = err, tolerance = tol, passed = err <= tol,
        spatstat_explore_version = as.character(utils::packageVersion("spatstat.explore")))
      if (!is.finite(err) || err > tol)
        stop("Cached published Kmark estimator does not match spatstat::Kmark; no tests run. ",
             "Image/domain ", image_id, "/", domain, ", max error ", signif(err, 4),
             ". Retain validation records and check package version/binning.")
    }
  }
  do.call(rbind, out)
}

spa_ripley_image <- function(log_expression, xy, cfg, image_id, domain, output_dir = NULL) {
  for (p in c("Matrix", "Rcpp", "spatstat.geom", "spatstat.explore", "GET", "digest"))
    if (!requireNamespace(p, quietly = TRUE)) stop("Ripley requires package: ", p)
  if (is.null(rownames(log_expression)) || anyDuplicated(rownames(log_expression)))
    stop("Ripley gene rownames must be unique.")
  if (ncol(log_expression) != nrow(xy)) stop("Ripley expression/coordinate dimensions differ.")
  B <- if (is.null(cfg$ripley_permutations)) 9999L else as.integer(cfg$ripley_permutations)
  if (length(B) != 1L || !is.finite(B) || B < 19L)
    stop("ripley_permutations must be an integer >=19; recommended 9999 for genome-wide BH.")
  alpha <- if (is.null(cfg$fdr_cutoff)) 0.05 else cfg$fdr_cutoff
  min_spots <- if (is.null(cfg$min_spots)) 20L else cfg$min_spots
  min_positive <- if (is.null(cfg$min_detected_spots)) 3L else cfg$min_detected_spots
  alternative <- if (is.null(cfg$ripley_alternative)) "two.sided" else cfg$ripley_alternative
  if (!alternative %in% c("two.sided", "greater", "less")) stop("Invalid Ripley alternative.")
  if (!is.null(cfg$ripley_backend) && cfg$ripley_backend != "cached")
    stop("This implementation supports ripley_backend='cached', verified against published Kmark.")
  genes <- rownames(log_expression)
  out <- data.frame(gene = genes, image_id = image_id, domain = domain,
    p_spatial = NA_real_, statistic = NA_real_, n_spots = ncol(log_expression),
    n_detected_spots = as.integer(Matrix::rowSums(log_expression > 0)),
    eligible = FALSE, status = "insufficient_spots", n_simulations = 0L,
    min_monte_carlo_p = 1/(B+1), stringsAsFactors = FALSE)
  empty <- list(results = out, curves = data.frame(), validation = data.frame(), geometry = data.frame())
  if (ncol(log_expression) < min_spots || !length(genes)) return(empty)
  finite_gene <- if (inherits(log_expression, "sparseMatrix")) {
    if (any(!is.finite(log_expression@x) | log_expression@x < 0))
      stop("Ripley requires finite nonnegative expression marks.")
    rep(TRUE, nrow(log_expression))
  } else apply(log_expression, 1, function(z) all(is.finite(z) & z >= 0))
  sums <- as.numeric(Matrix::rowSums(log_expression))
  sq <- as.numeric(Matrix::rowSums(log_expression * log_expression))
  variance_numerator <- pmax(0, sq - sums^2/ncol(log_expression))
  eligible <- finite_gene & out$n_detected_spots >= min_positive &
    variance_numerator > 1e-12*pmax(1,sq)
  out$status <- ifelse(!finite_gene, "invalid_marks", ifelse(out$n_detected_spots < min_positive,
    "insufficient_positive_spots", ifelse(!eligible, "constant_expression", "pending")))
  geometry <- spa_ripley_geometry(xy, cfg, image_id, domain)
  geo_df <- data.frame(image_id = image_id, domain = domain, radius_pitch = geometry$r,
    n_available_pairs = geometry$n_pairs, tested_radius = geometry$use,
    window_source = geometry$window_source, n_spots = ncol(log_expression))
  if (sum(geometry$use) < 2L) {
    out$status[eligible] <- "insufficient_distance_support"
    return(list(results = out, curves = data.frame(), validation = data.frame(), geometry = geo_df))
  }
  spa_ripley_compile()
  validation <- spa_ripley_validate(log_expression, geometry, eligible, cfg, image_id, domain)
  ids <- which(eligible)
  if (!length(ids)) return(list(results = out, curves = data.frame(), validation = validation, geometry = geo_df))
  chunk_size <- if (is.null(cfg$gene_chunk_size)) 50L else max(1L, as.integer(cfg$gene_chunk_size))
  groups <- split(ids, ceiling(seq_along(ids)/chunk_size))
  signature <- digest::digest(list(version = "published_Kmark_GET_v1", expression = log_expression,
    xy = xy, image = image_id, domain = domain, r = geometry$r, W = geometry$window,
    B = B, seed = cfg$seed, alpha = alpha, alternative = alternative, eligibility = eligible,
    spatstat = as.character(utils::packageVersion("spatstat.explore")),
    GET = as.character(utils::packageVersion("GET"))), algo = "xxhash64")
  checkpoint_dir <- if (!is.null(output_dir)) file.path(output_dir, "ripley_checkpoints",
    paste0(gsub("[^A-Za-z0-9_.-]", "_", paste(image_id, domain, sep="__")), "__", signature)) else NULL
  if (!is.null(checkpoint_dir)) dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
  curves <- vector("list", length(groups))
  for (k in seq_along(groups)) {
    checkpoint <- if (!is.null(checkpoint_dir)) file.path(checkpoint_dir, sprintf("chunk_%05d.rds", k)) else NULL
    cached <- if (!is.null(checkpoint) && file.exists(checkpoint)) tryCatch(readRDS(checkpoint), error=function(e) NULL) else NULL
    if (!is.null(cached) && identical(cached$signature, signature) && identical(cached$ids, groups[[k]])) {
      out[cached$ids,] <- cached$results; curves[[k]] <- cached$curves
      next
    }
    run_gene <- function(g) {
      row <- out[g,,drop=FALSE]
      set.seed(spa_ripley_seed(if (is.null(cfg$seed)) 20260928L else cfg$seed,
                             c("Ripley", image_id, domain, genes[g])))
      mat <- spa_ripley_cached_curves(as.numeric(log_expression[g,]), geometry, B)
      mat <- mat[geometry$use,,drop=FALSE]
      r <- geometry$r[geometry$use]
      # Official GET ERL global test controls scanning over radii within a gene.
      # It does not perform BH across genes; that is a later mouse-level step.
      if (all(apply(mat, 1L, function(z) max(z)-min(z)) < 1e-12)) {
        p <- 1; center <- mat[,1]; lo <- center; hi <- center
      } else {
        cs <- GET::create_curve_set(list(r = r, obs = mat[,1], sim_m = mat[,-1,drop=FALSE]))
        ge <- GET::global_envelope_test(cs, type = "erl", alternative = alternative, alpha = alpha)
        p <- as.numeric(attr(ge, "p"))[1L]
        if (!is.finite(p) || p < 0 || p > 1) stop("GET did not return a valid global P value.")
        # Never report impossible zero Monte Carlo P values.
        p <- max(p, 1/(B+1))
        center <- as.numeric(ge$central); lo <- as.numeric(ge$lo); hi <- as.numeric(ge$hi)
        if (length(center) != length(r)) center <- rowMeans(mat[,-1,drop=FALSE])
        if (length(lo) != length(r) || length(hi) != length(r))
          stop("Unexpected GET envelope structure; inspect installed GET version.")
      }
      # Descriptive maximum gap only. The inferential P is GET's rank test.
      gap <- mat[,1] - center
      peak <- which.max(abs(gap))
      row$p_spatial <- p; row$statistic <- gap[peak]
      row$eligible <- TRUE; row$status <- "tested"
      row$n_simulations <- B
      curve <- data.frame(gene = genes[g], image_id = image_id, domain = domain,
        radius_pitch = r, observed = mat[,1], null_center = center,
        null_lower = lo, null_upper = hi, p_spatial = p,
        envelope_alpha = alpha, stringsAsFactors = FALSE)
      list(row=row, curve=curve)
    }
    cores <- if (is.null(cfg$cores)) 1L else max(1L, as.integer(cfg$cores))
    cores <- min(cores, length(groups[[k]]))
    # Compiled code and immutable geometry are inherited by workers. Each gene
    # receives its own deterministic RNG seed; only the parent saves checkpoints.
    jobs <- if (.Platform$OS.type == "unix" && cores > 1L)
      parallel::mclapply(groups[[k]], run_gene, mc.cores=cores,
                        mc.preschedule=TRUE, mc.set.seed=FALSE) else lapply(groups[[k]], run_gene)
    failed <- vapply(jobs, inherits, logical(1), what="try-error")
    if (any(failed)) stop("Ripley worker failed: ", as.character(jobs[[which(failed)[1L]]]))
    out[groups[[k]],] <- do.call(rbind, lapply(jobs, `[[`, "row"))
    curves[[k]] <- do.call(rbind, lapply(jobs, `[[`, "curve"))
    if (!is.null(checkpoint)) {
      tmp <- paste0(checkpoint, ".tmp")
      saveRDS(list(signature = signature, ids = groups[[k]], results = out[groups[[k]],],
                   curves = curves[[k]]), tmp, compress = TRUE)
      if (!file.rename(tmp, checkpoint)) stop("Failed to commit Ripley checkpoint: ", checkpoint)
    }
    message("Ripley Kmark/GET ", image_id, " / ", domain, ": chunk ", k, "/", length(groups),
            " (", min(k*chunk_size, length(ids)), "/", length(ids), " eligible genes)")
  }
  list(results = out, curves = do.call(rbind, curves), validation = validation, geometry = geo_df,
       settings = list(method = "mark-weighted_Ripley_K_GET_ERL_random_labelling", B = B,
                       min_monte_carlo_p = 1/(B+1), window_source = geometry$window_source,
                       seed = cfg$seed, checkpoint_signature = signature))
}
