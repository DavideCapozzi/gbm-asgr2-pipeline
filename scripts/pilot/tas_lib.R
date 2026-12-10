# Pure functions for the ASGR2 / CLEC10A atlas-profile-state analysis
# (docs/preregistration/targets_atlas_state.md). No I/O, no globals: every threshold is an argument.
# Conventions: `cnt` = genes x cells raw-count matrix (dgCMatrix ok); `umi` = per-cell nCount_RNA.

# Panels and gene sets (prereg §4). The lectin-hub panel drops the target gene at use time.
TAS_PANELS <- list(
  IS = c("CD274", "PDCD1LG2", "IL10", "TGFB1", "CD163", "MRC1", "IDO1", "ARG1", "HAVCR2", "VSIG4", "CCL22"),
  AP = c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "CD74", "CIITA", "CD1C", "CD1E",
         "CD80", "CD86", "CD40"),
  LH = c("CLEC10A", "ASGR2", "CLEC12A", "CLEC4A", "CLEC7A", "SIGLEC7", "SIGLEC9", "SIGLEC10", "SIGLEC11",
         "LGALS8", "LGALS9")
)
TAS_SETS <- list(
  MONO = c("FCN1", "S100A8", "S100A9", "S100A12", "VCAN", "SELL", "CCR2"),
  MAC  = c("C1QA", "C1QB", "C1QC", "APOE", "APOC1", "TREM2", "GPNMB"),
  HYP  = c("VEGFA", "ADM", "NDRG1", "BNIP3", "P4HA1", "ANGPTL4", "SLC2A1", "PGK1", "CA9", "ERO1A", "MXI1", "PDK1")
)

# DC3 exclusion (docs/preregistration/targets_replication_dc3.md): DC identity genes, none of them an outcome
# (no MHC-II, CD74, CIITA, panel gene or target).
TAS_DC_GENES <- c("FCER1A", "FLT3")
TAS_MHC2 <- c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1")

# Per patient: the 10th percentile of the DC score of that patient's cDC2 cells; patients with < min_cells cDC2
# cells get the percentile of all cDC2 cells of the cohort. Returns a named vector (one value per patient).
dc_threshold <- function(score, lab, pat, min_cells = 20, prob = 0.10) {
  pooled <- unname(stats::quantile(score[lab == "cDC2"], prob))
  sapply(split(seq_along(pat), pat), function(i) {
    j <- i[lab[i] == "cDC2"]
    if (length(j) >= min_cells) unname(stats::quantile(score[j], prob)) else pooled
  })
}

# Run f() with a fixed seed and restore the caller's RNG state afterwards.
with_seed <- function(seed, f) {
  had <- exists(".Random.seed", envir = globalenv())
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else
    rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  f()
}

# Per-cell mean of log1p(counts / umi * 1e4) over the genes of `set` present in cnt (§3 C).
set_score <- function(cnt, set, umi) {
  g <- intersect(set, rownames(cnt))
  if (!length(g)) return(rep(NA_real_, ncol(cnt)))
  x <- as.matrix(cnt[g, , drop = FALSE])
  x <- log1p(sweep(x, 2, umi, "/") * 1e4)
  colMeans(x)
}

zscore <- function(x) {
  s <- stats::sd(x)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  (x - mean(x)) / s
}

# §3 B: k negatives per positive, nearest log10(depth), without replacement; greedy, positives in random order.
# Returns indices into depth_neg. If fewer than k x n_pos negatives exist, all negatives are returned.
match_negatives <- function(depth_pos, depth_neg, k = 3, seed = 42) {
  np <- length(depth_pos); nn <- length(depth_neg)
  if (nn <= k * np) return(seq_len(nn))
  lp <- log10(depth_pos); ln <- log10(depth_neg)
  used <- logical(nn)
  out <- integer(0)
  ord <- with_seed(seed, function() sample.int(np))
  for (r in seq_len(k)) for (i in ord) {
    d <- abs(ln - lp[i]); d[used] <- Inf
    j <- which.min(d)
    used[j] <- TRUE
    out <- c(out, j)
  }
  out
}

# Binomial GLM: y ~ x + covariates; returns logOR, SE, converged flag for the first non-intercept term.
# Complete separation of y (all 0 / all 1) -> NA (not evaluable).
glm_logor <- function(y, x, covars = NULL) {
  if (all(y) || !any(y)) return(c(logor = NA_real_, se = NA_real_, converged = NA_real_))
  d <- data.frame(y = as.numeric(y), x = x)
  f <- "y ~ x"
  if (!is.null(covars)) {
    covars <- as.data.frame(covars)
    d <- cbind(d, covars)
    f <- paste(f, "+", paste(colnames(covars), collapse = " + "))
  }
  fit <- suppressWarnings(stats::glm(stats::as.formula(f), family = stats::binomial(), data = d))
  co <- summary(fit)$coefficients
  if (!"x" %in% rownames(co)) return(c(logor = NA_real_, se = NA_real_, converged = as.numeric(fit$converged)))
  c(logor = unname(co["x", 1]), se = unname(co["x", 2]), converged = as.numeric(fit$converged))
}

# DerSimonian-Laird random-effects pooling of per-patient estimates (§3, pooling).
dl_meta <- function(est, se) {
  ok <- is.finite(est) & is.finite(se) & se > 0
  est <- est[ok]; se <- se[ok]; k <- length(est)
  if (k == 0) return(c(est = NA_real_, se = NA_real_, p = NA_real_, tau2 = NA_real_, k = 0))
  w <- 1 / se^2
  fe <- sum(w * est) / sum(w)
  tau2 <- 0
  if (k > 1) {
    q <- sum(w * (est - fe)^2)
    cc <- sum(w) - sum(w^2) / sum(w)
    tau2 <- max(0, (q - (k - 1)) / cc)
  }
  wr <- 1 / (se^2 + tau2)
  m <- sum(wr * est) / sum(wr)
  s <- sqrt(1 / sum(wr))
  c(est = m, se = s, p = 2 * stats::pnorm(-abs(m / s)), tau2 = tau2, k = k)
}

# §5 tier rule. est_c / k_c: per-cohort direction estimates and evaluable-patient counts. Direction is judged on the
# cohorts with >= min_cohort patients, and at least two are needed (identical to v1 with two cohorts; replication v2).
tier_rule <- function(k_pooled, q, est_pooled, est_c, k_c, min_patients = 5, alpha = 0.05, min_cohort = 2) {
  cond_i <- isTRUE(k_pooled >= min_patients)
  cond_ii <- isTRUE(q < alpha)
  s <- sign(est_pooled)
  ok <- k_c >= min_cohort
  cond_iii <- sum(ok) >= 2 && all(is.finite(est_c[ok])) && all(sign(est_c[ok]) == s) && s != 0
  if (cond_i && cond_ii && isTRUE(cond_iii)) "CONFIRMATORY" else "EXPLORATORY"
}

# edgeR paired pseudobulk: Y = genes x samples, patient and status ("neg"/"pos") per column.
# keep = NULL -> filterByExpr(group = status); else the given gene set (cohort-direction fits).
fit_pseudobulk <- function(Y, patient, status, keep = NULL) {
  y <- edgeR::DGEList(Y)
  if (is.null(keep)) {
    k <- edgeR::filterByExpr(y, group = status)
  } else {
    k <- rownames(Y) %in% keep & rowSums(Y) > 0
  }
  y <- y[k, , keep.lib.sizes = FALSE]
  y <- edgeR::normLibSizes(y)
  st <- factor(status, levels = c("neg", "pos"))
  des <- stats::model.matrix(~ factor(patient) + st)
  y <- edgeR::estimateDisp(y, des)
  fit <- edgeR::glmQLFit(y, des, robust = TRUE)
  res <- edgeR::glmQLFTest(fit, coef = ncol(des))
  tt <- edgeR::topTags(res, n = Inf, sort.by = "none")$table
  data.frame(feature = rownames(tt), logFC = tt$logFC, logCPM = tt$logCPM, PValue = tt$PValue, FDR = tt$FDR,
             stringsAsFactors = FALSE)
}
