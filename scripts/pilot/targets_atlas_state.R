# ASGR2 / CLEC10A: atlas (A), within-compartment profile (B), monocyte -> macrophage state (C).
# Rules: docs/preregistration/targets_atlas_state.md (v1). Pure functions: scripts/pilot/tas_lib.R.
# Dataset-independent: each cohort is loaded into list(cohort, cnt, lab, pat, umi, stratum); the analyses
# never look at the cohort name except for the S2 rule (drop rGBM) and the per-cohort direction.
# Aggregates only in outputs (per patient x compartment); no barcodes, no per-cell values.
# Run (repo root, background): /usr/bin/time -v Rscript scripts/pilot/targets_atlas_state.R
# Out: results/pilot/<TAS_TAG>*.tsv, results/pilot/<TAS_TAG>run.log
# Env: TAS_COHORTS (comma list, default "GSE182109,GSE162631"), TAS_TAG (output prefix, default "tas_"),
# TAS_DC_EXCLUDE=1 drops DC-like Mono/BDM cells (docs/preregistration/targets_replication_dc3.md).

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(edgeR)
})
source("scripts/pilot/tas_lib.R")

OUT <- "results/pilot"
TARGETS <- c("ASGR2", "CLEC10A")
COMPS <- c("BDM", "Mono", "MG", "cDC2")
CONTRASTS <- c("Mono", "MG", "cDC2")          # A: each vs BDM
MIN_POS <- 20; MIN_NEG <- 20; MIN_CELLS <- 20  # §3
K_MATCH <- 3; SEED <- 42                       # §3 B
MIN_PATIENTS <- 5; ALPHA <- 0.05; MIN_COHORT <- 2  # §5
COHORTS <- strsplit(Sys.getenv("TAS_COHORTS", "GSE182109,GSE162631"), ",")[[1]]
TAG <- Sys.getenv("TAS_TAG", "tas_")
DC_EXCLUDE <- Sys.getenv("TAS_DC_EXCLUDE") == "1"
# named per-cohort values -> one-row data.frame with columns <prefix><cohort>
cc_cols <- function(x, prefix) as.data.frame(as.list(setNames(x, paste0(prefix, COHORTS))))

LOG <- file.path(OUT, paste0(TAG, "run.log"))
cat(sprintf("targets_atlas_state.R run %s\n", format(Sys.time())), file = LOG)
say <- function(...) { m <- sprintf(...); cat(m, "\n"); cat(m, "\n", file = LOG, append = TRUE) }
tsv <- function(x, f) write.table(x, file.path(OUT, paste0(TAG, f)), sep = "\t", quote = FALSE, row.names = FALSE)
t0 <- Sys.time()
say("fix 1 (2026-12-10): B per-cohort patient counts used sapply on an empty list -> vapply; no rule changed")

# ---- load ----------------------------------------------------------------------------------------------
load_cohort <- function(ds) {
  if (ds == "GSE163120") {  # built by scripts/pilot/tasrep_prep_gse163120.R (all genes, author labels)
    o <- readRDS("data/processed/GSE163120/tas_input.rds")
    keep <- o$lab %in% COMPS
    return(list(cohort = ds, cnt = o$cnt[, keep], lab = o$lab[keep], pat = o$pat[keep], umi = o$umi[keep],
                stratum = o$stratum[keep]))
  }
  if (ds == "GSE182109") {
    o <- readRDS("data/processed/GSE182109/03_myeloid_labelled_v2.rds")
    lab <- as.character(o$gate_label); pat <- as.character(o$patient); str <- as.character(o$stratum)
  } else if (ds == "GSE162631") {
    o <- readRDS("data/processed/GSE162631/02_gbm_clustered.rds")
    lt <- read.delim(file.path(OUT, "gse162631_cluster_labels.tsv"), stringsAsFactors = FALSE)
    lab <- lt$label[match(as.character(o$seurat_clusters), as.character(lt$cluster))]
    pat <- as.character(o$sample); str <- rep("GBM", ncol(o))
  } else stop("unknown cohort ", ds)
  keep <- lab %in% COMPS
  cnt <- LayerData(o, assay = "RNA", layer = "counts")[, keep]
  out <- list(cohort = ds, cnt = cnt, lab = lab[keep], pat = pat[keep], umi = as.numeric(o$nCount_RNA[keep]),
              stratum = str[keep])
  rm(o); invisible(gc())
  out
}
D <- lapply(COHORTS, load_cohort); names(D) <- COHORTS
stopifnot(!anyDuplicated(unlist(lapply(D, function(d) unique(d$pat)))))  # B keys patients by id
universe <- Reduce(intersect, lapply(D, function(d) rownames(d$cnt)))
say("genes in both cohorts: %d", length(universe))
for (d in D) say("%s: %d cells in %s; patients %d", d$cohort, ncol(d$cnt), paste(COMPS, collapse = "/"),
                 length(unique(d$pat)))

# gene presence (sets and panels)
pres <- do.call(rbind, lapply(c(names(TAS_SETS), names(TAS_PANELS)), function(s) {
  g <- c(TAS_SETS, TAS_PANELS)[[s]]
  data.frame(set = s, gene = g, sapply(D, function(d) g %in% rownames(d$cnt)), stringsAsFactors = FALSE)
}))
tsv(pres, "genesets.tsv")
miss <- pres[!apply(pres[, COHORTS, drop = FALSE], 1, all), ]
if (nrow(miss)) say("set/panel genes missing in a cohort: %s", paste(miss$gene, collapse = ", "))
for (nm in COHORTS) D[[nm]]$cnt <- D[[nm]]$cnt[universe, ]  # one gene space for pseudobulks

# ---- per-cell scores (C and B diagnostics), z within patient over Mono + BDM ---------------------------
for (nm in COHORTS) {
  d <- D[[nm]]
  mono <- set_score(d$cnt, TAS_SETS$MONO, d$umi)
  mac <- set_score(d$cnt, TAS_SETS$MAC, d$umi)
  d$axis <- mac - mono
  d$hyp <- set_score(d$cnt, TAS_SETS$HYP, d$umi)
  d$axis_z <- d$hyp_z <- rep(NA_real_, length(d$axis))
  mb <- d$lab %in% c("Mono", "BDM")
  for (p in unique(d$pat)) {
    i <- mb & d$pat == p
    if (sum(i) > 2) { d$axis_z[i] <- zscore(d$axis[i]); d$hyp_z[i] <- zscore(d$hyp[i]) }
  }
  D[[nm]] <- d
}
ax <- do.call(rbind, lapply(D, function(d) {
  k <- interaction(d$pat, d$lab, drop = TRUE, sep = "\r")
  do.call(rbind, lapply(split(seq_along(k), k), function(i) data.frame(
    cohort = d$cohort, patient = d$pat[i[1]], comp = d$lab[i[1]], n_cells = length(i),
    axis_median = round(median(d$axis[i]), 4), hyp_median = round(median(d$hyp[i]), 4))))
}))
tsv(ax, "axis_by_comp.tsv")
say("scores done %s", format(Sys.time() - t0))

# ---- DC3 exclusion (only with TAS_DC_EXCLUDE=1) --------------------------------------------------------
if (DC_EXCLUDE) {
  stopifnot(all(TAS_DC_GENES %in% universe))
  g <- "CLEC10A"
  cov_pat <- list(); excl <- list()
  for (nm in COHORTS) {
    d <- D[[nm]]
    dc <- set_score(d$cnt, TAS_DC_GENES, d$umi)
    thr <- dc_threshold(dc, d$lab, d$pat, MIN_CELLS)
    out <- d$lab %in% c("Mono", "BDM") & dc > thr[d$pat]
    pos <- as.numeric(d$cnt[g, ]) > 0
    # sensitivity (report only), all cells kept: MHC-II score ~ CLEC10A+ (+ DC score) + log(nCount), per patient
    mhc <- set_score(d$cnt, TAS_MHC2, d$umi)
    for (cc in c("Mono", "BDM")) for (p in sort(unique(d$pat))) {
      i <- which(d$pat == p & d$lab == cc)
      npos <- sum(pos[i]); nneg <- length(i) - npos
      excl[[length(excl) + 1]] <- data.frame(cohort = nm, patient = p, comp = cc, n_cells = length(i),
        threshold = round(thr[[p]], 4), n_cDC2 = sum(d$pat == p & d$lab == "cDC2"), n_pos = npos,
        n_pos_excluded = sum(out[i] & pos[i]), n_neg = nneg, n_neg_excluded = sum(out[i] & !pos[i]))
      if (npos < MIN_POS || nneg < MIN_NEG) next
      x <- data.frame(y = mhc[i], pos = as.numeric(pos[i]), dc = dc[i], lu = log(d$umi[i]))
      for (m in c("no_dc", "with_dc")) {
        f <- stats::lm(if (m == "no_dc") y ~ pos + lu else y ~ pos + dc + lu, data = x)
        co <- summary(f)$coefficients["pos", ]
        cov_pat[[length(cov_pat) + 1]] <- data.frame(model = m, comp = cc, cohort = nm, patient = p,
                                                     est = co[[1]], se = co[[2]])
      }
    }
    keep <- !out
    d$cnt <- d$cnt[, keep]
    for (f in c("lab", "pat", "umi", "stratum", "axis", "hyp", "axis_z", "hyp_z")) d[[f]] <- d[[f]][keep]
    D[[nm]] <- d
    say("%s: DC exclusion removed %d Mono/BDM cells", nm, sum(out))
  }
  tsv(do.call(rbind, excl), "dc_excluded.tsv")
  cov_pat <- do.call(rbind, cov_pat)
  tsv(cov_pat, "dc_cov_patients.tsv")
  tsv(do.call(rbind, lapply(split(cov_pat, list(cov_pat$model, cov_pat$comp), drop = TRUE), function(v) {
    m <- dl_meta(v$est, v$se)
    data.frame(model = v$model[1], comp = v$comp[1], k = m[["k"]], est = m[["est"]], se = m[["se"]], p = m[["p"]])
  })), "dc_cov_tests.tsv")
}

# ---- positive / negative definitions -------------------------------------------------------------------
# primary: pos > 0, neg == 0; S1: pos >= 2, neg == 0 (cells with 1 count excluded)
posneg <- function(d, g, variant) {
  x <- as.numeric(d$cnt[g, ])
  if (variant == "S1") list(pos = x >= 2, inc = x >= 2 | x == 0) else list(pos = x > 0, inc = rep(TRUE, length(x)))
}

# ---- tests from patient tables (shared by A and C) -----------------------------------------------------
# pt: rows with cohort, patient, stratum, n_pos, evaluable, logor, se, converged; one test key per call
test_from_patients <- function(pt, variant) {
  u <- pt[pt$evaluable & !is.na(pt$converged) & pt$converged == 1 & is.finite(pt$se), ]
  dropped <- ""
  if (variant == "S2") u <- u[u$stratum != "rGBM", ]
  if (variant == "S3" && nrow(u)) { j <- which.max(u$n_pos); dropped <- u$patient[j]; u <- u[-j, ] }
  m <- dl_meta(u$logor, u$se)
  bc <- lapply(COHORTS, function(c) { v <- u[u$cohort == c, ]; c(est = unname(dl_meta(v$logor, v$se)["est"]), k = nrow(v)) })
  by_c <- do.call(cbind, lapply(seq_along(COHORTS), function(i) setNames(
    data.frame(bc[[i]][["est"]], bc[[i]][["k"]]), paste0(c("est_", "k_"), COHORTS[i]))))
  cbind(data.frame(variant = variant, k_eval = sum(pt$evaluable), k_used = m[["k"]], est = m[["est"]], se = m[["se"]],
                   p = m[["p"]], tau2 = m[["tau2"]], stringsAsFactors = FALSE),
        by_c, data.frame(n_extreme = sum(abs(u$logor) > 10), dropped = dropped, stringsAsFactors = FALSE))
}
add_q_tier <- function(tt) {
  tt$q <- NA_real_; tt$tier <- NA_character_
  for (v in unique(tt$variant)) {
    i <- tt$variant == v
    tt$q[i] <- p.adjust(tt$p[i], "BH")
  }
  tt$tier <- sapply(seq_len(nrow(tt)), function(r) tier_rule(
    tt$k_used[r], tt$q[r], tt$est[r], unlist(tt[r, paste0("est_", COHORTS)]),
    unlist(tt[r, paste0("k_", COHORTS)]), MIN_PATIENTS, ALPHA, MIN_COHORT))
  tt
}

# ---- A: atlas, X vs BDM ---------------------------------------------------------------------------------
a_pat <- list()
for (variant in c("primary", "S1")) for (g in TARGETS) for (X in CONTRASTS) for (d in D) {
  pn <- posneg(d, g, variant)
  for (p in sort(unique(d$pat))) {
    i <- d$pat == p & d$lab %in% c("BDM", X) & pn$inc
    nB <- sum(i & d$lab == "BDM"); nX <- sum(i & d$lab == X)
    npos <- sum(pn$pos[i]); nneg <- sum(i) - npos
    ev <- nB >= MIN_CELLS && nX >= MIN_CELLS && npos >= MIN_POS && nneg >= MIN_NEG
    r <- if (ev) glm_logor(pn$pos[i], as.numeric(d$lab[i] == X), data.frame(lu = log(d$umi[i]))) else
      c(logor = NA, se = NA, converged = NA)
    a_pat[[length(a_pat) + 1]] <- data.frame(
      variant = variant, gene = g, contrast = paste0(X, "_vs_BDM"), cohort = d$cohort, patient = p,
      stratum = d$stratum[d$pat == p][1], n_BDM = nB, n_X = nX,
      pct_BDM = round(100 * mean(pn$pos[i & d$lab == "BDM"]), 2), pct_X = round(100 * mean(pn$pos[i & d$lab == X]), 2),
      n_pos = npos, n_neg = nneg, evaluable = ev, logor = r[["logor"]], se = r[["se"]], converged = r[["converged"]],
      stringsAsFactors = FALSE)
  }
}
a_pat <- do.call(rbind, a_pat)
tsv(a_pat, "A_patients.tsv")
a_tests <- do.call(rbind, lapply(c("primary", "S1", "S2", "S3"), function(v) {
  src <- if (v == "S1") "S1" else "primary"
  do.call(rbind, lapply(TARGETS, function(g) do.call(rbind, lapply(CONTRASTS, function(X) {
    pt <- a_pat[a_pat$variant == src & a_pat$gene == g & a_pat$contrast == paste0(X, "_vs_BDM"), ]
    cbind(gene = g, contrast = paste0(X, "_vs_BDM"), test_from_patients(pt, v))
  }))))
}))
tsv(add_q_tier(a_tests), "A_tests.tsv")
say("A done %s", format(Sys.time() - t0))

# ---- C: state, within Mono + BDM -------------------------------------------------------------------------
c_pat <- list()
for (variant in c("primary", "S1")) for (g in TARGETS) for (d in D) {
  pn <- posneg(d, g, variant)
  for (p in sort(unique(d$pat))) {
    i <- d$pat == p & d$lab %in% c("Mono", "BDM") & pn$inc
    npos <- sum(pn$pos[i]); nneg <- sum(i) - npos
    ev <- npos >= MIN_POS && nneg >= MIN_NEG
    lu <- log(d$umi[i])
    r1 <- if (ev) glm_logor(pn$pos[i], d$axis_z[i], data.frame(lu = lu)) else c(logor = NA, se = NA, converged = NA)
    r2 <- if (ev) glm_logor(pn$pos[i], d$hyp_z[i], data.frame(ax = d$axis_z[i], lu = lu)) else
      c(logor = NA, se = NA, converged = NA)
    for (tt in list(list("C1_axis", r1), list("C2_hypoxia", r2)))
      c_pat[[length(c_pat) + 1]] <- data.frame(
        variant = variant, gene = g, test = tt[[1]], cohort = d$cohort, patient = p,
        stratum = d$stratum[d$pat == p][1], n_cells = sum(i), n_pos = npos, n_neg = nneg, evaluable = ev,
        logor = tt[[2]][["logor"]], se = tt[[2]][["se"]], converged = tt[[2]][["converged"]], stringsAsFactors = FALSE)
  }
}
c_pat <- do.call(rbind, c_pat)
tsv(c_pat, "C_patients.tsv")
c_tests <- do.call(rbind, lapply(c("primary", "S1", "S2", "S3"), function(v) {
  src <- if (v == "S1") "S1" else "primary"
  do.call(rbind, lapply(TARGETS, function(g) do.call(rbind, lapply(c("C1_axis", "C2_hypoxia"), function(tn) {
    pt <- c_pat[c_pat$variant == src & c_pat$gene == g & c_pat$test == tn, ]
    cbind(gene = g, test = tn, test_from_patients(pt, v))
  }))))
}))
tsv(add_q_tier(c_tests), "C_tests.tsv")
say("C done %s", format(Sys.time() - t0))

# ---- B: positives vs depth-matched negatives, paired pseudobulk ------------------------------------------
b_pat <- list(); PB <- list()
for (variant in c("primary", "S1")) for (g in TARGETS) for (cc in COMPS) for (d in D) {
  pn <- posneg(d, g, variant)
  for (p in sort(unique(d$pat))) {
    i <- which(d$pat == p & d$lab == cc & pn$inc)
    ip <- i[pn$pos[i]]; ineg <- i[!pn$pos[i]]
    ev <- length(ip) >= MIN_POS && length(ineg) >= MIN_NEG
    row <- data.frame(variant = variant, gene = g, comp = cc, cohort = d$cohort, patient = p,
                      stratum = d$stratum[d$pat == p][1], n_cells = length(i), n_pos = length(ip),
                      n_neg = length(ineg), evaluable = ev, n_matched = NA, depth_pos = NA, depth_neg_matched = NA,
                      depth_diff = NA, axis_diff = NA, stringsAsFactors = FALSE)
    if (ev) {
      im <- ineg[match_negatives(d$umi[ip], d$umi[ineg], K_MATCH, SEED)]
      row$n_matched <- length(im)
      row$depth_pos <- round(median(log10(d$umi[ip])), 4)
      row$depth_neg_matched <- round(median(log10(d$umi[im])), 4)
      row$depth_diff <- round(row$depth_pos - row$depth_neg_matched, 4)
      row$axis_diff <- round(mean(d$axis[ip]) - mean(d$axis[im]), 4)
      key <- paste(variant, g, cc, sep = "|")
      PB[[key]][[p]] <- list(cohort = d$cohort, stratum = row$stratum, n_pos = length(ip),
                             pos = Matrix::rowSums(d$cnt[, ip, drop = FALSE]),
                             neg = Matrix::rowSums(d$cnt[, im, drop = FALSE]))
    }
    b_pat[[length(b_pat) + 1]] <- row
  }
}
b_pat <- do.call(rbind, b_pat)
tsv(b_pat, "B_patients.tsv")
say("B pseudobulks done %s", format(Sys.time() - t0))

b_panel <- list(); b_fits <- list(); b_all <- list()
for (variant in c("primary", "S1", "S2", "S3")) for (g in TARGETS) for (cc in COMPS) {
  src <- if (variant == "S1") "S1" else "primary"
  pl <- PB[[paste(src, g, cc, sep = "|")]]
  dropped <- ""
  if (!is.null(pl) && variant == "S2") pl <- pl[vapply(pl, function(z) z$stratum != "rGBM", logical(1))]
  if (!is.null(pl) && variant == "S3" && length(pl)) {
    j <- which.max(vapply(pl, function(z) z$n_pos, numeric(1))); dropped <- names(pl)[j]; pl <- pl[-j]
  }
  k <- length(pl)
  kc <- sapply(COHORTS, function(c) sum(vapply(pl, function(z) z$cohort, character(1)) == c))
  if (k < 2) {
    b_fits[[length(b_fits) + 1]] <- cbind(
      data.frame(variant = variant, gene = g, comp = cc, k = k, stringsAsFactors = FALSE), cc_cols(kc, "k_"),
      data.frame(status = "not fitted (< 2 patients)", n_tested = NA, n_fdr05 = NA, dropped = dropped,
                 stringsAsFactors = FALSE))
    next
  }
  Y <- do.call(cbind, lapply(pl, function(z) cbind(z$neg, z$pos)))
  pats <- rep(names(pl), each = 2); st <- rep(c("neg", "pos"), k)
  coh <- rep(vapply(pl, function(z) z$cohort, character(1)), each = 2)
  Y <- Y[setdiff(rownames(Y), g), , drop = FALSE]
  fit <- fit_pseudobulk(Y, pats, st)
  dirs <- lapply(COHORTS, function(c) {
    j <- coh == c
    if (sum(j) / 2 < MIN_COHORT) return(NULL)
    fit_pseudobulk(Y[, j, drop = FALSE], pats[j], st[j], keep = fit$feature)
  })
  names(dirs) <- COHORTS
  for (c in COHORTS) fit[[paste0("logFC_", c)]] <- if (is.null(dirs[[c]])) NA_real_ else
    dirs[[c]]$logFC[match(fit$feature, dirs[[c]]$feature)]
  b_fits[[length(b_fits) + 1]] <- cbind(
    data.frame(variant = variant, gene = g, comp = cc, k = k, stringsAsFactors = FALSE), cc_cols(kc, "k_"),
    data.frame(status = "fitted", n_tested = nrow(fit), n_fdr05 = sum(fit$FDR < 0.05), dropped = dropped,
               stringsAsFactors = FALSE))
  if (variant == "primary") b_all[[length(b_all) + 1]] <- cbind(gene = g, comp = cc, fit)
  for (pn in names(TAS_PANELS)) {
    gs <- setdiff(TAS_PANELS[[pn]], g)
    f <- fit[fit$feature %in% gs, ]
    f$q_panel <- p.adjust(f$PValue, "BH")
    f$tier <- sapply(seq_len(nrow(f)), function(r) tier_rule(
      k, f$q_panel[r], f$logFC[r], unlist(f[r, paste0("logFC_", COHORTS)]), kc, MIN_PATIENTS, ALPHA, MIN_COHORT))
    nt <- setdiff(gs, f$feature)
    if (length(nt)) f <- rbind(f, cbind(
      data.frame(feature = nt, logFC = NA, logCPM = NA, PValue = NA, FDR = NA, stringsAsFactors = FALSE),
      cc_cols(rep(NA, length(COHORTS)), "logFC_"),
      data.frame(q_panel = NA, tier = "not tested", stringsAsFactors = FALSE)))
    b_panel[[length(b_panel) + 1]] <- cbind(
      data.frame(variant = variant, gene = g, comp = cc, panel = pn, k = k, stringsAsFactors = FALSE),
      cc_cols(kc, "k_"), f)
  }
}
tsv(do.call(rbind, b_fits), "B_fits.tsv")
tsv(do.call(rbind, b_panel), "B_panel.tsv")
tsv(do.call(rbind, b_all), "B_all_primary.tsv")
say("B fits done %s", format(Sys.time() - t0))
say("done %s", format(Sys.time() - t0))
