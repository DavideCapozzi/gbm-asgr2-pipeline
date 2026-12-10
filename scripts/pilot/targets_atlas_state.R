# ASGR2 / CLEC10A: atlas (A), within-compartment profile (B), monocyte -> macrophage state (C).
# Rules: docs/preregistration/targets_atlas_state.md (v1). Pure functions: scripts/pilot/tas_lib.R.
# Dataset-independent: each cohort is loaded into list(cohort, cnt, lab, pat, umi, stratum); the analyses
# never look at the cohort name except for the S2 rule (drop rGBM) and the per-cohort direction.
# Aggregates only in outputs (per patient x compartment); no barcodes, no per-cell values.
# Run (repo root, background): /usr/bin/time -v Rscript scripts/pilot/targets_atlas_state.R
# Out: results/pilot/tas_*.tsv, results/pilot/tas_run.log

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
COHORTS <- c("GSE182109", "GSE162631")

LOG <- file.path(OUT, "tas_run.log")
cat(sprintf("targets_atlas_state.R run %s\n", format(Sys.time())), file = LOG)
say <- function(...) { m <- sprintf(...); cat(m, "\n"); cat(m, "\n", file = LOG, append = TRUE) }
tsv <- function(x, f) write.table(x, file.path(OUT, f), sep = "\t", quote = FALSE, row.names = FALSE)
t0 <- Sys.time()
say("fix 1 (2026-12-10): B per-cohort patient counts used sapply on an empty list -> vapply; no rule changed")

# ---- load ----------------------------------------------------------------------------------------------
load_cohort <- function(ds) {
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
universe <- Reduce(intersect, lapply(D, function(d) rownames(d$cnt)))
say("genes in both cohorts: %d", length(universe))
for (d in D) say("%s: %d cells in %s; patients %d", d$cohort, ncol(d$cnt), paste(COMPS, collapse = "/"),
                 length(unique(d$pat)))

# gene presence (sets and panels)
pres <- do.call(rbind, lapply(c(names(TAS_SETS), names(TAS_PANELS)), function(s) {
  g <- c(TAS_SETS, TAS_PANELS)[[s]]
  data.frame(set = s, gene = g, sapply(D, function(d) g %in% rownames(d$cnt)), stringsAsFactors = FALSE)
}))
tsv(pres, "tas_genesets.tsv")
miss <- pres[!apply(pres[, COHORTS], 1, all), ]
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
tsv(ax, "tas_axis_by_comp.tsv")
say("scores done %s", format(Sys.time() - t0))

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
  data.frame(variant = variant, k_eval = sum(pt$evaluable), k_used = m[["k"]], est = m[["est"]], se = m[["se"]],
             p = m[["p"]], tau2 = m[["tau2"]],
             est_GSE182109 = bc[[1]][["est"]], k_GSE182109 = bc[[1]][["k"]],
             est_GSE162631 = bc[[2]][["est"]], k_GSE162631 = bc[[2]][["k"]],
             n_extreme = sum(abs(u$logor) > 10), dropped = dropped, stringsAsFactors = FALSE)
}
add_q_tier <- function(tt) {
  tt$q <- NA_real_; tt$tier <- NA_character_
  for (v in unique(tt$variant)) {
    i <- tt$variant == v
    tt$q[i] <- p.adjust(tt$p[i], "BH")
  }
  tt$tier <- sapply(seq_len(nrow(tt)), function(r) tier_rule(
    tt$k_used[r], tt$q[r], tt$est[r], c(tt$est_GSE182109[r], tt$est_GSE162631[r]),
    c(tt$k_GSE182109[r], tt$k_GSE162631[r]), MIN_PATIENTS, ALPHA, MIN_COHORT))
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
tsv(a_pat, "tas_A_patients.tsv")
a_tests <- do.call(rbind, lapply(c("primary", "S1", "S2", "S3"), function(v) {
  src <- if (v == "S1") "S1" else "primary"
  do.call(rbind, lapply(TARGETS, function(g) do.call(rbind, lapply(CONTRASTS, function(X) {
    pt <- a_pat[a_pat$variant == src & a_pat$gene == g & a_pat$contrast == paste0(X, "_vs_BDM"), ]
    cbind(gene = g, contrast = paste0(X, "_vs_BDM"), test_from_patients(pt, v))
  }))))
}))
tsv(add_q_tier(a_tests), "tas_A_tests.tsv")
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
tsv(c_pat, "tas_C_patients.tsv")
c_tests <- do.call(rbind, lapply(c("primary", "S1", "S2", "S3"), function(v) {
  src <- if (v == "S1") "S1" else "primary"
  do.call(rbind, lapply(TARGETS, function(g) do.call(rbind, lapply(c("C1_axis", "C2_hypoxia"), function(tn) {
    pt <- c_pat[c_pat$variant == src & c_pat$gene == g & c_pat$test == tn, ]
    cbind(gene = g, test = tn, test_from_patients(pt, v))
  }))))
}))
tsv(add_q_tier(c_tests), "tas_C_tests.tsv")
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
tsv(b_pat, "tas_B_patients.tsv")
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
    b_fits[[length(b_fits) + 1]] <- data.frame(variant = variant, gene = g, comp = cc, k = k,
      k_GSE182109 = kc[[1]], k_GSE162631 = kc[[2]], status = "not fitted (< 2 patients)", n_tested = NA,
      n_fdr05 = NA, dropped = dropped, stringsAsFactors = FALSE)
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
  b_fits[[length(b_fits) + 1]] <- data.frame(variant = variant, gene = g, comp = cc, k = k,
    k_GSE182109 = kc[[1]], k_GSE162631 = kc[[2]], status = "fitted", n_tested = nrow(fit),
    n_fdr05 = sum(fit$FDR < 0.05), dropped = dropped, stringsAsFactors = FALSE)
  if (variant == "primary") b_all[[length(b_all) + 1]] <- cbind(gene = g, comp = cc, fit)
  for (pn in names(TAS_PANELS)) {
    gs <- setdiff(TAS_PANELS[[pn]], g)
    f <- fit[fit$feature %in% gs, ]
    f$q_panel <- p.adjust(f$PValue, "BH")
    f$tier <- sapply(seq_len(nrow(f)), function(r) tier_rule(
      k, f$q_panel[r], f$logFC[r], c(f$logFC_GSE182109[r], f$logFC_GSE162631[r]), kc, MIN_PATIENTS, ALPHA, MIN_COHORT))
    nt <- setdiff(gs, f$feature)
    if (length(nt)) f <- rbind(f, data.frame(feature = nt, logFC = NA, logCPM = NA, PValue = NA, FDR = NA,
                                             logFC_GSE182109 = NA, logFC_GSE162631 = NA, q_panel = NA,
                                             tier = "not tested", stringsAsFactors = FALSE))
    b_panel[[length(b_panel) + 1]] <- cbind(variant = variant, gene = g, comp = cc, panel = pn, k = k,
                                            k_GSE182109 = kc[[1]], k_GSE162631 = kc[[2]], f)
  }
}
tsv(do.call(rbind, b_fits), "tas_B_fits.tsv")
tsv(do.call(rbind, b_panel), "tas_B_panel.tsv")
tsv(do.call(rbind, b_all), "tas_B_all_primary.tsv")
say("B fits done %s", format(Sys.time() - t0))
say("done %s", format(Sys.time() - t0))
