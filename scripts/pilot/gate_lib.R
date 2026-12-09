# Pure functions for Gate 4 (docs/preregistration/gate4_gse182109.md). One function per rule.
# No I/O, no global variables: every threshold is an argument (values live in gate4_rules.R).
# Deterministic: the only random step (Part C background draw) restores the caller's RNG state.
# Adapted from scripts/pilot/gse162631_replication.R (Gate 3 R), which is left untouched.
# Conventions: `det` = cells x genes logical matrix (raw counts > 0); `lab`, `pat`, `umi` = per-cell vectors.

# ceiling(frac x n), e.g. ceiling(0.75 x 5) = 4 (§5, §6, §8)
needed_count <- function(n, frac) as.integer(ceiling(frac * n))

# §3 step 1: per-cluster myeloid call (>= min_ptprc of cells PTPRC > 0 AND mean Myeloid score > min_score)
myeloid_clusters <- function(myeloid_score, ptprc_pos, cl, min_ptprc, min_score) {
  cl <- as.character(cl)
  ids <- sort_ids(unique(cl))
  n <- as.integer(table(cl)[ids])
  pct <- as.numeric(tapply(ptprc_pos, cl, mean)[ids])
  sc <- as.numeric(tapply(myeloid_score, cl, mean)[ids])
  data.frame(cluster = ids, n_cells = n, pct_PTPRC = pct, Myeloid = sc,
             myeloid = pct >= min_ptprc & sc > min_score, stringsAsFactors = FALSE)
}

# §3 labels: subcluster label = top mean score; top - second < margin -> "mixed"
label_clusters <- function(sc, cl, types, margin) {
  cl <- as.character(cl)
  ids <- sort_ids(unique(cl))
  m <- sapply(types, function(t) as.numeric(tapply(sc[[t]], cl, mean)[ids]))
  m <- matrix(m, nrow = length(ids), dimnames = list(ids, types))
  srt <- t(apply(m, 1, sort, decreasing = TRUE))
  top <- types[max.col(m, ties.method = "first")]
  out <- data.frame(cluster = ids, n_cells = as.integer(table(cl)[ids]), m, check.names = FALSE,
                    stringsAsFactors = FALSE)
  out$top <- top
  out$margin <- srt[, 1] - srt[, 2]
  out$label <- ifelse(out$margin < margin, "mixed", top)
  rownames(out) <- NULL
  out
}

# v2 row 1: only types with mean score > min_score are candidates; label = top candidate;
# another candidate within margin -> "mixed"; no candidate -> "unassigned"
label_clusters_pos <- function(sc, cl, types, margin, min_score) {
  out <- label_clusters(sc, cl, types, margin)
  m <- as.matrix(out[, types, drop = FALSE])
  lab <- character(nrow(m))
  mg <- rep(NA_real_, nrow(m))
  for (r in seq_len(nrow(m))) {
    cand <- sort(m[r, m[r, ] > min_score], decreasing = TRUE)
    if (!length(cand)) { lab[r] <- "unassigned"; next }
    if (length(cand) > 1) mg[r] <- unname(cand[1] - cand[2])
    lab[r] <- if (!is.na(mg[r]) && mg[r] < margin) "mixed" else names(cand)[1]
  }
  out$n_candidates <- as.integer(rowSums(m > min_score))
  out$margin <- mg
  out$label <- lab
  out
}

# choose the labelling rule named in the rules file (v1 default: top score margin)
label_by_rule <- function(rule, sc, cl, types, margin, min_score = 0) {
  if (identical(rule, "positive_candidates")) label_clusters_pos(sc, cl, types, margin, min_score)
  else label_clusters(sc, cl, types, margin)
}

sort_ids <- function(x) {
  num <- suppressWarnings(as.numeric(x))
  if (!anyNA(num)) x[order(num)] else sort(x)
}

# Map a cluster table back to cells
cells_from_clusters <- function(cl, ids, labels) labels[match(as.character(cl), as.character(ids))]

# One-step labelling (Gate 3 R): non-myeloid clusters get "non-myeloid", the rest their label
label_onestep <- function(myel_tab, lab_tab) {
  lab <- lab_tab$label[match(myel_tab$cluster, lab_tab$cluster)]
  ifelse(myel_tab$myeloid, lab, "non-myeloid")
}

# S2 (Gate 3 R sensitivity): cell-level MG/BDM call inside myeloid cells by score difference
cell_level_labels <- function(lab, score_mg, score_bdm, types, margin) {
  myel <- lab %in% c(types, "mixed", "unassigned")
  dd <- score_mg - score_bdm
  keep <- setdiff(types, c("MG", "BDM"))
  ifelse(myel & dd > margin, "MG", ifelse(myel & dd < -margin, "BDM", ifelse(lab %in% keep, lab, "other")))
}

# S1: merge one label into another (e.g. Mono -> BDM)
merge_labels <- function(lab, from, to) ifelse(lab %in% from, to, lab)

# Positive-cell counts per patient x label (aggregates only). Returns long table.
pos_table <- function(det, lab, pat, types) {
  keep <- lab %in% types
  key <- interaction(pat[keep], lab[keep], drop = TRUE, sep = "\r")
  pos <- rowsum(det[keep, , drop = FALSE] * 1, key, reorder = TRUE)
  n <- as.integer(table(key)[rownames(pos)])
  parts <- do.call(rbind, strsplit(rownames(pos), "\r", fixed = TRUE))
  out <- data.frame(patient = parts[, 1], type = parts[, 2], n_cells = n, stringsAsFactors = FALSE)
  cbind(out, as.data.frame(pos, row.names = NULL))
}

# % > 0 from a pos_table
pct_from_pos <- function(pos, genes) {
  out <- pos[, c("patient", "type", "n_cells")]
  for (g in genes) out[[g]] <- 100 * pos[[g]] / pos$n_cells
  out
}

# §4: evaluable patients for a BDM vs MG comparison (>= min_cells in both groups)
patient_counts <- function(lab, pat, groups = c("BDM", "MG")) {
  pts <- sort(unique(pat))
  out <- data.frame(patient = pts, stringsAsFactors = FALSE)
  for (g in groups) out[[paste0("n_", g)]] <- as.integer(sapply(pts, function(p) sum(pat == p & lab == g)))
  out
}
evaluable_patients <- function(lab, pat, min_cells, groups = c("BDM", "MG")) {
  pc <- patient_counts(lab, pat, groups)
  ok <- Reduce(`&`, lapply(groups, function(g) pc[[paste0("n_", g)]] >= min_cells))
  pc$patient[ok]
}

# §4: separation = gene all 0 or all > 0 among a patient's BDM + MG cells -> not evaluable for that gene
separated <- function(y) all(y) || !any(y)

# §4: depth-adjusted log-odds ratio, detected ~ is_BDM + log(nCount_RNA), binomial
logor_one <- function(y, is_bdm, umi) {
  if (separated(y)) return(c(logor = NA_real_, converged = NA_real_))
  x <- cbind(1, as.numeric(is_bdm), log(umi))
  fit <- suppressWarnings(stats::glm.fit(x, as.numeric(y), family = stats::binomial()))
  c(logor = unname(fit$coefficients[2]), converged = as.numeric(fit$converged))
}

# §4: logOR of one gene in each evaluable patient (NA = not evaluable for that gene)
logor_by_patient <- function(y, lab, pat, umi, patients) {
  if (!length(patients)) return(data.frame(patient = character(0), logor = numeric(0), converged = numeric(0)))
  res <- t(sapply(patients, function(p) {
    i <- pat == p & lab %in% c("BDM", "MG")
    logor_one(y[i], lab[i] == "BDM", umi[i])
  }))
  data.frame(patient = patients, logor = res[, "logor"], converged = res[, "converged"],
             stringsAsFactors = FALSE, row.names = NULL)
}

# patients x genes logOR matrix
logor_matrix <- function(det, lab, pat, umi, patients) {
  if (!length(patients)) return(matrix(NA_real_, 0, ncol(det), dimnames = list(NULL, colnames(det))))
  m <- sapply(colnames(det), function(g) logor_by_patient(det[, g], lab, pat, umi, patients)$logor)
  matrix(m, nrow = length(patients), dimnames = list(patients, colnames(det)))
}

# §5: Part A for one gene
part_a_gene <- function(y, lab, pat, umi, patients, min_patients, frac, min_terciles, drop_frac) {
  win <- 0L
  ev <- character(0)
  for (p in patients) {
    i <- pat == p & lab %in% c("BDM", "MG")
    if (separated(y[i])) next
    ev <- c(ev, p)
    win <- win + as.integer(mean(y[pat == p & lab == "BDM"]) > mean(y[pat == p & lab == "MG"]))
  }
  n <- length(ev)
  terc <- NA_integer_
  idx <- which(pat %in% ev & lab %in% c("BDM", "MG"))
  if (n > 0 && all(c("BDM", "MG") %in% lab[idx])) {
    u <- umi[idx]
    cuts <- cut(u, unique(stats::quantile(u, c(0, 1 / 3, 2 / 3, 1))), include.lowest = TRUE)
    d <- tapply(y[idx], list(cuts, lab[idx]), mean)
    terc <- as.integer(sum(d[, "BDM"] > d[, "MG"], na.rm = TRUE))
  }
  need <- needed_count(n, frac)
  data.frame(evaluable_pts = n, excluded_separation = length(patients) - n, bdm_gt_mg_pts = win,
             needed = need, terciles_bdm_gt_mg = terc,
             pass_A = n >= min_patients && win >= need && !is.na(terc) && terc >= min_terciles,
             drop = if (n > 0) win / n < drop_frac else NA)
}

# §5: Part A over genes; gate passes if >= min_module_pass module genes pass
part_a <- function(det, lab, pat, umi, patients, module, min_patients, frac, min_terciles, drop_frac,
                   min_module_pass) {
  tab <- do.call(rbind, lapply(colnames(det), function(g) {
    cbind(data.frame(gene = g, in_module = g %in% module, stringsAsFactors = FALSE),
          part_a_gene(det[, g], lab, pat, umi, patients, min_patients, frac, min_terciles, drop_frac))
  }))
  tab$drop[!tab$in_module] <- NA
  n_pass <- sum(tab$pass_A[tab$in_module])
  list(table = tab, n_pass = n_pass, pass = n_pass >= min_module_pass)
}

# §6: Part B. lor = patients x genes logOR matrix; a_pass = named logical (Part A per gene)
part_b <- function(lor, module, refs, a_pass, frac, min_patients, min_refs, min_module_pass) {
  pairs <- do.call(rbind, lapply(module, function(g) do.call(rbind, lapply(refs, function(r) {
    d <- lor[, g] - lor[, r]
    d <- d[!is.na(d)]
    n <- length(d)
    need <- needed_count(n, frac)
    data.frame(gene = g, reference = r, n_pts = n, d_pos_pts = sum(d > 0), needed = need,
               median_D = if (n) stats::median(d) else NA_real_,
               beats = n >= min_patients && sum(d > 0) >= need, stringsAsFactors = FALSE)
  }))))
  genes <- data.frame(gene = module, pass_A = unname(a_pass[module]),
                      refs_beaten = as.integer(sapply(module, function(g) sum(pairs$beats[pairs$gene == g]))),
                      stringsAsFactors = FALSE)
  genes$pass_B <- genes$pass_A & genes$refs_beaten >= min_refs
  n_pass <- sum(genes$pass_B)
  list(pairs = pairs, genes = genes, n_pass = n_pass, pass = n_pass >= min_module_pass)
}

# §7: background genes for one module gene. det_frac = named myeloid-wide detection fraction (all genes).
select_background <- function(det_frac, target, exclude, n, min_detect, window_frac, seed) {
  elig <- det_frac[det_frac >= min_detect & !(names(det_frac) %in% c(exclude, target))]
  all <- c(elig, det_frac[target])
  all <- all[order(all, names(all))]
  pos <- match(target, names(all))
  w <- ceiling(window_frac * length(all))
  win <- names(all)[max(1, pos - w):min(length(all), pos + w)]
  cand <- sort(setdiff(win, target))
  if (length(cand) <= n) return(cand)
  had <- exists(".Random.seed", envir = globalenv())
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  sort(sample(cand, n))
}

# §7: percentile of the module gene's statistic among background statistics
c_percentile <- function(stat_target, stat_bg) {
  bg <- stat_bg[!is.na(stat_bg)]
  if (is.na(stat_target) || !length(bg)) return(NA_real_)
  100 * mean(bg < stat_target)
}

# median over patients of logOR, per gene (NA if no evaluable patient)
median_logor <- function(lor) apply(lor, 2, function(v) if (all(is.na(v))) NA_real_ else stats::median(v, na.rm = TRUE))

# §8 D1: gene % highest in target type vs each other type, per eligible patient
part_d1 <- function(pos, gene, target, others, min_target, min_other, frac) {
  pts <- sort(unique(pos$patient))
  rows <- lapply(pts, function(p) {
    s <- pos[pos$patient == p, ]
    n <- setNames(s$n_cells, s$type)
    k <- setNames(s[[gene]], s$type)
    ok <- !is.na(n[target]) && n[target] >= min_target && all(!is.na(n[others])) && all(n[others] >= min_other)
    if (!ok) return(NULL)
    pct <- 100 * k / n
    data.frame(patient = p, pct_target = unname(pct[target]), max_other = max(pct[others]),
               highest_in_target = all(pct[target] > pct[others]), stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows)
  n <- if (is.null(tab)) 0L else nrow(tab)
  win <- if (n) sum(tab$highest_in_target) else 0L
  list(table = tab, n = n, wins = win, needed = needed_count(n, frac), pass = n > 0 && win >= needed_count(n, frac))
}

# §8 D2: positive cells summed over source types exceed target type, pooled and per patient
part_d2 <- function(pos, gene, patients, sources, target, frac) {
  s <- pos[pos$patient %in% patients, ]
  src <- sapply(patients, function(p) sum(s[[gene]][s$patient == p & s$type %in% sources]))
  tgt <- sapply(patients, function(p) sum(s[[gene]][s$patient == p & s$type == target]))
  n <- length(patients)
  win <- sum(src > tgt)
  pooled <- sum(src) > sum(tgt)
  list(table = data.frame(patient = patients, pos_sources = as.integer(src), pos_target = as.integer(tgt),
                          stringsAsFactors = FALSE),
       pooled_sources = sum(src), pooled_target = sum(tgt), pooled = pooled, n = n, wins = win,
       needed = needed_count(n, frac), pass = n > 0 && pooled && win >= needed_count(n, frac))
}

# §8 D4: % > 0 in a group >= min_pct in >= min_patients patients (groups with >= min_cells)
part_d4 <- function(pos, gene, group, min_cells, min_pct, min_patients) {
  s <- pos[pos$type == group & pos$n_cells >= min_cells, ]
  pct <- 100 * s[[gene]] / s$n_cells
  k <- sum(pct >= min_pct)
  list(table = data.frame(patient = s$patient, n_cells = s$n_cells, pct = pct, stringsAsFactors = FALSE),
       n = nrow(s), patients_ok = k, pass = k >= min_patients)
}

# §9: decision branch
decide <- function(evaluable, a_pass, b_pass) {
  if (!evaluable) return("NOT EVALUABLE -> no ADR change; next candidate = glioma cohort atlas or GSE235676")
  if (!a_pass) return("A fails -> ADR 0002 overturned -> blind skeptic pass + ADR 0003")
  if (!b_pass) return("A passes, B fails -> reframe as lectins that mark the BDM lineage -> ADR 0003")
  "A passes, B passes -> ADR 0002 strengthened -> write-up"
}
