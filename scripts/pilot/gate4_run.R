# Gate 4 runner: thin command line over gate_lib.R + gate4_rules.R. Dataset-agnostic.
# Usage (repo root):
#   Rscript scripts/pilot/gate4_run.R <rds> <tag> [--labels precomputed|onestep] [--patient-col patient]
#                                     [--rules scripts/pilot/gate4_rules_v2.R]
# v2: if the subcluster labels give no MG/BDM or < 5 evaluable patients in a stratum and FALLBACK_CELL_LEVEL is
#   TRUE, the cell-level call decides there (S2 then reports the subcluster labels); S4 drops S4_EXCLUDE_PATIENTS.
# Input RDS meta: <patient-col>, nCount_RNA; with precomputed also gate_label (MG/BDM/Mono/cDC2/mixed)
#   and optionally score_MG, score_BDM (for S2) and stratum (ndGBM/rGBM; absent -> one stratum "all").
#   With onestep, labels are made here as in Gate 3 R (whole object, seurat_clusters).
# Out: results/pilot/<tag>_gate4_{samples,labels,pct,logor,A,B,C,D,sens}.tsv and <tag>_gate4_run.log.
# Aggregates only (counts, %, medians, per-patient logOR). A tag starting with "mech_" marks a MECHANICAL run.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
args <- commandArgs(trailingOnly = TRUE)
RULES <- if (is.na(match("--rules", args))) "scripts/pilot/gate4_rules_v2.R" else args[match("--rules", args) + 1]
source(RULES)
source("scripts/pilot/gate_lib.R")
PREREG <- if (exists("PREREG_FILES")) PREREG_FILES else "docs/preregistration/gate4_gse182109.md"
if (!exists("LABEL_RULE")) LABEL_RULE <- "top_margin"
if (!exists("CANDIDATE_MIN")) CANDIDATE_MIN <- 0
if (!exists("FALLBACK_CELL_LEVEL")) FALLBACK_CELL_LEVEL <- FALSE
if (!exists("S4_EXCLUDE_PATIENTS")) S4_EXCLUDE_PATIENTS <- character(0)
OUT <- "results/pilot"

if (length(args) < 2) stop("usage: gate4_run.R <rds> <tag> [--labels precomputed|onestep] [--patient-col col]")
opt <- function(name, default) {
  i <- match(name, args)
  if (is.na(i)) default else args[i + 1]
}
RDS <- args[1]
TAG <- args[2]
LABELS <- opt("--labels", "precomputed")
PCOL <- opt("--patient-col", "patient")
stopifnot(LABELS %in% c("precomputed", "onestep"), file.exists(RDS))
MECH <- grepl("^mech_", TAG)

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
sink(file.path(OUT, paste0(TAG, "_gate4_run.log")), split = TRUE)
out_tsv <- function(x, part) {
  write.table(x, file.path(OUT, sprintf("%s_gate4_%s.tsv", TAG, part)), sep = "\t", quote = FALSE, row.names = FALSE)
}
fmt <- function(df, digits = 3) {
  if (is.null(df) || !nrow(df)) return(cat("  (none)\n"))
  s <- lapply(df, function(x) {
    v <- if (is.double(x)) formatC(x, digits = digits, format = "f") else as.character(x)
    v[is.na(x)] <- "NA"
    v
  })
  w <- as.integer(pmax(nchar(names(df)), sapply(s, function(v) max(nchar(v)))))
  line <- function(v) paste(sprintf("%-*s", w, v), collapse = " | ")
  cat(line(names(df)), "\n", sep = "")
  for (r in seq_len(nrow(df))) cat(line(sapply(s, `[`, r)), "\n", sep = "")
}
git <- function(...) tryCatch(system2("git", c(...), stdout = TRUE, stderr = FALSE)[1], error = function(e) NA)

# ---- header -------------------------------------------------------------------------------
if (MECH) cat("*** MECHANICAL RUN: numbers below do not count and must not be read as results ***\n")
cat(sprintf("=== GATE 4 run | tag %s | %s ===\n", TAG, format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat("git HEAD          :", git("rev-parse", "HEAD"), "\n")
for (f in PREREG) {
  cm <- git("log", "-1", shQuote("--format=%H %ci"), "--", f)
  cat("prereg            :", f, "| commit:", if (is.na(cm)) "NOT COMMITTED" else cm,
      "| local edits:", if (system2("git", c("diff", "--quiet", "HEAD", "--", f)) == 0) "none" else "YES", "\n")
}
cat("rules             :", RULES, "| md5:", unname(tools::md5sum(RULES)), "| label rule:", LABEL_RULE,
    "| fallback:", FALLBACK_CELL_LEVEL, "\n")
cat("input             :", normalizePath(RDS), "\n")
cat("labels            :", LABELS, "| patient column:", PCOL, "\n")
cat("R                 :", R.version.string, "\n")
t0 <- Sys.time()

# ---- load and label -----------------------------------------------------------------------
obj <- readRDS(RDS)
DefaultAssay(obj) <- "RNA"
TYPES <- names(LABEL_SETS)
GENES <- unique(c(MODULE, REFERENCES, TARGETS))
miss <- setdiff(GENES, rownames(obj))
if (length(miss)) stop("gate genes missing from rownames: ", paste(miss, collapse = ", "))
md <- obj@meta.data
stopifnot(PCOL %in% names(md), "nCount_RNA" %in% names(md))
score_mg <- score_bdm <- NULL

if (LABELS == "onestep") {
  sets <- c(LABEL_SETS, list(Myeloid = MYELOID_SET))
  cat("label markers missing:", paste(unlist(lapply(sets, setdiff, rownames(obj))), collapse = ", "), "\n")
  sets <- lapply(sets, intersect, rownames(obj))
  obj <- AddModuleScore(obj, features = sets, name = "gate4sc_", seed = SEED)
  sc <- obj@meta.data[, paste0("gate4sc_", seq_along(sets))]
  colnames(sc) <- names(sets)
  cl <- obj$seurat_clusters
  ptprc <- as.numeric(LayerData(obj, assay = "RNA", layer = "counts")["PTPRC", ] > 0)
  mt <- myeloid_clusters(sc$Myeloid, ptprc, cl, MYELOID_MIN_PTPRC_FRAC, MYELOID_MIN_SCORE)
  lt <- label_by_rule(LABEL_RULE, sc, cl, TYPES, LABEL_MARGIN, CANDIDATE_MIN)
  lt$label <- label_onestep(mt, lt)
  tab <- cbind(mt[, c("cluster", "n_cells", "pct_PTPRC", "Myeloid", "myeloid")], lt[, c(TYPES, "margin", "label")])
  cat("\n[LABELS] one-step cluster labels\n")
  fmt(tab, 4)
  out_tsv(tab, "labels")
  lab <- cells_from_clusters(cl, tab$cluster, tab$label)
  score_mg <- sc$MG
  score_bdm <- sc$BDM
} else {
  stopifnot("gate_label" %in% names(md))
  lab <- as.character(md$gate_label)
  if (all(c("score_MG", "score_BDM") %in% names(md))) {
    score_mg <- md$score_MG
    score_bdm <- md$score_BDM
  }
}
pat <- as.character(obj@meta.data[[PCOL]])
umi <- obj$nCount_RNA
stratum <- if ("stratum" %in% names(md)) as.character(md$stratum) else rep("all", ncol(obj))
cnt <- LayerData(obj, assay = "RNA", layer = "counts")
rm(obj, md)
invisible(gc())

# ---- one stratum ----------------------------------------------------------------------------
gate_ab <- function(det, l, p, u, ev) {
  A <- part_a(det, l, p, u, ev, MODULE, A_MIN_PATIENTS, A_PATIENT_FRAC, A_MIN_TERCILES, DROP_FRAC,
              A_MIN_MODULE_PASS)
  lor <- logor_matrix(det, l, p, u, ev)
  B <- part_b(lor, MODULE, REFERENCES, setNames(A$table$pass_A, A$table$gene), B_PATIENT_FRAC, B_MIN_PATIENTS,
              B_MIN_REFS_BEATEN, B_MIN_MODULE_PASS)
  list(A = A, B = B, lor = lor)
}

run_stratum <- function(s) {
  i <- which(stratum == s)
  l <- lab[i]
  p <- pat[i]
  u <- umi[i]
  det <- as.matrix(t(cnt[GENES, i, drop = FALSE] > 0))
  cat(sprintf("\n################ STRATUM %s%s ################\n", s,
              if (s %in% c(PRIMARY_STRATUM, "all")) " (primary, decides)" else " (reported only)"))
  l_sub <- l
  l_cell <- if (is.null(score_mg)) NULL else cell_level_labels(l_sub, score_mg[i], score_bdm[i], TYPES, LABEL_MARGIN)
  sub_ok <- all(c("BDM", "MG") %in% l_sub) && length(evaluable_patients(l_sub, p, MIN_GROUP_CELLS)) >= A_MIN_PATIENTS
  used <- "subcluster"
  if (!sub_ok && FALLBACK_CELL_LEVEL && !is.null(l_cell)) {
    l <- l_cell
    used <- "cell-level (fallback, v2 row 2)"
  }
  cat("labelling that decides in this stratum:", used, "\n")

  pc <- patient_counts(l, p, c(TYPES, setdiff(sort(unique(l)), TYPES)))
  ev <- evaluable_patients(l, p, MIN_GROUP_CELLS)
  pc$evaluable <- pc$patient %in% ev
  pc$reason <- ifelse(pc$evaluable, "", paste0(ifelse(pc$n_BDM < MIN_GROUP_CELLS, "BDM<50 ", ""),
                                               ifelse(pc$n_MG < MIN_GROUP_CELLS, "MG<50", "")))
  has_groups <- all(c("BDM", "MG") %in% l)
  evaluable <- has_groups && length(ev) >= A_MIN_PATIENTS
  cat("\n[SAMPLES] patients x label (cells); evaluable = >= 50 BDM and >= 50 MG\n")
  fmt(pc)
  cat(sprintf("evaluable patients: %d (need >= %d); MG and BDM both present: %s -> %s\n", length(ev),
              A_MIN_PATIENTS, has_groups, if (evaluable) "EVALUABLE" else "NOT EVALUABLE"))

  pos <- pos_table(det, l, p, TYPES)
  pct <- pct_from_pos(pos, GENES)
  cat("\n[PCT] % cells > 0 by patient x label\n")
  fmt(pct, 2)

  ab <- gate_ab(det, l, p, u, ev)
  A <- ab$A
  B <- ab$B
  cat("\n[A] replication of direction (module genes decide; others reported)\n")
  fmt(A$table)
  cat(sprintf("Gate A: module genes passing = %d/%d (need %d) -> %s\n", A$n_pass, length(MODULE),
              A_MIN_MODULE_PASS, if (A$pass) "PASS" else "FAIL"))
  dropped <- A$table$gene[A$table$in_module & A$table$drop %in% TRUE]
  cat("per-gene drop rule (BDM > MG in < 2/3 of evaluable patients):",
      if (length(dropped)) paste(dropped, collapse = ", ") else "none dropped", "\n")

  cat("\n[LOGOR] depth-adjusted logOR (BDM vs MG) per evaluable patient; NA = not evaluable for the gene\n")
  lor_df <- data.frame(patient = rownames(ab$lor), ab$lor, check.names = FALSE, row.names = NULL)
  fmt(lor_df)

  cat("\n[B] beyond the lineage: D = logOR(gene) - logOR(reference)\n")
  fmt(B$pairs)
  fmt(B$genes)
  cat(sprintf("Gate B: module genes passing B = %d/%d (need %d) -> %s\n", B$n_pass, length(MODULE),
              B_MIN_MODULE_PASS, if (B$pass) "PASS" else "FAIL"))

  # Part C: matched background
  m <- i[!is.na(l_sub) & l_sub != "non-myeloid"]
  x <- cnt[, m, drop = FALSE]
  det_frac <- Matrix::rowSums(x > 0) / ncol(x)
  rm(x)
  bgs <- lapply(setNames(MODULE, MODULE), function(g) select_background(det_frac, g, PANEL, C_N_BACKGROUND,
                                                                         C_MIN_DETECT_FRAC, C_RANK_WINDOW_FRAC, SEED))
  allbg <- sort(unique(unlist(bgs)))
  j <- i[p %in% ev & l %in% c("BDM", "MG")]
  stat_mod <- median_logor(ab$lor)
  ctab <- NULL
  if (length(allbg) && length(j)) {
    dbg <- as.matrix(t(cnt[allbg, j, drop = FALSE] > 0))
    stat_bg <- median_logor(logor_matrix(dbg, lab[j], pat[j], umi[j], ev))
    ctab <- do.call(rbind, lapply(MODULE, function(g) {
      sb <- stat_bg[bgs[[g]]]
      pc_ <- c_percentile(stat_mod[g], sb)
      data.frame(gene = g, myeloid_det_frac = unname(det_frac[g]), n_background = length(bgs[[g]]),
                 n_bg_with_stat = sum(!is.na(sb)), median_logOR = unname(stat_mod[g]),
                 bg_median_logOR = stats::median(sb, na.rm = TRUE), percentile = pc_,
                 ge_90th = !is.na(pc_) && pc_ >= C_PERCENTILE, stringsAsFactors = FALSE)
    }))
  }
  cat("\n[C] matched background (reported, not gating); statistic = median over evaluable patients of logOR\n")
  fmt(ctab)

  # Part D
  d1 <- part_d1(pos, "CLEC10A", "cDC2", c("BDM", "Mono", "MG"), D1_MIN_CDC2, D1_MIN_OTHER, D_PATIENT_FRAC)
  d1p <- if (is.null(d1$table)) character(0) else d1$table$patient
  d2 <- part_d2(pos, "CLEC10A", d1p, c("BDM", "Mono"), "cDC2", D_PATIENT_FRAC)
  d4 <- part_d4(pos, "ASGR2", "BDM", MIN_GROUP_CELLS, D4_MIN_PCT, D4_MIN_PATIENTS)
  d3 <- A$table[A$table$gene == "CLEC10A", ]
  cat("\n[D] CLEC10A and ASGR2 (predictions, reported)\n")
  cat("D1 CLEC10A % highest in cDC2 (patients with >= 30 cDC2 and >= 50 BDM, Mono, MG):\n")
  fmt(d1$table, 2)
  cat(sprintf("D1: %d/%d patients (need %d) -> %s\n", d1$wins, d1$n, d1$needed,
              if (d1$n == 0) "NOT EVALUABLE" else if (d1$pass) "PASS" else "FAIL"))
  cat("D2 CLEC10A+ cells in BDM + Mono vs cDC2 (D1 patients):\n")
  fmt(d2$table)
  cat(sprintf("D2: pooled %d vs %d (%s); per patient %d/%d (need %d) -> %s\n", as.integer(d2$pooled_sources),
              as.integer(d2$pooled_target), if (d2$pooled) "sources > cDC2" else "sources <= cDC2", d2$wins, d2$n,
              d2$needed, if (d2$n == 0) "NOT EVALUABLE" else if (d2$pass) "PASS" else "FAIL"))
  cat(sprintf("D3 CLEC10A BDM > MG (Part A row): %d/%d patients, terciles %s, pass_A %s\n", d3$bdm_gt_mg_pts,
              d3$evaluable_pts, d3$terciles_bdm_gt_mg, d3$pass_A))
  cat("D4 ASGR2 % > 0 in BDM (patients with >= 50 BDM):\n")
  fmt(d4$table, 2)
  cat(sprintf("D4: %d patients >= %d%% (need %d) -> %s\n", d4$patients_ok, D4_MIN_PCT, D4_MIN_PATIENTS,
              if (d4$pass) "PASS" else "FAIL (ASGR2 stays a stated mRNA limit; ASGR1 its proxy)"))
  dtab <- rbind(
    data.frame(part = "D1", n = d1$n, wins = d1$wins, needed = d1$needed, pass = d1$pass),
    data.frame(part = "D2", n = d2$n, wins = d2$wins, needed = d2$needed, pass = d2$pass),
    data.frame(part = "D3", n = d3$evaluable_pts, wins = d3$bdm_gt_mg_pts, needed = d3$needed, pass = d3$pass_A),
    data.frame(part = "D4", n = d4$n, wins = d4$patients_ok, needed = D4_MIN_PATIENTS, pass = d4$pass))

  # Sensitivity labellings
  sens <- list()
  sens$S1 <- list(lab = merge_labels(l, "Mono", "BDM"), keep = TRUE)
  if (used == "subcluster" && !is.null(l_cell)) sens$S2 <- list(lab = l_cell, keep = TRUE)
  if (used != "subcluster") sens$S2_subcluster <- list(lab = l_sub, keep = TRUE)
  if (length(S4_EXCLUDE_PATIENTS) && any(p %in% S4_EXCLUDE_PATIENTS))
    sens$S4 <- list(lab = l, keep = !p %in% S4_EXCLUDE_PATIENTS)
  cat("\n[SENS] sensitivity labellings (reported, never decide)\n")
  stab <- NULL
  for (nm in names(sens)) {
    k <- sens[[nm]]$keep
    if (length(k) == 1) k <- rep(TRUE, length(p))
    ls <- sens[[nm]]$lab[k]
    evs <- evaluable_patients(ls, p[k], MIN_GROUP_CELLS)
    r <- gate_ab(det[k, , drop = FALSE], ls, p[k], u[k], evs)
    cat(sprintf("%s: evaluable patients %d\n", nm, length(evs)))
    t_ <- merge(r$A$table[r$A$table$in_module, c("gene", "evaluable_pts", "bdm_gt_mg_pts", "needed",
                                                 "terciles_bdm_gt_mg", "pass_A", "drop")],
                r$B$genes[, c("gene", "refs_beaten", "pass_B")], by = "gene", sort = FALSE)
    fmt(t_)
    cat(sprintf("%s: Gate A %d/3 -> %s; Gate B %d/3 -> %s\n", nm, r$A$n_pass, if (r$A$pass) "PASS" else "FAIL",
                r$B$n_pass, if (r$B$pass) "PASS" else "FAIL"))
    stab <- rbind(stab, cbind(labelling = nm, evaluable_patients = length(evs), t_,
                              gate_A = r$A$pass, gate_B = r$B$pass))
  }
  if (is.null(l_cell)) cat("S2: not run (no score_MG / score_BDM in input)\n")
  if (!"S4" %in% names(sens)) cat("S4: not run (no S4 patients in this stratum or none listed in rules)\n")
  cat("S3: not run (no author labels in input)\n")

  dec <- decide(evaluable, A$pass, B$pass)
  cat("\n[DECISION]", s, "| decided by:", used, "\n")
  cat(sprintf("Gate A: %s (%d/3)\nGate B: %s (%d/3)\nbranch: %s\ndropped by per-gene rule: %s\n",
              if (A$pass) "PASS" else "FAIL", A$n_pass, if (B$pass) "PASS" else "FAIL", B$n_pass,
              if (evaluable) dec else decide(FALSE, FALSE, FALSE),
              if (length(dropped)) paste(dropped, collapse = ", ") else "none"))

  tag_s <- function(df) if (is.null(df)) NULL else cbind(stratum = s, df)
  list(samples = tag_s(pc), pct = tag_s(pct), A = tag_s(A$table), logor = tag_s(lor_df),
       B = tag_s(cbind(B$pairs, gate_B = B$pass)), Bg = tag_s(B$genes), C = tag_s(ctab), D = tag_s(dtab),
       sens = tag_s(stab), decision = data.frame(stratum = s, labelling = used, evaluable = evaluable, gate_A = A$pass,
                                                 gate_B = B$pass, branch = dec, dropped = paste(dropped, collapse = ",")))
}

strata <- intersect(c(PRIMARY_STRATUM, SECOND_STRATUM, "all"), unique(stratum))
other <- setdiff(unique(stratum), c(strata, EXCLUDED_CLASSES))
if (length(other)) cat("strata not run (not in rules):", paste(other, collapse = ", "), "\n")
res <- lapply(strata, run_stratum)
for (part in c("samples", "pct", "A", "logor", "B", "C", "D", "sens", "decision")) {
  x <- do.call(rbind, lapply(res, `[[`, part))
  if (part == "B") x <- merge(x, do.call(rbind, lapply(res, `[[`, "Bg"))[, c("stratum", "gene", "pass_B")],
                              by = c("stratum", "gene"), sort = FALSE)
  if (!is.null(x)) out_tsv(x, part)
}
cat(sprintf("\nruntime: %.1f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
if (MECH) cat("*** MECHANICAL RUN: numbers above do not count ***\n")
cat("=== END ===\n")
sink()
