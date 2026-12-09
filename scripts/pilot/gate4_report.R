# Gate 4 report writer: reads only the output files of a Gate 4 run (TSVs and logs in results/pilot/) and
# writes a plain-ASCII report. No number is typed by hand: every value comes from a file read here.
# Usage (repo root):
#   Rscript scripts/pilot/gate4_report.R [tag] [prep_prefix] [out]
#   defaults: gse182109_v2  gse182109_v2_prep_  results/pilot/gse182109_gate4_v2_report.txt
# Inputs (results/pilot/):
#   <tag>_gate4_{samples,labels?,pct,A,logor,B,C,D,sens,decision}.tsv, <tag>_gate4_run.log, <tag>_gate4_time.txt
#   <prep_prefix>{labels,cells,cells_cell_level,step1_clusters}.tsv, <prep_prefix>time.txt, <prep_prefix>.. log
#   gse182109_samples.tsv (GEO sample sheet), <tag>_tests.log, <tag>_fixes.txt (one line per bug fix; absent = none)
# Aggregates only (counts, %, medians, per-patient logOR).

args <- commandArgs(trailingOnly = TRUE)
TAG <- if (length(args) >= 1) args[1] else "gse182109_v2"
PREP <- if (length(args) >= 2) args[2] else "gse182109_v2_prep_"
OUTF <- if (length(args) >= 3) args[3] else "results/pilot/gse182109_gate4_v2_report.txt"
D <- "results/pilot"
f_ <- function(...) file.path(D, paste0(...))
rd <- function(path) {
  if (!file.exists(path)) return(NULL)
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
}
gt <- function(part) rd(f_(TAG, "_gate4_", part, ".tsv"))
lines_of <- function(path) if (file.exists(path)) readLines(path, warn = FALSE) else character(0)

out <- character(0)
w <- function(...) out <<- c(out, paste0(...))
tab <- function(df, digits = 3, indent = "") {
  if (is.null(df) || !nrow(df)) return(w(indent, "(none)"))
  s <- lapply(df, function(x) {
    v <- if (is.double(x)) formatC(x, digits = digits, format = "f") else as.character(x)
    v[is.na(x)] <- "NA"
    v
  })
  wd <- as.integer(pmax(nchar(names(df)), sapply(s, function(v) max(nchar(v)))))
  line <- function(v) sub(" +$", "", paste(sprintf("%-*s", wd, v), collapse = " | "))
  w(indent, line(names(df)))
  for (r in seq_len(nrow(df))) w(indent, line(sapply(s, `[`, r)))
}
grab <- function(x, pattern) {
  v <- grep(pattern, x, value = TRUE)
  if (length(v)) trimws(v) else NA_character_
}
timev <- function(path) {
  x <- lines_of(path)
  g <- function(p) sub(".*: ", "", grab(x, p)[1])
  rss <- suppressWarnings(as.numeric(g("Maximum resident set size")))
  sprintf("%s wall / %s kB (~%.1f GB) / exit %s", g("Elapsed \\(wall clock\\)"), g("Maximum resident set size"),
          rss / 1024^2, g("Exit status"))
}
yn <- function(x) ifelse(is.na(x), "NA", ifelse(as.logical(x), "PASS", "FAIL"))

run_log <- lines_of(f_(TAG, "_gate4_run.log"))
prep_log <- lines_of(f_(sub("_$", "", PREP), ".log"))
dec <- gt("decision")
if (is.null(dec) || !length(run_log)) stop("gate outputs for tag '", TAG, "' not found in ", D)
prim <- dec$stratum[1]                              # the runner writes the primary stratum first
date_run <- sub(".*\\| (\\d{4}-\\d{2}-\\d{2}).*", "\\1", grab(run_log, "^=== GATE 4 run")[1])

w(sprintf("=== GATE 4 v2 | GSE182109 | %s ===", date_run))
w("")
# ---- RUN ------------------------------------------------------------------------------------------------
w("[RUN]")
w("commands (repo root, ~/micromamba/envs/gbm-asgr2-pipeline/bin/Rscript, each wrapped in /usr/bin/time -v):")
w("  1. scripts/pilot/tests/test_gate_lib.R")
w("  2. scripts/pilot/gse182109_prep.R scripts/pilot/gate4_rules_v2.R v2   (v2 labels)")
w(sprintf("  3. scripts/pilot/gate4_run.R data/processed/GSE182109/03_myeloid_labelled_v2.rds %s", TAG))
w("        --labels precomputed --rules scripts/pilot/gate4_rules_v2.R")
w("  4. scripts/pilot/gate4_report.R   (this report; reads only the files of steps 1-3)")
w("  not re-run: 01 + 02 (session 8, data/processed/GSE182109/02_gbm_clustered.rds)")
w("duration / peak RSS / exit:")
w("  prep v2 : ", timev(f_(PREP, "time.txt")))
w("  gate    : ", timev(f_(TAG, "_gate4_time.txt")))
w("  gate runtime (inside R): ", sub("runtime: ", "", grab(run_log, "^runtime:")[1]))
for (p in c("^git HEAD", "^prereg ", "^rules ", "^input ", "^labels ", "^R  ")) for (l in grab(run_log, p)) w("  ", l)
w("  prep rules line: ", grab(prep_log, "^rules:")[1])
fx <- lines_of(f_(TAG, "_fixes.txt"))
fx <- fx[nzchar(trimws(fx))]
w("bug fixes (v2 row 4): ", if (length(fx)) "" else "none")
for (l in fx) w("  - ", l)
w("")
# ---- TESTS ------------------------------------------------------------------------------------------------
w("[TESTS]")
tl <- lines_of(f_(TAG, "_tests.log"))
tl <- grep("PASS|FAIL|exit", tl, value = TRUE)
if (!length(tl)) w("  test log not found") else for (l in tl) w("  ", l)
w("")
# ---- SAMPLES ----------------------------------------------------------------------------------------------
w("[SAMPLES]")
geo <- rd(f_("gse182109_samples.tsv"))
gs <- gt("samples")
if (!is.null(geo)) {
  pg <- do.call(rbind, lapply(split(geo, geo$patient), function(x) data.frame(
    patient = x$patient[1], class = x$class[1], n_samples = nrow(x),
    grade_geo = paste(sort(unique(x$tumor_grade_geo)), collapse = "/"),
    platform = paste(sort(unique(x$platform)), collapse = "/"), stringsAsFactors = FALSE)))
  w(sprintf("GEO: %d samples, %d patients; IDH on GEO: %s -> author classes ndGBM / rGBM used (v1 2).",
            nrow(geo), length(unique(geo$patient)), if (all(is.na(geo$idh))) "absent" else "present"))
} else pg <- NULL
w("Evaluable patient = >= 50 BDM and >= 50 MG cells (v1 4), counted under the labelling that decides the stratum.")
s1 <- gs[, c("stratum", "patient", "n_MG", "n_BDM", "n_Mono", "n_cDC2", "evaluable", "reason")]
if (!is.null(pg)) s1 <- merge(s1, pg[, c("patient", "n_samples", "grade_geo", "platform")], by = "patient", sort = FALSE, all.x = TRUE)
s1 <- s1[order(match(s1$stratum, dec$stratum), s1$patient), ]
tab(s1, indent = "  ")
if (!is.null(pg)) {
  ex <- pg[!pg$class %in% unique(gs$stratum), ]
  for (r in seq_len(nrow(ex))) w(sprintf("  %s | %s | %d samples | excluded before processing (v1 2)",
                                         ex$patient[r], ex$class[r], ex$n_samples[r]))
}
for (s in dec$stratum) w(sprintf("  evaluable %s: %d/%d", s, sum(gs$evaluable[gs$stratum == s]), sum(gs$stratum == s)))
w("")
# ---- LABELS -----------------------------------------------------------------------------------------------
w("[LABELS]")
st1 <- rd(f_(PREP, "step1_clusters.tsv"))
if (!is.null(st1)) w(sprintf("step 1 (whole object): myeloid clusters %s -> %d cells (same as v1; rule unchanged).",
                             paste(st1$cluster[st1$myeloid], collapse = ", "), sum(st1$n_cells[st1$myeloid])))
w("step 2 subclusters, v2 rule 1: candidate = type with mean score > 0; label = top candidate;")
w("  mixed if another candidate within 0.1; unassigned if no candidate.")
lab <- rd(f_(PREP, "labels.tsv"))
tab(lab, 4, "  ")
w("  subclusters per label: ", paste(sprintf("%s %d", names(table(lab$label)), table(lab$label)), collapse = ", "))
w("  ", grab(prep_log, "MG subcluster present")[1])
w("labelling that decides, per stratum (v2 row 2):")
for (r in seq_len(nrow(dec))) w(sprintf("  %s: %s", dec$stratum[r], dec$labelling[r]))
w("")
# ---- CELLS ------------------------------------------------------------------------------------------------
w("[CELLS]")
w("subcluster labels, patients x label (myeloid subset):")
tab(rd(f_(PREP, "cells.tsv")), indent = "  ")
w("cell-level call (MG - BDM score > 0.1 -> MG, < -0.1 -> BDM; v2 row 2), patients x label:")
tab(rd(f_(PREP, "cells_cell_level.tsv")), indent = "  ")
w("")
# ---- A ----------------------------------------------------------------------------------------------------
A <- gt("A")
pct <- gt("pct")
w("[A] replication of direction (module genes decide; other genes reported)")
tab(A)
for (s in dec$stratum) {
  a <- A[A$stratum == s & A$in_module, ]
  w(sprintf("  %s: Gate A %d/%d module genes pass -> %s", s, sum(a$pass_A), nrow(a), yn(dec$gate_A[dec$stratum == s])))
}
w("% cells > 0, BDM vs MG, evaluable patients:")
ev <- gs[gs$evaluable, c("stratum", "patient")]
pp <- merge(pct[pct$type %in% c("BDM", "MG"), ], ev, by = c("stratum", "patient"))
genes <- setdiff(names(pct), c("stratum", "patient", "type", "n_cells"))
if (nrow(pp)) {
  pp <- pp[order(match(pp$stratum, dec$stratum), pp$patient, pp$type), ]
  tab(pp[, c("stratum", "patient", "type", "n_cells", genes)], 1, "  ")
} else w("  (no evaluable patient)")
w("")
# ---- B ----------------------------------------------------------------------------------------------------
w("[B] beyond the lineage: D = logOR(gene) - logOR(reference); beats = D > 0 in >= ceiling(0.75 n), n >= 5")
B <- gt("B")
tab(B)
for (s in dec$stratum) w(sprintf("  %s: Gate B -> %s", s, yn(dec$gate_B[dec$stratum == s])))
w("depth-adjusted logOR (BDM vs MG) per evaluable patient; NA = not evaluable for the gene:")
lor <- gt("logor")
tab(lor, 3, "  ")
# Post hoc robustness (not pre-registered, never decides): |logOR| > QS_LIM marks quasi-separation (one group
# at 0 %), which v1 4 does not exclude. Part B is recomputed without those patient x gene entries.
QS_LIM <- 10
source(sub("^rules +: ([^ ]+) .*", "\\1", grab(run_log, "^rules ")[1]))   # constants of the run's rules file
lg <- setdiff(names(lor), c("stratum", "patient"))
qs <- which(abs(as.matrix(lor[, lg])) > QS_LIM, arr.ind = TRUE)
w(sprintf("post hoc check (NOT pre-registered, does not decide): |logOR| > %d = quasi-separation (a group at 0 %%),", QS_LIM))
w("  kept by v1 4 (which excludes only all-0 / all->0 genes). Entries:")
w("  ", if (nrow(qs)) paste(sprintf("%s %s %s", lor$stratum[qs[, 1]], lor$patient[qs[, 1]], lg[qs[, 2]]),
                            collapse = "; ") else "none")
for (s in dec$stratum) {
  L <- lor[lor$stratum == s, lg]
  L[abs(L) > QS_LIM] <- NA
  a_pass <- setNames(A$pass_A[A$stratum == s], A$gene[A$stratum == s])
  nb <- sapply(MODULE, function(g) sum(sapply(REFERENCES, function(r) {
    ok <- !is.na(L[[g]]) & !is.na(L[[r]])
    n <- sum(ok)
    n >= B_MIN_PATIENTS && sum((L[[g]] - L[[r]])[ok] > 0) >= ceiling(B_PATIENT_FRAC * n)
  })))
  g_pass <- a_pass[MODULE] & nb >= B_MIN_REFS_BEATEN
  w(sprintf("  %s without these entries: refs beaten %s -> module genes passing B %d/3 -> Gate B %s (pre-registered: %s)",
            s, paste(sprintf("%s %d", MODULE, nb), collapse = ", "), sum(g_pass),
            yn(sum(g_pass) >= B_MIN_MODULE_PASS), yn(dec$gate_B[dec$stratum == s])))
}
w("")
# ---- C ----------------------------------------------------------------------------------------------------
w("[C] matched background (reported, not gating): median over evaluable patients of logOR; >= 90th = more")
w("    BDM-skewed than typical genes of similar detection")
tab(gt("C"))
w("")
# ---- D ----------------------------------------------------------------------------------------------------
w("[D] CLEC10A and ASGR2 (predictions, reported; do not decide ADR 0002)")
Dt <- gt("D")
tab(Dt)
w("  D1 CLEC10A highest in cDC2; D2 CLEC10A+ cells BDM+Mono > cDC2; D3 CLEC10A BDM > MG (Part A row);")
w("  D4 ASGR2 > 0 in >= 5 % of BDM in >= 3 patients (patients with >= 50 BDM).")
w("% cells > 0 for CLEC10A and ASGR2 by patient x type (groups with >= 30 cells):")
pd <- pct[pct$type %in% c("BDM", "Mono", "MG", "cDC2") & pct$n_cells >= 30,
          c("stratum", "patient", "type", "n_cells", "CLEC10A", "ASGR2")]
pd <- pd[order(match(pd$stratum, dec$stratum), pd$patient, pd$type), ]
tab(pd, 2, "  ")
w("")
# ---- SENS -------------------------------------------------------------------------------------------------
w("[SENS] sensitivity labellings (reported, never decide)")
w("  S1 = BDM + Mono vs MG; S2 = the other labelling (S2_subcluster when the fallback decides);")
w("  S4 = primary stratum without ndGBM-10 and ndGBM-11 (v2).")
sens <- gt("sens")
tab(sens)
if (!is.null(sens)) {
  ss <- unique(sens[, c("stratum", "labelling", "evaluable_patients", "gate_A", "gate_B")])
  for (r in seq_len(nrow(ss))) w(sprintf("  %s %s: evaluable %d; Gate A %s; Gate B %s", ss$stratum[r], ss$labelling[r],
                                         ss$evaluable_patients[r], yn(ss$gate_A[r]), yn(ss$gate_B[r])))
}
w("  S3 (author labels): not available -- GEO provides no author cell labels.")
w("")
# ---- DECISION ---------------------------------------------------------------------------------------------
w("[DECISION]")
for (r in seq_len(nrow(dec))) {
  s <- dec$stratum[r]
  w(sprintf("%s%s | decided by: %s | evaluable: %s", s, if (r == 1) " (primary, decides)" else " (reported only)",
            dec$labelling[r], dec$evaluable[r]))
  a <- A[A$stratum == s & A$in_module, ]
  bg <- unique(B[B$stratum == s, c("gene", "pass_B")])
  w(sprintf("  Gate A: %s (%d/3: %s)", yn(dec$gate_A[r]), sum(a$pass_A),
            paste(sprintf("%s %s", a$gene, yn(a$pass_A)), collapse = ", ")))
  w(sprintf("  Gate B: %s (%d/3: %s)", yn(dec$gate_B[r]), sum(bg$pass_B),
            paste(sprintf("%s %s", bg$gene, yn(bg$pass_B)), collapse = ", ")))
  w("  branch (v1 9): ", dec$branch[r])
  dr <- dec$dropped[r]
  w(sprintf("  per-gene rule (v1 5, BDM > MG in < 2/3 of evaluable patients): %s",
            if (is.na(dr) || !nzchar(dr)) "none dropped" else paste("dropped", dr)))
  dd <- Dt[Dt$stratum == s, ]
  w("  ", paste(sprintf("%s %s (%d/%d, need %d)", dd$part, yn(dd$pass), dd$wins, dd$n, dd$needed), collapse = "; "))
}
w(sprintf("DECISION FOR ADR 0002 = primary stratum %s: %s", prim, dec$branch[1]))
w("")
# ---- PROBLEMS ---------------------------------------------------------------------------------------------
w("[PROBLEMS]")
pr <- character(0)
if (any(grepl("fallback", dec$labelling))) pr <- c(pr, sprintf(
  "subcluster labelling failed (no MG/BDM subcluster or < 5 evaluable patients) in: %s -> cell-level call decided there.",
  paste(dec$stratum[grepl("fallback", dec$labelling)], collapse = ", ")))
if (any(!dec$evaluable)) pr <- c(pr, sprintf("not evaluable under both labellings: %s",
                                             paste(dec$stratum[!dec$evaluable], collapse = ", ")))
if (nrow(qs)) pr <- c(pr, sprintf(paste0("quasi-separation (|logOR| > %d, one group at 0 %%) in %d patient x gene ",
  "entries; v1 4 keeps them; Part B recomputed without them in [B] (post hoc, does not decide)."), QS_LIM, nrow(qs)))
pr <- c(pr, "S3 not possible: no author labels on GEO.",
        "IDH status absent from GEO: author ndGBM / rGBM classes used (v1 2); ndGBM-10/11 have GEO grade III/II (see S4).",
        "Peak RAM = max RSS of the whole Rscript process (/usr/bin/time -v).")
wl <- grep("^Warning|warning", c(prep_log, run_log), value = TRUE)
if (length(wl)) pr <- c(pr, paste("warnings in logs:", paste(unique(trimws(wl)), collapse = " || ")))
for (l in pr) w("- ", l)
w("")
w("=== END ===")

txt <- iconv(out, "UTF-8", "ASCII", sub = "?")
if (any(txt != out)) warning("non-ASCII characters replaced by '?' in ", sum(txt != out), " line(s)")
writeLines(txt, OUTF)
cat("written:", OUTF, "|", length(txt), "lines | ASCII only:", all(!grepl("[^ -~]", txt)), "\n")
