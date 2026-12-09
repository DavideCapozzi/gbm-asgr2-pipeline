# Synthetic tests with known answers for scripts/pilot/gate_lib.R. Base R + stopifnot only, < 30 s.
# Run (repo root): ~/micromamba/envs/gbm-asgr2-pipeline/bin/Rscript scripts/pilot/tests/test_gate_lib.R
source("scripts/pilot/gate_lib.R")
source("scripts/pilot/gate4_rules.R")
t0 <- Sys.time()
set.seed(1)

# Simulated cohort: n_pat patients, n_cells BDM + n_cells MG each.
# genes = list(name = c(p_BDM, p_MG)); depth-driven genes use p = plogis(a + b log(umi)).
sim <- function(n_pat = 6, n_cells = 200, genes, depth = NULL, umi_bdm = 8, umi_mg = 8) {
  pat <- rep(sprintf("P%d", seq_len(n_pat)), each = 2 * n_cells)
  lab <- rep(rep(c("BDM", "MG"), each = n_cells), n_pat)
  umi <- round(exp(rnorm(length(lab), ifelse(lab == "BDM", umi_bdm, umi_mg), 0.5)))
  det <- sapply(genes, function(p) runif(length(lab)) < ifelse(lab == "BDM", p[1], p[2]))
  if (!is.null(depth)) det <- cbind(det, depth = runif(length(lab)) < plogis(depth[1] + depth[2] * log(umi)))
  list(det = det, lab = lab, pat = pat, umi = umi)
}
run_a <- function(s, pts = unique(s$pat)) {
  part_a(s$det, s$lab, s$pat, s$umi, pts, colnames(s$det), A_MIN_PATIENTS, A_PATIENT_FRAC, A_MIN_TERCILES,
         DROP_FRAC, A_MIN_MODULE_PASS)$table
}
ok <- function(name) cat(sprintf("PASS  %s\n", name))

# (1) BDM 60 % vs MG 20 % in 6 patients -> A passes
s1 <- sim(genes = list(G = c(0.6, 0.2)))
a1 <- run_a(s1)
stopifnot(a1$evaluable_pts == 6, a1$bdm_gt_mg_pts == 6, a1$terciles_bdm_gt_mg == 3, a1$pass_A)
ok("(1) BDM 60% vs MG 20% in 6 patients -> A passes")

# (2) gene identical to the reference -> does not beat it; larger effect -> beats it
s2 <- sim(genes = list(REF = c(0.4, 0.3), BIG = c(0.7, 0.1)))
s2$det <- cbind(s2$det, SAME = s2$det[, "REF"])
lor <- logor_matrix(s2$det, s2$lab, s2$pat, s2$umi, unique(s2$pat))
b2 <- part_b(lor, c("SAME", "BIG"), "REF", c(SAME = TRUE, BIG = TRUE), B_PATIENT_FRAC, B_MIN_PATIENTS, 1, 1)
stopifnot(!b2$pairs$beats[b2$pairs$gene == "SAME"], b2$pairs$d_pos_pts[b2$pairs$gene == "SAME"] == 0,
          b2$pairs$beats[b2$pairs$gene == "BIG"], b2$pairs$d_pos_pts[b2$pairs$gene == "BIG"] == 6)
ok("(2) identical to reference -> no beat; larger effect -> beats")

# (3) no difference (exactly equal detection pattern in both groups) -> A fails
s3 <- sim(genes = list(G = c(0.3, 0.3)))
s3$det[, "G"] <- rep(c(TRUE, FALSE, FALSE, FALSE), length.out = nrow(s3$det))
a3 <- run_a(s3)
stopifnot(a3$bdm_gt_mg_pts == 0, !a3$pass_A, a3$drop)
ok("(3) no difference -> A fails (and gene would be dropped)")

# (4) depth-only gene, BDM deeper -> raw % differs but depth-corrected logOR median ~ 0
s4 <- sim(n_cells = 500, genes = list(N = c(0.3, 0.3)), depth = c(-12, 1.5), umi_bdm = 8.5, umi_mg = 7.5)
raw_gap <- mean(s4$det[s4$lab == "BDM", "depth"]) - mean(s4$det[s4$lab == "MG", "depth"])
l4 <- logor_by_patient(s4$det[, "depth"], s4$lab, s4$pat, s4$umi, unique(s4$pat))
stopifnot(raw_gap > 0.2, abs(median(l4$logor)) < 0.3)
ok(sprintf("(4) depth-only gene: raw gap %.2f, |median logOR| %.3f < 0.3", raw_gap, abs(median(l4$logor))))

# (5) gene all 0 in one patient -> that patient excluded for that gene, no error
s5 <- sim(genes = list(G = c(0.6, 0.2)))
s5$det[s5$pat == "P1", "G"] <- FALSE
l5 <- logor_by_patient(s5$det[, "G"], s5$lab, s5$pat, s5$umi, unique(s5$pat))
a5 <- run_a(s5)
stopifnot(is.na(l5$logor[l5$patient == "P1"]), sum(!is.na(l5$logor)) == 5,
          a5$evaluable_pts == 5, a5$excluded_separation == 1, a5$pass_A)
ok("(5) all-0 patient -> excluded for that gene (A: 5 evaluable, still passes)")

# (6) patient with 40 MG -> not evaluable
s6 <- sim(genes = list(G = c(0.6, 0.2)))
drop_mg <- which(s6$pat == "P2" & s6$lab == "MG")[-(1:40)]
s6 <- lapply(s6, function(x) if (is.matrix(x)) x[-drop_mg, , drop = FALSE] else x[-drop_mg])
ev6 <- evaluable_patients(s6$lab, s6$pat, MIN_GROUP_CELLS)
stopifnot(!"P2" %in% ev6, length(ev6) == 5, sum(s6$pat == "P2" & s6$lab == "MG") == 40)
ok("(6) patient with 40 MG -> not evaluable")

# (7) margin between first and second score < 0.1 -> "mixed"
sc <- data.frame(MG = c(0.30, 0.30, 0.50, 0.50), BDM = c(0.25, 0.25, 0.10, 0.10), Mono = 0, cDC2 = 0)
lt <- label_clusters(sc, c("a", "a", "b", "b"), names(LABEL_SETS), LABEL_MARGIN)
stopifnot(lt$label[lt$cluster == "a"] == "mixed", lt$label[lt$cluster == "b"] == "MG",
          abs(lt$margin[lt$cluster == "a"] - 0.05) < 1e-12)
ok("(7) margin < 0.1 -> mixed; margin 0.4 -> MG")

# (8) ceiling(0.75 x 5) = 4
stopifnot(needed_count(5, 0.75) == 4, needed_count(4, 0.75) == 3, needed_count(8, 0.75) == 6)
ok("(8) ceiling(0.75 x 5) = 4")

# extra: drop rule at the 2/3 boundary (4/6 kept, 3/6 dropped)
s9 <- sim(genes = list(G = c(0.6, 0.2)))
flip <- s9$pat %in% c("P1", "P2") & s9$lab == "MG"
s9$det[flip, "G"] <- TRUE
stopifnot(run_a(s9)$bdm_gt_mg_pts == 4, !run_a(s9)$drop)
s9$det[s9$pat == "P3" & s9$lab == "MG", "G"] <- TRUE
stopifnot(run_a(s9)$bdm_gt_mg_pts == 3, run_a(s9)$drop)
ok("(extra) drop rule: 4/6 kept, 3/6 dropped")

# extra: Part C background is deterministic, in window, outside the panel, and leaves the RNG untouched
df <- setNames(seq(0, 1, length.out = 5001), sprintf("g%04d", 0:5000))
df[c("LGALS3", "CLEC12A")] <- c(0.5, 0.5001)
set.seed(7); r_before <- runif(1); set.seed(7)
bg1 <- select_background(df, "LGALS3", PANEL, C_N_BACKGROUND, C_MIN_DETECT_FRAC, C_RANK_WINDOW_FRAC, SEED)
r_after <- runif(1)
bg2 <- select_background(df, "LGALS3", PANEL, C_N_BACKGROUND, C_MIN_DETECT_FRAC, C_RANK_WINDOW_FRAC, SEED)
stopifnot(identical(bg1, bg2), length(bg1) == 100, !any(bg1 %in% PANEL), r_before == r_after,
          all(abs(df[bg1] - 0.5) <= 0.011), all(df[bg1] >= 0.01))
stopifnot(abs(c_percentile(1, c(0, 0.5, 2, NA)) - 200 / 3) < 1e-9)
ok(sprintf("(extra) Part C background: %d genes in window, deterministic, RNG untouched", length(bg1)))

# extra: Part D on a hand-made table
pos <- data.frame(patient = rep(c("P1", "P2"), each = 4), type = rep(c("cDC2", "BDM", "Mono", "MG"), 2),
                  n_cells = c(40, 100, 100, 100, 20, 100, 100, 100), CLEC10A = c(20, 10, 5, 1, 10, 10, 5, 1),
                  ASGR2 = c(0, 6, 0, 0, 0, 2, 0, 0))
d1 <- part_d1(pos, "CLEC10A", "cDC2", c("BDM", "Mono", "MG"), D1_MIN_CDC2, D1_MIN_OTHER, D_PATIENT_FRAC)
d2 <- part_d2(pos, "CLEC10A", d1$table$patient, c("BDM", "Mono"), "cDC2", D_PATIENT_FRAC)
d4 <- part_d4(pos, "ASGR2", "BDM", MIN_GROUP_CELLS, D4_MIN_PCT, D4_MIN_PATIENTS)
stopifnot(d1$n == 1, d1$pass, !d2$pass, d2$pooled_sources == 15, d2$pooled_target == 20,
          d4$patients_ok == 1, !d4$pass)
ok("(extra) Part D1/D2/D4 on a hand-made table")

# extra: decision branches and label helpers
stopifnot(grepl("^NOT EVALUABLE", decide(FALSE, TRUE, TRUE)), grepl("^A fails", decide(TRUE, FALSE, TRUE)),
          grepl("B fails", decide(TRUE, TRUE, FALSE)), grepl("strengthened", decide(TRUE, TRUE, TRUE)))
mt <- myeloid_clusters(c(1, 1, -1, -1, 1, 1), c(1, 0, 1, 1, 0, 0), c(0, 0, 1, 1, 2, 2), 0.5, 0)
stopifnot(identical(mt$myeloid, c(TRUE, FALSE, FALSE)))
stopifnot(identical(cell_level_labels(c("BDM", "MG", "Mono", "non-myeloid"), c(0.5, 0, 0, 0.5), c(0, 0.5, 0, 0),
                                      names(LABEL_SETS), LABEL_MARGIN), c("MG", "BDM", "Mono", "other")))
stopifnot(identical(merge_labels(c("Mono", "MG", "BDM"), "Mono", "BDM"), c("BDM", "MG", "BDM")))
pt <- pos_table(s1$det, s1$lab, s1$pat, c("BDM", "MG"))
stopifnot(nrow(pt) == 12, all(pt$n_cells == 200), sum(pt$G) == sum(s1$det[, "G"]))
ok("(extra) decide(), myeloid_clusters(), cell_level_labels(), merge_labels(), pos_table()")

# v2 row 1: only positive scores compete; all-negative -> unassigned; close positive competitor -> mixed
sc2 <- data.frame(MG = c(0.058, -0.28, -0.05, -0.38), BDM = c(-0.42, 0.237, -0.09, 0.083),
                  Mono = c(-0.11, 0.171, -0.06, -0.22), cDC2 = c(-0.011, -0.012, -0.01, 0.432))
lp <- label_clusters_pos(sc2, rep(c("0", "8", "5", "11"), each = 1), names(LABEL_SETS), LABEL_MARGIN, 0)
stopifnot(identical(lp$label[match(c("0", "8", "5", "11"), lp$cluster)], c("MG", "mixed", "unassigned", "cDC2")),
          identical(label_clusters(sc2, c("0", "8", "5", "11"), names(LABEL_SETS), LABEL_MARGIN)$label[1], "mixed"),
          identical(label_by_rule("top_margin", sc2, c("0", "8", "5", "11"), names(LABEL_SETS), LABEL_MARGIN)$label,
                    label_clusters(sc2, c("0", "8", "5", "11"), names(LABEL_SETS), LABEL_MARGIN)$label),
          cell_level_labels("unassigned", 0.5, 0, names(LABEL_SETS), LABEL_MARGIN) == "MG")
ok("(v2) positive candidates: MG alone -> MG; BDM vs Mono 0.066 -> mixed; all negative -> unassigned")

cat(sprintf("ALL TESTS PASSED in %.1f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
