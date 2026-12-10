# Report for the ASGR2 / CLEC10A atlas-profile-state analysis (docs/preregistration/targets_atlas_state.md).
# Reads only results/pilot/tas_*.tsv, tas_run.log, tas_time.txt and an optional local lookup list
# (notes/tas_lookup_genes.txt, one gene per line). Writes results/pilot/tas_report.txt (ASCII only).
# Every claim carries its tier (CONFIRMATORY / EXPLORATORY) and the gap it touches (G1-G5).
# Run (repo root): Rscript scripts/pilot/tas_report.R

IN <- "results/pilot"
rd <- function(f) read.delim(file.path(IN, f), stringsAsFactors = FALSE, check.names = FALSE)
A <- rd("tas_A_tests.tsv"); Ap <- rd("tas_A_patients.tsv")
C <- rd("tas_C_tests.tsv"); Cp <- rd("tas_C_patients.tsv")
Bf <- rd("tas_B_fits.tsv"); Bp <- rd("tas_B_panel.tsv"); Bpat <- rd("tas_B_patients.tsv")
Ball <- rd("tas_B_all_primary.tsv"); AX <- rd("tas_axis_by_comp.tsv")
L <- character(0)
w <- function(...) L <<- c(L, sprintf(...))
f2 <- function(x) ifelse(is.na(x), "NA", sprintf("%.2f", x))
fp <- function(x) ifelse(is.na(x), "NA", formatC(x, format = "g", digits = 2))
sens_line <- function(tab, keycols, key) {
  s <- tab[Reduce(`&`, Map(function(k, v) tab[[k]] == v, keycols, key)) & tab$variant != "primary", ]
  paste(sprintf("%s est %s q %s k %d", s$variant, f2(s$est), fp(s$q), s$k_used), collapse = " | ")
}

w("ASGR2 / CLEC10A: atlas (A), within-compartment profile (B), monocyte->macrophage state (C)")
w("Pre-registration: docs/preregistration/targets_atlas_state.md (v1). Cohorts: GSE182109 (16 pts) + GSE162631 (4 pts).")
w("Tiers: CONFIRMATORY = >= 5 patients, BH q < 0.05 in family, same sign in both cohorts (>= 2 pts each).")
w("Effects: A and C = random-effects pooled logOR (per-patient GLM with log nCount); B = edgeR logFC (pos vs matched neg).")
tm <- readLines(file.path(IN, "tas_time.txt"))
el <- sub(".*: ", "", grep("Elapsed", tm, value = TRUE)); rss <- as.numeric(sub(".*: ", "", grep("Maximum resident", tm, value = TRUE)))
w("Run: wall %s, peak RSS %.1f GB. Log lines:", el, rss / 1024^2)
for (l in readLines(file.path(IN, "tas_run.log"))) w("  %s", l)

# ---- 0. sanity: the axis separates Mono from BDM --------------------------------------------------------
w(""); w("0. SANITY: monocyte->macrophage axis (MAC - MONO score), median over patients of per-patient medians")
for (co in unique(AX$cohort)) {
  s <- AX[AX$cohort == co & AX$n_cells >= 20, ]
  m <- tapply(s$axis_median, s$comp, median); h <- tapply(s$hyp_median, s$comp, median)
  w("  %s: axis %s | hypoxia %s", co, paste(sprintf("%s %s", names(m), f2(m)), collapse = ", "),
    paste(sprintf("%s %s", names(h), f2(h)), collapse = ", "))
}

# ---- A ---------------------------------------------------------------------------------------------------
w(""); w("A. ATLAS (G1, G2 descriptive): detection in compartment X vs BDM, depth-adjusted logOR (> 0 = X higher)")
w("  %-8s %-12s %4s %7s %9s %9s %11s %11s  %s", "gene", "contrast", "k", "logOR", "p", "q", "est_182109", "est_162631", "tier")
for (r in which(A$variant == "primary")) with(A[r, ], w("  %-8s %-12s %4d %7s %9s %9s %11s %11s  %s",
  gene, contrast, k_used, f2(est), fp(p), fp(q), f2(est_GSE182109), f2(est_GSE162631), tier))
w("  Sensitivities (report only):")
for (r in which(A$variant == "primary")) w("    %s %s: %s", A$gene[r], A$contrast[r], sens_line(A, c("gene", "contrast"), c(A$gene[r], A$contrast[r])))
w("  Per-patient sign (evaluable, primary): positive / evaluable")
for (r in which(A$variant == "primary")) {
  s <- Ap[Ap$variant == "primary" & Ap$gene == A$gene[r] & Ap$contrast == A$contrast[r] & Ap$evaluable & is.finite(Ap$logor), ]
  w("    %s %s: %d / %d; median pct BDM %s, X %s", A$gene[r], A$contrast[r], sum(s$logor > 0), nrow(s),
    f2(median(s$pct_BDM)), f2(median(s$pct_X)))
}

# ---- C ---------------------------------------------------------------------------------------------------
w(""); w("C. STATE (G2): within Mono + BDM, logOR per SD (C1 axis: < 0 = positives at the monocyte end;")
w("   C2 hypoxia, adjusted for axis: < 0 = positives in less hypoxic cells). Predicted: C1 < 0 both; C2 < 0 ASGR2.")
w("  %-8s %-11s %4s %7s %9s %9s %11s %11s  %s", "gene", "test", "k", "logOR", "p", "q", "est_182109", "est_162631", "tier")
for (r in which(C$variant == "primary")) with(C[r, ], w("  %-8s %-11s %4d %7s %9s %9s %11s %11s  %s",
  gene, test, k_used, f2(est), fp(p), fp(q), f2(est_GSE182109), f2(est_GSE162631), tier))
w("  Sensitivities (report only):")
for (r in which(C$variant == "primary")) w("    %s %s: %s", C$gene[r], C$test[r], sens_line(C, c("gene", "test"), c(C$gene[r], C$test[r])))
w("  Per-patient sign (evaluable, primary): negative / evaluable")
for (r in which(C$variant == "primary")) {
  s <- Cp[Cp$variant == "primary" & Cp$gene == C$gene[r] & Cp$test == C$test[r] & Cp$evaluable & is.finite(Cp$logor), ]
  w("    %s %s: %d / %d", C$gene[r], C$test[r], sum(s$logor < 0), nrow(s))
}

# ---- B ---------------------------------------------------------------------------------------------------
w(""); w("B. PROFILE (G3; LH also G4): positives vs depth-matched negatives within compartment, paired pseudobulk")
w("  Fits (primary): k patients (182109 + 162631), genes tested, genes FDR < 0.05 genome-wide")
for (r in which(Bf$variant == "primary")) with(Bf[r, ], w("    %-8s %-5s k %2d (%d + %d) %s tested %s fdr05 %s",
  gene, comp, k, k_GSE182109, k_GSE162631, status, ifelse(is.na(n_tested), "-", n_tested), ifelse(is.na(n_fdr05), "-", n_fdr05)))
w("  Matching diagnostics (primary, evaluable patients): median depth_diff (log10) and axis_diff (pos - matched neg)")
e <- Bpat[Bpat$variant == "primary" & Bpat$evaluable, ]
for (k in unique(paste(e$gene, e$comp))) {
  s <- e[paste(e$gene, e$comp) == k, ]
  w("    %-14s n %2d  depth_diff median %s (max |.| %s)  axis_diff median %s, < 0 in %d/%d",
    k, nrow(s), f2(median(s$depth_diff)), f2(max(abs(s$depth_diff))), f2(median(s$axis_diff)), sum(s$axis_diff < 0), nrow(s))
}
P <- Bp[Bp$variant == "primary", ]
w("  Panel results (primary). CONFIRMATORY genes, then the 3 lowest-q genes per panel (EXPLORATORY unless marked):")
for (k in unique(paste(P$gene, P$comp, P$panel))) {
  s <- P[paste(P$gene, P$comp, P$panel) == k & P$tier != "not tested", ]
  nt <- sum(P$tier[paste(P$gene, P$comp, P$panel) == k] == "not tested")
  conf <- s[s$tier == "CONFIRMATORY", ]
  conf <- conf[order(conf$q_panel), ]
  top <- head(s[order(s$q_panel), ], 3)
  w("    %-20s k %2d | CONFIRMATORY: %s | top: %s | not tested %d", k, P$k[paste(P$gene, P$comp, P$panel) == k][1],
    if (nrow(conf)) paste(sprintf("%s %s (q %s; %s/%s)", conf$feature, f2(conf$logFC), fp(conf$q_panel),
                                  f2(conf$logFC_GSE182109), f2(conf$logFC_GSE162631)), collapse = ", ") else "none",
    if (nrow(top)) paste(sprintf("%s %s q %s", top$feature, f2(top$logFC), fp(top$q_panel)), collapse = ", ") else "-", nt)
}
w("  Sensitivity check of CONFIRMATORY panel genes (same sign and q < 0.05 in S1 / S2 / S3?):")
cf <- P[P$tier == "CONFIRMATORY", ]
if (!nrow(cf)) w("    none")
for (r in seq_len(nrow(cf))) {
  s <- Bp[Bp$variant != "primary" & Bp$gene == cf$gene[r] & Bp$comp == cf$comp[r] & Bp$panel == cf$panel[r] & Bp$feature == cf$feature[r], ]
  w("    %s %s %s: %s", cf$gene[r], cf$comp[r], cf$feature[r], paste(sprintf("%s %s q %s", s$variant, f2(s$logFC), fp(s$q_panel)), collapse = " | "))
}
w("  Genome-wide, outside panels (EXPLORATORY by definition): top 8 up and 8 down by FDR, FDR < 0.05 only")
for (k in unique(paste(Ball$gene, Ball$comp))) {
  s <- Ball[paste(Ball$gene, Ball$comp) == k & Ball$FDR < 0.05, ]
  up <- head(s[s$logFC > 0, ][order(s$FDR[s$logFC > 0]), ], 8); dn <- head(s[s$logFC < 0, ][order(s$FDR[s$logFC < 0]), ], 8)
  w("    %-14s up: %s", k, if (nrow(up)) paste(sprintf("%s %s", up$feature, f2(up$logFC)), collapse = ", ") else "-")
  w("    %-14s dn: %s", "", if (nrow(dn)) paste(sprintf("%s %s", dn$feature, f2(dn$logFC)), collapse = ", ") else "-")
}
lk <- "notes/tas_lookup_genes.txt"
if (file.exists(lk)) {
  g <- grep("^[A-Za-z0-9-]+$", trimws(readLines(lk)), value = TRUE)
  w("  Local lookup list (EXPLORATORY; declared in LEDGER before the run): logFC (FDR) [182109 / 162631]")
  for (k in unique(paste(Ball$gene, Ball$comp))) {
    s <- Ball[paste(Ball$gene, Ball$comp) == k, ]; s <- s[match(g, s$feature), ]
    w("    %-14s %s", k, paste(sprintf("%s %s (%s) [%s/%s]", g, f2(s$logFC), fp(s$FDR), f2(s$logFC_GSE182109), f2(s$logFC_GSE162631)), collapse = "; "))
  }
}

# ---- post hoc identity check (EXPLORATORY, not pre-registered) ----------------------------------------
ID <- c("FCER1A", "CD1C", "CD1D", "FCGR2B", "BATF3", "CCR7", "P2RY12", "TMEM119", "CX3CR1", "FCN1", "C1QA")
w(""); w("D. POST HOC IDENTITY CHECK (EXPLORATORY, not pre-registered): identity markers in B, logFC (FDR); '-' = not tested")
for (k in unique(paste(Ball$gene, Ball$comp))) {
  s <- Ball[paste(Ball$gene, Ball$comp) == k, ]; s <- s[match(ID, s$feature), ]
  w("    %-14s %s", k, paste(sprintf("%s %s", ID, ifelse(is.na(s$logFC), "-", sprintf("%s(%s)", f2(s$logFC), fp(s$FDR)))), collapse = "; "))
}

# ---- claims ------------------------------------------------------------------------------------------
gt <- function(tab, ...) { a <- list(...); tab[Reduce(`&`, Map(function(k, v) tab[[k]] == v, names(a), a)), ] }
ca <- function(g, x) { r <- gt(A, variant = "primary", gene = g, contrast = x); sprintf("logOR %s, k %d, q %s, %s", f2(r$est), r$k_used, fp(r$q), r$tier) }
cc <- function(g, t) { r <- gt(C, variant = "primary", gene = g, test = t); sprintf("logOR/SD %s, k %d, q %s, %s", f2(r$est), r$k_used, fp(r$q), r$tier) }
cp <- function(g, t) { s <- gt(Cp, variant = "primary", gene = g, test = t); s <- s[s$evaluable & is.finite(s$logor), ]; sprintf("%d/%d patients < 0", sum(s$logor < 0), nrow(s)) }
nconf <- function(g, cmp, pn) { s <- gt(P, gene = g, comp = cmp, panel = pn); sum(s$tier == "CONFIRMATORY") }
bd <- function(g, cmp) { s <- gt(Bpat, variant = "primary", gene = g, comp = cmp); s <- s[s$evaluable, ]; sprintf("axis_diff median %s, < 0 in %d/%d", f2(median(s$axis_diff)), sum(s$axis_diff < 0), nrow(s)) }
w(""); w("CLAIMS (tier, gap). Numbers are from the tables above.")
w("1. [G1/G2, CONFIRMATORY] Depth-adjusted, ASGR2 is detected more in Mono than BDM (%s) and in cDC2 than BDM (%s),", ca("ASGR2", "Mono_vs_BDM"), ca("ASGR2", "cDC2_vs_BDM"))
w("   and less in MG than BDM (%s). BDM > MG agrees in direction with the macrophage > microglia flow data (Pace 2026).", ca("ASGR2", "MG_vs_BDM"))
w("2. [G1, CONFIRMATORY] CLEC10A: cDC2 >> BDM (%s); MG < BDM (%s). Mono vs BDM is EXPLORATORY (%s; cohorts disagree).",
  ca("CLEC10A", "cDC2_vs_BDM"), ca("CLEC10A", "MG_vs_BDM"), ca("CLEC10A", "Mono_vs_BDM"))
w("3. [G2, CONFIRMATORY] Within Mono + BDM, ASGR2+ cells sit at the monocyte end of the axis (%s; %s) and are less hypoxic", cc("ASGR2", "C1_axis"), cp("ASGR2", "C1_axis"))
w("   than expected from the axis (%s; %s). Same for CLEC10A, weaker on the axis (%s; %s) and clear on hypoxia (%s).",
  cc("ASGR2", "C2_hypoxia"), cp("ASGR2", "C2_hypoxia"), cc("CLEC10A", "C1_axis"), cp("CLEC10A", "C1_axis"), cc("CLEC10A", "C2_hypoxia"))
w("   Caveat: the C predictions came from the old GSE162631 DEA, so only GSE182109 is new for C; blind replication pending.")
w("   Within one compartment (report-only diagnostic, EXPLORATORY): ASGR2 Mono %s; ASGR2 BDM %s.", bd("ASGR2", "Mono"), bd("ASGR2", "BDM"))
w("4. [G3, CONFIRMATORY negative] ASGR2+ BDM: no confirmatory shift on IS (%d genes) or AP (%d genes); genome-wide only %d genes FDR < 0.05.",
  nconf("ASGR2", "BDM", "IS"), nconf("ASGR2", "BDM", "AP"), gt(Bf, variant = "primary", gene = "ASGR2", comp = "BDM")$n_fdr05)
w("   ASGR2+ Mono: mixed IS (%d confirmatory genes, both directions), AP %d (CD40 down); genome-wide %d genes, monocyte genes up (EXPLORATORY).",
  nconf("ASGR2", "Mono", "IS"), nconf("ASGR2", "Mono", "AP"), gt(Bf, variant = "primary", gene = "ASGR2", comp = "Mono")$n_fdr05)
w("5. [G3, CONFIRMATORY] CLEC10A+ cells carry more MHC-II than matched CLEC10A- cells in Mono (%d AP genes), BDM (%d) and MG (%d);",
  nconf("CLEC10A", "Mono", "AP"), nconf("CLEC10A", "BDM", "AP"), nconf("CLEC10A", "MG", "AP"))
w("   IL10 up in BDM and MG. Robust in Mono across S1-S3; in BDM the GSE162631 effects are small and S1/S2 lose q < 0.05 (fragile).")
w("   Caveat (D, EXPLORATORY): CLEC10A+ Mono also have CD1D and FCGR2B up, so a DC3-like admixture cannot be excluded.")
w("6. [G4, CONFIRMATORY] Lectin co-detection within compartment, depth-matched: ASGR2+ Mono have CLEC10A, CLEC12A, CLEC4A up")
w("   (%d LH genes); ASGR2+ BDM %d LH genes; CLEC10A+ BDM and Mono have ASGR2, CLEC12A, CLEC4A up (%d and %d).",
  nconf("ASGR2", "Mono", "LH"), nconf("ASGR2", "BDM", "LH"), nconf("CLEC10A", "BDM", "LH"), nconf("CLEC10A", "Mono", "LH"))
w("   This is pseudobulk co-expression at matched depth, not a per-cell co-detection test.")
w("7. [G1, EXPLORATORY] CLEC10A+ vs - within cDC2 restates identity (CLEC10A- has BATF3 up: cDC1 admixture, see D).")
w("8. [G2, EXPLORATORY] ASGR2 in cDC2: only 1 patient evaluable for B; no profile possible.")
w("Literature check (2026-12-10, Europe PMC): title/abstract glioma-myeloid hits ASGR2 0, CLEC10A 0; full-text single-cell")
w("hits 2024-2026 checked at abstract level, none quantifies either gene per patient x compartment; 2 full texts not retrievable.")
w("So G1/G2/G3 look open, not verified closed.")
L <- iconv(L, to = "ASCII", sub = "?")
writeLines(L, file.path(IN, "tas_report.txt"))
cat("wrote", file.path(IN, "tas_report.txt"), length(L), "lines\n")
