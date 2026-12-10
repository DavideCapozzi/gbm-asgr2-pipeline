# Pre-registration: ASGR2 / CLEC10A atlas, within-compartment profile and monocyte -> macrophage state (v1)

Written 2026-12-09 (session 10), before any readout below was computed. Frozen by the commit that adds it.
Script: `scripts/pilot/targets_atlas_state.R` (pure functions in `scripts/pilot/tas_lib.R`); outputs
`results/pilot/tas_*.tsv`; report `results/pilot/tas_report.txt` (written by `scripts/pilot/tas_report.R`).

## 1. Questions and literature gaps
- **A, atlas (G1, G2 descriptive):** depth-adjusted, by patient: is detection of ASGR2 / CLEC10A in Mono, MG
  and cDC2 different from detection in BDM?
- **B, profile (G3):** within one compartment, do positive cells differ from depth-matched negative cells on an
  immunosuppression, antigen-presentation or lectin-hub panel?
- **C, state (G2):** within Mono + BDM, are positive cells at the monocyte end of a monocyte -> macrophage axis
  ("recent tumour entry")? Is detection associated with a hypoxia score beyond the axis?

## 2. Data, compartments, positives
- GSE182109: `03_myeloid_labelled_v2.rds`, `gate_label`, all 16 GBM patients (ndGBM + rGBM). GSE162631:
  `02_gbm_clustered.rds`, labels from `results/pilot/gse162631_cluster_labels.tsv`, patient = `sample` (4).
- Compartments: BDM, Mono, MG, cDC2. `mixed`, `unassigned` and `non-myeloid` are excluded.
- Positive = raw count > 0; negative = raw count 0. Depth = `nCount_RNA`.

## 3. Analyses
**A.** For each gene and contrast X in {Mono, MG, cDC2} vs BDM, per patient: binomial GLM
`detected ~ is_X + log(nCount)` on the BDM + X cells. Evaluable patient: >= 20 cells in each compartment, and >= 20
positive and >= 20 negative cells across the two compartments. Family: 6 tests.

**B.** For each gene x compartment, per evaluable patient (>= 20 positive and >= 20 negative cells):
match 3 negatives to each positive by nearest log10(nCount), without replacement (greedy, positives in random order,
seed 42; all negatives are used if fewer than 3x are available). Pseudobulk = summed raw counts of the positives and of
the matched negatives. The target gene is removed. edgeR: `filterByExpr(group = status)`, TMM,
`~ patient + status`, `glmQLFit(robust = TRUE)`, QL F-test on status. Pooled fit over all evaluable patients of both
cohorts. One fit per cohort (if >= 2 evaluable patients there) gives the direction. Panel genes removed by
`filterByExpr` are reported as "not tested". Report-only diagnostics: per-patient depth balance (median log10 nCount,
positives - matched negatives) and axis score (positives - matched negatives).

**C.** Cells: Mono + BDM of each patient. Scores per cell = mean of log1p(counts / nCount x 1e4) over a gene set.
Axis = MAC - MONO, z-scored within patient; hypoxia z-scored within patient. Per evaluable patient (>= 20 positive
and >= 20 negative cells in Mono + BDM): C1 `detected ~ axis_z + log(nCount)`, C2 `detected ~ hyp_z + axis_z +
log(nCount)`; effect = logOR per SD. Family: 4 tests (2 genes x C1, C2). Predicted direction (tests are two-sided):
C1 < 0 for both genes; C2 < 0 for ASGR2.

Pooling in A and C: DerSimonian-Laird random-effects meta-analysis of per-patient logOR (SE from the GLM). Patients with
complete separation or non-converged fits are dropped from that test and counted. Direction by cohort = DL estimate
within the cohort (>= 2 evaluable patients).

## 4. Panels (checked gene by gene; approximate members left out, so they fall in "Other")
- **IS, immunosuppression (11):** CD274, PDCD1LG2, IL10, TGFB1, CD163, MRC1, IDO1, ARG1, HAVCR2, VSIG4, CCL22.
- **AP, antigen presentation / co-stimulation (13):** HLA-DRA, HLA-DRB1, HLA-DPA1, HLA-DPB1, HLA-DQA1, HLA-DQB1,
  CD74, CIITA, CD1C, CD1E, CD80, CD86, CD40.
- **LH, lectin hubs (10, without the target):** CLEC10A, ASGR2, CLEC12A, CLEC4A, CLEC7A, SIGLEC7, SIGLEC9,
  SIGLEC10, SIGLEC11, LGALS8, LGALS9.
- **MONO (7):** FCN1, S100A8, S100A9, S100A12, VCAN, SELL, CCR2. **MAC (7):** C1QA, C1QB, C1QC, APOE, APOC1,
  TREM2, GPNMB. LYZ and CD14 are left out (also high in macrophages / DC).
- **HYP (12):** VEGFA, ADM, NDRG1, BNIP3, P4HA1, ANGPTL4, SLC2A1, PGK1, CA9, ERO1A, MXI1, PDK1.

## 5. Rigour (confirmed with Davide, 2026-12-09)
A result is **CONFIRMATORY** only if all three hold: (i) >= 5 evaluable patients pooled across cohorts; (ii) BH
q < 0.05 within its family (A: the 6 tests; B: one gene x compartment x panel; C: the 4 tests); (iii) same sign in
both cohorts, each with >= 2 evaluable patients. Everything else is **EXPLORATORY**: per-patient effects and counts,
no verdict, never the sole basis of an ADR. Genes outside the panels are exploratory by definition.

**Negative results.** A: X not distinguishable from BDM. B: a compartment that meets (i) and (iii) but where no gene of a
panel passes means no confirmatory shift on that panel. C1 null or > 0: the "recent entry" hypothesis is not supported.

## 6. Sensitivities (reported, never decide)
S1: positive = >= 2 counts (negatives still 0). S2: ndGBM only (rGBM patients of GSE182109 dropped). S3: the
patient with the most positives in each test is dropped.

## 7. Seen before writing (disclosure)
Positive-cell census (`poscensus_*.tsv`: positives per patient x label / cluster, cells with >= 2 counts, CLEC10A & ASGR2
co-detection); old cell-level MAST DEA in GSE162631 (ASGR2 cluster 3: FCN1, S100A8/9/12, PLAC8, LYZ, CLEC12A,
CLEC4A, LGALS2 up, BNIP3, ANGPTL4, P4HA1 down; CLEC10A cluster 13: FCER1A, CD1C, CD1E); Gate 3/4 (CLEC12A, MRC1
and SIGLEC1 mark the BDM lineage); Core GBmap % by fine label. The C predictions come from that old DEA, so C needs a
blind replication (planned for session 11). Not computed before this file: A, B and C as defined above.

## 8. Fixes
A bug fix that leaves rules and thresholds unchanged is allowed: one line in the run log, then the whole script is
re-run. A change to a rule or threshold needs v2 (after asking Davide).
