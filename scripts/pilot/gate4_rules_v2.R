# Gate 4 rules v2: constants only. v1 constants (gate4_rules.R, from gate4_gse182109.md) plus the v2
# changes in docs/preregistration/gate4_gse182109_v2.md (numbered rows of its change table). No functions.
# If this file and the pre-registration (v1 + v2) disagree, the pre-registration wins and the run stops.

# §0 / ADR 0002: genes
MODULE <- c("LGALS3", "CLEC5A", "ASGR1")                  # §0 module under test
REFERENCES <- c("CLEC12A", "MRC1", "SIGLEC1")             # §6 lineage references
TARGETS <- c("CLEC10A", "ASGR2")                          # §8 Part D
# §7 "outside the panel": the 15-gene lectin panel of ADR 0002 (scripts/pilot/panel_genes.txt)
PANEL <- c("ASGR2", "CLEC10A", "ASGR1", "SIGLEC9", "CLEC12A", "SIGLEC7", "SIGLEC10", "CD33",
           "SIGLEC1", "CLEC7A", "CLEC4A", "CLEC5A", "CD209", "MRC1", "LGALS3")

# §2: strata
PRIMARY_STRATUM <- "ndGBM"                                # decides
SECOND_STRATUM <- "rGBM"                                  # reported only
EXCLUDED_CLASSES <- c("LGG")                              # LGG and IDH-mutant excluded

# §3: processing (GSE162631 config parameters)
QC_MIN_FEAT <- 200
QC_MAX_FEAT <- 6000
QC_MAX_MT <- 20
NFEATURES <- 2000                                         # VST HVG
NPCS <- 30                                                # RunPCA npcs as in 02 (dims used: PCA_DIMS)
PCA_DIMS <- 1:20
RESOLUTION <- 0.5                                         # Louvain
HARMONY_VAR <- "patient"
SEED <- 42
# §3 step 1: myeloid cluster
MYELOID_SET <- c("AIF1", "CD68")
MYELOID_MIN_PTPRC_FRAC <- 0.5                             # >= 50 % cells with PTPRC > 0
MYELOID_MIN_SCORE <- 0                                    # mean Myeloid score > 0
# §3 labels
LABEL_SETS <- list(
  MG   = c("P2RY12", "TMEM119", "CX3CR1", "SALL1"),
  BDM  = c("ITGA4", "CD163", "TGFBI", "LYZ", "EMP3"),
  Mono = c("CD14", "FCN1", "VCAN", "S100A8"),
  cDC2 = c("CD1C", "FCER1A", "CD1E", "FLT3")
)
LABEL_MARGIN <- 0.1                                       # top - second < 0.1 -> "mixed"

# §4: measures
MIN_GROUP_CELLS <- 50                                     # patient x label group counts if >= 50 cells
# detection = raw counts > 0; logOR from detected ~ is_BDM + log(nCount_RNA), binomial

# §5: Part A
A_MIN_PATIENTS <- 5
A_PATIENT_FRAC <- 0.75                                    # BDM > MG in >= ceiling(0.75 n)
A_MIN_TERCILES <- 2                                       # of 3 nCount terciles
A_MIN_MODULE_PASS <- 2                                    # of 3 module genes
DROP_FRAC <- 2 / 3                                        # module gene dropped if BDM > MG in < 2/3

# §6: Part B
B_PATIENT_FRAC <- 0.75                                    # D > 0 in >= ceiling(0.75 n)
B_MIN_PATIENTS <- 5
B_MIN_REFS_BEATEN <- 2                                    # of 3 references
B_MIN_MODULE_PASS <- 2

# §7: Part C
C_N_BACKGROUND <- 200
C_MIN_DETECT_FRAC <- 0.01                                 # detected in >= 1 % of myeloid cells
C_RANK_WINDOW_FRAC <- 0.01                                # +/- 1 % rank window
C_PERCENTILE <- 90                                        # >= 90th percentile reading

# §8: Part D
D1_MIN_CDC2 <- 30
D1_MIN_OTHER <- 50
D_PATIENT_FRAC <- 0.75
D4_MIN_PCT <- 5
D4_MIN_PATIENTS <- 3

# ---- v2 (docs/preregistration/gate4_gse182109_v2.md) ----
PREREG_FILES <- c("docs/preregistration/gate4_gse182109.md", "docs/preregistration/gate4_gse182109_v2.md")
LABEL_RULE <- "positive_candidates"   # v2 row 1: candidate type = subcluster mean score > CANDIDATE_MIN
CANDIDATE_MIN <- 0                     # v2 row 1
FALLBACK_CELL_LEVEL <- TRUE            # v2 row 2: cell-level MG/BDM call decides if subcluster labels fail
S4_EXCLUDE_PATIENTS <- c("ndGBM-10", "ndGBM-11")   # v2 S4: GEO grade III / II, reported only
