# Gate 3 part R: does the lectin module (LGALS3, CLEC5A, ASGR1) replicate BDM > MG in GSE162631 (Xie 2021, 4 pts)?
# Rules fixed in notes/LEDGER.md (Gate 3, 2026-12-04) before any GSE162631 expression value was seen:
# - Cluster labels: top AddModuleScore among MG / BDM / Mono / cDC2 (no panel gene used as marker);
#   myeloid cluster = >= 50 % PTPRC > 0 and Myeloid (AIF1, CD68) score > 0; top - second < 0.1 -> "mixed", excluded.
# - Detection = % cells with counts > 0. Evaluable patient x type = >= 50 cells.
# - Gene passes: >= 3 evaluable patients, BDM > MG in >= 75 % of them, and BDM > MG in >= 2/3 nCount terciles.
# - Gate R passes: >= 2/3 module genes pass. CLEC10A, ASGR2 (targets) and CLEC12A (control) reported, not gated.
# Sensitivity (reported, not gating): cell-level MG/BDM call inside myeloid clusters (|MG - BDM score| > 0.1).
# Run (repo root, workstation):
#   ~/micromamba/envs/gbm-asgr2-pipeline/bin/Rscript scripts/pilot/gse162631_replication.R
# Out: results/pilot/gse162631_{cluster_labels,pct_by_patient_type,gate_r}.tsv (aggregates only)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
RDS <- if (length(args)) args[1] else "data/processed/GSE162631/02_gbm_clustered.rds"
OUT <- "results/pilot"
MIN_CELLS <- 50
MARGIN <- 0.1
TYPES <- c("MG", "BDM", "Mono", "cDC2")
SETS <- list(
  MG = c("P2RY12", "TMEM119", "CX3CR1", "SALL1"),
  BDM = c("ITGA4", "CD163", "TGFBI", "LYZ", "EMP3"),
  Mono = c("CD14", "FCN1", "VCAN", "S100A8"),
  cDC2 = c("CD1C", "FCER1A", "CD1E", "FLT3"),
  Myeloid = c("AIF1", "CD68")
)
MODULE <- c("LGALS3", "CLEC5A", "ASGR1")
GENES <- c(MODULE, "CLEC10A", "ASGR2", "CLEC12A")

write_tsv <- function(x, f) write.table(x, file.path(OUT, f), sep = "\t", quote = FALSE, row.names = FALSE)

label_clusters <- function(sc, cl, ptprc_pos) {
  cs <- aggregate(sc, list(cluster = cl), mean)
  cs$n_cells <- as.integer(table(cl)[as.character(cs$cluster)])
  cs$pct_PTPRC <- as.numeric(tapply(ptprc_pos, cl, mean)[as.character(cs$cluster)])
  cs$myeloid <- cs$pct_PTPRC >= 0.5 & cs$Myeloid > 0
  m <- as.matrix(cs[, TYPES])
  srt <- t(apply(m, 1, sort, decreasing = TRUE))
  cs$top <- TYPES[max.col(m, ties.method = "first")]
  cs$margin <- srt[, 1] - srt[, 2]
  cs$label <- ifelse(!cs$myeloid, "non-myeloid", ifelse(cs$margin < MARGIN, "mixed", cs$top))
  cs
}

pct_table <- function(det, lab, pat) {
  keep <- lab %in% TYPES
  pct <- aggregate(det[keep, , drop = FALSE] * 100, list(patient = pat[keep], type = lab[keep]), mean)
  n <- as.data.frame(table(patient = pat[keep], type = lab[keep]), responseName = "n_cells")
  merge(n[n$n_cells > 0, ], pct, by = c("patient", "type"))
}

gate_gene <- function(g, pct, det, lab, umi) {
  ev <- 0
  win <- 0
  for (p in unique(pct$patient)) {
    b <- pct[pct$patient == p & pct$type == "BDM", ]
    m <- pct[pct$patient == p & pct$type == "MG", ]
    if (nrow(b) == 1 && nrow(m) == 1 && b$n_cells >= MIN_CELLS && m$n_cells >= MIN_CELLS) {
      ev <- ev + 1
      win <- win + (b[[g]] > m[[g]])
    }
  }
  idx <- which(lab %in% c("BDM", "MG"))
  dep <- NA
  if (all(c("BDM", "MG") %in% lab[idx])) {
    terc <- cut(umi[idx], unique(quantile(umi[idx], c(0, 1 / 3, 2 / 3, 1))), include.lowest = TRUE)
    d <- tapply(det[idx, g], list(terc, lab[idx]), mean)
    dep <- sum(d[, "BDM"] > d[, "MG"], na.rm = TRUE)
  }
  need <- ceiling(0.75 * ev)
  data.frame(gene = g, in_module = g %in% MODULE, evaluable_pts = ev, bdm_gt_mg_pts = win, needed = need,
             depth_terciles_bdm_gt_mg = dep,
             pass = ev >= 3 && win >= need && !is.na(dep) && dep >= 2)
}

run_gate <- function(det, lab, pat, umi, tag) {
  pct <- pct_table(det, lab, pat)
  pct$labelling <- tag
  g <- do.call(rbind, lapply(GENES, gate_gene, pct = pct, det = det, lab = lab, umi = umi))
  g$labelling <- tag
  n <- sum(g$pass[g$in_module])
  cat(sprintf("\nGate 3 R [%s]: module genes passing = %d/3 -> %s\n", tag, n, if (n >= 2) "PASS" else "FAIL"))
  list(pct = pct, gate = g)
}

main <- function() {
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  obj <- readRDS(RDS)
  DefaultAssay(obj) <- "RNA"
  miss <- lapply(SETS, setdiff, rownames(obj))
  cat("markers missing from rownames:", paste(unlist(miss), collapse = ", "), "\n")
  sets <- lapply(SETS, intersect, rownames(obj))
  obj <- AddModuleScore(obj, features = sets, name = "sc_", seed = 42)
  sc <- obj@meta.data[, paste0("sc_", seq_along(sets))]
  colnames(sc) <- names(sets)
  cl <- obj$seurat_clusters
  cnt <- LayerData(obj, assay = "RNA", layer = "counts")
  cs <- label_clusters(sc, cl, as.numeric(cnt["PTPRC", ] > 0))
  write_tsv(cs, "gse162631_cluster_labels.tsv")
  print(cs, digits = 3, row.names = FALSE)

  lab <- cs$label[match(as.character(cl), as.character(cs$cluster))]
  pat <- as.character(obj$sample)
  det <- as.matrix(t(cnt[GENES, ] > 0))
  umi <- obj$nCount_RNA
  cat("\ncells per patient x label:\n")
  print(table(pat, lab))
  prim <- run_gate(det, lab, pat, umi, "cluster")

  # sensitivity: cell-level MG/BDM call inside myeloid clusters
  myel <- lab %in% c(TYPES, "mixed")
  dd <- sc$MG - sc$BDM
  lab2 <- ifelse(myel & dd > MARGIN, "MG", ifelse(myel & dd < -MARGIN, "BDM",
                 ifelse(lab %in% c("Mono", "cDC2"), lab, "other")))
  sens <- run_gate(det, lab2, pat, umi, "cell_sensitivity")

  pct <- rbind(prim$pct, sens$pct)
  write_tsv(pct, "gse162631_pct_by_patient_type.tsv")
  gate <- rbind(prim$gate, sens$gate)
  write_tsv(gate, "gse162631_gate_r.tsv")
  cat("\n% > 0 by patient x type:\n")
  print(pct, digits = 3, row.names = FALSE)
  cat("\ngate table:\n")
  print(gate, row.names = FALSE)
}

main()
