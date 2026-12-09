# Positive-cell census for the target lectins (CLEC10A, ASGR2): where are the positive cells, and how many per
# patient x compartment? Feeds the power assessment for a CLEC10A/ASGR2-first reframing (session 9, 2026-12-09).
# Descriptive only, aggregates only (counts, %). Detection = raw counts > 0; "robust" = counts >= 2.
# Run (repo root): Rscript scripts/pilot/positive_cell_census.R
# Out: results/pilot/poscensus_<dataset>_{bycluster,bylabel}.tsv, results/pilot/poscensus_coexpr.tsv

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
OUT <- "results/pilot"
GENES <- c("CLEC10A", "ASGR2", "ASGR1", "CLEC12A")
MARK <- c("PTPRC", "AIF1", "CD68", "P2RY12", "TMEM119", "ITGA4", "CD163", "CD14", "FCN1", "CD1C", "FCER1A",
          "GFAP", "SOX2", "OLIG2", "PECAM1", "CD3E", "MKI67")
tsv <- function(x, f) write.table(x, file.path(OUT, f), sep = "\t", quote = FALSE, row.names = FALSE)

census <- function(cnt, group, patient) {
  g <- intersect(GENES, rownames(cnt))
  x <- cnt[g, , drop = FALSE]
  key <- paste(group, patient, sep = "\r")
  rows <- lapply(split(seq_along(key), key), function(i) {
    xi <- x[, i, drop = FALSE]
    d <- data.frame(group = group[i[1]], patient = patient[i[1]], n_cells = length(i), stringsAsFactors = FALSE)
    for (gg in g) {
      d[[paste0(gg, "_pos")]] <- sum(xi[gg, ] > 0)
      d[[paste0(gg, "_pos2")]] <- sum(xi[gg, ] >= 2)
    }
    if (all(c("CLEC10A", "ASGR2") %in% g)) d$both_pos <- sum(xi["CLEC10A", ] > 0 & xi["ASGR2", ] > 0)
    d
  })
  do.call(rbind, rows)
}

cluster_table <- function(obj, cl, ds) {
  cnt <- LayerData(obj, assay = "RNA", layer = "counts")
  m <- intersect(c(GENES, MARK), rownames(cnt))
  det <- cnt[m, , drop = FALSE] > 0
  res <- do.call(rbind, lapply(split(seq_along(cl), cl), function(i) {
    d <- data.frame(dataset = ds, cluster = cl[i[1]], n_cells = length(i))
    pr <- Matrix::rowMeans(det[, i, drop = FALSE]) * 100
    for (g in m) d[[g]] <- round(pr[[g]], 2)
    for (g in intersect(c("CLEC10A", "ASGR2"), m)) d[[paste0(g, "_n")]] <- sum(det[g, i])
    d
  }))
  res[order(as.numeric(as.character(res$cluster))), ]
}

coex <- list()
add_coex <- function(cnt, mask, ds, grp) {
  a <- cnt["CLEC10A", mask] > 0
  b <- cnt["ASGR2", mask] > 0
  n <- sum(mask)
  coex[[length(coex) + 1]] <<- data.frame(dataset = ds, group = grp, n_cells = n, CLEC10A_pos = sum(a),
                                          ASGR2_pos = sum(b), both_obs = sum(a & b),
                                          both_exp = round(sum(a) * sum(b) / n, 2))
}

# ---- GSE182109: whole TME clusters + v2 myeloid labels --------------------------------------------------
t0 <- Sys.time()
o <- readRDS("data/processed/GSE182109/02_gbm_clustered.rds")
tsv(cluster_table(o, as.character(o$seurat_clusters), "GSE182109"), "poscensus_GSE182109_bycluster.tsv")
rm(o); invisible(gc())
m <- readRDS("data/processed/GSE182109/03_myeloid_labelled_v2.rds")
cnt <- LayerData(m, assay = "RNA", layer = "counts")
lab <- as.character(m$gate_label)
bl <- census(cnt, lab, as.character(m$patient))
bl$stratum <- m$stratum[match(bl$patient, m$patient)]
tsv(bl, "poscensus_GSE182109_bylabel.tsv")
sc <- as.character(m$seurat_clusters)
bs <- census(cnt, paste0("sub", sc, ":", lab), as.character(m$patient))
tsv(bs, "poscensus_GSE182109_bysubcluster.tsv")
for (l in c("BDM", "Mono", "MG", "cDC2", "unassigned")) add_coex(cnt, lab == l, "GSE182109", l)
add_coex(cnt, rep(TRUE, ncol(cnt)), "GSE182109", "all myeloid")
rm(m, cnt); invisible(gc())
cat("GSE182109 done", format(Sys.time() - t0), "\n")

# ---- GSE162631: clusters labelled as in Gate 3 R ---------------------------------------------------------
o <- readRDS("data/processed/GSE162631/02_gbm_clustered.rds")
cl <- as.character(o$seurat_clusters)
tsv(cluster_table(o, cl, "GSE162631"), "poscensus_GSE162631_bycluster.tsv")
lt <- read.delim(file.path(OUT, "gse162631_cluster_labels.tsv"), stringsAsFactors = FALSE)
lab <- lt$label[match(cl, as.character(lt$cluster))]
cnt <- LayerData(o, assay = "RNA", layer = "counts")
tsv(census(cnt, lab, as.character(o$sample)), "poscensus_GSE162631_bylabel.tsv")
for (l in c("BDM", "Mono", "MG", "cDC2")) add_coex(cnt, lab %in% l, "GSE162631", l)
rm(o, cnt); invisible(gc())
cat("GSE162631 done", format(Sys.time() - t0), "\n")

# ---- GSM3828672 (Smart-seq2, TPM): clusters only; patient = cell-name prefix ----------------------------
o <- readRDS("data/processed/GSM3828672/02_gbm_clustered.rds")
cl <- as.character(o$seurat_clusters)
tsv(cluster_table(o, cl, "GSM3828672"), "poscensus_GSM3828672_bycluster.tsv")
pat <- sub("[-_.].*$", "", colnames(o))
cnt <- LayerData(o, assay = "RNA", layer = "counts")
tsv(census(cnt, cl, pat), "poscensus_GSM3828672_bylabel.tsv")
rm(o, cnt); invisible(gc())

tsv(do.call(rbind, coex), "poscensus_coexpr.tsv")
cat("done", format(Sys.time() - t0), "\n")
