# GSE163120 (human ND and recurrent GBM, CD45+; GEO raw Cell Ranger counts) -> input of targets_atlas_state.R.
# Author labels are mapped to the compartments of targets_atlas_state.md; the map is part of
# docs/preregistration/targets_replication_dc3.md. Only identity markers outside every panel, gene set and target
# are summarised here. Aggregates only in the outputs.
# Run (repo root): Rscript scripts/pilot/tasrep_prep_gse163120.R
# Out: data/processed/GSE163120/tas_input.rds, results/pilot/tasrep_prep_{cells,identity}.tsv, tasrep_prep.log

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})

RAW <- "data/raw/GSE163120"
OUT <- "results/pilot"
FILES <- list(
  rGBM  = c("GSM4972210_Human.GBM.R1_2_3_4_4nc.filtered.gene.bc.matrix.csv.gz",
            "GSM4972210_annot.Human.GBM.R1_2_3_4_4nc.csv.gz"),
  ndGBM = c("GSM4972211_Human.GBM.ND1_2_3_4_5_6_7.filtered.gene.bc.matrix.csv.gz",
            "GSM4972211_annot.Human.GBM.ND1_2_3_4_5_6_7.csv.gz"))
# TAM 1 = Mo-TAM, TAM 2 = MG-TAM (GEO summary + per-stratum counts; checked below on microglial markers).
# prol. TAM mixes origins; DC 1 / 3 / 4 are not cDC2 (checked below). The single ND "DC" cluster is coarse.
LABEL_MAP <- c("Monocytes" = "Mono", "TAM 1" = "BDM", "TAM 2" = "MG", "DC 2" = "cDC2", "DC" = "cDC2",
               "prol. TAM" = "mixed", "DC 1" = "other_DC", "DC 3" = "other_DC", "DC 4" = "other_DC",
               "T cells" = "non-myeloid", "NK cells" = "non-myeloid", "Regulatory T cells" = "non-myeloid",
               "B cells" = "non-myeloid", "Plasma B" = "non-myeloid", "Mast cells" = "non-myeloid")
IDENTITY <- c("P2RY12", "TMEM119", "CX3CR1", "FCER1A", "FLT3", "CLEC9A", "XCR1", "BATF3", "LILRA4", "CLEC4C",
              "CCR7", "LAMP3")

LOG <- file.path(OUT, "tasrep_prep.log")
cat(sprintf("tasrep_prep_gse163120.R run %s\n", format(Sys.time())), file = LOG)
say <- function(...) { m <- sprintf(...); cat(m, "\n"); cat(m, "\n", file = LOG, append = TRUE) }
tsv <- function(x, f) write.table(x, file.path(OUT, f), sep = "\t", quote = FALSE, row.names = FALSE)

load_part <- function(stratum) {
  f <- file.path(RAW, FILES[[stratum]])
  d <- fread(cmd = paste("zcat", shQuote(f[1])), header = TRUE)
  genes <- d[[1]]; d[[1]] <- NULL
  # dense -> sparse in column blocks to bound memory
  blocks <- split(seq_along(d), ceiling(seq_along(d) / 2000))
  m <- do.call(cbind, lapply(blocks, function(j) {
    x <- as.matrix(d[, ..j])
    stopifnot(!anyNA(x), all(x >= 0), all(x == round(x)))   # raw integer counts
    as(x, "CsparseMatrix")
  }))
  rownames(m) <- genes
  a <- fread(cmd = paste("zcat", shQuote(f[2])), header = TRUE)
  stopifnot(!anyDuplicated(genes), !anyDuplicated(a$cell), setequal(a$cell, colnames(m)))
  a <- a[match(colnames(m), a$cell), ]
  say("%s: %d genes x %d cells, integer counts", stratum, nrow(m), ncol(m))
  colnames(m) <- paste(stratum, colnames(m))
  list(m = m, author = a$cluster, sample = a$sample, stratum = rep(stratum, ncol(m)))
}
P <- lapply(names(FILES), load_part)

genes <- intersect(rownames(P[[1]]$m), rownames(P[[2]]$m))
say("genes: %d + %d, shared %d", nrow(P[[1]]$m), nrow(P[[2]]$m), length(genes))
cnt <- cbind(P[[1]]$m[genes, ], P[[2]]$m[genes, ])
author <- unlist(lapply(P, `[[`, "author")); sample <- unlist(lapply(P, `[[`, "sample"))
stratum <- unlist(lapply(P, `[[`, "stratum"))
# nCount over all genes of each file (before the intersection)
umi <- unlist(lapply(P, function(p) Matrix::colSums(p$m)), use.names = FALSE)
pat <- sub(" n\\.c\\.$", "", sample)                          # "R4 n.c." is a second sample of patient R4
stopifnot(all(author %in% names(LABEL_MAP)), length(umi) == ncol(cnt))
lab <- unname(LABEL_MAP[author])

dir.create("data/processed/GSE163120", recursive = TRUE, showWarnings = FALSE)
saveRDS(list(cnt = cnt, lab = lab, author = author, pat = pat, sample = sample, umi = umi, stratum = stratum),
        "data/processed/GSE163120/tas_input.rds")

cells <- as.data.table(list(patient = pat, sample = sample, stratum = stratum, author = author, label = lab))
tsv(cells[, .(n_cells = .N), by = .(patient, sample, stratum, author, label)][order(patient, sample, author)],
    "tasrep_prep_cells.tsv")

key <- paste(stratum, author, sep = "\r")
myel <- lab %in% c("Mono", "BDM", "MG", "cDC2", "mixed", "other_DC")
id <- intersect(IDENTITY, genes)
say("identity markers absent: %s", paste(setdiff(IDENTITY, genes), collapse = ", "))
ident <- rbindlist(lapply(split(which(myel), key[myel]), function(i) {
  pc <- round(100 * Matrix::rowMeans(cnt[id, i, drop = FALSE] > 0), 1)
  as.data.table(c(list(stratum = stratum[i[1]], author = author[i[1]], label = lab[i[1]], n_cells = length(i)),
                  as.list(pc)))
}))
tsv(ident, "tasrep_prep_identity.tsv")
print(ident)
say("median nCount (all cells): rGBM %.0f, ndGBM %.0f", median(umi[stratum == "rGBM"]), median(umi[stratum == "ndGBM"]))
