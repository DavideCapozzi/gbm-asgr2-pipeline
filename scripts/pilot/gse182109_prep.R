# GSE182109 two-step myeloid labelling for Gate 4 (docs/preregistration/gate4_gse182109.md §3).
# Labelling only, separate from the gate: uses QC metrics, label markers and cluster scores, never panel genes.
# Step 1: whole object (02 output) -> myeloid clusters (>= 50 % PTPRC > 0 AND mean Myeloid score > 0).
# Step 2: myeloid subset -> HVG, PCA, Harmony (patient), clustering with the same parameters -> label each
#         subcluster by top AddModuleScore (MG / BDM / Mono / cDC2); top - second < 0.1 -> "mixed".
# Run (repo root): ~/micromamba/envs/gbm-asgr2-pipeline/bin/Rscript scripts/pilot/gse182109_prep.R
# Out: data/processed/GSE182109/03_myeloid_labelled.rds (meta: patient, stratum, nCount_RNA, gate_label,
#      score_MG/BDM/Mono/cDC2) and results/pilot/gse182109_prep_{step1_clusters,labels,cells}.tsv

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(harmony)
})
source("scripts/pilot/gate4_rules.R")
source("scripts/pilot/gate_lib.R")
IN <- "data/processed/GSE182109/02_gbm_clustered.rds"
OUT_RDS <- "data/processed/GSE182109/03_myeloid_labelled.rds"
OUT <- "results/pilot"
TYPES <- names(LABEL_SETS)
out_tsv <- function(x, f) write.table(x, file.path(OUT, f), sep = "\t", quote = FALSE, row.names = FALSE)
set.seed(SEED)

obj <- readRDS(IN)
DefaultAssay(obj) <- "RNA"
cat("cells:", ncol(obj), "| genes:", nrow(obj), "| step-1 clusters:", nlevels(obj$seurat_clusters), "\n")

# ---- step 1: myeloid clusters (same 5-set score call as Gate 3 R; only Myeloid is used here) -------------
sets1 <- c(LABEL_SETS, list(Myeloid = MYELOID_SET))
cat("label markers missing:", paste(unlist(lapply(sets1, setdiff, rownames(obj))), collapse = ", "), "\n")
obj <- AddModuleScore(obj, features = lapply(sets1, intersect, rownames(obj)), name = "s1sc_", seed = SEED)
ptprc <- as.numeric(LayerData(obj, assay = "RNA", layer = "counts")["PTPRC", ] > 0)
mt <- myeloid_clusters(obj@meta.data[[paste0("s1sc_", length(sets1))]], ptprc, obj$seurat_clusters,
                       MYELOID_MIN_PTPRC_FRAC, MYELOID_MIN_SCORE)
cat("\n[STEP 1] whole-object clusters\n")
print(mt, digits = 3, row.names = FALSE)
out_tsv(mt, "gse182109_prep_step1_clusters.tsv")
keep <- colnames(obj)[as.character(obj$seurat_clusters) %in% mt$cluster[mt$myeloid]]
cat("myeloid clusters:", paste(mt$cluster[mt$myeloid], collapse = ", "), "| cells:", length(keep), "\n")
obj$step1_cluster <- obj$seurat_clusters
sub <- subset(obj, cells = keep)
rm(obj)
invisible(gc())
sub[["RNA"]] <- CreateAssay5Object(counts = LayerData(sub, assay = "RNA", layer = "counts"),
                                   data = LayerData(sub, assay = "RNA", layer = "data"))
sub@reductions <- list()

# ---- step 2: re-embed and re-cluster the myeloid subset --------------------------------------------------
sub <- FindVariableFeatures(sub, selection.method = "vst", nfeatures = NFEATURES, verbose = FALSE)
sub <- ScaleData(sub, features = VariableFeatures(sub), verbose = FALSE)
sub <- RunPCA(sub, npcs = NPCS, seed.use = SEED, verbose = FALSE)
set.seed(SEED)
sub <- RunHarmony(sub, group.by.vars = HARMONY_VAR, verbose = FALSE)
sub <- FindNeighbors(sub, dims = PCA_DIMS, reduction = "harmony", verbose = FALSE)
sub <- FindClusters(sub, resolution = RESOLUTION, random.seed = SEED, verbose = FALSE)

sets <- lapply(LABEL_SETS, intersect, rownames(sub))
sub <- AddModuleScore(sub, features = sets, name = "lab_", seed = SEED)
sc <- sub@meta.data[, paste0("lab_", seq_along(sets))]
colnames(sc) <- names(sets)
lt <- label_clusters(sc, sub$seurat_clusters, TYPES, LABEL_MARGIN)
lt$second <- apply(lt[, TYPES], 1, function(v) TYPES[order(-v)][2])
lt <- lt[, c("cluster", "n_cells", TYPES, "top", "second", "margin", "label")]
cat("\n[LABELS] myeloid subclusters (scores = AddModuleScore subcluster means)\n")
print(lt, digits = 3, row.names = FALSE)
out_tsv(lt, "gse182109_prep_labels.tsv")

sub$gate_label <- cells_from_clusters(sub$seurat_clusters, lt$cluster, lt$label)
for (t in TYPES) sub@meta.data[[paste0("score_", t)]] <- sc[[t]]
cells <- as.data.frame.matrix(table(patient = sub$patient, label = sub$gate_label))
cells <- cbind(patient = rownames(cells), stratum = sub$stratum[match(rownames(cells), sub$patient)], cells)
cat("\n[CELLS] patients x label\n")
print(cells, row.names = FALSE)
out_tsv(cells, "gse182109_prep_cells.tsv")
has <- c(MG = any(lt$label == "MG"), BDM = any(lt$label == "BDM"))
cat("\nMG subcluster present:", has["MG"], "| BDM subcluster present:", has["BDM"], "->",
    if (all(has)) "labelling usable" else "Gate 4 = NOT EVALUABLE (prereg §3, no rescue)", "\n")

sub <- DietSeurat(sub, layers = c("counts", "data"), assays = "RNA")
saveRDS(sub, OUT_RDS)
cat("saved:", OUT_RDS, "| cells:", ncol(sub), "\n")
