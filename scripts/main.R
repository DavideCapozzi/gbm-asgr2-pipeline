# scripts/main.R
# Usage:
#   Rscript scripts/main.R GSM3828672
#   Rscript scripts/main.R GSE162631

DATASET <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(DATASET)) DATASET <- "GSE162631"

configs <- list(
  GSM3828672 = list(
    dataset_id        = "GSM3828672",
    format            = "tpm_tsv",
    data_path         = "data/raw/GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz",
    project_name      = "GBM_SmartSeq2",
    norm_method       = "log2tpm",
    feature_method    = "dispersion",
    nfeatures         = 2000,
    qc_min_feat       = 1000,
    qc_max_feat       = 8000,
    qc_max_mt         = 15,
    scale_all         = TRUE,
    use_harmony       = FALSE,
    harmony_var       = NULL,
    samples           = NULL,
    genes_of_interest = c("ASGR2", "CLEC10A"),
    violin_genes      = NULL,
    results_dir       = "results/GSM3828672",
    processed_dir     = "data/processed/GSM3828672"
  ),
  GSE162631 = list(
    dataset_id        = "GSE162631",
    format            = "10x_nested_zip",
    data_path         = "data/raw/GSE162631_raw_counts_matrix.zip.gz",
    project_name      = "GBM_10X_GSE162631",
    norm_method       = "lognorm",
    feature_method    = "vst",
    nfeatures         = 2000,
    qc_min_feat       = 200,
    qc_max_feat       = 6000,
    qc_max_mt         = 20,
    scale_all         = FALSE,
    use_harmony       = TRUE,
    harmony_var       = "sample",
    samples           = c("R1_T", "R2_T", "R3_T", "R4_T"),
    genes_of_interest = c("ASGR2", "CLEC10A"),
    violin_genes      = c("MRC1"),   # immunosuppressive M2/TAM marker (pro-tumor narrative)
    results_dir       = "results/GSE162631",
    processed_dir     = "data/processed/GSE162631"
  ),
  # Gate 4 (docs/preregistration/gate4_gse182109.md): parameters from GSE162631, Harmony on patient.
  # Run only 01 and 02 for this dataset (03 is not part of Gate 4).
  GSE182109 = list(
    dataset_id        = "GSE182109",
    format            = "10x_flat_mtx",
    data_path         = "data/raw/GSE182109/extracted",
    project_name      = "GBM_10X_GSE182109",
    norm_method       = "lognorm",
    feature_method    = "vst",
    nfeatures         = 2000,
    qc_min_feat       = 200,
    qc_max_feat       = 6000,
    qc_max_mt         = 20,
    scale_all         = FALSE,
    use_harmony       = TRUE,
    harmony_var       = "patient",
    # LGG-03, LGG-04 excluded (prereg §2); no IDH status on GEO, so author classes ndGBM / rGBM are used
    samples           = c("ndGBM-01-A", "ndGBM-01-C", "ndGBM-01-D", "ndGBM-01-F",
                          "ndGBM-02-1", "ndGBM-02-2", "ndGBM-02-4", "ndGBM-02-5",
                          "ndGBM-03-1", "ndGBM-03-2", "ndGBM-03-3",
                          "ndGBM-04", "ndGBM-05", "ndGBM-06", "ndGBM-07", "ndGBM-08", "ndGBM-09", "ndGBM-10",
                          "ndGBM-11-A", "ndGBM-11-B", "ndGBM-11-C", "ndGBM-11-D",
                          "rGBM-01-A", "rGBM-01-B", "rGBM-01-C", "rGBM-01-D",
                          "rGBM-02-2", "rGBM-02-3", "rGBM-02-4", "rGBM-02-5",
                          "rGBM-03-1", "rGBM-03-2", "rGBM-03-3",
                          "rGBM-04-1", "rGBM-04-2", "rGBM-04-3", "rGBM-04-4",
                          "rGBM-05-1", "rGBM-05-2", "rGBM-05-3"),
    patient_pattern   = "^([A-Za-z]+-[0-9]+).*$",   # sample -> patient (all regions pooled)
    stratum_pattern   = "^([A-Za-z]+)-.*$",         # sample -> ndGBM / rGBM
    genes_of_interest = character(0),   # blinded: 02 must not compute panel-gene detection (prereg §10)
    violin_genes      = NULL,
    results_dir       = "results/GSE182109",
    processed_dir     = "data/processed/GSE182109"
  )
)

if (!DATASET %in% names(configs)) {
  stop(paste0("Unknown dataset: '", DATASET, "'. Valid options: ", paste(names(configs), collapse = ", ")))
}

config <- configs[[DATASET]]
assign("config", config, envir = .GlobalEnv)

# Pre-flight checks — fail early with a clear message rather than mid-pipeline
if (isTRUE(config$use_harmony) && !requireNamespace("harmony", quietly = TRUE)) {
  stop("Package 'harmony' is required for dataset '", DATASET, "' but is not installed.\n",
       "Install it with: conda install -n gbm-asgr2-pipeline r-harmony\n",
       "Or from within R: install.packages('harmony')")
}

message(paste0("\n=== Running pipeline for dataset: ", DATASET, " ===\n"))

source("scripts/01_preprocessing.R")
source("scripts/02_clustering_annotation.R")
source("scripts/03_dea_and_plotting.R")

message(paste0("\n=== Pipeline completed for dataset: ", DATASET, " ==="))
message(paste0("Results: ", config$results_dir))
message(paste0("Processed data: ", config$processed_dir))
