# Runs pipeline steps 01 and 02 only for GSE182109 (Gate 4), with the config parsed from scripts/main.R.
# main.R is not sourced because it would also run 03 (DEA), which is not part of Gate 4.
# Run (repo root): ~/micromamba/envs/gbm-asgr2-pipeline/bin/Rscript scripts/pilot/gse182109_run01_02.R
ex <- parse("scripts/main.R")
for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("configs"))) eval(e)
config <- configs$GSE182109
set.seed(42)
source("scripts/01_preprocessing.R")
rm(list = setdiff(ls(), "config")); invisible(gc())
set.seed(42)
source("scripts/02_clustering_annotation.R")
