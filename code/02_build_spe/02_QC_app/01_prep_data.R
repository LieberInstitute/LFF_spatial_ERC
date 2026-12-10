## Prepare QC Visium app inputs for spatialLIBD::prepare_app_inputs().

library("spatialLIBD")
library("dplyr")
library("here")
library("sessioninfo")

## Preparation requires the new spatialLIBD dataset API and BPCells.
if (!"prepare_app_inputs" %in% getNamespaceExports("spatialLIBD")) {
    stop("Install a spatialLIBD version providing prepare_app_inputs() before running this script.")
}
if (!requireNamespace("BPCells", quietly = TRUE) ||
    utils::packageVersion("BPCells") < "0.3.1") {
    stop("App preparation requires BPCells >= 0.3.1.")
}
app_dir <- here("code", "02_build_spe", "02_QC_app")
app_inputs_dir <- file.path(app_dir, "spe_raw_app")
if (file.exists(app_inputs_dir)) {
    stop("Prepared dataset already exists: ", app_inputs_dir,
         ". Choose a new output directory or archive the previous dataset before rerunning.")
}

#### Load the data ####
spe_file <- here("processed-data", "02_build_spe", "spe_raw.rds")
if (!file.exists(spe_file)) {
    stop("Raw SpatialExperiment not found: ", spe_file)
}
spe <- readRDS(spe_file)

## Match the names used by the app
colnames(colData(spe)) <- gsub("X10x", "10x", colnames(colData(spe)))

#### Add QC annotations ####
qc_file <- here("processed-data", "02_build_spe", "05_QC_spe", "spe_qc_anno_clean.csv")
stopifnot(file.exists(qc_file))
qc_anno_clean <- read.csv(qc_file)
pd <- as.data.frame(colData(spe)) |>
    left_join(qc_anno_clean |> select(qc_anno, key = spot_name)) |>
    mutate(qc_anno = factor(ifelse(is.na(qc_anno) & in_tissue, "None", qc_anno)),
           scran_qc_anno = factor(ifelse(as.logical(scran_discard), paste0("scran-", qc_anno), as.character(qc_anno))))

spe$qc_anno <- pd$qc_anno
spe$scran_qc_anno <- pd$scran_qc_anno

## Drop images the app does not use
imgData(spe) <- imgData(spe)[
    !imgData(spe)$image_id %in% c("hires", "detected", "aligned"),
]

## Prepare once, not during app startup. Deploy the whole directory.
message(Sys.time(), " - Prepare disk-backed QC app dataset")
spatialLIBD::prepare_app_inputs(spe, output_dir = app_inputs_dir)

# slurmjobs::job_single('01_prep_data', create_shell = TRUE, memory = '25G', command = "Rscript 01_prep_data.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
sessioninfo::session_info()
