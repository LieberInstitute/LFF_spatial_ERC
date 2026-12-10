## Louise Huuki-Myers, Dec 2026
## Prepare Xenium spatialLIBD app inputs for spatialLIBD::prepare_app_inputs().
## Inputs: cell-level Bansky SPE (13_xenium_bansky_embedding) and the xSpD
## pseudobulk/modeling outputs from 14_xenium_pseudobulk_model_register.R (var = "xSpD").

#### Set Up ####

library("spatialLIBD")
library("here")
library("qs2")
library("sessioninfo")

## Preparation requires the new spatialLIBD dataset API and BPCells.
if (!"prepare_app_inputs" %in% getNamespaceExports("spatialLIBD")) {
    stop("Install a spatialLIBD version providing prepare_app_inputs() before running this script.")
}
if (!requireNamespace("BPCells", quietly = TRUE) ||
    utils::packageVersion("BPCells") < "0.3.1") {
    stop("App preparation requires BPCells >= 0.3.1.")
}
app_dir <- here("code", "23_spatialLIBD_app_Xenium")
app_inputs_dir <- file.path(app_dir, "spe_xenium_app")
if (file.exists(app_inputs_dir)) {
    stop("Prepared dataset already exists: ", app_inputs_dir,
         ". Choose a new output directory or archive the previous dataset before rerunning.")
}

#### Load the cell-level SPE ####
spe_file <- here("processed-data", "21_Xenium", "13_xenium_bansky_embedding", "spe_xenium_bansky.qs2")
if (!file.exists(spe_file)) {
    stop("Input not found: ", spe_file,
         ". 13_xenium_bansky_embedding.R writes spe_xenium_bansky_prelim.qs2.")
}
message(Sys.time(), " - Load SPE data")
spe <- qs_read(spe_file)

## Keep the SpX palette, which covers the xSpD domains, then drop metadata
SpX_colors <- metadata(spe)$SpX_colors
metadata(spe) <- list()

## Drop assays and reduced dims the app does not use
assays(spe)$counts <- NULL
assays(spe)$nucleus_normcounts <- NULL
assays(spe)$cell_normcounts <- NULL
assays(spe)$H0 <- NULL
assays(spe)$H1 <- NULL

spe$path <- NULL
spe$total <- NULL

reducedDims(spe)$PCA <- NULL
reducedDims(spe)$TSNE <- NULL
reducedDims(spe)$UMAP <- NULL
reducedDims(spe)$UMAP_M1_lam0.8 <- NULL

colnames(rowData(spe))[1:2] <- c("gene_id", "gene_name")
rowData(spe)$gene_search <- paste0(rowData(spe)$gene_name, "; ", rowData(spe)$gene_id)
rownames(spe) <- rowData(spe)$gene_id

spe$key <- colnames(spe)
spe$ManualAnnotation <- spe$xSpD

stopifnot(all(as.character(spe$xSpD) %in% names(SpX_colors)))
spe$xSpD_colors <- SpX_colors[as.character(spe$xSpD)]

check_spe(spe,
          datatype = "Xenium",
          variables = c("sum_gex", "detected_gex"))

#### Modeling outputs from 14_xenium_pseudobulk_model_register.R (var = "xSpD") ####
data_dir_14 <- here("processed-data", "21_Xenium", "14_xenium_pseudobulk_model_register")
pb_file <- file.path(data_dir_14, "spe_xenium_pseudobulk-xSpD.rds")
modeling_file <- file.path(data_dir_14, "xenium_modeling_results-xSpD.rds")
stopifnot(file.exists(pb_file), file.exists(modeling_file))

## The pseudobulk object gets xSpD_colors, so it is saved here rather than linked
spe_pb <- readRDS(pb_file)
stopifnot(all(as.character(spe_pb$xSpD) %in% names(SpX_colors)))
spe_pb$xSpD_colors <- SpX_colors[as.character(spe_pb$xSpD)]
saveRDS(spe_pb, file = file.path(app_dir, "spe_xenium_pseudobulk-xSpD.rds"))

file.copy(modeling_file, file.path(app_dir, "xenium_modeling_results-xSpD.rds"), overwrite = TRUE)

## Prepare once, not during app startup. Deploy the whole directory.
message(Sys.time(), " - Prepare disk-backed Xenium app dataset")
spatialLIBD::prepare_app_inputs(spe, output_dir = app_inputs_dir)

slurmjobs::job_single('01_prep_data', create_shell = TRUE, memory = '50G', command = "Rscript 01_prep_data.R")


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
sessioninfo::session_info()
