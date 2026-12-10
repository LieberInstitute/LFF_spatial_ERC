## Louise Huuki-Myers, Nov 2024
## Prepare vSpD Visium app inputs for spatialLIBD::prepare_app_inputs().
## Assays stay HDF5-backed; prepare_app_inputs() streams them into BPCells.

library("spatialLIBD")
library("HDF5Array")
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
app_dir <- here("code", "07_spatialLIBD_app")
app_inputs_dir <- file.path(app_dir, "spe_ERC_app-vSpD")
if (file.exists(app_inputs_dir)) {
    stop("Prepared dataset already exists: ", app_inputs_dir,
         ". Choose a new output directory or archive the previous dataset before rerunning.")
}

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "spe_objects", "spe_ERC_annotated"))

## Require current domain annotations; do not relabel legacy SpD models.
stopifnot("vSpD" %in% colnames(colData(spe)), !anyNA(spe$vSpD))
spe$spatialLIBD <- spe$vSpD

## Use the project palette stored by 19_SpD_update_spe.R.
vSpD_colors <- metadata(spe)$SpD_colors
stopifnot(!is.null(names(vSpD_colors)), !anyDuplicated(names(vSpD_colors)),
          all(unique(as.character(spe$vSpD)) %in% names(vSpD_colors)))
spe$vSpD_colors <- vSpD_colors[as.character(spe$vSpD)]
stopifnot(!anyNA(spe$vSpD_colors))

## Nuclei per spot from segmentation (16_nuclear_counts); keys are barcode_VNum
nuc_counts <- do.call(rbind, lapply(
    list.files(here("processed-data", "16_nuclear_counts"), pattern = "[.]csv[.]gz$", full.names = TRUE),
    function(f) read.csv(gzfile(f))
))
spot_key <- paste0(sub("_Br[0-9]+$", "", colnames(spe)), "_", spe$VNum)
stopifnot(all(spot_key %in% nuc_counts$key))
spe$cell_count <- nuc_counts$num_nuclei_within[match(spot_key, nuc_counts$key)]
stopifnot(!anyNA(spe$cell_count))

## Complete spot-level annotations before writing the prepared dataset.
rowData(spe)$gene_search <- paste0(rowData(spe)$gene_name, "; ", rowData(spe)$gene_id)

## Drop 10x reducedDims and images the app does not use
reducedDims(spe)$`10x_pca` <- NULL
reducedDims(spe)$`10x_tsne` <- NULL
reducedDims(spe)$`10x_umap` <- NULL

imgData(spe) <- imgData(spe)[
    !imgData(spe)$image_id %in% c("hires", "detected", "aligned"),
]

#### Extract sig genes ####
modeling_results <- readRDS(here("processed-data", "05_spe_correct_cluster", "20_model_pseudobulk_anno", "modeling_results-SpD.rds"))
spe_pb <- readRDS(here("processed-data", "05_spe_correct_cluster", "20_model_pseudobulk_anno", "spe_pseudobulk-SpD.rds"))

## Upstream filenames retain SpD, but their contents must use vSpD.
stopifnot("vSpD" %in% colnames(colData(spe_pb)), !anyNA(spe_pb$vSpD),
          setequal(as.character(spe_pb$vSpD), as.character(spe$vSpD)))
spe_pb$spatialLIBD <- spe_pb$vSpD
spe_pb$vSpD_colors <- vSpD_colors[as.character(spe_pb$vSpD)]
stopifnot(!anyNA(spe_pb$vSpD_colors))
rowData(spe_pb)$gene_search <- paste0(rowData(spe_pb)$gene_name, "; ", rowData(spe_pb)$gene_id)

tests <- lapply(modeling_results, function(x) {
    colnames(x)[grep("stat", colnames(x))]
})

k <- length(unique(as.character(spe_pb$vSpD)))
stopifnot(length(tests$anova) == 1) ## assuming only "all"
stopifnot(length(tests$enrichment) == k)
stopifnot(length(tests$pairwise) == choose(k, 2))

sig_genes <- sig_genes_extract_all(
    modeling_results = modeling_results,
    sce_layer = spe_pb,
    n = nrow(spe_pb),
    gene_name = "gene_id"
)

saveRDS(sig_genes, file = here("processed-data", "05_spe_correct_cluster", "20_model_pseudobulk_anno", "sig_genes_SpD.rds"))


## Prepare once on the cluster, not during app startup.
## Deploy this entire directory; do not rename its individual backing files.
message(Sys.time(), " - Prepare disk-backed vSpD app dataset")
spatialLIBD::prepare_app_inputs(spe, output_dir = app_inputs_dir)

## Modeling data is passed to run_app() separately via links in app_dir.
## file.exists() follows symlinks and is FALSE for broken links.
message("Check modling file links")
app_links <- file.path(app_dir, c("spe_pseudobulk-SpD.rds", "modeling-results-SpD.rds", "sig_genes_SpD.rds"))
stopifnot(all(file.exists(app_links)))


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
sessioninfo::session_info()
