## Louise Huuki-Myers, Nov 2024
## Prepare vSpD Visium app inputs; retain portable RDS and qs2 exports.
## Old workflow: converts assays to sparseMatrix in memory and writes
## full RDS/qs2 copies of the SPE alongside the prepared dataset.

library("spatialLIBD")
library("HDF5Array")
library("Matrix")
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

## local data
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

message("Size upon loading")
lobstr::obj_size(spe)
# 3.20 GB <- but assays are DelayedArray

#### Convert Assays to sparseMatrix for portability #### 
assayNames(spe)
# [1] "counts"    "logcounts"

message(Sys.time(), " - Convert Assays")
logcounts(spe) <- as(logcounts(spe), "sparseMatrix")  
counts(spe) <- as(counts(spe), "sparseMatrix")  

## keep 10x UMAP
reducedDimNames(spe)
# [1] "10x_pca"  "10x_tsne" "10x_umap" "PCA_p1"   "PCA_p2"   "TSNE"     "UMAP"     "HARMONY" 

reducedDims(spe)$`10x_pca` <- NULL
reducedDims(spe)$`10x_tsne` <- NULL
reducedDims(spe)$`10x_umap` <- NULL

## Drop images we don't really use in the app
imgData(spe) <- imgData(spe)[
    !imgData(spe)$image_id %in% c("hires", "detected", "aligned"),
]

message("Size after dropping reducedDims")
lobstr::obj_size(spe)
# 5.34 GB

spe
# class: SpatialExperiment 
# dim: 30494 122202 
# metadata(0):
#     assays(2): counts logcounts
# rownames(30494): ENSG00000243485 ENSG00000238009 ... ENSG00000278817 ENSG00000277196
# rowData names(7): source type ... gene_type gene_search
# colnames(122202): AAACAACGAATAGTTC-1_Br5212 AAACAAGTATCTCCCA-1_Br5212 ... TTGTTTGTATTACACG-1_Br6263
# TTGTTTGTGTAAATTC-1_Br6263
# colData names(76): sample_id in_tissue ... BayesSpace_PCA_Harmony_k27 BayesSpace_PCA_Harmony_k28
# reducedDimNames(5): PCA_p1 PCA_p2 TSNE UMAP HARMONY
# mainExpName: NULL
# altExpNames(0):
#     spatialCoords names(2) : pxl_col_in_fullres pxl_row_in_fullres
# imgData names(4): sample_id image_id data scaleFactor

saveRDS(spe, here("code", "07_spatialLIBD_app", "spe_ERC_app.rds"))
qs2::qs_save(spe, file = here("code", "07_spatialLIBD_app", "spe_ERC_app.qs2"))

#### Extract sig genes #####

modeling_results <- readRDS(here("processed-data","05_spe_correct_cluster","20_model_pseudobulk_anno","modeling_results-SpD.rds"))
spe_pb <- readRDS(here("processed-data","05_spe_correct_cluster","20_model_pseudobulk_anno","spe_pseudobulk-SpD.rds"))

colnames(rowData(spe_pb))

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

# names(tests)

# modeling_results$anova

k <- length(unique(as.character(spe_pb$vSpD)))
stopifnot(length(tests$anova) == 1) ## assuming only "all"
stopifnot(length(tests$enrichment) == k)
stopifnot(length(tests$pairwise) == choose(k, 2))


# check_sce_layer(spe_pb)
# check_modeling_results(modeling_results)

sig_genes <- sig_genes_extract_all(
    modeling_results = modeling_results,
    sce_layer = spe_pb,
    n = nrow(spe_pb),
    gene_name = "gene_id"
)

nrow(sig_genes)
# 1023032

saveRDS(sig_genes, file = here("processed-data", "05_spe_correct_cluster", "20_model_pseudobulk_anno", "sig_genes_SpD.rds"))

## Export supporting data as qs2 directly into the app directory
qs2::qs_save(spe_pb, file = here("code", "07_spatialLIBD_app", "spe_pseudobulk-SpD.qs2"))
qs2::qs_save(modeling_results, file = here("code", "07_spatialLIBD_app", "modeling-results-SpD.qs2"))
qs2::qs_save(sig_genes, file = here("code", "07_spatialLIBD_app", "sig_genes_SpD.qs2"))

## Explicit vSpD filenames for the migrated app; retain legacy exports above.
qs2::qs_save(spe_pb, file = file.path(app_dir, "spe_pseudobulk-vSpD.qs2"))
qs2::qs_save(modeling_results, file = file.path(app_dir, "modeling-results-vSpD.qs2"))
qs2::qs_save(sig_genes, file = file.path(app_dir, "sig_genes_vSpD.qs2"))

## Prepare once on the cluster, not during app startup.
## Deploy this entire directory; do not rename its individual backing files.
message(Sys.time(), " - Prepare disk-backed vSpD app dataset")
spatialLIBD::prepare_app_inputs(spe, output_dir = app_inputs_dir)

# slurmjobs::job_single('01_prep_data', create_shell = TRUE, memory = '50G', command = "Rscript 01_prep_data.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
sessioninfo::session_info()
