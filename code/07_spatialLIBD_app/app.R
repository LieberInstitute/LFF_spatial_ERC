library("spatialLIBD")
library("markdown")

## spatialLIBD uses golem.
## Golem is a framework for building production-grade shiny applications
options("golem.app.prod" = TRUE)

## You need this to enable shinyapps to install Bioconductor packages
options(repos = BiocManager::repositories())

#### load data ####
## Prepared disk-backed SPE from 01_prep_data.R; deploy the whole directory
erc_dataset <- open_app_dataset(path = "spe_ERC_app-vSpD/")

## Modeling data is not part of the prepared dataset; pass it to run_app()
spe_pb <- readRDS("spe_pseudobulk-SpD.rds")

## Enrichment and registration plots take colors from a <group>_colors column in spe_pb
vSpD_palette <- unique(SummarizedExperiment::colData(erc_dataset$spe)[, c("vSpD", "vSpD_colors")])
spe_pb$vSpD_colors <- vSpD_palette$vSpD_colors[match(as.character(spe_pb$vSpD), as.character(vSpD_palette$vSpD))]
stopifnot(!anyNA(spe_pb$vSpD_colors))
modeling_results <- readRDS("modeling-results-SpD.rds")
sig_genes <- readRDS("sig_genes_SpD.rds")


discrete_vars = c(
    "vSpD",
    "ManualAnnotation",
    vars[grep("^10x_", vars)],
    vars[grep("^scran_", vars)],
    "edge_spot",
    "scran_low_lib_size_edge",
    "qc_anno",
    "scran_qc_anno",
    sprintf("BayesSpace_SVGm_k%02d", 2:28)
)

spatialLIBD::run_app(
    dataset = erc_dataset,
    sce_layer = spe_pb,
    modeling_results = modeling_results,
    sig_genes = sig_genes,
    title = "LFF ERC Visium",
    docs_path = "www",
    default_cluster = "vSpD",
    spe_discrete_vars = discrete_vars
)
