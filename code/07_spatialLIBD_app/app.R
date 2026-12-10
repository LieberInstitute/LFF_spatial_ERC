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
    "ss_qc_anno",
    "qc_anno_all",
    "local_outliers",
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
