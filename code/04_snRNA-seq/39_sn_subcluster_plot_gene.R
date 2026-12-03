## Plot violin of a single gene's expression across cell_type_anno
## Usage: Rscript 39_sn_subcluster_plot_gene.R --gene APOE

## Required libraries
library("here")
library("sessioninfo")
library("SingleCellExperiment")
library("HDF5Array")
library("tidyverse")
library("getopt")
library("DeconvoBuddies")

# Import command-line parameters
spec <- matrix(
    c("gene", "g", "1", "character", "Gene name (gene_name) to plot"),
    ncol = 5, byrow = TRUE
)
opt <- getopt(spec)

if (is.null(opt$gene)) stop("Provide a gene name with --gene")

plot_dir <- here("plots", "04_snRNA-seq", "39_sn_subcluster_plot_gene")
if(!dir.exists(plot_dir)) dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

#### Load the data ####
message(Sys.time(), " - Load HDF5 sce")
sce <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "sce_objects", "sce_ERC_subcluster"))

rownames(sce) <- rowData(sce)$gene_name

if (!opt$gene %in% rownames(sce)) stop(sprintf("Gene %s not found in sce", opt$gene))

cell_type_colors <- metadata(sce)$cell_type_colors

#### Violin plot ####
message(Sys.time(), " - Plot gene expression: ", opt$gene)

gene_plot <- plot_gene_express(sce, genes = opt$gene,
                               category = "cell_type_anno",
                               color_pal = cell_type_colors$anno) +
    labs(x = "Cell Type") +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))

ggsave(gene_plot, filename = here(plot_dir, sprintf("ERC_sn_express_%s.png", opt$gene)),
       width = 9, height = 5)

sessioninfo::session_info()
