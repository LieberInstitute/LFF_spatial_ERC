## Louise Huuki-Myers, July 2025
## Make dotplots of select gene sets

library("here")
library("sessioninfo")
library("SingleCellExperiment")
library("HDF5Array")
library("scDotPlot")
library("tidyverse")
library("readxl")

data_dir <- here("processed-data", "04_snRNA-seq", "36_sn_subcluster_dotplot")
if(!dir.exists(data_dir)) dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

plot_dir <- here("plots", "04_snRNA-seq", "36_sn_subcluster_dotplot")
if(!dir.exists(plot_dir)) dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

#### Load the data ####
message(Sys.time(), " - Load HDF5 sce")
sce <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "sce_objects", "sce_ERC_subcluster"))
message(Sys.time(), " - Loaded sce")

rownames(sce) <- rowData(sce)$gene_name

load(here("processed-data", "project_colors.Rdata"), verbose = TRUE)

cell_type_colors <- metadata(sce)$cell_type_colors

#### Sex gene dot plot ####
message(Sys.time(), " - Section: Sex gene dot plot")

# table(as.list(rowRanges(sce)[["seqnames"]]))
sex_check <- list(male = c("SRY", "RPS4Y1", "RPS4Y2", "DDX3Y", "KDM5D", "UTY", "ZFY", "EIF1AY", "USP9Y", "TSPY1"),
                  female = c("XIST", "TSIX", "KDM6A", "EIF2S3X", "RPS4X"))

sex_check <- map(sex_check, ~.x[.x %in% rownames(sce)])

sex_check_tb <- tibble(gene = unlist(sex_check), 
                       sex_check = unlist(map2(names(sex_check), sex_check, ~rep(.x, length(.y)))))

# Autosomal, Hormone-Responsive
# "FOXP3", "ESR1", "AR", "TSHR", "PRLR"

rowData(sce)$sex_check <- sex_check_tb$sex_check[match(rownames(sce), sex_check_tb$gene)] 
table(rowData(sce)$sex_check)


dotplot_sex_genes <- sce |>
    scDotPlot(features = unlist(sex_check),
              group = "sample_id",
              groupAnno = "Sex",
              featureAnno = "sex_check",
              # scale = TRUE,
              annoColors = list("Sex" = sex_colors),
              clusterRows = FALSE,
              groupLegends = FALSE
              )

ggsave(dotplot_sex_genes, filename = here(plot_dir, "sn_sample_dotplot_Sex_genes.pdf"))
ggsave(dotplot_sex_genes, filename = here(plot_dir, "sn_sample_dotplot_Sex_genes.png"))


#### risk gene dot plot ####
message(Sys.time(), " - Section: risk gene dot plot")

AD_risk <- read_csv(here("processed-data", "00_project_prep", "07_OpenTargets_AD_data", "clin_var_genes.csv")) |>
    filter(symbol %in% rowData(sce)$gene_name) 

nrow(AD_risk)


dotplot_AD_risk <- sce |>
    scDotPlot(features = unique(AD_risk$symbol),
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              clusterColumns = FALSE,
              scale = TRUE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno),
              clusterRows = TRUE,
              groupLegends = FALSE
    )

ggsave(dotplot_AD_risk, filename = here(plot_dir, "sn_cell_type_anno_dotplot_AD_risk.pdf"), height = 7)
ggsave(dotplot_AD_risk, filename = here(plot_dir, "sn_cell_type_anno_dotplot_AD_risk.png"), height = 7)

dotplot_AD_risk_logCounts <- sce |>
    scDotPlot(features = unique(AD_risk$symbol),
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              clusterColumns = FALSE,
              scale = FALSE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno),
              clusterRows = TRUE,
              groupLegends = FALSE
    )

ggsave(dotplot_AD_risk_logCounts, filename = here(plot_dir, "sn_cell_type_anno_dotplot_AD_risk_logCounts.pdf"), height = 7)
ggsave(dotplot_AD_risk_logCounts, filename = here(plot_dir, "sn_cell_type_anno_dotplot_AD_risk_logCounts.png"), height = 7)

#### lit marker dot plot ####
message(Sys.time(), " - Section: lit marker dot plot")

lit_markers <- read_csv(here("processed-data","04_snRNA-seq", "00_lit_marker_genes", "lit_marker_summary.csv")) |>
    mutate(cell_type_broad = factor(gsub("Endo", "Vasc", cell_type_broad), 
                                    levels = c(levels(sce$cell_type_broad), "Neuron"))) |>
    filter(gene_name %in% rowData(sce)$gene_name,
           !is.na(cell_type_broad)) |>
    # mutate(cell_type_broad = gsub("Endo", "Vasc", cell_type_broad)) |>
    arrange(cell_type_broad) 


lit_markers |> ungroup() |> count(cell_type_broad)
lit_markers |> count(gene_name) |> filter(n > 1)
lit_markers |> filter(gene_name == "CLDN5")

cell_type_colors$broad <- c(cell_type_colors$broad, Neuron = "lightblue")
levels(lit_markers$cell_type_broad)[!unique(lit_markers$cell_type_broad) %in% names(cell_type_colors$broad)]

rowData(sce)$LitMarker <- NULL
rowData(sce)$LitMarker <- lit_markers$cell_type_broad[match(rownames(sce), lit_markers$gene_name)] 
table(rowData(sce)$LitMarker)


dotplot_lit_genes <- sce |>
    scDotPlot(features = unique(lit_markers$gene_name),
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "LitMarker",
              scale = TRUE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno,
                                "LitMarker" = cell_type_colors$broad),
              clusterRows = FALSE,
              groupLegends = FALSE
    )

ggsave(dotplot_lit_genes, filename = here(plot_dir, "sn_cell_type_anno_dotplot_lit_genes.pdf"), height = 10, width = 12)
ggsave(dotplot_lit_genes, filename = here(plot_dir, "sn_cell_type_anno_dotplot_lit_genes.png"), height = 10, width = 12)


#### Global Enrichment Dot plot ####
message(Sys.time(), " - Section: Global Enrichment dot plot")
enrichment_stats_top <- read.csv(here("processed-data", "04_snRNA-seq", "31_sn_subcluster_heatmap", "sce_subcluster_enrichment_top5.csv")) |> filter(top == 1)

non_unique <- enrichment_stats_top |> count(ensembl) |> filter(n != 1) |> pull(ensembl)

enrichment_stats_top |> filter(ensembl %in% non_unique) |> count(cell_type_anno)
enrichment_stats_top |> filter(cell_type_anno == "Oligo.3")

enrichment_stats_top_unique <- enrichment_stats_top |> filter(!ensembl %in% non_unique)

rowData(sce)$GlobalEnrich <- NULL
rowData(sce)$GlobalEnrich <- enrichment_stats_top_unique$cell_type_anno[match(rownames(sce), enrichment_stats_top_unique$ensembl)] 
table(rowData(sce)$GlobalEnrich)

dotplot_Enrich_genes <- sce |>
    scDotPlot(features = enrichment_stats_top_unique$ensembl,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "GlobalEnrich",
              scale = FALSE,
              annoColors = list(cell_type_anno = cell_type_colors$anno,
                                GlobalEnrich = cell_type_colors$anno),
              clusterColumns = FALSE,
              clusterRows = FALSE,
              groupLegends = FALSE
    )

ggsave(dotplot_Enrich_genes, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Enrich_genes.pdf"), height = 14, width = 10)
ggsave(dotplot_Enrich_genes, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Enrich_genes.png"), height = 14, width = 10)


#### Mean Ratio Dot plot ####
message(Sys.time(), " - Section: Mean Ratio dot plot")

load(here("processed-data", "04_snRNA-seq", "34_sn_subcluster_MeanRatio","marker_stats_MeanRatio_cell_type_anno.Rdata"), verbose = TRUE)

marker_stats_top <- marker_stats_MeanRatio |>
    filter(MeanRatio.rank <= 2, MeanRatio > 1, gene_name %in% rownames(sce)) |>
    arrange(cellType.target)

marker_stats_top  |> print(n = 35)

rowData(sce)$MeanRatio <- NULL
rowData(sce)$MeanRatio <- marker_stats_top$cellType.target[match(rownames(sce), marker_stats_top$gene)] 
table(rowData(sce)$MeanRatio)

dotplot_MeanRatio_genes <- sce |>
    scDotPlot(features = marker_stats_top$gene,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "MeanRatio",
              scale = TRUE,
              annoColors = list(cell_type_anno = cell_type_colors$anno,
                                MeanRatio = cell_type_colors$anno),
              clusterColumns = FALSE,
              clusterRows = FALSE,
              groupLegends = FALSE
    )

ggsave(dotplot_MeanRatio_genes, filename = here(plot_dir, "sn_cell_type_anno_dotplot_MeanRatio_genes.pdf"), height = 14, width = 10)
ggsave(dotplot_MeanRatio_genes, filename = here(plot_dir, "sn_cell_type_anno_dotplot_MeanRatio_genes.png"), height = 14, width = 10)


#### Oligo Enrich genes ####
message(Sys.time(), " - Section: Oligo Enrich genes")

dotplot_Enrich_genes_Oligo.3 <- sce |>
    scDotPlot(features = enrichment_stats_top |> filter(cell_type_anno == "Oligo.3") |> pull(ensembl),
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "GlobalEnrich",
              scale = TRUE,
              annoColors = list(cell_type_anno = cell_type_colors$anno,
                                GlobalEnrich = cell_type_colors$anno),
              clusterRows = FALSE,
              groupLegends = FALSE
    )

ggsave(dotplot_Enrich_genes_Oligo.3, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Enrich_genes_Oligo.3.pdf"), height = 5, width = 10)
ggsave(dotplot_Enrich_genes_Oligo.3, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Enrich_genes_Oligo.3.png"), height = 5, width = 10)


#### MeanRatio dot plots ####
message(Sys.time(), " - Section: MeanRatio dot plots")
celltype <- "Oligo"
top_MeanRatio_genes <- read_csv(here("processed-data", "04_snRNA-seq", "35_sn_subcluster_marker_modeling", "Oligo", "subtype_MeanRatio_top10_Oligo.csv"))

rowData(sce)$Marker <- NULL
rowData(sce)$Marker <- top_MeanRatio_genes$cellType.target[match(rownames(sce), top_MeanRatio_genes$gene)] 
table(rowData(sce)$Marker)

dotplot_subtype_MeanRatio <- sce |>
    scDotPlot(features = top_MeanRatio_genes$gene,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "Marker",
              scale = TRUE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno,
                                "Marker" = cell_type_colors$anno),
              clusterRows = FALSE,
              groupLegends = FALSE)

ggsave(dotplot_subtype_MeanRatio, filename = here(plot_dir, sprintf("sn_subtype_%s_dotplot_MeanRatio.pdf", celltype)))
ggsave(dotplot_subtype_MeanRatio, filename = here(plot_dir, sprintf("sn_subtype_%s_dotplot_MeanRatio.png", celltype)))

#### Oligo OPC marker genes ####
message(Sys.time(), " - Section: Oligo OPC marker genes")

Oligo_AD_risk_genes <- tibble(BroadCategory= "Disease relevance",
                             Category_short = "AD risk",
                             Gene = c("APOE", "APP", "BACE1", "PSEN1", "PSEN2", "MAPT", "SORCS1"),
                             Confidence = "High")

olig_marker_genes_lit <- read_xlsx(here("external-data", "Claude2026","olig_marker_genes_lit_comparison", "oligodendrocyte_marker_genes_lit_comparison.xlsx")) |>
    filter(Gene %in% rownames(sce), 
           Category_short != "Amyloid processing", Gene != "APOE") |> # overlaps with AD risk genes
    mutate(Category_short = gsub(" / ", "/", Category_short)) |>
    bind_rows(Oligo_AD_risk_genes)

## levels
Category_short_levels <- olig_marker_genes_lit |> 
    count(BroadCategory, Category_short) |>
    arrange(BroadCategory, Category_short) |>
    pull(Category_short) |>
    setdiff("Committed Precursor") |>
    append("Committed Precursor", after=8)

olig_marker_genes_lit$Category_short <- factor(olig_marker_genes_lit$Category_short, levels = Category_short_levels)

olig_marker_genes_lit |> 
    count(BroadCategory, Confidence)

load(here("processed-data","00_project_prep","Oligo_OPC_colors.Rdata"), verbose = TRUE)

# ## from https://www.biocompare.com/Editorial-Articles/590587-A-Guide-to-Oligodendrocyte-Markers/
# oligo_lit_markers <- list(OPC = c("PDGFRA", "CSPG4", "MAG", "CNP", "A2B5"),
#                     Oligo = c("PLP1", "ZFP191", "ZFP488", "ZFP536", "SOX17", "NKX6-2", "SMARCA4", "CD82", "TFR", "MAL"),
#                     premyelin_Oligo = c("SOX10", "OLIG1", "OLIG2", "NKX2-2", "CD9"),
#                     myelinating_Oligo = c("BMP4", "ENPP4", "ASAP", "TMEM10", "MOG"),
#                     disease_associated = c("SERPINA3", "C4B", "TNFRSF1A", "IL1B", "IL33", "HMOX1", "TNF", "ERK", "ERK2"), # Kedia & Simons review https://doi.org/10.1038/s41593-025-01873-x
#                     AD_risk = c("APOE", "APP", "BACE1", "PSEN1", "PSEN2", "MAPT", "SORCS1")
# )
# 
# # MBP, BACE1, and APP capable of producing ABeta  Bright/Ranjani
# oligo_lit_markers <- map(oligo_lit_markers, ~.x[.x %in% rownames(sce)])

# oligo_lit_markers$AD_risk[!oligo_lit_markers$AD_risk %in% (olig_marker_genes_lit |> filter(Category_short == "Amyloid processing") |> pull(Gene))]

# oligo_lit_markers <- AnnotationDbi::unlist2(oligo_lit_markers)
# 
# 
# oligo_lit_markers[!oligo_lit_markers %in% olig_marker_genes_lit$Gene]

rowData(sce)$oligo_marker <- NULL
rowData(sce)$oligo_marker <- olig_marker_genes_lit$Category_short[match(rownames(sce), olig_marker_genes_lit$Gene)] 
table(rowData(sce)$oligo_marker)

## lineage genes 
message(Sys.time(), " - Subsection: OPC lineage genes")
oligo_lineage_markers <- olig_marker_genes_lit |> 
    filter(BroadCategory != "Disease relevance", Confidence != "low") |>
    arrange(Category_short) |>
    pull(Gene) 

dotplot_OligoOPC5_lineage <- sce[, sce$cell_type_broad == "Oligo" | sce$cell_type_anno == "OPC.5"] |>
    scDotPlot(features = oligo_lineage_markers,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "oligo_marker",
              scale = TRUE,
              # annoColors = list("cell_type_anno" = cell_type_colors$anno),
              annoColors = list("cell_type_anno" = Oligo_OPC_colors),
              clusterRows = FALSE,
              groupLegends = FALSE)

ggsave(dotplot_OligoOPC5_lineage, filename = here(plot_dir, "sn_subtype_OligoOPC5_lineage_dotplot_lit_alt_colors.pdf"))
ggsave(dotplot_OligoOPC5_lineage, filename = here(plot_dir, "sn_subtype_OligoOPC5_lineage_dotplot_lit_alt_colors.png"))

dotplot_OligoOPC5_lineage_exp <- sce[, sce$cell_type_broad == "Oligo" | sce$cell_type_anno == "OPC.5"] |>
    scDotPlot(features = oligo_lineage_markers,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "oligo_marker",
              scale = FALSE,
              # annoColors = list("cell_type_anno" = cell_type_colors$anno),
              annoColors = list("cell_type_anno" = Oligo_OPC_colors),
              clusterRows = FALSE,
              groupLegends = FALSE)

ggsave(dotplot_OligoOPC5_lineage_exp, filename = here(plot_dir, "sn_subtype_OligoOPC5_lineage_dotplot_lit_alt_colors_exp.pdf"))
ggsave(dotplot_OligoOPC5_lineage_exp, filename = here(plot_dir, "sn_subtype_OligoOPC5_lineage_dotplot_lit_alt_colors_exp.png"))

dotplot_OligoOPC_lineage <- sce[, sce$cell_type_broad == "Oligo" | sce$cell_type_broad == "OPC"] |>
    scDotPlot(features = oligo_lineage_markers,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "oligo_marker",
              scale = TRUE,
              annoColors = list("cell_type_anno" = Oligo_OPC_colors),
              clusterRows = FALSE,
              groupLegends = FALSE)

ggsave(dotplot_OligoOPC_lineage, filename = here(plot_dir, "sn_subtype_OligoOPC_lineage_dotplot_lit_alt_colors.pdf"))
ggsave(dotplot_OligoOPC_lineage, filename = here(plot_dir, "sn_subtype_OligoOPC_lineage_dotplot_lit_alt_colors.png"))

dotplot_OligoOPC_lineage_exp <- sce[, sce$cell_type_broad == "Oligo" | sce$cell_type_broad == "OPC"] |>
    scDotPlot(features = oligo_lineage_markers,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "oligo_marker",
              scale = FALSE,
              annoColors = list("cell_type_anno" = Oligo_OPC_colors),
              clusterRows = FALSE,
              groupLegends = FALSE)

ggsave(dotplot_OligoOPC_lineage_exp, filename = here(plot_dir, "sn_subtype_OligoOPC_lineage_dotplot_lit_alt_colors_exp.pdf"))
ggsave(dotplot_OligoOPC_lineage_exp, filename = here(plot_dir, "sn_subtype_OligoOPC_lineage_dotplot_lit_alt_colors_exp.png"))


## Oligo disease associated genes 
message(Sys.time(), " - Subsection: Oligo disease associated genes")
oligo_disease_assoc_markers <- olig_marker_genes_lit |> 
    filter(BroadCategory == "Disease relevance", Confidence != "low") |>
    arrange(Category_short) |>
    pull(Gene) 


dotplot_OligoOPC5_disease <- sce[, sce$cell_type_broad == "Oligo" | sce$cell_type_anno == "OPC.5"] |>
    scDotPlot(features = oligo_disease_assoc_markers,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "oligo_marker",
              scale = TRUE,
              # annoColors = list("cell_type_anno" = cell_type_colors$anno),
              annoColors = list("cell_type_anno" = Oligo_OPC_colors),
              clusterRows = FALSE,
              groupLegends = FALSE)

ggsave(dotplot_OligoOPC5_disease, filename = here(plot_dir, "sn_subtype_OligoOPC5_disease_dotplot_lit_alt_colors.pdf"), height = 6)
ggsave(dotplot_OligoOPC5_disease, filename = here(plot_dir, "sn_subtype_OligoOPC5_disease_dotplot_lit_alt_colors.png"), height = 6)

dotplot_OligoOPC5_disease_exp <- sce[, sce$cell_type_broad == "Oligo" | sce$cell_type_anno == "OPC.5"] |>
    scDotPlot(features = oligo_disease_assoc_markers,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "oligo_marker",
              scale = FALSE,
              # annoColors = list("cell_type_anno" = cell_type_colors$anno),
              annoColors = list("cell_type_anno" = Oligo_OPC_colors),
              clusterRows = FALSE,
              groupLegends = FALSE)

ggsave(dotplot_OligoOPC5_disease_exp, filename = here(plot_dir, "sn_subtype_OligoOPC5_disease_dotplot_lit_alt_colors_exp.pdf"), height = 6)
ggsave(dotplot_OligoOPC5_disease_exp, filename = here(plot_dir, "sn_subtype_OligoOPC5_disease_dotplot_lit_alt_colors_exp.png"), height = 6)

## Genes of interest from Bernie Jun 26, 2026
message(Sys.time(), " - Subsection: Genes of interest (Bernie)")
oligo_explore_genes <- c("FGFR3", "PLPP3", "NTSR2", "RYR3") 
all(oligo_explore_genes %in% rownames(sce))

dotplot_OligoOPC_explore <- sce[, sce$cell_type_broad == "Oligo" | sce$cell_type_broad == "OPC"] |>
    scDotPlot(features = oligo_explore_genes,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              # featureAnno = "oligo_lineage_markers",
              scale = TRUE,
              annoColors = list("cell_type_anno" = Oligo_OPC_colors),
              clusterRows = FALSE,
              groupLegends = FALSE)

ggsave(dotplot_OligoOPC_explore, filename = here(plot_dir, "sn_subtype_OligoOPC_dotplot_explore.pdf"), width = 5)
ggsave(dotplot_OligoOPC_explore, filename = here(plot_dir, "sn_subtype_OligoOPC_dotplot_explore.png"), width = 5)

## Oligo Enrichment genes w/ OPC.5 outgroup
message(Sys.time(), " - Subsection: Oligo enrichment genes w/ OPC.5 outgroup")

oligo_enrichment_genes <- read_csv(here("processed-data", "04_snRNA-seq", "35_sn_subcluster_marker_modeling", "Oligo", "subtype_enrichment_top10_Oligo.csv")) |>
    select(-`...1`)

rowData(sce)$oligo_enrich_marker <- NULL
rowData(sce)$oligo_enrich_marker <- oligo_enrichment_genes$test[match(rownames(sce), oligo_enrichment_genes$gene)] 
table(rowData(sce)$oligo_enrich_marker)

dotplot_OligoOPC5_enrichment <- sce[, sce$cell_type_broad == "Oligo" | sce$cell_type_anno == "OPC.5"]  |>
    scDotPlot(features = oligo_enrichment_genes$gene,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "oligo_enrich_marker",
              scale = TRUE,
              # annoColors = list("cell_type_anno" = cell_type_colors$anno,
              #                   "oligo_enrich_marker" = cell_type_colors$anno),
              annoColors = list("cell_type_anno" = Oligo_OPC_colors,
                                "oligo_enrich_marker" = Oligo_OPC_colors),
              clusterRows = FALSE,
              groupLegends = FALSE)

ggsave(dotplot_OligoOPC5_enrichment, filename = here(plot_dir, "sn_subtype_OligoOPC5_dotplot_enrichment_alt_colors.pdf"), width = 5)
ggsave(dotplot_OligoOPC5_enrichment, filename = here(plot_dir, "sn_subtype_OligoOPC5_dotplot_enrichment_alt_colors.png"), width = 5)

## Oligo markers in ALL cell types
message(Sys.time(), " - Subsection: Oligo markers in all cell types")
dotplot_OligoEnrichment_all <- sce |>
    scDotPlot(features = oligo_enrichment_genes$gene,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "oligo_enrich_marker",
              scale = TRUE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno,
                                "oligo_enrich_marker" = Oligo_OPC_colors),
              clusterRows = FALSE,
              groupLegends = FALSE)

ggsave(dotplot_OligoEnrichment_all, filename = here(plot_dir, "sn_subtype_dotplot_OligoEnrichment.pdf"), width = 12, height = 9)
ggsave(dotplot_OligoEnrichment_all, filename = here(plot_dir, "sn_subtype_dotplot_OligoEnrichment.png"), width = 12, height = 9)

## top 5 genes

oligo_enrichment_genes |> filter(top <=5) |> pull(gene)

dotplot_OligoOPC5_enrichment5 <- sce[, sce$cell_type_broad == "Oligo" | sce$cell_type_anno == "OPC.5"]  |>
    scDotPlot(features = oligo_enrichment_genes |> filter(top <=5) |> pull(gene),
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "oligo_enrich_marker",
              scale = TRUE,
              annoColors = list("cell_type_anno" = Oligo_OPC_colors,
                                "oligo_enrich_marker" = Oligo_OPC_colors),
              clusterRows = FALSE,
              groupLegends = FALSE)

ggsave(dotplot_OligoOPC5_enrichment5, filename = here(plot_dir, "sn_subtype_OligoOPC5_dotplot_enrichment5_alt_colors.pdf"), width = 5, height = 5)
ggsave(dotplot_OligoOPC5_enrichment5, filename = here(plot_dir, "sn_subtype_OligoOPC5_dotplot_enrichment5_alt_colors.png"), width = 5, height = 5)

#### Oligo OPC gene list dotplots ####
message(Sys.time(), " - Section: Oligo OPC gene list dotplots")

## blanchard data
source(here("external-data", "Blanchard2022", "get_Blanchard_gene_list.R"))

Blanchard_gene_list <- map(Blanchard_gene_list, ~.x[.x %in% rownames(sce)])
map_int(Blanchard_gene_list, length)


plot_OligoOPC_dotplot <- function(gene_list, name){
    
    dotplot_height <- (length(gene_list)/3) + 1
    
    dotplot_OligoOPC5 <- sce[, sce$cell_type_broad == "Oligo" | sce$cell_type_anno == "OPC.5"] |>
        scDotPlot(features = gene_list,
                  group = "cell_type_anno",
                  groupAnno = "cell_type_anno",
                  # featureAnno = "oligo_marker",
                  scale = TRUE,
                  # annoColors = list("cell_type_anno" = cell_type_colors$anno),
                  annoColors = list("cell_type_anno" = Oligo_OPC_colors),
                  clusterRows = TRUE,
                  groupLegends = FALSE)
    
    ggsave(dotplot_OligoOPC5, filename = here(plot_dir, sprintf("sn_subtype_OligoOPC5_dotplot_%s_alt_colors.pdf", name)), width = 5, height = dotplot_height)
    ggsave(dotplot_OligoOPC5, filename = here(plot_dir, sprintf("sn_subtype_OligoOPC5_dotplot_%s_alt_colors.png", name)), width = 5, height = dotplot_height)
}

map2(Blanchard_gene_list, names(Blanchard_gene_list), ~plot_OligoOPC_dotplot(.x, .y))


#### Inhib sub-types ####
message(Sys.time(), " - Section: Inhib sub-types")

lit_markers |> filter(cell_type_broad == "Inhib")

dotplot_Inhib_logCounts <- sce[, sce$cell_type_broad == "Inhib"]|>
    scDotPlot(features = c(unique(lit_markers |> dplyr::filter(cell_type_broad == "Inhib") |> pull(gene_name)), "PAX6", "HTR3A"),
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              # featureAnno = "LitMarker",
              scale = FALSE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno),
               # clusterRows = FALSE,
              groupLegends = FALSE
    )

ggsave(dotplot_Inhib_logCounts, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Inhib_logCounts.pdf"), height = 5, width = 5)
ggsave(dotplot_Inhib_logCounts, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Inhib_logCounts.png"), height = 5, width = 5)

dotplot_Inhib <- sce[, sce$cell_type_broad == "Inhib"]|>
    scDotPlot(features = c(unique(lit_markers |> dplyr::filter(cell_type_broad == "Inhib") |> pull(gene_name)), "PAX6", "HTR3A"),
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              # featureAnno = "LitMarker",
              scale = TRUE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno),
               # clusterRows = FALSE,
              groupLegends = FALSE
    )

ggsave(dotplot_Inhib, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Inhib.pdf"), height = 5, width = 5)
ggsave(dotplot_Inhib, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Inhib.png"), height = 5, width = 5)

#### Excit subtypes ####
message(Sys.time(), " - Section: Excit subtypes")
excit_annotation_marker <- read_csv(here("external-data", "Claude2026", "ERC_excit_annotation_marker_genes", "ERC_excit_annotation_marker_genes.csv")) |>
    filter(gene %in% rownames(sce))
    
excit_annotation_marker |> count(annotation)

rowData(sce)$excit_anno_marker <- NULL
rowData(sce)$excit_anno_marker <- excit_annotation_marker$annotation[match(rownames(sce), excit_annotation_marker$gene)] 
table(rowData(sce)$excit_anno_marker)

excit_anno_colors <- c(
    "Pan-excitatory"     = "#a67254",
    "Upper layer"        = "#cd1e1c",
    "L2 CALB1+"          = "#a94500",
    "L2 RELN+"           = "#e4c35e",
    "L5a/Va output"      = "#878200",
    "L5b/Vb feedback"    = "#91d950",
    "Deep layer (L5/6)"  = "#01ba58",
    "L5/6 NP"            = "#85abff",
    "L6 CT"              = "#d750d2",
    "L6b subplate"       = "#ff5c84"
)


dotplot_Excit_lit_markers <- sce[, sce$cell_type_broad == "Excit"]  |>
    scDotPlot(features = excit_annotation_marker$gene,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "excit_anno_marker",
              scale = TRUE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno,
                                "excit_anno_marker" = excit_anno_colors
                                ),
              clusterRows = FALSE,
              groupLegends = FALSE)

ggsave(dotplot_Excit_lit_markers, filename = here(plot_dir, "sn_subtype_Excit_dotplot_lit_markers.pdf"), width = 5)
ggsave(dotplot_Excit_lit_markers, filename = here(plot_dir, "sn_subtype_Excit_dotplot_lit_markers.png"), width = 5)

dotplot_Excit_lit_markers_clustered <- sce[, sce$cell_type_broad == "Excit"]  |>
    scDotPlot(features = excit_annotation_marker$gene,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "excit_anno_marker",
              scale = TRUE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno,
                                "excit_anno_marker" = excit_anno_colors
                                ),
              clusterRows = TRUE,
              groupLegends = FALSE)

ggsave(dotplot_Excit_lit_markers_clustered, filename = here(plot_dir, "sn_subtype_Excit_dotplot_lit_markers_clustered.pdf"), width = 5)
ggsave(dotplot_Excit_lit_markers_clustered, filename = here(plot_dir, "sn_subtype_Excit_dotplot_lit_markers_clustered.png"), width = 5)


#### Micro sub-types ####
message(Sys.time(), " - Section: Micro sub-types")

lit_markers |> filter(cell_type_broad %in% c("Micro", "Macro"))

# 10.15252/embj.2019101997
# micro_genes <- c("IBA1", "CD11B", "CX3CR1", "CR3", "CD11B", "CX3CR1-EGFP", "CD45", "CCR2", "TREM2", "4D4")

# 10.1083/jcb.201709069
# micro_gene <- c("APOE", "CLU", "SORL1", "ABCA7", "TREM2", "CD33", "MS4A6A", "CR1", "EPHA1", "HLA-DRB1", "IL1RAP")

## 
micro_lit_markers <- c("C1QB", "CSF1R", "CX3CR1", "HLA-DRA", "APOE", "TREM2", "CD33")
micro_lit_markers2 <- micro_lit_markers[micro_lit_markers %in% rownames(sce)]

dotplot_Micro <- sce[, sce$cell_type_broad == "Micro" | sce$cell_type_broad == "Macro"]|>
    scDotPlot(features = micro_lit_markers2,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              # featureAnno = "LitMarker",
              scale = TRUE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno),
              clusterRows = FALSE,
              groupLegends = FALSE
    )

ggsave(dotplot_Micro, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Micro.pdf"), height = 5, width = 5)
ggsave(dotplot_Micro, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Micro.png"), height = 5, width = 5)

dotplot_Micro_logCounts <- sce[, sce$cell_type_broad == "Micro" | sce$cell_type_broad == "Macro"]|>
    scDotPlot(features = micro_lit_markers2,
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              # featureAnno = "LitMarker",
              scale = FALSE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno),
              clusterRows = FALSE,
              groupLegends = FALSE
    )

ggsave(dotplot_Micro_logCounts, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Micro_logCounts.pdf"), height = 5, width = 5)
ggsave(dotplot_Micro_logCounts, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Micro_logCounts.png"), height = 5, width = 5)

#### Astro sub-types ####
message(Sys.time(), " - Section: Astro sub-types")

lit_markers |> filter(cell_type_broad == "Astro")

Astro_lit_markers <- list(
    # Dai et al. 2023 https://doi.org/10.1186/s40478-023-01624-8
    # Top upregulated genes in reactive protoplasmic astrocytes (pseudotime regression, Fig 3d)
    reactive_upregulated = c("ITM2C", "CHI3L1", "FTL", "VIM", "ITM2B"),
    # Dai et al. 2023
    # Top downregulated genes in reactive protoplasmic astrocytes (pseudotime regression, Fig 3d)
    # Dominated by transcription factors and homeostatic function genes
    reactive_downregulated = c("NRXN1", "ERBB4", "NFIA", "NRG3", "GPC5", 
                               "CADM1", "CADM2", "CTNNA2"),
    AD_risk = c("APOE", "CLU", "SORL1", "ABCA1", "SORCS1"), 
    Protoplasmic = c("SLC1A2", "SLC1A3"), # Dai et al. 2023
    Fibrous = c("GFAP", "CD44", "AQP4", "CPAMD8"), 
    Siletti_cortical = c("WIF1",   # grey matter; Siletti et al. 2023
                         "TNC",    # white matter; Siletti et al. 2023
                         "LMO2")   # interlaminar/perivascular; Siletti et al. 2023
)

Astro_lit_markers <- AnnotationDbi::unlist2(Astro_lit_markers)

rowData(sce)$astro_marker <- NULL
rowData(sce)$astro_marker <- names(Astro_lit_markers)[match(rownames(sce), Astro_lit_markers)] 
table(rowData(sce)$astro_marker)

dotplot_Astro_logCount <- sce[, sce$cell_type_broad == "Astro"]|>
    scDotPlot(features = Astro_lit_markers[!grepl("reactive|risk", names(Astro_lit_markers))],
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "astro_marker",
              scale = FALSE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno),
              clusterRows = FALSE,
              groupLegends = FALSE
    )

ggsave(dotplot_Astro_logCount, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro_logCount.pdf"), height = 5, width = 5)
ggsave(dotplot_Astro_logCount, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro_logCount.png"), height = 5, width = 5)

dotplot_Astro <- sce[, sce$cell_type_broad == "Astro"]|>
    scDotPlot(features = Astro_lit_markers[!grepl("reactive|risk", names(Astro_lit_markers))],
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "astro_marker",
              scale = TRUE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno),
              clusterRows = FALSE,
              groupLegends = FALSE
    )

ggsave(dotplot_Astro, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro.pdf"), height = 5, width = 5)
ggsave(dotplot_Astro, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro.png"), height = 5, width = 5)

dotplot_Astro_disease_logCount <- sce[, sce$cell_type_broad == "Astro"]|>
    scDotPlot(features = Astro_lit_markers[!grepl("reactive|risk", names(Astro_lit_markers))],
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "astro_marker",
              scale = FALSE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno),
              clusterRows = FALSE,
              groupLegends = FALSE
    )

ggsave(dotplot_Astro_disease_logCount, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro_disease_logCount.pdf"), height = 5, width = 5)
ggsave(dotplot_Astro_disease_logCount, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro_disease_logCount.png"), height = 5, width = 5)

dotplot_Astro_disease <- sce[, sce$cell_type_broad == "Astro"]|>
    scDotPlot(features = Astro_lit_markers[grepl("reactive|risk", names(Astro_lit_markers))],
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "astro_marker",
              scale = TRUE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno),
              clusterRows = FALSE,
              groupLegends = FALSE
    )

ggsave(dotplot_Astro_disease, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro_disease.pdf"), height = 5, width = 5)
ggsave(dotplot_Astro_disease, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro_disease.png"), height = 5, width = 5)

Astro_explore_genes <- read_csv(here(data_dir, "astrocyte_marker_genes_claude.csv")) |>
    select(-ERC_specific_notes) |>
    filter(gene %in% rownames(sce))

Astro_explore_genes |> filter(gene %in% Astro_lit_markers)

Astro_explore_genes |> filter()

# rowData(sce)$astro_marker <- NULL
# rowData(sce)$astro_marker <- names(Astro_lit_markers)[match(rownames(sce), Astro_lit_markers)] 
# table(rowData(sce)$astro_marker)


test <- sce[, sce$cell_type_broad == "Astro"]|> 
    scDotPlot(features = Astro_explore_genes|> filter(contamination_risk == "none") |> pull(gene),
                  group = "cell_type_anno",
                  groupAnno = "cell_type_anno",
                  featureAnno = "astro_marker",
                  scale = TRUE,
                  annoColors = list("cell_type_anno" = cell_type_colors$anno),
                  clusterRows = TRUE,
                  groupLegends = FALSE
)

p_build <- ggplot_build(test)


dotplot_Astro_explore_none <- sce[, sce$cell_type_broad == "Astro"]|>
    scDotPlot(features = Astro_explore_genes|> filter(contamination_risk == "none") |> pull(gene),
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "astro_marker",
              scale = TRUE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno),
              clusterRows = TRUE,
              groupLegends = FALSE
    )

ggsave(dotplot_Astro_explore_none, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro_explore_none.pdf"))
ggsave(dotplot_Astro_explore_none, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro_explore_none.png"))

dotplot_Astro_explore_risk <- sce[, sce$cell_type_broad == "Astro"]|>
    scDotPlot(features = Astro_explore_genes |> filter(contamination_risk != "none") |> pull(gene),
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              featureAnno = "astro_marker",
              scale = FALSE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno),
              clusterRows = FALSE,
              groupLegends = FALSE
    )

ggsave(dotplot_Astro_explore_risk, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro_explore_risk.pdf"))
ggsave(dotplot_Astro_explore_risk, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro_explore_risk.png"))

# Allen brain atlas Astros 
# WIF1+ — grey matter astrocytes
# TNC+ — white matter astrocytes
# LMO2+ — interlaminar astrocytes

# Bhattacharjee et al. Layer 1 Astros superficial astrocyte state enriched for Id1 and Id3

astro_genes2 <- c("GFAP", "ITGB4", "ANGPTL4", "SLC1A2", "WIF1", "TNC", "LMO2",
                  "ID1", "ID3")
all(astro_genes2 %in% rownames(sce))
astro_genes2 %in% Astro_explore_genes$gene

dotplot_Astro_explore2 <- sce[, sce$cell_type_broad == "Astro"]|>
    scDotPlot(features = astro_genes2[astro_genes2 %in% rownames(sce)],
              group = "cell_type_anno",
              groupAnno = "cell_type_anno",
              # featureAnno = "astro_marker",
              scale = TRUE,
              annoColors = list("cell_type_anno" = cell_type_colors$anno),
              clusterRows = TRUE,
              groupLegends = FALSE
    )

ggsave(dotplot_Astro_explore2, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro_explore2.pdf"))
ggsave(dotplot_Astro_explore2, filename = here(plot_dir, "sn_cell_type_anno_dotplot_Astro_explore2.png"))

# slurmjobs::job_single('36_sn_subcluster_dotplot', create_shell = TRUE, memory = '10G', command = "Rscript 36_sn_subcluster_dotplot.R")

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
