## Louise Huuki-Myers, Oct 2025
## Compile format and export supp tables

library("tidyverse")
library("writexl")
library("here")
library("sessioninfo")
library("spatialLIBD")
library("SingleCellExperiment")

# data_dir <- here("processed-data", "00_project_prep", "09_supp_tables")
# if(!dir.exists(data_dir)) dir.create(data_dir)

supp_tables <- list()
supp_tables_big <- list()

#### Table S1 Donor demographics. ####
supp_tables$TableS01 <- read.csv(
    here("processed-data", "00_project_prep", "05_pathology", "sample_taupathy.csv")
) |>
    dplyr::mutate(Note = "")

br1289_corrected <- supp_tables$TableS01 |>
    dplyr::filter(BrNum == "Br1289") |>
    dplyr::mutate(
        APOE = "E3/E4",
        APOE_carrier = "E4+",
        Ancestry = "AA",
        Sex = "F",
        Age = 17.27,
        Diagnosis = "Control",
        Note = paste(
            "Case-list error: Br1289 was sampled instead of Br1285",
            "and initially assigned Br1285's demographics.",
            "Demographics corrected here; included in initial clustering",
            "but excluded from downstream statistical analyses."
        )
    )

stopifnot(nrow(br1289_corrected) == 1L)

supp_tables$TableS01 <- supp_tables$TableS01 |>
    dplyr::filter(BrNum != "Br1289") |>
    tibble::add_row(br1289_corrected)

supp_tables$TableS01 |> filter(BrNum == "Br1289") 

## write a central csv file for easy access
write_csv(supp_tables$TableS01, file = here("processed-data", "LFF_ERC_donor_info.csv"))

# Br1289 according to previous LIBD demographic info was supposed to be a female donor, AA ancestry, 17.27 age at time of death, "control" diagnosis E3/E4, E4+ carrier.

#### Table S2 SRT sample information ####

xenium_TableS02 <- read.csv(here("processed-data", "21_Xenium", "08_xenium_QC_normalize", "ERC_Xenium_QC_summary.csv"), row.names = 1) |>
    select(sample_id = BrNum, 
           Xenium_Run = Run, 
           Xenium_chip = chip, 
           Xenium_n_cells = nCells_Final, 
           Xenium_median_sum = median_sum, 
           Xenium_median_detected = median_detected, 
           Xenium_median_cell_area = median_cell_area)

supp_tables$TableS02 <- read.csv(here("processed-data", "05_spe_correct_cluster", "22_SpD_clean_plots", "ERC_Visium_summary_sample.csv"), row.names = 1) |>
    dplyr::rename(Visium_round = round,
                  Visium_n_spots = n_spots,
                  Visium_median_sum_umi = median_sum_umi,
                  Visium_median_sum_gene = median_sum_gene,
                  Visium_median_expr_chrM_ratio = median_expr_chrM_ratio) |>
    mutate(Xenium_sample = sample_id %in% xenium_TableS02$sample_id) |>
    left_join(xenium_TableS02)


## visium info
read.csv(here("processed-data", "02_build_spe", "sample_info.csv"))

#### Table S3 SpD Marker Genes ####

## SpD markers
load(here("processed-data", "05_spe_correct_cluster", "27_SpD_MeanRatio", "marker_stats_MeanRatio_SpD.Rdata"), verbose = TRUE)
# marker_stats

erc_SpD_modeling <- readRDS(here("processed-data", "05_spe_correct_cluster", "20_model_pseudobulk_anno", "modeling_results-SpD.rds"))
spe_pb <- readRDS(here("processed-data", "05_spe_correct_cluster", "20_model_pseudobulk_anno", "spe_pseudobulk-SpD.rds"))

sig_genes <- sig_genes_extract(
    modeling_results = erc_SpD_modeling["enrichment"],
    sce_layer = spe_pb,
    n = nrow(spe_pb),
    gene_name = "gene_id",
)

head(sig_genes)
dim(sig_genes)
# [1] 112284     10

# marker_stats |> filter(gene_name == "MBP")
# sig_genes |> filter(ensembl == "ENSG00000197971")
# marker_stats |> filter(gene_ensembl == "ENSG00000197971")

SpD_markers <- sig_genes |> 
    select(SpD.target = test, ensembl, enrichment_stat = stat, enrichment_pval = pval, enrichment_fdr= fdr, enrichment_logFC = logFC) |>
    mutate(SpD.target = gsub("_", "~", SpD.target)) |>
    left_join(marker_stats |> 
                  select(SpD.target = cellType.target, ensembl = gene_ensembl, gene_name, MeanRatio, MeanRatio.rank, mean.target, SpD.2nd = cellType.2nd,  mean.2nd) |> 
                  mutate(SpD.target = as.character(SpD.target))) |>
    as_tibble()

SpD_markers |> filter(!is.na(enrichment_stat), !is.na(MeanRatio))

SpD_markers |> filter(gene_name == "MBP")

supp_tables_big$TableS03 <- SpD_markers
rm(SpD_markers)

#### Table S4 SpD Differential Proportions ####

supp_tables$TableS04 <- read.csv(here("processed-data", "05_spe_correct_cluster", "26_crumblr_SpD", "SpD_diff_prop_tree_test_APOE_carrier.csv"))

#### Table S5 Xenium probe table ####
"ERC_Xenium_ALL_probes_summary.xlsx"

#### Table S5 snRNA-seq sample information ####
sn_sample_qc <-read.csv(here("processed-data", "04_snRNA-seq", "02_droplet_QC", "erc_sn_sample_QC_summary.csv"))
sn_sample_summary <- read.csv(here("processed-data", "04_snRNA-seq", "33_sn_subcluster_summary", "ERC_sn_subcluster_summary_sample.csv"), row.names = 1)  |>
    dplyr::rename(BrNum = sample_id)

supp_tables$TableS05 <- sn_sample_qc |> left_join(sn_sample_summary)

## snRNA-seq sub-cluster metrics
# read.csv(here("processed-data", "04_snRNA-seq", "33_sn_subcluster_summary", "ERC_sn_subcluster_summary_cell_type.csv"), row.names = 1) 

#### Table S6 Cell type subcluster marker genes ####

## cell_type_anno markers
load(here("processed-data", "04_snRNA-seq", "34_sn_subcluster_MeanRatio", "marker_stats_MeanRatio_cell_type_anno.Rdata"), verbose = TRUE)
# marker_stats_MeanRatio

erc_sn_modeling <- readRDS(here("processed-data", "04_snRNA-seq", "29_sn_subcluster_model_pseudobulk", "sce_subcluster_modeling_results-cell_type_anno.rds"))
sce_pb <- readRDS(here("processed-data", "04_snRNA-seq", "29_sn_subcluster_model_pseudobulk", "sce_subcluster_pseudobulk-cell_type_anno.rds"))

sig_genes <- sig_genes_extract(
    modeling_results = erc_sn_modeling["enrichment"],
    sce_layer = sce_pb,
    n = nrow(sce_pb),
    gene_name = "gene_name",
)

# marker_stats_MeanRatio |> filter(gene_name == "MBP")
# sig_genes |> filter(ensembl == "ENSG00000197971")
# marker_stats |> filter(gene_ensembl == "ENSG00000197971")

head(sig_genes)
dim(sig_genes)
# [1] 941640     10 TOO BIG keep in sperate file

cell_type_markers <- sig_genes |> 
    select(cellType.target = test, ensembl, gene_name = gene, enrichment_stat = stat, enrichment_pval = pval, enrichment_fdr= fdr, enrichment_logFC = logFC) |>
    left_join(marker_stats_MeanRatio |>
                  select(cellType.target = cellType.target, ensembl = gene_ensembl, gene_name, MeanRatio, MeanRatio.rank, mean.target, cellType.2nd = cellType.2nd, mean.2nd) |>
                  mutate(cellType.target = as.character(cellType.target))) |>
    as_tibble()


cell_type_markers |> filter(gene_name == "MBP")

# write_csv(cell_type_markers, "/Users/louise.huuki/Library/CloudStorage/OneDrive-LieberInstituteforBrainDevelopment/LFF_ERC_paper/SuppTables/SuppTable6_cell_type_marker.csv")
# write_xlsx(cell_type_markers, "/Users/louise.huuki/Library/CloudStorage/OneDrive-LieberInstituteforBrainDevelopment/LFF_ERC_paper/SuppTables/SuppTable6_cell_type_marker.xlsx")

supp_tables_big$TableS06 <- cell_type_markers
rm(cell_type_markers)

#### Table S7 Spot deconvolution results ####
spe_RCTD <- readRDS(here("processed-data", "15_spot_deconvolution", "03_results_RCTD", "cell_type_broad", "spe_RCTD-cell_type_broad.rds"))
assayNames(spe_RCTD)
dim(spe_RCTD)

supp_tables_big$TableS07 <- t(assay(spe_RCTD, "weights")) |>
    as.matrix() |>
    as.data.frame() |>
    rownames_to_column("key") |>
    add_column(SpD = spe_RCTD$SpD, .after = 1)

head(supp_tables$TableS07)
rm(spe_RCTD)

#### Table S8 snRNA-seq cell type differential proportions. ####

supp_tables$TableS08 <- map_dfr(c("APOE_carrier", "Sex", "Age"), 
    ~read.csv(here("processed-data", "04_snRNA-seq", "22_crumblr_sn", paste0("sn_diff_prop_tree_test_",.x,".csv"))) |>
        mutate(test = .x)
    )

#### Table S9, 11, 13 differential expression results. ####
datatypes <- c("Visium", "sn_broad", "sn_fine")
# datatypes <- c("Visium", "sn_broad", "sn_fine", "Xenium_cell_type_anno")
    
DEG_carrier <- map(datatypes, ~readRDS(here("processed-data", "13_compile_DGE", "01_compile_DGE", .x, sprintf("DGE_results_carrier_%s.Rds", .x))) |> 
                       dplyr::select(1:20) |>
                       dplyr::rename_with(~gsub("vlmf", "carrier", .))
                   )

DEG_ancestry <- map(datatypes, ~readRDS(here("processed-data", "13_compile_DGE", "05_compile_DGE_ancestry", .x, sprintf("DGE_results_ancestry_%s.Rds", .x))) |> 
                        dplyr::select(1:20) |>
                        dplyr::rename_with(~gsub("vlmf", "ancestry", .))
                    )

## no xenium validation data for Xenium
DEG_Sex <- map(c("Visium", "sn_broad", "sn_fine"), ~readRDS(here("processed-data", "13_compile_DGE", "09_compile_DGE_Sex", .x, sprintf("DGE_results_Sex_%s.Rds", .x))) |> 
                   dplyr::select(1:20) |>
                   dplyr::rename_with(~gsub("vlmf", "sex", .))
               )

combined_data <- pmap(list(carrier = DEG_carrier, anc = DEG_ancestry, sex = DEG_Sex), function(carrier, anc, sex){
    carrier |>
        left_join(anc) |>
        left_join(sex)
})

map(combined_data, ncol)

supp_tables_big$TableS09 <- combined_data[[1]]
supp_tables_big$TableS11 <- combined_data[[2]]
supp_tables_big$TableS13 <- combined_data[[3]]

rm(combined_data)

#### Table S10, 12, 14 GO over-representation analysis. ####

GO_carrier <- map(datatypes, ~readRDS(here("processed-data", "13_compile_DGE", "02_GO_analysis", sprintf("GO_compare_clus_%s.rds", .x))) |>
                      mutate(DEG = "carrier", .before = 1))

GO_ancestry <- map(datatypes, ~read.csv(here("processed-data", "13_compile_DGE", "10_GO_analysis_contrast", "GO_ancestry", sprintf("GO_results_ancestry_%s.csv", .x))) |>
                       mutate(DEG = "ancestry", .before = 1))

GO_sex <- map(datatypes, ~read.csv(here("processed-data", "13_compile_DGE", "10_GO_analysis_contrast", "GO_Sex", sprintf("GO_results_Sex_%s.csv", .x)))|>
                  mutate(DEG = "Sex", .before = 1))

# GO_carrier[[1]] |> dplyr::count(DE_class_cluster)

# GO_ancestry[[3]] |> dplyr::count(DE_classes)

combined_GO <- pmap(list(carrier = GO_carrier, anc = GO_ancestry, sex = GO_sex), function(carrier, anc, sex){
    carrier |>
        bind_rows(anc) |>
        bind_rows(sex)
})

# combined_GO[[1]] |> dplyr::count(DEG, DE_class_cluster, DE_classes)

supp_tables$TableS10 <- combined_GO[[1]]
supp_tables$TableS12 <- combined_GO[[2]]
supp_tables$TableS14 <- combined_GO[[3]]

#### Table S15 External dataset DEG enrichment results. ####

# list.files(here("processed-data", "13_compile_DGE", "12.5_DE_enrichment_contrast"), pattern = "sn_fine_Blanchard")

external_data_Blanchard <- read.csv(here("processed-data", "13_compile_DGE", "12_DE_enrichment", "DE_gene_enrichment_sn_fine_Blanchard.csv")) |>
    mutate(DEG_data = "sn_fine_carrier")

external_data_anc_Blanchard <- read.csv(here("processed-data", "13_compile_DGE", "12.5_DE_enrichment_contrast", "DE_gene_enrichment_sn_fine_Blanchard.csv")) |>
    mutate(DEG_data = "sn_fine_carrier_anc")

external_data_Grubman <- read.csv(here("processed-data", "13_compile_DGE", "12_DE_enrichment", "DE_gene_enrichment_sn_fine_Grubman_reg.csv")) |> 
    mutate(gene_set = "Grubman",
           DEG_data = "sn_fine_carrier")

external_data_anc_Grubman <- read.csv(here("processed-data", "13_compile_DGE", "12.5_DE_enrichment_contrast", "DE_gene_enrichment_sn_fine_Grubman_reg.csv")) |> 
    mutate(gene_set = "Grubman",
           DEG_data = "sn_fine_carrier_anc")


supp_tables$TableS15 <- do.call("rbind", list(external_data_Blanchard, external_data_anc_Blanchard, external_data_Grubman, external_data_anc_Grubman))

head(supp_tables$TableS15)
supp_tables$TableS15 |> dplyr::count(gene_set, DEG_data)

#### Table S16 Xenium Probes #### 
## TODO fix table numbers

supp_tables$TableS16 <- read_xlsx(here("processed-data", "21_Xenium", "02_xenium_compile_custom", "ERC_Xenium_select_custom_probes.xlsx"))


#### Table S16 Cell to cell communication results summary. ####

## counts of commonly observed LR pairs by source and target
supp_tables$TableS16a <- read.csv(here("processed-data", "17_cell_cell_comm", "10_LR_DEG_check", "Liana_source_target_counts_sn_fine.csv"))

## LR source-target interactions involving a DEG including mean bivariate score
supp_tables$TableS16b <- read.csv(here("processed-data", "17_cell_cell_comm", "10_LR_DEG_check", "Liana_LR_DEGs_sn_fine.csv"))

#### Table S17 MOFA results. ####

# covariate p-values
supp_tables$TableS17a <- read.csv(here("processed-data", "14_MOFA", "01_MOFA", "sn_fine", "MOFA_factor_associations_df-sn_fine.csv"))
head(supp_tables$TableS17a)
dim(supp_tables$TableS17a)

# donor factor scores
supp_tables$TableS17b <- read.csv(here("processed-data", "14_MOFA", "01_MOFA", "sn_fine", "MOFA_factor_df-sn_fine.csv")) 
head(supp_tables$TableS17b)
dim(supp_tables$TableS17b)

# gene expression variance explained
gene_weight <- readRDS(here("processed-data", "14_MOFA", "01_MOFA", "sn_fine", "MOFA_gene_weights_sn_fine.rds"))
supp_tables_big$TableS17c <- gene_weight$Factor4 |> dplyr::mutate(Factor = "Factor4") |> dplyr::rename(view = ctype)

head(supp_tables_big$TableS17c)
dim(supp_tables_big$TableS17c)
rm(gene_weight)

# MOFA projection scores

supp_tables$TableS17d <- read.csv(here("processed-data", "14_MOFA", "09_plot_xenium", "projection_factor_df.csv"))
head(supp_tables$TableS17d)
dim(supp_tables$TableS17d)

#### Write table ####

supp_tables <- supp_tables[sort(names(supp_tables))]
length(supp_tables)
map(supp_tables, dim)

map_int(supp_tables, nrow)
# TableS01  TableS02  TableS04  TableS05  TableS08  TableS10  TableS12  TableS14 
# 31        31        17        31       225      1077      3435      9829 
# TableS15 TableS16a TableS16b TableS17b TableS17c 
# 4620       601        75        49       210 

message(Sys.time(), " - Write XLSX")
write_xlsx(supp_tables, path =  "/Users/louise.huuki/Library/CloudStorage/OneDrive-LieberInstituteforBrainDevelopment/LFF_ERC_paper/SuppTables/SuppTables.xlsx")

message(Sys.time(), " - Done")

## write large tables to individual csv files
length(supp_tables_big)
map(supp_tables_big, dim)

map_int(supp_tables_big, nrow)
# TableS03  TableS06  TableS07  TableS09  TableS11  TableS13 TableS17a 
# 112284    941640    122152    105721    132819    402317    218639

message(Sys.time(), " - Write big tables CSV")

walk2(supp_tables_big, names(supp_tables_big), 
      ~write_csv(.x, sprintf("/Users/louise.huuki/Library/CloudStorage/OneDrive-LieberInstituteforBrainDevelopment/LFF_ERC_paper/SuppTables/SuppTable_%s.csv", 
                             gsub("TableS", "",.y))
      )
      )
      


message(Sys.time(), " - Done")

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()

