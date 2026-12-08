## Test Allan2025 SOX6 gene sets against mediated / non-mediated Oligo.3 DEGs
## Inputs: mediation outcomes (out-erc_astro) and the human SOX6 matches from
## code/13_compile_DGE/12.6_DE_enrichment_Oligo3.R

#### Set up ####
suppressPackageStartupMessages({
    library(tidyverse)
    library(here)
    library(sessioninfo)
})

data_dir <- here("processed-data", "22_Mediation", "07_Mediation_enrichment")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

enrich_dir <- here("processed-data", "13_compile_DGE", "12.6_DE_enrichment_Oligo3")
mediation_file <- here("processed-data", "22_Mediation", "out-erc_astro", "mediator_outcome_fdr_impact.tsv.gz")

fdr_cut <- 0.05

#### Inputs ####

erc <- readRDS(here("processed-data", "13_compile_DGE", "01_compile_DGE", "sn_fine", "DGE_results_carrier_sn_fine.Rds")) |>
    filter(cluster == "Oligo.3") |>
    transmute(
        gene_id = sub("\\.[0-9]+$", "", gene_id), gene_name,
        logFC = vlmf_logFC, t = vlmf_t, p = vlmf_P.Value, fdr = vlmf_adj.P.Val,
        DEG = fdr < fdr_cut
    )

stopifnot(!anyDuplicated(erc$gene_id), !anyDuplicated(erc$gene_name))

mediation <- read_tsv(mediation_file, show_col_types = FALSE)

sox6_sets <- c("Allan2025_SOX6", "Allan2025_SOX6_KO_up", "Allan2025_SOX6_KO_down")

sets <- map(sox6_sets, function(id) {
    read_csv(file.path(enrich_dir, paste0(id, "_human_matches.csv")), show_col_types = FALSE) |>
        filter(accepted, tested_in_ERC) |>
        pull(gene_id) |>
        unique()
}) |>
    set_names(sox6_sets)

#### Mediated Yes/No status per Oligo.3 DEG ####
## Background: ERC Oligo.3 DEGs at FDR < 0.05 (the 1,022 baseline outcomes).
## Mediated Yes: the gene appears as an outcome in the mediation table, where
## every row already meets fdr_base < 0.05, fdr_med >= 0.05, fdr_med_vec < 0.05.
## The table holds only mediated hits, so non-listed DEGs are No.

outcome_status <- erc |>
    # filter(fdr < fdr_cut) |>
    dplyr::select(gene_id, outcome = gene_name, DEG) |>
    left_join(
        mediation |>
            filter(fdr_base < fdr_cut, fdr_med >= fdr_cut, fdr_med_vec < fdr_cut) |>
            group_by(outcome) |>
            summarise(n_mediators_yes = n_distinct(mediator), .groups = "drop"),
        by = "outcome"
    ) |>
    mutate(
        mediated = !is.na(n_mediators_yes),
        n_mediators_yes = replace_na(n_mediators_yes, 0L)
    )

outcome_status |> count(DEG, mediated)

#### Enrichment: SOX6 sets vs mediated and non-mediated Oligo.3 DEGs ####
## DE_gene_set_enrichment() tests directional DEG status, so each group is
## encoded as "up" DEGs (fdr_enc = 0, logFC_enc = 1). Only the "_up" tests are
## kept; the "_down" tests are empty by construction.
## Background: the 1,022 ERC Oligo.3 DEGs, because mediated status is only
## defined for DEGs. BH is applied across all group x set tests.

source(here("code", "13_compile_DGE", "DE_gene_set_enrichment.R"))

deg_status <- outcome_status |>
    filter(DEG)

de_encoded <- bind_rows(
    deg_status |>
        mutate(status = "mediated", fdr_enc = if_else(mediated, 0, 1), logFC_enc = 1),
    deg_status |>
        mutate(status = "not_mediated", fdr_enc = if_else(mediated, 1, 0), logFC_enc = 1)
)

enrich_results <- DE_gene_set_enrichment(
    gene_list = sets,
    de_results = de_encoded,
    fdr_cut = fdr_cut,
    test_col = "status",
    logFC_col = "logFC_enc",
    FDR_col = "fdr_enc",
    gene_col = "gene_id"
) |>
    filter(str_ends(test, "_up")) |>
    mutate(
        test = sub("_up$", "", test),
        FDR = p.adjust(Pval, method = "BH"),
        # Report gene symbols rather than Ensembl IDs.
        common_genes = map_chr(common_genes, function(overlap_ids) {
            if (overlap_ids == "") return("")
            ids <- str_split(overlap_ids, fixed(", "))[[1]]
            paste(erc$gene_name[match(ids, erc$gene_id)], collapse = ", ")
        })
    )

write_csv(enrich_results, file.path(data_dir, "SOX6_sets_mediated_Oligo3_enrichment.csv"), na = "")

enrich_results |>
    dplyr::select(ID, test, SetSize, overlap = NumSig, DEG_n, OR, Pval, FDR, common_genes)

## Reproducibility information
options(width = 120)
session_info()
