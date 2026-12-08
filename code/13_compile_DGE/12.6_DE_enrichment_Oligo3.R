## Oligo.3 carrier DEG enrichment in published oligodendrocyte programs
## Run from the project checkout: Rscript code/13_compile_DGE/12.6_DE_enrichment_Oligo3.R
## Figure-derived Craig2026 subtype markers are NOT used here.

#### Set up ####
suppressPackageStartupMessages({
    library(tidyverse)
    library(here)
    library(readxl)
    library(babelgene)
    library(AnnotationDbi)
    library(org.Hs.eg.db)
    library(org.Mm.eg.db)
    library(sessioninfo)
    library(ggrepel)
})

data_dir <- file.path("processed-data", "13_compile_DGE", "12.6_DE_enrichment_Oligo3")

plot_dir <- file.path("plots", "13_compile_DGE", "12.6_DE_enrichment_Oligo3")
dir.create(here(data_dir), recursive = TRUE, showWarnings = FALSE)
dir.create(here(plot_dir), recursive = TRUE, showWarnings = FALSE)

erc_fdr <- 0.05

min_support <- 3L

#### Inputs and the tested ERC universe ####

input_files <- c(
    ERC = here("processed-data", "13_compile_DGE", "01_compile_DGE", "sn_fine", "DGE_results_carrier_sn_fine.Rds"),
    Allan2025 = here("external-data", "Allan2025", "mmc6.xlsx"),
    Allan2025_KO = here("external-data", "Allan2025", "GSE181952_20200510.NTCvsSox6KO.DP.DESEQ2.results.g1andg2.mm10.csv.gz"),
    Kenigsbuch2022 = here("external-data", "Kenigsbuch2022", "Kenigsbuch_DOL_genes_mouse.txt"),
    Kenigsbuch2022_legacy = here("external-data", "Kenigsbuch2022", "Kenigsbuch_DOL_genes.R"),
    Jakel2019 = here("external-data", "Jakel2019", "Jakel2019_STab4.xlsx"),
    Craig2026 = here("external-data", "Craig2026", "Craig2026_SuppData1.xlsx")
    # Ramirez2025 = here("external-data", "Ramirez2025", "alz70593-sup-0007-tables16-s19.xlsx")
)

stopifnot(all(file.exists(input_files)))

write_csv(
    tibble(
        input = names(input_files), path = unname(input_files),
        md5 = unname(tools::md5sum(input_files))
    ),
    here(data_dir, "input_manifest.csv"),
    na = ""
)

erc <- readRDS(input_files[["ERC"]]) |>
    filter(cluster == "Oligo.3") |>
    transmute(
        gene_id = sub("\\.[0-9]+$", "", gene_id), gene_name,
        logFC = vlmf_logFC, t = vlmf_t, p = vlmf_P.Value, fdr = vlmf_adj.P.Val
    )

stopifnot(
    !anyDuplicated(erc$gene_id), all(is.finite(erc$t)),
    all(is.finite(erc$fdr)), all(sign(erc$t) == sign(erc$logFC))
)

#### Human identifiers: exact ERC symbol first, then unambiguous annotation alias ####
## Never pick an identifier based on DEG status. Ambiguous mappings are excluded.

resolve_human <- function(symbols) {
    symbols <- unique(na.omit(as.character(symbols)))

    exact <- tibble(source_symbol = symbols) |>
        left_join(
            erc |>
                dplyr::select(gene_id, gene_name),
            by = c("source_symbol" = "gene_name"), relationship = "many-to-many"
        )

    missing <- exact$source_symbol[is.na(exact$gene_id)]

    valid <- intersect(missing, AnnotationDbi::keys(org.Hs.eg.db, keytype = "ALIAS"))

    aliases <- if (length(valid)) {
        suppressMessages(AnnotationDbi::select(org.Hs.eg.db,
            keys = valid,
            keytype = "ALIAS", columns = "ENSEMBL"
        )) |>
            as_tibble() |>
            dplyr::rename(source_symbol = ALIAS, gene_id = ENSEMBL) |>
            filter(gene_id %in% erc$gene_id) |>
            distinct()
    } else {
        tibble(source_symbol = character(), gene_id = character())
    }
    bind_rows(
        exact |>
            filter(!is.na(gene_id)) |>
            mutate(match_method = "exact_ERC_symbol"),
        aliases |>
            mutate(match_method = "org.Hs.eg.db_alias")
    ) |>
        right_join(tibble(source_symbol = symbols), by = "source_symbol") |>
        group_by(source_symbol) |>
        mutate(
            n_matches = n_distinct(gene_id, na.rm = TRUE),
            accepted = n_matches == 1 & !is.na(gene_id)
        ) |>
        ungroup() |>
        left_join(erc |>
            dplyr::select(gene_id, erc_symbol = gene_name), by = "gene_id")
}

#### Allan2025 SOX6 knockout signatures ####
## Combined guides in differentiated oligodendrocytes, GSE181952.
## Deposited coefficients are control / KO. Verify against normalized counts,
## then reverse the sign to report KO / control.
allan_ko <- read_csv(input_files[["Allan2025_KO"]], show_col_types = FALSE) |>
    mutate(
        control_mean = (NTC_A + NTC_B + NTC_C) / 3,
        KO_mean = (S6g1_A + S6g1_B + S6g1_C + S6g2_A + S6g2_B + S6g2_C) / 6,
        count_logFC = log2(KO_mean / control_mean),
        KO_log2FC = -log2FoldChange,
        direction = case_when(
            padj < 0.05 & KO_log2FC > 0.5 ~ "up",
            padj < 0.05 & KO_log2FC < -0.5 ~ "down",
            TRUE ~ "not_selected"
        )
    )
direction_check <- allan_ko |> filter(is.finite(log2FoldChange), is.finite(count_logFC))
stopifnot(!anyDuplicated(allan_ko$GeneID),
    cor(direction_check$log2FoldChange, direction_check$count_logFC) < -0.99)
write_csv(allan_ko |> dplyr::select(mouse_symbol = GeneID, KO_log2FC, padj,
    control_mean, KO_mean, direction), here(data_dir, "Allan2025_KO_source_results.csv"))

#### Consistent mouse -> human orthology for all mouse signatures ####

mouse_sets <- bind_rows(
    allan_ko |> filter(direction != "not_selected") |>
        transmute(ID = paste0("Allan2025_SOX6_KO_", direction), mouse_symbol = GeneID),
    ## Include nonsignificant genes to define the shared tested background.
    allan_ko |> filter(is.finite(padj), is.finite(KO_log2FC)) |>
        transmute(ID = "Allan2025_SOX6_KO_tested", mouse_symbol = GeneID),
    read_xlsx(input_files[["Allan2025"]], sheet = "Sox6 cluster genes", skip = 1) |>
        transmute(ID = "Allan2025_SOX6", mouse_symbol = Gene),
    read_tsv(input_files[["Kenigsbuch2022"]], show_col_types = FALSE) |>
        transmute(ID = "Kenigsbuch2022_DOL", mouse_symbol = Genes)
) |>
    filter(!is.na(mouse_symbol)) |>
    distinct()

## babelgene 22.9 is a bundled HCOP snapshot, not a live Ensembl query.
## Export every candidate. Primary: >=3 supporting databases and a unique
## reciprocal highest-support partner (not a claim of strict Ensembl 1:1 orthology).
## Query both directions, including all ERC-tested genes, to define an eligible
## mouse-comparable background independent of the signature or DEG status.

human_candidates <- babelgene::orthologs(erc$gene_id,
    species = "mouse",
    human = TRUE, min_support = 1, top = FALSE
)

mouse_candidates <- babelgene::orthologs(
    unique(c(
        mouse_sets$mouse_symbol,
        human_candidates$symbol
    )),
    species = "mouse", human = FALSE,
    min_support = 1, top = FALSE
)

## Rescue older mouse symbols through unambiguous NCBI IDs, e.g. Qk -> Qki.

mouse_lookup <- mouse_sets |>
    distinct(mouse_symbol) |>
    left_join(
        mouse_candidates |>
            distinct(symbol, entrez),
        by = c("mouse_symbol" = "symbol")
    ) |>
    ## A symbol with multiple mouse IDs needs unambiguous alias resolution.
    group_by(mouse_symbol) |>
    mutate(entrez = if (n_distinct(entrez, na.rm = TRUE) > 1) NA_integer_ else entrez) |>
    ungroup() |>
    distinct() |>
    mutate(mouse_id_method = if_else(!is.na(entrez), "HCOP_symbol", NA_character_))

missing_mouse <- mouse_lookup$mouse_symbol[is.na(mouse_lookup$entrez)]

valid_mouse <- intersect(missing_mouse, AnnotationDbi::keys(org.Mm.eg.db, keytype = "ALIAS"))
if (length(valid_mouse)) {
    alias_mouse <- suppressMessages(AnnotationDbi::select(org.Mm.eg.db,
        keys = valid_mouse, keytype = "ALIAS", columns = c("ENTREZID", "SYMBOL")
    )) |>
        as_tibble() |>
        distinct() |>
        group_by(ALIAS) |>
        mutate(n_mouse_ids = n_distinct(ENTREZID, na.rm = TRUE)) |>
        ungroup()
    write_csv(
        alias_mouse,
        here(data_dir, "mouse_alias_candidates.csv"),
        na = ""
    )

    resolved <- alias_mouse |>
        filter(n_mouse_ids == 1, !is.na(ENTREZID)) |>
        transmute(
            mouse_symbol = ALIAS, entrez = as.integer(ENTREZID),
            mouse_id_method = "org.Mm.eg.db_alias"
        )

    mouse_lookup <- bind_rows(mouse_lookup |>
        filter(!mouse_symbol %in% resolved$mouse_symbol), resolved)

    mouse_candidates <- bind_rows(mouse_candidates, babelgene::orthologs(resolved$entrez,
        species = "mouse", human = FALSE, min_support = 1, top = FALSE
    )) |>
        distinct()
}

write_csv(
    mouse_lookup,
    here(data_dir, "mouse_input_identifier_audit.csv"),
    na = ""
)

reverse_candidates <- babelgene::orthologs(unique(na.omit(mouse_candidates$human_entrez)),
    species = "mouse", human = TRUE, min_support = 1, top = FALSE
)

pairs <- bind_rows(human_candidates, mouse_candidates, reverse_candidates) |>
    filter(!is.na(entrez), !is.na(human_entrez)) |>
    distinct()

forward_best <- pairs |>
    filter(support_n >= min_support) |>
    group_by(entrez) |>
    filter(support_n == max(support_n)) |>
    mutate(n_forward_best = n_distinct(human_entrez)) |>
    ungroup() |>
    dplyr::select(entrez, human_entrez, n_forward_best)

reverse_best <- pairs |>
    filter(support_n >= min_support) |>
    group_by(human_entrez) |>
    filter(support_n == max(support_n)) |>
    mutate(n_reverse_best = n_distinct(entrez)) |>
    ungroup() |>
    dplyr::select(entrez, human_entrez, n_reverse_best)

pairs <- pairs |>
    left_join(forward_best, by = c("entrez", "human_entrez")) |>
    left_join(reverse_best, by = c("entrez", "human_entrez")) |>
    mutate(
        accepted = coalesce(n_forward_best == 1 & n_reverse_best == 1 &
            support_n >= min_support, FALSE),
        mapping_status = case_when(
            accepted ~ "accepted_reciprocal_unique_best",
            support_n < min_support ~ "below_min_support",
            is.na(n_forward_best) ~ "not_mouse_best",
            n_forward_best > 1 ~ "tied_mouse_best",
            is.na(n_reverse_best) ~ "not_human_best",
            TRUE ~ "tied_human_best"
        ),
        gene_id = human_ensembl,
        tested_in_ERC = gene_id %in% erc$gene_id
    )

saveRDS(pairs, here(data_dir, "HCOP_mapping_snapshot.rds"))

write_csv(
    pairs |>
        filter(tested_in_ERC),
    here(data_dir, "mouse_comparable_background_candidates.csv"),
    na = ""
)

mapping_audit <- mouse_sets |>
    left_join(mouse_lookup, by = "mouse_symbol") |>
    left_join(pairs, by = "entrez", relationship = "many-to-many") |>
    mutate(
        accepted = replace_na(accepted, FALSE),
        mapping_status = replace_na(mapping_status, "no_HCOP_candidate")
    ) |>
    left_join(erc |>
        dplyr::select(gene_id, erc_symbol = gene_name), by = "gene_id")

write_csv(
    mapping_audit,
    here(data_dir, "mouse_to_human_all_candidates.csv"),
    na = ""
)
walk(unique(mouse_sets$ID), function(id) {
    write_csv(
        mapping_audit |>
            filter(ID == id),
        here(data_dir, paste0(id, "_mapping_audit.csv")),
        na = ""
    )
    write_csv(
        mapping_audit |>
            filter(ID == id, accepted),
        here(data_dir, paste0(id, "_human_matches.csv")),
        na = ""
    )
})

mouse_universe <- pairs |>
    filter(accepted, tested_in_ERC) |>
    pull(gene_id) |>
    unique()

stopifnot(length(mouse_universe) > 0)

allan_ko_universe <- mapping_audit |>
    filter(ID == "Allan2025_SOX6_KO_tested", accepted, tested_in_ERC) |>
    pull(gene_id) |> unique()
stopifnot(length(allan_ko_universe) > 0)

legacy <- new.env()
sys.source(input_files[["Kenigsbuch2022_legacy"]], envir = legacy)

legacy_symbols <- legacy$DOL_human_single_candidate

new_symbols <- mapping_audit |>
    filter(ID == "Kenigsbuch2022_DOL", accepted) |>
    pull(human_symbol)

write_csv(
    tibble(human_symbol = union(legacy_symbols, new_symbols)) |>
        mutate(
            in_legacy_list = human_symbol %in% legacy_symbols,
            in_current_mapping = human_symbol %in% new_symbols
        ),
    here(data_dir, "Kenigsbuch2022_legacy_mapping_comparison.csv"),
    na = ""
)

#### Craig2026 direction audit ####
## Fig 2c: more negative cognitive slopes mean more severe decline.
## Fig 2g/h: negative logFC = severe-up; positive logFC = mild-up (severe-down).
## IPA sheets independently define activated as increased in mild decline.
## The prose calls MND1 severe-up, but Fig 2g and its positive workbook logFC
## place it on the mild-up side. Follow the numerical table and figure, record it.

craig <- map_dfr(c(4, 5), function(k) {
    read_xlsx(input_files[["Craig2026"]], sheet = paste0("Oligo", k, "_mild_vs_severe_decline")) |>
        filter(!is.na(gene_symbol)) |>
        mutate(craig_cluster = paste0("Oligo", k))
})

anchors <- tribble(
    ~craig_cluster, ~gene_symbol, ~expected_sign,
    "Oligo4", "NRXN3", -1, "Oligo4", "OXR1", -1, "Oligo4", "MND1", 1,
    "Oligo5", "MT-CO1", -1, "Oligo5", "OPALIN", -1,
    "Oligo5", "CERS6", 1, "Oligo5", "SQSTM1", 1, "Oligo5", "HSPA4L", 1
)

direction_audit <- anchors |>
    left_join(craig, by = c("craig_cluster", "gene_symbol")) |>
    mutate(
        sign_verified = sign(logFC) == expected_sign,
        interpretation = if_else(logFC < 0, "higher_with_severe_decline", "lower_with_severe_decline"),
        source = "https://www.nature.com/articles/s41591-026-04608-y/figures/2",
        note = if_else(gene_symbol == "MND1", "Prose disagrees; use workbook and plotted sign", "Figure/table agree")
    )

stopifnot(all(direction_audit$sign_verified), all(craig$coef == "Sg"))

write_csv(
    direction_audit,
    here(data_dir, "Craig2026_contrast_direction_audit.csv"),
    na = ""
)

write_csv(
    craig |>
        group_by(craig_cluster) |>
        summarise(
            n_supplied = n(),
            n_FDR10 = sum(adj.P.Val < .10), n_FDR05 = sum(adj.P.Val < .05),
            .groups = "drop"
        ),
    here(data_dir, "Craig2026_supplied_table_summary.csv"),
    na = ""
)

#### Ramirez2025 S17 oligodendrocyte APOE genotype signatures ####
## Positive avg_log2FC = higher in APOE4/4 than APOE3/3, verified against
## the workbook's red/blue legend and RTN1, VSNL1, SORL1, and IGF1R.
## Adjusted P < 0.05 and |log2FC| > log2(1.25) reproduce all highlighted
## S17 genes and the published 1,653 OL DEGs (1,410 E4-up; 243 E4-down).
## S17 includes nonsignificant results: use its mapped tested genes as the
## shared background. S16, S18, and S19 are not included in this analysis.
## Source: https://doi.org/10.1002/alz.70593 (Table S17; Fig. 2C/D).

# ramirez_padj <- 0.05

# ramirez_logFC <- log2(1.25)

# ramirez <- read_xlsx(
#     input_files[["Ramirez2025"]],
#     sheet = "Table S17. 33 vs 44 OLs",
#     range = cell_limits(c(3, 2), c(NA, 8))
# ) |>
#     filter(!is.na(Gene)) |>
#     transmute(
#         source_symbol = Gene,
#         source_log2FC = avg_log2FC,
#         source_padj = p_val_adj,
#         selected = source_padj < ramirez_padj & abs(source_log2FC) > ramirez_logFC,
#         direction = if_else(source_log2FC > 0, "E4_up", "E4_down")
#     )

# stopifnot(
#     all(is.finite(ramirez$source_log2FC)),
#     all(is.finite(ramirez$source_padj)),
#     sum(ramirez$selected & ramirez$direction == "E4_up") == 1410,
#     sum(ramirez$selected & ramirez$direction == "E4_down") == 243
# )

# ramirez_direction_audit <- tibble(
#     source_symbol = c("RTN1", "VSNL1", "SORL1", "IGF1R"),
#     expected_sign = c(1, 1, 1, -1)
# ) |>
#     left_join(ramirez, by = "source_symbol") |>
#     mutate(sign_verified = sign(source_log2FC) == expected_sign)

# stopifnot(all(ramirez_direction_audit$sign_verified))

# write_csv(
#     ramirez_direction_audit,
#     here(data_dir, "Ramirez2025_S17_contrast_direction_audit.csv"),
#     na = ""
# )

#### Gene-set membership and human symbol audit ####

jakel <- read_xlsx(input_files[["Jakel2019"]], sheet = "imOLGs")

# Ramirez2025 temporarily excluded pending discussion with colleagues.
# human_audit <- resolve_human(c(jakel$gene, craig$gene_symbol, ramirez$source_symbol))
human_audit <- resolve_human(c(jakel$gene, craig$gene_symbol))

write_csv(
    human_audit,
    here(data_dir, "human_symbol_mapping_audit.csv"),
    na = ""
)

human_ids <- function(g) {
    human_audit |>
        filter(source_symbol %in% g, accepted) |>
        pull(gene_id) |>
        unique()
}

# ramirez_mapping_audit <- ramirez |>
#     add_count(source_symbol, name = "n_source_rows") |>
#     left_join(human_audit, by = "source_symbol", relationship = "many-to-many")

# write_csv(
#     ramirez_mapping_audit,
#     here(data_dir, "Ramirez2025_S17_gene_mapping_audit.csv"),
#     na = ""
# )

# ## Collapse duplicate symbols/aliases to one ERC gene without choosing the
# ## most significant row. Any conflicting significant directions are excluded
# ## from signatures, while the gene remains in the shared tested background.
# ## The duplicated S17 symbol MARCH2 has no significant rows.

# ramirez_genes <- ramirez_mapping_audit |>
#     filter(accepted) |>
#     group_by(gene_id, erc_symbol) |>
#     summarise(
#         source_symbols = paste(sort(unique(source_symbol)), collapse = ", "),
#         selected_up = any(selected & direction == "E4_up"),
#         selected_down = any(selected & direction == "E4_down"),
#         .groups = "drop"
#     ) |>
#     mutate(
#         direction = case_when(
#             selected_up & selected_down ~ "mixed",
#             selected_up ~ "E4_up",
#             selected_down ~ "E4_down",
#             TRUE ~ "not_selected"
#         )
#     )

# ramirez_universe <- ramirez_genes$gene_id

# stopifnot(length(ramirez_universe) > 0, !anyDuplicated(ramirez_universe))

# write_csv(
#     ramirez_genes,
#     here(data_dir, "Ramirez2025_S17_human_matches.csv"),
#     na = ""
# )

# write_csv(
#     ramirez_genes |>
#         count(direction, name = "ERC_tested_genes") |>
#         mutate(
#             source_padj_cut = ramirez_padj,
#             source_abs_log2FC_cut = ramirez_logFC,
#             universe_n = length(ramirez_universe)
#         ),
#     here(data_dir, "Ramirez2025_S17_gene_set_coverage.csv"),
#     na = ""
# )

base_sets <- list(
    Jakel2019_imOLG = human_ids(jakel$gene),
#     Ramirez2025_S17_OL_E4_up = ramirez_genes |>
#         filter(direction == "E4_up") |>
#         pull(gene_id),
#     Ramirez2025_S17_OL_E4_down = ramirez_genes |>
#         filter(direction == "E4_down") |>
#         pull(gene_id),
    Allan2025_SOX6_KO_up = mapping_audit |>
        filter(ID == "Allan2025_SOX6_KO_up", accepted) |>
        pull(gene_id) |> unique() |> na.omit(),
    Allan2025_SOX6_KO_down = mapping_audit |>
        filter(ID == "Allan2025_SOX6_KO_down", accepted) |>
        pull(gene_id) |> unique() |> na.omit(),
    Allan2025_SOX6 = mapping_audit |>
        filter(ID == "Allan2025_SOX6", accepted) |>
        pull(gene_id) |>
        unique() |>
        na.omit(),
    Kenigsbuch2022_DOL = mapping_audit |>
        filter(ID == "Kenigsbuch2022_DOL", accepted) |>
        pull(gene_id) |>
        unique() |>
        na.omit()
)

make_sets <- function(craig_fdr) {
    sets <- base_sets
    for (k in c("Oligo4", "Oligo5")) {
        for (direction in c("severe_up", "severe_down")) {
            g <- craig |>
                filter(
                    craig_cluster == k, adj.P.Val < craig_fdr,
                    abs(logFC) > 1, if (direction == "severe_up") logFC < 0 else logFC > 0
                )
            sets[[paste("Craig2026", k, direction, sep = "_")]] <- human_ids(g$gene_symbol)
        }
    }
    sets
}

labels <- c(
    Jakel2019_imOLG = "Jakel2019: immune oligodendrocytes",
    # Ramirez2025_S17_OL_E4_up = "Ramirez2025 OL: higher in E4/4 vs E3/3",
    # Ramirez2025_S17_OL_E4_down = "Ramirez2025 OL: lower in E4/4 vs E3/3",
    Allan2025_SOX6_KO_up = "Allan2025: up after SOX6 knockout",
    Allan2025_SOX6_KO_down = "Allan2025: down after SOX6 knockout",
    Allan2025_SOX6 = "Allan2025: SOX6 cluster genes",
    Kenigsbuch2022_DOL = "Kenigsbuch2022: disease-associated OL",
    Craig2026_Oligo4_severe_up = "Craig2026 Oligo4: higher in severe decline",
    Craig2026_Oligo4_severe_down = "Craig2026 Oligo4: lower in severe decline",
    Craig2026_Oligo5_severe_up = "Craig2026 Oligo5: higher in severe decline",
    Craig2026_Oligo5_severe_down = "Craig2026 Oligo5: lower in severe decline"
)

primary_sets <- make_sets(.10)

members <- imap_dfr(primary_sets, ~ tibble(ID = .y, gene_id = .x)) |>
    left_join(erc |>
        dplyr::select(gene_id, gene_name), by = "gene_id")

write_csv(
    members,
    here(data_dir, "human_gene_set_membership.csv"),
    na = ""
)

write_csv(
    mapping_audit |>
        group_by(ID) |>
        summarise(
            mouse_genes = n_distinct(mouse_symbol),
            mapped_mouse_genes = n_distinct(mouse_symbol[accepted]),
            human_genes = n_distinct(human_entrez[accepted], na.rm = TRUE),
            ERC_tested_human_genes = n_distinct(gene_id[accepted & !is.na(tested_in_ERC) & tested_in_ERC], na.rm = TRUE),
            .groups = "drop"
        ),
    here(data_dir, "mouse_mapping_coverage.csv"),
    na = ""
)

#### Directional Fisher enrichment using the shared DE helper ####
source(here("code", "13_compile_DGE", "DE_gene_set_enrichment.R"))

## Ramirez2025 shared-background analysis is temporarily disabled.
## Primary background: all ERC-tested genes for human sets; ERC-tested genes with accepted
## orthologs for mouse sets. Craig2026 complete tested universes are
## unavailable: this is ORA of published lists, NOT a joint-DE replication test.

run_enrichment <- function(sets, background_mode = "species_eligible") {
    result <- imap_dfr(sets, function(ids, id) {
        use_allan_ko <- id %in% c("Allan2025_SOX6_KO_up", "Allan2025_SOX6_KO_down")
        use_mouse <- id %in% c("Allan2025_SOX6", "Kenigsbuch2022_DOL") && background_mode == "species_eligible"

        # use_ramirez <- id %in% c("Ramirez2025_S17_OL_E4_up", "Ramirez2025_S17_OL_E4_down")

        d <- if (use_allan_ko) {
            filter(erc, gene_id %in% allan_ko_universe)
        # } else if (use_ramirez) {
        #     filter(erc, gene_id %in% ramirez_universe)
        } else if (use_mouse) {
            filter(erc, gene_id %in% mouse_universe)
        } else {
            erc
        }

        ids <- intersect(unique(ids), d$gene_id)

        d <- d |>
            mutate(contrast = "E4")

        DE_gene_set_enrichment(
            gene_list = setNames(list(ids), id),
            de_results = d,
            fdr_cut = erc_fdr,
            test_col = "contrast",
            logFC_col = "logFC",
            FDR_col = "fdr",
            gene_col = "gene_id"
        ) |>
            mutate(
                # Report ERC symbols while retaining Ensembl IDs for testing.
                common_genes = map_chr(common_genes, function(overlap_ids) {
                    if (overlap_ids == "") return("")

                    matched_ids <- str_split(overlap_ids, fixed(", "))[[1]]

                    paste(d$gene_name[match(matched_ids, d$gene_id)], collapse = ", ")
                }),
                universe_n = nrow(d),
                overlap = NumSig,
                set_not_DEG = SetSize - NumSig,
                DEG_not_set = DEG_n - NumSig,
                neither = universe_n - SetSize - DEG_n + NumSig,
                universe = case_when(
                    use_allan_ko ~ "ERC_and_Allan2025_KO_tested_reciprocal_orthologs",
                    # use_ramirez ~ "ERC_and_Ramirez2025_S17_tested",
                    use_mouse ~ "ERC_tested_reciprocal_orthologs",
                    TRUE ~ "all_ERC_tested"
                )
            )
    })
    result |>
        mutate(FDR = p.adjust(Pval, method = "BH"), label = unname(labels[ID]))
}

primary <- run_enrichment(primary_sets)

stopifnot(nrow(primary) == 2 * length(primary_sets), all(primary$overlap <= primary$SetSize))

write_csv(
    primary,
    here(data_dir, "ERC_Oligo3_core_enrichment.csv")
)


#### Main figure ####
## Color is log2 OR, area is overlap count, black outline indicates BH FDR < .05.
## Zero overlap is shown as x rather than disappearing; infinities are clipped
## only in the visualization, never in the exported result table.

plot_data <- primary |>
    mutate(
        signature_group = case_when(
            str_detect(ID, "^(Craig2026|Kenigsbuch2022)_") ~ "Disease-related",
            str_detect(ID, "^(Allan2025|Jakel2019)_") ~ "Cell state and regulation",
            TRUE ~ NA_character_
        ),
        signature_group = factor(
            signature_group,
            levels = c("Disease-related", "Cell state and regulation")
        ),
        row_label = gsub(": ", "\n", paste0(label, " (n=", SetSize, ")")),
        row_label = fct_inorder(row_label),
        test = factor(test, levels = c("E4_down", "E4_up")),
        log2_OR_display = pmax(-3, pmin(3, log2(OR))), significant = FDR < .05
    )

stopifnot(!anyNA(plot_data$signature_group))

enrichment_plot <- ggplot(plot_data, aes(test, row_label)) +
    facet_grid(
        rows = vars(signature_group),
        scales = "free_y", space = "free_y"
    ) +
    geom_point(
        data = filter(plot_data, NumSig > 0),
        aes(size = NumSig, fill = log2_OR_display, colour = significant), shape = 21, stroke = 0.6
    ) +
    # geom_point(data = filter(plot_data, NumSig == 0), shape = 4, size = 3, colour = "grey55") +
    scale_fill_gradient2(
        low = "#3565A3", mid = "#F5F5F5", high = "#B33D3D", midpoint = 0,
        limits = c(-3, 3), name = "log2 odds ratio\n(clipped at ±3)"
    ) +
    scale_colour_manual(
        values = c(`TRUE` = "black", `FALSE` = "grey75"),
        breaks = c(TRUE, FALSE), labels = c("FDR < 0.05", "Not significant"), name = NULL
    ) +
    scale_size_area(max_size = 6, breaks = c(10, 25, 50), name = "Overlapping DEGs") +
    scale_x_discrete(labels = c(E4_up = "Up in E4", E4_down = "Down in E4"), expand = expansion(add = .6)) +
    theme_bw(base_size = 8) +
    theme(
        axis.text = element_text(size = 7, colour = "black"),
        axis.text.y = element_text(lineheight = 0.95),
        strip.text.y = element_text(angle = 270, size = 7, face = "bold"),
        panel.spacing.y = grid::unit(2, "mm"),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 8),
        legend.key.height = grid::unit(3, "mm"),
        legend.key.width = grid::unit(4, "mm"),
        legend.spacing.y = grid::unit(2, "mm"),
        legend.box.spacing = grid::unit(2, "mm")
    ) +
    labs(x = NULL, y = NULL)

# + labs(caption = paste("× = zero overlap"))
ggsave(enrichment_plot,
       filename = here(plot_dir, "Oligo3_core_enrichment.png"),
       width = 157, height = 110, units = "mm", dpi = 300)

ggsave(enrichment_plot,
       filename = here(plot_dir, "Oligo3_core_enrichment.pdf"),
       width = 157, height = 110, units = "mm")

# enrichment_plot_details <- enrichment_plot +
#     labs(
#         x = NULL, y = NULL, title = "Oligo.3 APOE-associated gene-set enrichment",
#         subtitle = "E4 versus E2 carrier DEGs; n = signature genes tested in ERC",
#         caption = paste("One-sided Fisher tests; BH correction across all tested sets and directions. × = zero overlap.",
#             "Craig2026 signatures: source FDR < 0.10 and |coefficient| > 1; signs verified against Fig. 2.",
#             # "Ramirez2025 uses shared tested genes; mouse sets use ortholog-eligible genes; other sets use all ERC-tested genes.",
#             sep = "\n"
#         )
#     ) +
#     theme_bw(base_size = 11) +
#     theme(
#         panel.grid.minor = element_blank(),
#         panel.grid.major = element_line(colour = "grey93"), plot.caption = element_text(hjust = 0, size = 8),
#         axis.text.y = element_text(colour = "black"), legend.position = "right"
#     )
# 
# ggsave(here(plot_dir, "Oligo3_core_enrichment.pdf"), enrichment_plot_details, width = 11, height = 6.5)
# 
# ggsave(here(plot_dir, "Oligo3_core_enrichment.png"), enrichment_plot_details, width = 11, height = 6.5, dpi = 300)

#### Oligo.3 volcano plot for each tested gene set ####
source(here("code", "utils", "custom_volcano.R"))

## custom_volcano expects vlmf_* column names; map the ERC statistics onto them.
oligo3_volcano_data <- erc |>
    mutate(cluster = "Oligo.3", vlmf_logFC = logFC, vlmf_P.Value = p, vlmf_adj.P.Val = fdr)

walk(unique(members$ID), function(set_id) {
    set_genes <- members |>
        filter(ID == set_id) |>
        pull(gene_name)

    vol_set <- custom_volcano(oligo3_volcano_data |> filter(gene_name %in% set_genes),
        clus = "Oligo.3", FDR_cut = erc_fdr, save = FALSE, text = TRUE
    ) +
        geom_point(size = 1) +
        labs(subtitle = unname(labels[set_id]))

    ggsave(vol_set,
        filename = here(plot_dir, sprintf("Volcano_Oligo3_%s.png", set_id)),
        height = 3, width = 4.5
    )
})

#### Provenance and reproducibility ####

writeLines(c(
    "Ramirez2025 is temporarily excluded pending discussion with colleagues; previous standalone audit files are historical outputs.",
    paste0("Primary: ", length(primary_sets), " signatures x two ERC directions; BH correction across all ", nrow(primary), " tests."),
    # "Ramirez2025 Table S17 only: OL APOE4/4 versus APOE3/3; positive avg_log2FC = higher in APOE4/4.",
    # "Ramirez2025 source adjusted P < 0.05 and abs(log2FC) > log2(1.25): 1,410 up and 243 down, matching workbook highlighting and published OL total.",
    # "Ramirez2025 background is the intersection of mapped S17-tested genes and ERC-tested genes; source nonsignificant rows are retained.",
    # "Ramirez2025 uses the same unambiguous human-symbol mapping as other symbol-based sets; duplicate mapped genes collapse, conflicting significant directions excluded from sets only.",
    # "Ramirez2025 S17 duplicate MARCH2 rows are nonsignificant; S18/S19 Excel-converted gene names do not affect this S17-only analysis.",
    # "Ramirez2025 compares donor-derived E4/4 versus E3/3 OLs, unlike the ERC E4+ versus E2+ carrier contrast; DOI: 10.1002/alz.70593.",
    "Allan2025 KO: differentiated oligodendrocytes, combined guides; deposited log2FC signs reversed to KO/control and checked against normalized counts.",
    "Allan2025 KO sets: source padj < 0.05 and abs(log2FC) > 0.5, with up/down tested separately; binding-gene set retained.",
    "Allan2025 KO background: reciprocal-mapped ERC-tested genes with finite source KO padj and log2FC (including nonsignificant genes).",
    "Allan2025 KO source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181952",
    "ERC carrier contrast: mean(E3/E4,E4/E4) minus mean(E2/E2,E2/E3); DEG FDR < 0.05.",
    "Jakel2019 uses all supplied imOLG markers; human symbols are mapped without choosing by DEG status.",
    "Craig2026 primary: supplied adj.P.Val < 0.10, abs(logFC)>1. Negative=severe-up; positive=severe-down.",
    "Direction source: https://www.nature.com/articles/s41591-026-04608-y/figures/2, panels c,g,h; IPA sheet notes.",
    "MND1 prose conflicts with positive coefficient and mild-up position in Fig 2g. Numerical table/figure used.",
    "Craig2026 coefficients reflect cognitive slope, not a simple binary severe-vs-mild fold change.",
    "Craig2026 files contain filtered lists, not complete tested universes or subtype-marker statistics.",
    paste0(
        "Mapping: babelgene ", packageVersion("babelgene"), " bundled HCOP; support >= ", min_support,
        "; unique reciprocal highest-support partners. Ambiguous/lower-support pairs excluded."
    ),
    "This is a reciprocal-best mapping policy, not certified Ensembl one-to-one orthology.",
    "Older mouse symbols absent from HCOP are resolved via unambiguous org.Mm.eg.db alias-to-Entrez mappings.",
    "Mapping docs: https://igordot.github.io/babelgene/reference/orthologs.html",
    "Mouse background: ERC-tested genes with an accepted reciprocal match; human sets: all ERC-tested genes.",
    "Small signatures have limited power. Gene correlation/expression-related selection can affect Fisher enrichment.",
    "These are descriptive cross-study program overlaps, not causal validation or subtype equivalence.",
    "One-sided Fisher enrichment uses the shared DE_gene_set_enrichment helper; BH correction is applied here.",
    "All source files are read-only; input hashes and mapping candidates are exported."
), here(data_dir, "analysis_notes.txt"))

print(primary |>
    dplyr::select(ID, test, NumSig, SetSize, OR, Pval, FDR))


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()

