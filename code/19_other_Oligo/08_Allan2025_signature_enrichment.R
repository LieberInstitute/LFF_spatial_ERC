## Allan2025 in vivo signatures vs ERC oligodendrocyte subcluster markers
## Run from the project root:
## Rscript code/19_other_Oligo/08_Allan2025_signature_enrichment.R
## Rscript code/19_other_Oligo/08_Allan2025_signature_enrichment.R --celltype OligoOPC2
## Source: https://doi.org/10.1016/j.cell.2025.07.039, Table S5 (mmc5.xlsx)

library("here")
library("tidyverse")
library("readxl")
library("getopt")
library("babelgene")
library("spatialLIBD")
library("ComplexHeatmap")
library("sessioninfo")

#### Settings ####
scec <- matrix(
    c("celltype", "c", "1", "character", "OligoOPC or OligoOPC2"),
    ncol = 5, byrow = TRUE
)
opt <- getopt(scec)
celltype <- if (is.null(opt$celltype)) "OligoOPC" else opt$celltype
stopifnot(celltype %in% c("OligoOPC", "OligoOPC2"))

marker_fdr <- 0.05
enrichment_fdr <- 0.05

data_dir <- here("processed-data", "19_other_Oligo", "08_Allan2025_signature_enrichment", celltype)
plot_dir <- here("plots", "19_other_Oligo", "08_Allan2025_signature_enrichment", celltype)
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

#### Load the existing marker model ####
modeling_fn <- here("processed-data", "04_snRNA-seq",
    sprintf("35.5_sn_subcluster_marker_modeling_%s", celltype),
    sprintf("modeling_results_subtype-%s.rds", celltype))
modeling_results <- readRDS(modeling_fn)
marker_stats <- modeling_results$enrichment
tests <- sub("^t_stat_", "", grep("^t_stat_", names(marker_stats), value = TRUE))

## Keep the complete tested-gene background, not just significant markers.
## Align FDR columns with t-statistic columns for gene_set_enrichment().
stat_cols <- c(paste0("t_stat_", tests), paste0("fdr_", tests))
stopifnot(!anyDuplicated(marker_stats$ensembl),
    !anyNA(marker_stats$ensembl), all(stat_cols %in% names(marker_stats)),
    all(is.finite(as.matrix(marker_stats[, stat_cols]))))
modeling_results$enrichment <- marker_stats |>
    select(ensembl, gene, all_of(stat_cols))

#### Subcluster annotations ####
oligo_notes <- read_xlsx(here("processed-data", "19_other_Oligo",
    "00_check_Oligo_markers", "ERC_Oligo_notes.xlsx")) |>
    transmute(test = `Oligo subtype`, Annotation,
        Oligo_anno = Annotation_short, order = `pseudotime rank`)
stopifnot(!anyDuplicated(oligo_notes$test))

cluster_anno <- tibble(test = tests) |>
    left_join(oligo_notes, by = "test") |>
    mutate(
        Annotation = if_else(grepl("^OPC", test), "OPC", Annotation),
        Oligo_anno = if_else(grepl("^OPC", test), "OPC", Oligo_anno),
        order = if_else(grepl("^OPC", test), 0, order),
        Annotation = replace_na(Annotation, "Other oligodendrocyte"),
        Oligo_anno = replace_na(Oligo_anno, "Oligo.other")
    ) |>
    arrange(order, test)

Oligo_anno_colors <- c(Oligo.M = "#00C4B8",
    Oligo.PM = "#00767A",
    Oligo.L = "#0072E5",
    Oligo.NF = "#7B61FF",
    Oligo.PV = "#FF3D9A",
    OPC = "#C49A00",
    Oligo.other = "grey")
stopifnot(all(cluster_anno$Oligo_anno %in% names(Oligo_anno_colors)))

#### Read Allan state-specific signatures ####
## Row 1 is a title (internally labeled Table S6); row 2 contains the headers.
## Preserve the workbook's "Intermediate oligodendrocyte" label.
signature_fn <- here("external-data", "Allan2025", "mmc5.xlsx")
mouse_sets <- read_xlsx(signature_fn, sheet = "In vivo signature genes", skip = 1) |>
    pivot_longer(everything(), names_to = "ID", values_to = "mouse_gene") |>
    mutate(mouse_gene = trimws(mouse_gene)) |>
    filter(!is.na(mouse_gene), mouse_gene != "") |>
    distinct()
signature_order <- unique(mouse_sets$ID)
print(dplyr::count(mouse_sets, ID))

#### Mouse -> human genes ####
## babelgene uses a bundled HCOP snapshot, so no online lookup is needed.
## Require >=3 supporting sources and one unique highest-support human match.
## Tied best matches are excluded; this is not certified one-to-one orthology.
orthologs <- babelgene::orthologs(unique(mouse_sets$mouse_gene),
    species = "mouse", human = FALSE, min_support = 3, top = TRUE) |>
    filter(!is.na(human_ensembl)) |>
    distinct(symbol, human_symbol, human_ensembl) |>
    group_by(symbol) |>
    mutate(n_matches = n_distinct(human_ensembl)) |>
    ungroup()

ambiguous_genes <- orthologs$symbol[orthologs$n_matches > 1]
human_matches <- orthologs |>
    filter(n_matches == 1) |>
    select(mouse_gene = symbol, human_gene = human_symbol, human_ensembl)

gene_mapping <- mouse_sets |>
    left_join(human_matches, by = "mouse_gene") |>
    mutate(mapping_status = case_when(
        mouse_gene %in% ambiguous_genes ~ "Ambiguous best match",
        is.na(human_ensembl) ~ "No supported match",
        !human_ensembl %in% marker_stats$ensembl ~ "Not in marker model",
        TRUE ~ "Included"
    ))
write_csv(gene_mapping, here(data_dir, "Allan2025_mouse_to_human.csv"))

## Deduplicate human IDs within each set before enrichment testing.
gene_list <- setNames(lapply(signature_order, function(signature) {
    gene_mapping |>
        filter(ID == signature, mapping_status == "Included") |>
        pull(human_ensembl) |>
        unique()
}), signature_order)
stopifnot(all(lengths(gene_list) > 0))
print(lengths(gene_list))

#### Gene set enrichment ####
## One-sided Fisher test: signature genes among positive markers, FDR < 0.05.
## Marker FDR and enrichment FDR are different multiple-testing corrections.
## BH adjustment below includes all 3 signatures x all subclusters in this run.
enrichment <- gene_set_enrichment(
    gene_list = gene_list,
    fdr_cut = marker_fdr,
    modeling_results = modeling_results,
    model_type = "enrichment",
    reverse = FALSE
) |>
    mutate(FDR = p.adjust(Pval, method = "BH"),
        significant = FDR < enrichment_fdr,
        background_n = nrow(marker_stats), celltype = celltype) |>
    left_join(cluster_anno, by = "test") |>
    arrange(order, test, match(ID, signature_order))

stopifnot(nrow(enrichment) == length(tests) * length(gene_list))
write_csv(enrichment, here(data_dir, "Allan2025_signature_enrichment.csv"))
saveRDS(enrichment, here(data_dir, "Allan2025_signature_enrichment.rds"))

#### Heatmaps ####
## spatialLIBD plots -log10(raw enrichment p-value), capped at PThresh.
## Print odds ratios for raw p <= 0.001 (ORcut = 3); BH FDR stays in the table.
## Marker selection remains FDR < 0.05, t > 0.
plot_enrichment <- as.data.frame(enrichment)
plot_enrichment$test <- factor(plot_enrichment$test, levels = cluster_anno$test)

row_labels <- ifelse(grepl("^OPC", cluster_anno$test), cluster_anno$test,
    paste0(cluster_anno$test, " [", sub("^Oligo\\.", "", cluster_anno$Oligo_anno), "]"))
model_colors <- setNames(Oligo_anno_colors[cluster_anno$Oligo_anno], cluster_anno$test)

## Save plain and annotated versions; the latter adds the oligo color strip.
for (annotated in c(FALSE, TRUE)) {
    ht <- gene_set_enrichment_plot(
        enrichment = plot_enrichment,
        xlabs = unique(plot_enrichment$ID),
        PThresh = 12,
        ORcut = 3,
        enrichOnly = TRUE,
        model_colors = if (annotated) model_colors else NULL,
        row_labels = row_labels,
        column_names_rot = 30,
        heatmap_legend_param = list(at = c(0, 3, 6, 9, 12),
            labels = c("0", "3", "6", "9", ">=12")),
        column_title = paste("Allan2025 signatures:", celltype)
    )

    plot_name <- if (annotated) "Allan2025_signature_heatmap_annotated" else "Allan2025_signature_heatmap"
    plot_height <- if (celltype == "OligoOPC2") 7 else 6
    plot_caption <- "Color: -log10(raw p); numbers: OR at p <= 0.001. Marker FDR < 0.05. BH FDR in results table."

    pdf(here(plot_dir, paste0(plot_name, ".pdf")), width = 10, height = plot_height)
    draw(ht, padding = grid::unit(c(10, 4, 4, 4), "mm"))
    grid::grid.text(plot_caption, x = 0.5, y = grid::unit(3, "mm"),
        gp = grid::gpar(fontsize = 9))
    dev.off()

    png(here(plot_dir, paste0(plot_name, ".png")), width = 10,
        height = plot_height, units = "in", res = 180)
    draw(ht, padding = grid::unit(c(10, 4, 4, 4), "mm"))
    grid::grid.text(plot_caption, x = 0.5, y = grid::unit(3, "mm"),
        gp = grid::gpar(fontsize = 9))
    dev.off()
}

#### Reproducibility ####
writeLines(c(
    paste("Model:", modeling_fn),
    paste("Signatures:", signature_fn),
    "Mapping: babelgene HCOP; >=3 supporting sources; unique best human match; no alias rescue.",
    "Background: all genes tested in the selected ERC marker model (not ortholog-restricted).",
    "Cross-species mapping losses can affect enrichment; inspect the compact mapping table.",
    "Original marker statistics and FDRs are retained; no marker models are refitted.",
    "Signatures are relative developmental expression programs, not definitive cell identities.",
    "The source workbook labels its title Table S6 despite being supplied as Table S5/mmc5.xlsx."
), here(data_dir, "analysis_notes.txt"))
capture.output(session_info(), file = here(data_dir, "session_info.txt"))
print(enrichment |> filter(test == "Oligo.3") |>
    select(ID, OR, Pval, FDR, NumSig, SetSize))
