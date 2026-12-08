## Louise Huuki-Myers, Aug 2025
## MOFA gene weight heatmap

#### set up ####
library("tidyverse")
library("ComplexHeatmap")
library("grid")
library("here")
library("sessioninfo")
library("getopt")

# Import command-line parameters
scec <- matrix(
    c("datatype", "d", "1", "character", "Data type",
      "z_cutoff", "z", "1", "double", "Signature cutoff for absolute within-view z-score (default 1.96)"),
    ncol = 5, byrow = TRUE
)
opt <- getopt(scec)
if (is.null(opt$z_cutoff)) opt$z_cutoff <- 1.96
stopifnot(length(opt$z_cutoff) == 1L, is.finite(opt$z_cutoff), opt$z_cutoff > 0)
stopifnot(length(opt$datatype) == 1L, opt$datatype %in% c("sn_broad", "sn_fine"))

## test 
# opt$datatype = "sn_broad"
# opt$datatype = "sn_fine"

data_dir <- here("processed-data", "14_MOFA", "02_MOFA_gw_heatmaps", opt$datatype)
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "14_MOFA", "02_MOFA_gw_heatmaps", opt$datatype)
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

## colors
load(here("processed-data", "project_colors.Rdata"), verbose = TRUE)
load(here("processed-data", "00_project_prep", "cell_type_colors.V2.Rdata"), verbose = TRUE)
load(here("processed-data", "SpD_colors.Rdata"), verbose = TRUE)

## factors 
spd_factor_levels <- names(SpD_colors)

if(opt$datatype == "sn_broad"){
    cell_type_colors$broad <- cell_type_colors$broad[names(cell_type_colors$broad) != "Other"]
    sn_factor_levels <- names(cell_type_colors$broad)
    sn_type_colors <- cell_type_colors$broad
}else if(opt$datatype == "sn_fine"){
    sn_factor_levels <- names(cell_type_colors$anno)
    sn_type_colors <- cell_type_colors$anno
}

cluster_levels <- c(sn_factor_levels, spd_factor_levels)

#### load gene weight data ####

gene_weights <- readRDS(here("processed-data", "14_MOFA", "01_MOFA", opt$datatype, sprintf('MOFA_gene_weights_%s.rds', opt$datatype)))
        
head(gene_weights[[1]])
table(gene_weights[[1]]$ctype)
                
#### Reusable factor signatures ####
## Match the within-view standardization in MFA_LC-ERC_pilot,
## commit 47d60a0, code/01_main_analysis/07_gene_weights.R, lines 86-106.
## Compute across ALL modeled genes separately for every factor and view,
## before subsetting views or mapping identifiers. Keep raw value unchanged.
## |z| > 1.96 is a descriptive selection threshold, NOT a gene-level p/FDR.
## Direction refers to the centered weight; factor signs are model-dependent.
weight_zscore <- function(x) {
    ok <- is.finite(x)
    out <- rep(NA_real_, length(x))
    if (sum(ok) < 2L) return(out)
    spread <- sd(x[ok])
    if (!is.finite(spread) || spread == 0) return(out)
    out[ok] <- (x[ok] - mean(x[ok])) / spread
    out
}

signature_weights <- bind_rows(gene_weights, .id = "Factor") |>
    mutate(ctype = as.character(ctype))
stopifnot(!anyNA(signature_weights$ctype), !anyNA(signature_weights$feature),
          !anyDuplicated(signature_weights[c("Factor", "ctype", "feature")]))
signature_weights <- signature_weights |>
    group_by(Factor, ctype) |>
    mutate(weight_z = weight_zscore(value)) |>
    ungroup() |>
    mutate(z_cutoff = opt$z_cutoff,
           signature_direction = case_when(
               weight_z > opt$z_cutoff ~ "positive",
               weight_z < -opt$z_cutoff ~ "negative",
               TRUE ~ NA_character_
           ))

signature_genes <- signature_weights |>
    filter(!is.na(signature_direction)) |>
    arrange(Factor, ctype, signature_direction, desc(abs(weight_z)))

## Include zero-sized signatures in the counts and reusable lists.
signature_counts <- signature_weights |>
    group_by(Factor, ctype) |>
    summarise(n_modeled = n(), n_scored = sum(is.finite(weight_z)),
              positive = sum(signature_direction == "positive", na.rm = TRUE),
              negative = sum(signature_direction == "negative", na.rm = TRUE),
              .groups = "drop") |>
    mutate(z_cutoff = opt$z_cutoff)

## Nested Factor -> view -> positive/negative ENSEMBL vectors, plus the
## matching finite-weight modeled-gene universe for external enrichment.
## Example after readRDS(): x$gene_sets$Factor4$Oligo.3$positive and
## x$universes$Factor4$Oligo.3. For a panel-limited external experiment,
## intersect BOTH the signature and universe with the genes tested there.
signature_sets <- lapply(split(signature_weights, signature_weights$Factor), function(f) {
    lapply(split(f, f$ctype), function(v) {
        list(positive = unique(v$feature[which(v$signature_direction == "positive")]),
             negative = unique(v$feature[which(v$signature_direction == "negative")]))
    })
})
signature_universes <- lapply(split(signature_weights, signature_weights$Factor), function(f) {
    lapply(split(f, f$ctype), function(v) unique(v$feature[is.finite(v$value)]))
})
saveRDS(list(z_cutoff = opt$z_cutoff,
             method = "(weight - mean(weight)) / sd(weight), within factor and view; strict |z| > cutoff",
             id_type = "ENSEMBL", weights = signature_weights,
             gene_sets = signature_sets, universes = signature_universes),
        here(data_dir, sprintf("MOFA_factor_signatures_%s.rds", opt$datatype)))
write_csv(signature_genes, here(data_dir, sprintf("MOFA_signature_genes_%s.csv", opt$datatype)))
write_csv(signature_counts, here(data_dir, sprintf("MOFA_signature_counts_%s.csv", opt$datatype)))

gene_weights <- map(gene_weights, ~.x |>
                            mutate(ctype = factor(ctype, levels = cluster_levels)))


map(gene_weights, ~.x |> group_by(ctype) |> slice_max(value))

#### Factor 4 heatmap ####

summary(gene_weights$Factor4$value)

if(opt$datatype == "sn_broad"){
    my_views <- c("Oligo", "Micro","vWMpv")
} else if(opt$datatype == "sn_fine"){
    my_views <- c("Oligo.3", "Oligo.4", "Oligo.5", "Excit.L2_5.RELN", "vWMd", "vWMpv")
}

## Historical broad-model outputs can carry older spatial-domain labels.
## Signatures above preserve the model labels; fail clearly before plotting
## rather than silently dropping an unavailable selected view.
missing_views <- setdiff(my_views, names(signature_sets$Factor4))
if (length(missing_views)) {
    stop("Selected views absent from saved model: ", paste(missing_views, collapse = ", "),
         ". Signature exports were saved; align model/view labels before plotting or GO.")
}

## Established anchor genes from the Visium carrier DGE analysis - the vL5a
## postsynaptic/glutamatergic program (CAMK2A, CPLX2, NPTX2, NPTXR) and the
## myelin-loss program (CD9, PLP1). Guaranteed a row in the heatmaps below
## even when they fall outside the top 5 by raw |weight| in a given view -
## their value here comes from replicating across independent analyses, not
## from their MOFA weight rank alone.
anchor_genes <- c("CAMK2A", "CPLX2", "NPTX2", "NPTXR", "CD9", "PLP1")

top_gene_weights <- gene_weights$Factor4 |>
    mutate(abs_value = abs(value),
           weight_pos = value > 0,
           datatype = ifelse(grepl("^v", ctype), "Visium", "snRNA-seq")) |>
    filter(ctype %in% my_views) |>
    group_by(ctype, weight_pos) |>
    arrange(-abs_value) |>
    mutate(weight_rank = row_number()) |>
    ungroup() |>
    filter(weight_rank <= 5 | gene_name %in% anchor_genes) |>
    mutate(gene_source = case_when(
        weight_rank <= 5 & gene_name %in% anchor_genes ~ "Top 5 & anchor",
        weight_rank <= 5 ~ "Top 5 weight",
        TRUE ~ "Anchor gene"
    ))

top_gene_weights |> count(ctype, datatype)
top_gene_weights |> count(gene_source)

# duplicated genes?
top_gene_weights |> ungroup() |> count(gene_name) |> arrange(-n)

view_table <- top_gene_weights |> 
    ungroup() |> 
    group_by(gene_name) |> 
    summarise(n = n(),
              weight_pos = Reduce('|', weight_pos),
              view = paste0(ctype, collapse = ", ")
              ) |>
    mutate(is_anchor = gene_name %in% anchor_genes)

view_table |> filter(n > 1)
# gene_name     n weight_pos view            
# <chr>     <int> <lgl>      <chr>           
# 1 CNTN5         2 FALSE      Oligo.3, Oligo.5
# 2 GPC6          2 FALSE      Oligo.3, Oligo.4

## prep heatmap 
top_gw_value_matrix <- gene_weights$Factor4 |>
    filter(feature %in% top_gene_weights$feature) |>
    select(gene_name, ctype, value) |>
    pivot_wider(names_from = ctype, values_from = value) |>
    column_to_rownames("gene_name") |>
    as.matrix()

col_order <- cluster_levels[cluster_levels %in% colnames(top_gw_value_matrix)]

# row_order <- order(top_gw_value_matrix[,"Oligo"])

row_order <- top_gene_weights |>
    group_by(gene_name) |> 
    summarise(max_value = max(value)) |>
    arrange(-max_value) |>
    pull(gene_name)

dim(top_gw_value_matrix)
top_gw_value_matrix[1:5, 1:5]


pdf_width_all <- (nrow(top_gw_value_matrix)/8) + 4
pdf_width_select <- (length(my_views)/8) + 4

pdf_height <- length(row_order)/5

## annotations
view_levels <- c("Multi", my_views)

view_table_anno <- view_table |>
    mutate(datatype = ifelse(grepl("^v", view), "Visium", "snRNA-seq"),  ## careful for overlapping datatypes
           view = factor(ifelse(n > 1, "Multi", view), levels = view_levels),
           ) |>
    select(gene_name, positive_weight = weight_pos, datatype, view, is_anchor) |>
    column_to_rownames("gene_name") |>
    arrange(-positive_weight, view)

# view_table_anno <- view_table_anno[rownames(top_gw_value_matrix),,drop= FALSE]

view_colors <- c(sn_type_colors, SpD_colors)[my_views]
view_colors <- c(view_colors, Multi = "grey30")

view_table_anno_row<- rowAnnotation(
    df = view_table_anno,
    col = list(view = view_colors,
               positive_weight = c(`TRUE` = "grey80", `FALSE` = "grey20"),
               datatype = c('Visium' = "#F87575", 'snRNA-seq' = "#D4DF9E"),
               is_anchor = c(`TRUE` = "#D4145A", `FALSE` = "grey95"))
)


# top_gw_value_matrix <- top_gw_value_matrix[row_order,col_order]
top_gw_value_matrix <- top_gw_value_matrix[rownames(view_table_anno),col_order]

## bold + color anchor gene names directly on the row labels, in addition to
## the is_anchor annotation bar
anchor_row_gp <- gpar(
    fontface = ifelse(rownames(top_gw_value_matrix) %in% anchor_genes, "bold", "plain"),
    col = ifelse(rownames(top_gw_value_matrix) %in% anchor_genes, "#D4145A", "black")
)

## weights across all clusters
pdf(here(plot_dir, sprintf("MOFA_gene_weight_heatmap_%s_all.pdf", opt$datatype)), width = pdf_width_all, height = pdf_height)
Heatmap(top_gw_value_matrix,
        name = "feature\nweights",
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        row_names_gp = anchor_row_gp,
        right_annotation = view_table_anno_row)
dev.off()

## select clusters
pdf(here(plot_dir, sprintf("MOFA_gene_weight_heatmap_%s_select.pdf", opt$datatype)), width = pdf_width_select, height = pdf_height)
Heatmap(top_gw_value_matrix[,my_views],
        name = "feature\nweights",
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        row_names_gp = anchor_row_gp,
        right_annotation = view_table_anno_row)
dev.off()

pdf(here(plot_dir, sprintf("MOFA_gene_weight_heatmap_%s_select_cluster.pdf", opt$datatype)), width = pdf_width_select, height = pdf_height)
Heatmap(top_gw_value_matrix[,my_views],
        name = "feature\nweights",
        cluster_rows = FALSE,
        cluster_columns = TRUE,
        row_names_gp = anchor_row_gp,
        right_annotation = view_table_anno_row)
dev.off()

#### DEG data ####

spd_dge_data <- readRDS(here("processed-data", "13_compile_DGE", "01_compile_DGE", "Visium",
                         sprintf("DGE_results_carrier_%s.Rds", "Visium"))) 

sn_dge_data <- readRDS(here("processed-data", "13_compile_DGE", "01_compile_DGE", opt$datatype,
                         sprintf("DGE_results_carrier_%s.Rds", opt$datatype))) 


dge_data <- bind_rows(spd_dge_data, sn_dge_data)

dge_data |> filter(gene_name %in% rownames(view_table_anno))

## needed below for common_genes, and again for the "select clusters" heatmap
MOFA_deg_data <- dge_data |> 
    filter(cluster %in% my_views, 
           gene_name %in% rownames(view_table_anno))

source(here("code", "13_compile_DGE", "logFC_heatmap.R"))

common_genes <- rownames(view_table_anno)[rownames(view_table_anno) %in% MOFA_deg_data$gene_name]

view_table_anno_row2 <- rowAnnotation(
    df = view_table_anno[common_genes,],
    col = list(view = view_colors,
               positive_weight = c(`TRUE` = "grey80", `FALSE` = "grey20"),
               datatype = c('Visium' = "#F87575", 'snRNA-seq' = "#D4DF9E"),
               is_anchor = c(`TRUE` = "#D4145A", `FALSE` = "grey95"))
)

## all clusters
logFC_Heatmap(dge_data, 
              # gene_list = row_order,
              gene_list = rownames(view_table_anno),
              title = "Factor4", 
              h = pdf_height, 
              w = pdf_width_all, 
              cluster_col = FALSE,
              datatype = "MOFA",
              flip = TRUE,
              save = TRUE,
              order_genes = FALSE,
              row_anno = view_table_anno_row2
              )

## select clusters

logFC_Heatmap(dge_data |> filter(cluster %in% my_views), 
              # gene_list = row_order,
              gene_list = rownames(view_table_anno),
              title = "Factor4_select", 
              h = pdf_height, 
              w = pdf_width_select, 
              cluster_col = FALSE,
              datatype = "MOFA",
              flip = TRUE,
              save = TRUE,
              order_genes = FALSE,
              row_anno = view_table_anno_row2)

#### gene weights vs logFC ####
head(gene_weights$Factor4)

Factor4_weights <- gene_weights$Factor4 |>
    rename(gene_id = feature, cluster = ctype, Factor4 = value)


dge_data <- dge_data |>
    left_join(Factor4_weights)

dge_data |> select(cluster, gene_name, vlmf_logFC, Factor4)


scatter_logFC_v_Factor4 <- dge_data |>
    filter(cluster %in% my_views) |>
    ggplot(aes(x = vlmf_logFC, y = Factor4, color = vlmf_adj.P.Val < 0.05)) +
    geom_point(size = 0.5, alpha = 0.5) +
    facet_wrap(~cluster) +
    theme_bw()

ggsave(scatter_logFC_v_Factor4, filename = here(plot_dir, "scatter_logFC_v_Factor4.png"))

#### GO on z-score signatures ####
library("org.Hs.eg.db")
library("clusterProfiler")

weight_density <- gene_weights$Factor4 |>
    filter(ctype %in% my_views) |>
    ggplot(aes(x = value, color = ctype)) +
    geom_density()
ggsave(weight_density, filename = here(plot_dir, "weight_density.png"))

signature_count_plot <- signature_counts |>
    filter(Factor == "Factor4", ctype %in% my_views) |>
    pivot_longer(c(positive, negative), names_to = "direction", values_to = "n_genes") |>
    ggplot(aes(x = ctype, y = n_genes, fill = direction)) +
    geom_col(position = "dodge") +
    theme_bw() +
    labs(x = "View", y = "Signature genes",
         title = paste0("Factor4: |weight z-score| > ", opt$z_cutoff)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(signature_count_plot,
       filename = here(plot_dir, sprintf("MOFA_signature_counts_%s.pdf", opt$datatype)),
       width = 8, height = 5)

## Each view needs its own background because preprocessing retains different
## genes per view. ENSEMBL keys avoid one-to-many Entrez joins changing selection.
## BH correction is within each direction/view/ontology, not across all tests.
ont_list <- set_names(c("CC", "BP", "MF"))
go_result <- map(set_names(my_views), function(this_view) {
    gene_list <- signature_sets$Factor4[[this_view]]
    universe <- signature_universes$Factor4[[this_view]]
    stopifnot(!is.null(gene_list), !is.null(universe))
    gene_list <- gene_list[lengths(gene_list) > 0L]
    map(ont_list, function(ontology) {
        if (!length(gene_list)) return(NULL)
        result <- compareCluster(
            gene_list, fun = "enrichGO", OrgDb = org.Hs.eg.db,
            keyType = "ENSEMBL", universe = universe, ont = ontology,
            pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE
        )
        if (is.null(result) || nrow(result@compareClusterResult) == 0L) return(NULL)
        result
    })
})

## New names distinguish these view-specific z-score results from legacy top-50 GO.
saveRDS(go_result, here(data_dir, sprintf("MOFA_GO_zscore_result_%s.rds", opt$datatype)))
compare_clus <- imap_dfr(go_result, function(view_results, this_view) {
    imap_dfr(view_results, function(result, ontology) {
        if (is.null(result)) return(tibble())
        as_tibble(result@compareClusterResult) |>
            mutate(Factor = "Factor4", ctype = this_view, ONTOLOGY = ontology,
                   z_cutoff = opt$z_cutoff)
    })
})
if (nrow(compare_clus) == 0L) {
    compare_clus <- tibble(Cluster = character(), ID = character(), Description = character(),
                          p.adjust = double(), Factor = character(), ctype = character(),
                          ONTOLOGY = character(), z_cutoff = double())
}
write_csv(compare_clus, here(data_dir, sprintf("MOFA_GO_zscore_table_%s.csv", opt$datatype)))

pdf(here(plot_dir, sprintf("MOFA_GO_zscore_dotplot_%s.pdf", opt$datatype)), width = 8, height = 8)
if (nrow(compare_clus) == 0L) {
    grid.newpage()
    grid.text("No GO terms passed the enrichment cutoffs.")
} else {
    iwalk(go_result, function(view_results, this_view) {
        iwalk(view_results, function(result, ontology) {
            if (!is.null(result)) {
                print(dotplot(result, showCategory = 5, label_format = 60) +
                      ggtitle(paste("Factor4 GO:", this_view, ontology,
                                    paste0("(|z| > ", opt$z_cutoff, ")"))))
            }
        })
    })
}
dev.off()


#### MOFA vs DE overlap enrichment (reviewer response 2.18) ####
## Goal: quantify how much of Factor4's signal overlaps with vs. is
## independent of standard DE, to support the "added value of MOFA" response.
##
## Problem: MOFA weights are continuous with no natural significance cutoff,
## so any single top-N "MOFA gene set" is arbitrary so use  A cutoff-free test: 
## does DE significance associate with |weight| as a continuous variable? 

## note: views with zero (or all) DE-significant genes have only one level
## of DE_sig, for which a two-sample Wilcoxon test is undefined -- rather
## than pre-filtering those views out, return NA 

wilcox_by_cluster <- dge_data |>
    filter(cluster %in% my_views) |>
    mutate(DE_sig = vlmf_adj.P.Val < 0.05,
           abs_weight = abs(Factor4)) |>
    filter(!is.na(abs_weight), !is.na(DE_sig)) |>
    group_by(cluster) |>
    summarise(
        n_sig = sum(DE_sig),
        n_nonsig = sum(!DE_sig),
        median_weight_sig = median(abs_weight[DE_sig]),
        median_weight_nonsig = median(abs_weight[!DE_sig]),
        wilcox_p = ifelse (n_sig == 0 || n_nonsig == 0, NA, wilcox.test(abs_weight ~ DE_sig)$p.value),
        .groups = "drop"
    ) |>
    mutate(p.adj = p.adjust(wilcox_p, method = "BH"))

wilcox_by_cluster

write_csv(wilcox_by_cluster, here(data_dir, sprintf("MOFA_DE_wilcox_%s.csv", opt$datatype)))

## plot: |weight| by DE significance, restricted to views where the test
## was both defined AND reasonably powered - a defined test on n_sig = 1
## (e.g. vWMd) is a single data point, not a distribution, and isn't any
## more interpretable than the undefined (n_sig = 0) cases
valid_views <- wilcox_by_cluster |> filter(!is.na(wilcox_p), n_sig >= 10) |> pull(cluster)

weight_by_DEsig_plot <- dge_data |>
    filter(cluster %in% valid_views) |>
    mutate(DE_sig = ifelse(vlmf_adj.P.Val < 0.05, "DE-signif", "not signif"),
           abs_weight = abs(Factor4)) |>
    filter(!is.na(abs_weight), !is.na(DE_sig)) |>
    ggplot(aes(x = DE_sig, y = abs_weight, fill = DE_sig)) +
    geom_violin(trim = FALSE, alpha = 0.5) +
    geom_boxplot(width = 0.15, outlier.size = 0.3, alpha = 0.8) +
    ggpubr::stat_compare_means(method = "wilcox.test", label = "p.format", label.y.npc = "top") +
    facet_wrap(~cluster, nrow = 1) +
    scale_fill_manual(values = c("DE-signif" = "skyblue", "not signif" = "grey60")) +
    theme_bw() +
    labs(x = NULL, y = "|Factor4 weight|",
         title = "MOFA Factor4 weight magnitude by DE significance:") +
    theme(legend.position = "none")

ggsave(weight_by_DEsig_plot,
       filename = here(plot_dir, sprintf("MOFA_Factor4_weight_by_DEsig_%s.png", opt$datatype)),
       width = 2 * length(valid_views), height = 5)

# slurmjobs::job_single('02_MOFA_gw_heatmaps', create_shell = TRUE, memory = '10G', command = "Rscript 02_MOFA_gw_heatmaps.R --datatype sn_fine")

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()


