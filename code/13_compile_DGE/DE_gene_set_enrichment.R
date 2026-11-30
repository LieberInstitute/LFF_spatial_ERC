#' Test gene-set enrichment among upregulated and downregulated DEGs
#'
#' For each observed group in a differential-expression results table, test each
#' supplied gene set separately against upregulated and downregulated DEGs using
#' a one-sided Fisher exact test (`alternative = "greater"`).
#'
#' @param gene_list Named list of gene-identifier vectors. List names become the
#'   output `ID`. Identifiers must use the same species and identifier convention
#'   as `de_results[[gene_col]]`. Within each set, missing values and duplicates
#'   are removed, then identifiers absent from the group's background are dropped.
#' @param de_results Data frame containing the full tested gene background and DE
#'   statistics, not just significant genes. Supply one row per gene per group,
#'   with nonmissing gene identifiers and finite log-fold changes and FDR values.
#'   These input requirements are the caller's responsibility; the helper does
#'   not validate or deduplicate rows in this table.
#' @param fdr_cut Numeric DEG threshold (default 0.05). A gene must have an FDR
#'   strictly less than this value to count as a DEG.
#' @param test_col Name of the grouping column (default "cluster"). Accepts
#'   character or factor columns. Observed nonmissing groups are processed in
#'   order of first appearance; unused factor levels are ignored.
#' @param logFC_col Name of the signed effect-size column (default "vlmf_logFC").
#'   Positive values define upregulation and negative values downregulation.
#'   Interpret these signs using the original DE contrast definition.
#' @param FDR_col Name of the adjusted DE p-value column
#'   (default "vlmf_adj.P.Val"). This is used to select DEGs, not to adjust the
#'   enrichment p-values returned by this function.
#' @param gene_col Name of the gene-identifier column (default "gene_name").
#'   Set to "gene_id", for example, when the sets contain Ensembl identifiers.
#'
#' @details
#' Background and identifiers:
#' All supplied rows within a group form that group's background. Do not filter
#' the table to DEGs before calling this function. Identifier matching is exact;
#' no alias resolution, Ensembl-version stripping, or ortholog mapping is done.
#' Perform those steps beforehand. If sets require different eligible backgrounds
#' (for example, mouse-derived sets restricted to mapped human orthologs), call
#' the helper separately with each appropriate subset of `de_results`.
#'
#' Test definition:
#' The 2 x 2 table crosses set membership (outside/inside) with directional DEG
#' status (not DEG/DEG). Upregulated DEGs have FDR < fdr_cut and logFC > 0;
#' downregulated DEGs have FDR < fdr_cut and logFC < 0. Zero-effect genes and
#' significant genes in the opposite direction remain in the background but
#' are not DEGs for that directional test. OR > 1 indicates enrichment. The OR
#' is Fisher's conditional maximum-likelihood estimate, which can be zero or
#' infinite for sparse tables. The test targets enrichment, not depletion.
#'
#' Multiple testing and small sets:
#' Returned enrichment p-values are unadjusted. Combine all tests belonging to
#' the intended testing family before applying, for example, BH correction.
#' Each group emits a warning naming any sets with fewer than 25 matched genes;
#' these sets are still tested. This threshold is a warning, not a size filter.
#'
#' Dependencies:
#' Attach tidyverse (or dplyr, purrr, and rlang) before sourcing and calling this
#' helper. Fisher's test is provided by stats.
#'
#' @return A combined data frame with one row per group, gene set, and direction
#'   (two rows per set per group). Columns are:
#'   * `OR`: Fisher's estimated odds ratio.
#'   * `Pval`: unadjusted one-sided enrichment p-value.
#'   * `NumSig`: number of directional DEGs in the gene set.
#'   * `SetSize`: number of unique set identifiers present in the background.
#'   * `test`: group label followed by "_up" or "_down".
#'   * `fdr_cut`: DEG-selection threshold used for this call.
#'   * `DEG_n`: total directional DEG count in the group's background.
#'   * `ID`: gene-set name from `gene_list`.
#'   * `common_genes`: comma-separated overlapping identifiers, in input-table
#'     order. These use `gene_col` and are not necessarily gene symbols.
#'   No enrichment FDR or odds-ratio confidence interval is returned.
#'
#' @examples
#' # Existing project data: gene-symbol sets and default DE column names.
#' library(tidyverse)
#' source(here::here("code", "13_compile_DGE", "DE_gene_set_enrichment.R"))
#'
#' enrichment <- DE_gene_set_enrichment(
#'     gene_list = mathys_ct_DEGs,
#'     de_results = DE_data
#' ) |>
#'     mutate(FDR = p.adjust(Pval, method = "BH"))
#'
#' # Oligo.3-style input: pre-mapped Ensembl sets and a single contrast.
#' # erc must contain ALL tested genes eligible for these sets.
#' enrichment <- DE_gene_set_enrichment(
#'     gene_list = human_gene_sets,
#'     de_results = erc |>
#'         mutate(contrast = "E4"),
#'     test_col = "contrast",
#'     logFC_col = "logFC",
#'     FDR_col = "fdr",
#'     gene_col = "gene_id"
#' )
#' # If calling separately for different backgrounds, combine the results first,
#' # then apply BH across the full intended family of enrichment tests.
#'
#' @references Adapted from the LIBD dlpfc_asd enrichment analysis:
#'   https://github.com/LieberInstitute/dlpfc_asd/blob/770647ed0b6c1e1dcca142af7bb2c7700581ee4a/code/06_differential_expression/13b_odds_ratio.R#L16-L74
DE_gene_set_enrichment <- function(gene_list,
                                   de_results,
                                   fdr_cut = 0.05,
                                   test_col = "cluster",
                                   logFC_col = "vlmf_logFC",
                                   FDR_col = "vlmf_adj.P.Val",
                                   gene_col = "gene_name") {


    ## Use observed groups for both factor and character columns.
    test_levels <- unique(as.character(de_results[[test_col]]))
    test_levels <- test_levels[!is.na(test_levels)]

    map_dfr(test_levels, function(test_lev){

        de_results_filter <- de_results |> filter(!!sym(test_col) == test_lev)

        ## Keep only the genes present- clean and match gene IDs
        geneList_present <- lapply(gene_list, function(x) {
            x <- unique(x[!is.na(x)])
            x[x %in% de_results_filter[[gene_col]]]
        })

        ## warn about low power for small geneLists
        geneList_length <- sapply(geneList_present, length)
        min_genes <- 25
        if (any(geneList_length < min_genes)) {
            warning(test_lev,
                " - Gene list with n < ",
                min_genes,
                " may have low power: ",
                paste(names(geneList_length)[geneList_length < min_genes], collapse = ", ")
            )
        }

        map_dfr(c(FALSE, TRUE), function(reverse){
            ## Select direction: reverse = TRUE for downregulated
            if (reverse) {
                sig_genes <- de_results_filter[[FDR_col]] < fdr_cut & de_results_filter[[logFC_col]] < 0 #downregulated
            } else {
                sig_genes <- de_results_filter[[FDR_col]] < fdr_cut & de_results_filter[[logFC_col]] > 0 #upregulated
            }

            ## Fisher’s test for each gene set
            tabList <- lapply(geneList_present, function(g) {
                table(Set = factor(de_results_filter[[gene_col]] %in% g, c(FALSE, TRUE)),
                      Sig = factor(sig_genes, c(FALSE, TRUE)))
            })

            enrichList <- lapply(tabList, fisher.test, alternative = "greater")

            sig_gene_names <- de_results_filter[[gene_col]][sig_genes]

            common_genes <- map_chr(geneList_present, ~paste(sig_gene_names[sig_gene_names %in% .x], collapse = ", "))

            enrichTab <- data.frame(
                OR = vapply(enrichList, `[[`, numeric(1), "estimate"),
                Pval = vapply(enrichList, `[[`, numeric(1), "p.value"),
                NumSig = vapply(tabList, function(x) x[2, 2], integer(1)),
                SetSize = vapply(geneList_present, length, integer(1)),
                test = paste0(test_lev, "_", DEG_regulation = ifelse(reverse, "down", "up")),
                fdr_cut = fdr_cut,
                DEG_n = sum(sig_genes),
                ID = names(geneList_present),
                common_genes = common_genes,
                stringsAsFactors = FALSE
            )
            rownames(enrichTab) <- NULL
            return(enrichTab)
        })

    })

}
