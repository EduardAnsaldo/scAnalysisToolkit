## ClusterProfiler MSigDB Pathway Enrichment Functions
## Functions for pathway enrichment analysis using MSigDB collections with clusterProfiler

#' Pathway Overrepresentation Analysis using MSigDB
#'
#' Performs pathway overrepresentation analysis using clusterProfiler's enricher
#' function with MSigDB pathway collections. Tests which pathways are statistically
#' enriched in a gene list compared to a background.
#'
#' @param significant_genes Character vector; gene symbols to test for enrichment
#' @param all_genes Character vector; background/universe gene symbols
#' @param local_path Character; path to save results and plots
#' @param minGSSize Integer; minimum gene set size. Default 4
#' @param maxGSSize Integer; maximum gene set size. Default 400
#' @param filename Character; prefix for output files. Default ''
#' @param group Character; group identifier for plot titles. Default ''
#' @param nterms_to_plot Integer; number of terms to show in the bar plot. Default 12
#' @param font_size Numeric; font size for plots. Default 10
#' @param label_length Integer; max character length for y-axis pathway labels.
#'   Used as the truncation width (default) or, when \code{wrap_labels = TRUE},
#'   the wrapping width. Default 60.
#' @param wrap_labels Logical; controls long y-axis pathway labels. In both
#'   modes underscores in the pathway names are shown as spaces
#'   (e.g. \code{"REACTOME_IFN_SIGNALING"} -> \code{"REACTOME IFN SIGNALING"}).
#'   When \code{FALSE} (default) labels are then truncated to \code{label_length};
#'   when \code{TRUE} they are wrapped onto multiple lines at \code{label_length}.
#'   Default \code{FALSE}.
#' @param collapse_redundancy Logical; whether to additionally collapse the enriched terms
#'   into non-redundant gene-overlap clusters with [collapse_pathway_redundancy()] and write
#'   the cluster bar plot, the term-overlap network and both cluster tables into
#'   \code{local_path}. The MSigDB collections used here are mixed
#'   (\code{HALLMARK_}/\code{REACTOME_}/\code{WP_}/\code{BIOCARTA_}/\code{GOBP_}), so
#'   \code{clusterProfiler::simplify()} does not apply and similarity is computed on the
#'   enriched genes instead. The plots are written to \code{local_path} and returned via the
#'   \code{pathway_redundancy_plots} attribute -- nothing is printed, so the caller decides where
#'   each figure goes. Default \code{FALSE}
#' @param topics Character vector or named list; when \code{collapse_redundancy = TRUE}, an
#'   extra pair of plots (terms and driving genes) is written per topic. Each element of a
#'   character vector is its own topic, and may be either a [pathway_topics()] name such as
#'   \code{'lipid'} or an arbitrary case-insensitive regex such as \code{'^(fatty|lanosterol)'}.
#'   Use the named list form to OR several regexes into one topic and name its output files,
#'   e.g. \code{list(cytokines = c('interleukin', 'chemokine'))}. A topic matching no enriched
#'   term writes no file. Default NULL
#' @param redundancy_padj Numeric; adjusted p-value cutoff for including a term in the
#'   collapse. Default 0.05
#' @param redundancy_min_sim Numeric; Jaccard similarity required to link two terms.
#'   Default 0.25
#' @param redundancy_resolution Numeric; Louvain granularity; above 1 splits large clusters.
#'   Default 1
#' @param redundancy_seed Integer; seed for the stochastic Louvain step. Default 1
#' @param redundancy_label_by Character; how to name each redundancy cluster. See
#'   \code{label_by} in [collapse_pathway_redundancy()] for the strategies. Default
#'   \code{'richfactor'}
#' @param redundancy_n_clusters Integer; clusters shown in the redundancy bar plot.
#'   Default 15
#' @param redundancy_max_clusters Integer; clusters coloured in the redundancy network;
#'   the rest are drawn grey. Default 12
#' @param species `"mouse"` or `"human"`; selects the annotation database (`org.Mm.eg.db` /
#'   `org.Hs.eg.db`) and MSigDB collections. Default `getOption("scAnalysisToolkit.species", "mouse")`
#' @param ... Additional arguments (unused)
#'
#' @return ggplot object; bar plot of enriched pathways (or no-data plot if insufficient
#'   genes/results). The clusterProfiler \code{enrichResult} behind the plot is attached as an
#'   \code{enrichment_results} attribute, so the statistics can be recovered without re-reading the
#'   CSV: \code{attr(p, 'enrichment_results')}, or \code{as_tibble()} of it for the table that was
#'   written. The attribute is \code{NULL} when no enrichment was run or none was found. It is an
#'   attribute rather than a list element because callers rely on the return value being a bare
#'   ggplot (\code{print}, \code{wrap_plots}, \code{p$data}). When
#'   \code{collapse_redundancy = TRUE} two more attributes are attached the same way:
#'   \code{pathway_clusters}, the \code{pathway_clusters} object, and
#'   \code{pathway_redundancy_plots}, a list of \code{clusters} (bar plot), \code{network} and
#'   \code{topics} (named by topic, each with \code{terms} and \code{genes}).
#'
#' @export
pathway_overrepresentation_analysis <- function (significant_genes, all_genes, local_path, minGSSize = 4, maxGSSize = 400, filename = '', group = '', nterms_to_plot = 12, font_size = 10, label_length = 60, wrap_labels = FALSE, collapse_redundancy = FALSE, topics = NULL, redundancy_padj = 0.05, redundancy_min_sim = 0.25, redundancy_resolution = 1, redundancy_seed = 1, redundancy_label_by = 'collection', redundancy_n_clusters = 15, redundancy_max_clusters = 12,  species = getOption("scAnalysisToolkit.species", "mouse"), ...)  {
     info <- species_info(species)
     rlang::check_installed(c("clusterProfiler", "enrichplot", "msigdbr", info$orgdb), reason = "to use `pathway_overrepresentation_analysis()`")

     set_enrichment_color_scale()

     # Set here so the early returns below can attach them unconditionally
     enrichment_results <- NULL
     redundancy <- NULL

     if (length(significant_genes) <= 4) {
          p1 <- create_no_data_plot()
          return(structure(p1, enrichment_results = enrichment_results,
                           pathway_clusters = redundancy$clusters,
                           pathway_redundancy_plots = redundancy$plots))
     }

     # Convert gene symbols to Entrez IDs
     significant_genes_ids <- clusterProfiler::bitr(significant_genes, fromType="SYMBOL", toType=c("ENTREZID"), OrgDb= info$orgdb)
     failed_ids <- setdiff(significant_genes, significant_genes_ids$SYMBOL)
          if (length(failed_ids) > 0) {
               message("Warning: The following gene symbols could not be mapped to Entrez IDs and will be excluded from enrichment analysis:")
               message(paste(failed_ids, collapse = ", "))
          }
     all_genes_ids <- clusterProfiler::bitr(all_genes, fromType="SYMBOL", toType=c("ENTREZID"), OrgDb= info$orgdb)

     significant_genes_entrez <- significant_genes_ids$ENTREZID
     all_genes_entrez <- all_genes_ids$ENTREZID

     if (length(significant_genes_entrez) <= 4) {
          p1 <- create_no_data_plot()
          return(structure(p1, enrichment_results = enrichment_results,
                           pathway_clusters = redundancy$clusters,
                           pathway_redundancy_plots = redundancy$plots))
     }

     # Create TERM2GENE database from MSigDB pathway collections
     pathway_collections <- info$msigdb_collections
     msigdbr_pathways <- purrr::map_dfr(
          pathway_collections,
          function(pc) {
               if (length(pc) >= 2 && !is.na(pc[2]) && nzchar(pc[2])) {
                    msigdbr::msigdbr(db_species = info$msigdb_db_species, species = info$msigdb_species, collection = pc[1], subcategory = pc[2])
               } else {
                    msigdbr::msigdbr(db_species = info$msigdb_db_species, species = info$msigdb_species, collection = pc[1])
               }
          }
     ) |> select("gs_name", "ncbi_gene")

     enrichment_results <- clusterProfiler::enricher(gene = significant_genes_entrez,
                    universe = all_genes_entrez,
                    pAdjustMethod = "BH",
                    minGSSize    = minGSSize,
                    maxGSSize    = maxGSSize,
                    qvalueCutoff = 0.25,
                    TERM2GENE = msigdbr_pathways)

     # Convert the geneID column from Entrez IDs back to gene symbols so the
     # genes detected in each pathway are readable in the saved table.
     if (!is.null(enrichment_results)) {
          enrichment_results <- clusterProfiler::setReadable(
               enrichment_results, OrgDb = info$orgdb, keyType = "ENTREZID"
          )
     }

     enrichment_results_table <- as_tibble(enrichment_results)
     
     write.csv(enrichment_results_table, here::here(local_path, paste0(filename,'Pathway_OverRepresentation_analysis_results.csv')))

     # Collapse the redundant terms into gene-overlap clusters. Runs here rather than in the
     # calling wrapper so both directions of a comparison are covered by one hook, and so the
     # output lands in the directory this ORA already owns.
     if (collapse_redundancy && nrow(enrichment_results_table) > 1) {
          redundancy <- run_pathway_redundancy_analysis(
               enrichment_results,
               local_path   = local_path,
               filename     = filename,
               title        = paste0(filename, 'Pathways UP in ', group),
               topics       = topics,
               padj         = redundancy_padj,
               min_sim      = redundancy_min_sim,
               resolution   = redundancy_resolution,
               seed         = redundancy_seed,
               label_by     = redundancy_label_by,
               n_clusters   = redundancy_n_clusters,
               max_clusters = redundancy_max_clusters
          )
     }

     # colnames(enrichment_results_table) |> print()

     # if (nrow(enrichment_results_table) > 1) {
     #      p1 <- enrichplot::dotplot(enrichment_results,
     #           showCategory=nterms_to_plot,
     #           title = paste0(filename,'Pathways UP in ', group),
     #           label_format = 60,
     #           font.size = font_size)
     #      print(p1)
     #      ggsave(plot = p1, filename = paste0(filename, 'Pathway_overrepresentation_analysis_dotplot.pdf'), width = 10, height = 18, path = local_path)
     # } else {
     #      p1 <- create_no_data_plot()
     #      print(p1)
     # }


     if (nrow(enrichment_results_table) > 1) {
          p1 <- enrichment_results_table |>
               mutate(log_q_value = -log10(.data$qvalue)) |>
               slice_max(order_by = .data$log_q_value, n = nterms_to_plot) |>
          ggplot(aes(x = .data$log_q_value, y = fct_reorder(.data$Description, .data$log_q_value , .desc = F), fill = .data$log_q_value)) +
               geom_col(width = 0.7) +
               scale_fill_stepsn(
                    colours = grDevices::hcl.colors(n = 6, 'YlOrRd', rev = TRUE),
                    breaks  = c(2, 4, 6, 10, 20),
                    limits  = c(0, 20)   # set explicit limits so boundary values don't fall outside
                    ) + 
               labs(x = '-log10(p-value)', y = '', title = paste0(filename,'Pathways UP in ', group)) +
               theme_classic() +
               scale_y_discrete(expand = expansion(0), labels = function(x) {
                    x <- gsub("_", " ", x)   # underscores -> spaces, keep original all-caps
                    if (wrap_labels) {
                         stringr::str_wrap(x, width = label_length)  # multi-line
                    } else {
                         stringr::str_trunc(x, label_length)         # truncate (default)
                    }
               }) +
               scale_x_continuous(expand = expansion(0)) +
               theme(axis.text.y = element_text(size = 8), title = element_text(size = 16), plot.title.position = 'plot', legend.position = 'none', axis.text.x = element_text(size = 8))
     #    print(plot2)
     ggsave(plot = p1, filename = paste0(filename, '_Pathway_enrichment_analysis_metascape', '.pdf'), width = 6, height = 6, path = local_path)
     } else {
          p1 <- create_no_data_plot()
     }
     return(structure(p1, enrichment_results = enrichment_results,
                      pathway_clusters = redundancy$clusters,
                      pathway_redundancy_plots = redundancy$plots))
}

#' Pathway Gene Set Enrichment Analysis using MSigDB
#'
#' Performs Gene Set Enrichment Analysis (GSEA) using clusterProfiler's GSEA function
#' with MSigDB pathway collections. Tests whether genes ranked by fold change show
#' enrichment for specific pathways. Creates dot plots and saves results to CSV files.
#'
#' @param results Data frame; differential expression results with columns: genes,
#'   log2FoldChange, padj
#' @param local_path Character; path to save results and plots
#' @param group Character; group identifier for plot titles
#' @param minGSSize Integer; minimum gene set size. Default 5
#' @param maxGSSize Integer; maximum gene set size. Default 500
#' @param pvalueCutoff Numeric; p-value cutoff for significance. Default 0.05
#' @param species `"mouse"` or `"human"`; selects the annotation database (`org.Mm.eg.db` /
#'   `org.Hs.eg.db`) and MSigDB collections. Default `getOption("scAnalysisToolkit.species", "mouse")`
#' @param ... Additional arguments (unused)
#'
#' @return Invisible NULL; creates CSV files and PDF plots
#'
#' @details
#' Uses MSigDB pathway collections: Hallmark (MH), BIOCARTA, REACTOME, WIKIPATHWAYS,
#' GO:BP, and Immunologic signatures (M7). Genes are ranked by log2 fold change.
#'
#' @export
pathway_GSEA_analysis <- function (results, local_path, group, minGSSize = 5, maxGSSize = 500, pvalueCutoff = 0.05, species = getOption("scAnalysisToolkit.species", "mouse"), ...) {
     info <- species_info(species)
     rlang::check_installed(c("clusterProfiler", "enrichplot", "msigdbr", info$orgdb), reason = "to use `pathway_GSEA_analysis()`")

     set_enrichment_color_scale()

     #### GSEA ####

     # Convert gene symbols to Entrez IDs
     gene_ids <- clusterProfiler::bitr(results$genes, fromType="SYMBOL", toType=c("ENTREZID"), OrgDb= info$orgdb)

     # Merge with results to keep fold changes
     results_with_ids <- results |>
          inner_join(gene_ids, by = c("genes" = "SYMBOL")) |>
          arrange(.data$padj, desc(.data$log2FoldChange))

     # Create TERM2GENE database from MSigDB pathway collections
     pathway_collections <- info$msigdb_collections
     msigdbr_pathways <- purrr::map_dfr(
          pathway_collections,
          function(pc) {
               if (length(pc) >= 2 && !is.na(pc[2]) && nzchar(pc[2])) {
                    msigdbr::msigdbr(db_species = info$msigdb_db_species, species = info$msigdb_species, collection = pc[1], subcategory = pc[2])
               } else {
                    msigdbr::msigdbr(db_species = info$msigdb_db_species, species = info$msigdb_species, collection = pc[1])
               }
          }
     ) |> select("gs_name", "ncbi_gene")

     fold_changes <- results_with_ids |> pull("log2FoldChange")
     names(fold_changes) <- results_with_ids |> pull("ENTREZID")

     gsea_results <- clusterProfiler::GSEA(geneList     = fold_changes,
               minGSSize    = minGSSize,
               maxGSSize    = maxGSSize,
               pvalueCutoff = pvalueCutoff,
               verbose      = FALSE,
               eps = 0,
               TERM2GENE = msigdbr_pathways)

     gsea_results_table <- as_tibble(gsea_results)
     write.csv(gsea_results_table, here::here(local_path, paste0('Pathway_GSEA_analysis_results.csv')))

     if (nrow(gsea_results_table) > 1) {
          p3 <- enrichplot::dotplot(gsea_results,
               showCategory=50,
               title = paste0('Pathway GSEA analysis ', group),
               label_format = 60)
          print(p3)
          ggsave(plot = p3, filename = paste0('Pathway_GSEA_dotplot.pdf'), width = 10, height = 18, path = local_path)
           }
}

#' Pathway Functional Analysis on Differential Expression Results using MSigDB
#'
#' Wrapper function that performs comprehensive pathway enrichment analysis on differential
#' expression results using MSigDB pathway collections. Runs overrepresentation analysis (ORA)
#' separately for upregulated and downregulated genes, with optional Gene Set Enrichment
#' Analysis (GSEA). Creates organized output directories with plots and tables.
#'
#' @param results Data frame; differential expression results with columns: genes,
#'   log2FoldChange, padj
#' @param grouping_var Character; identifier for cluster or group being analyzed
#' @param path Character; base output directory path. Default './'
#' @param FC_threshold Numeric; log2 fold change threshold for filtering genes. Default 0.3
#' @param p_value_threshold Numeric; adjusted p-value threshold. Default 0.05
#' @param group1 Character; name of control group. Default ''
#' @param group2 Character; name of treatment group. Default ''
#' @param run_GSEA Logical; whether to run GSEA in addition to ORA. Default FALSE
#' @param top_n_genes Integer or NULL; number of top genes to use for ORA. If NULL, uses all significant genes. Default NULL
#' @param file_suffix Character; appended to the output directory names. Needed when several
#'   comparisons share a \code{path}: the directory names encode only one group plus
#'   \code{grouping_var}, so two contrasts on the same groups (e.g. within different subgroups)
#'   otherwise resolve to the same directory, and \code{create_analysis_directory} deletes the
#'   earlier one. Default ''
#' @param collapse_redundancy Logical; passed to [pathway_overrepresentation_analysis()] to
#'   additionally collapse the enriched terms into non-redundant gene-overlap clusters. When TRUE,
#'   nothing is printed and every plot is returned instead. Default FALSE
#' @param ... Additional arguments passed to pathway_overrepresentation_analysis
#'
#' @return List with eight elements: plot_up and plot_down (ggplots for genes up in \code{group2}
#'   and in \code{group1}), results_up and results_down, the corresponding clusterProfiler
#'   \code{enrichResult} objects (NULL when no enrichment was run or none was found),
#'   redundancy_up and redundancy_down, the \code{pathway_clusters} objects from
#'   [collapse_pathway_redundancy()], and redundancy_plots_up and redundancy_plots_down, each a
#'   list of \code{clusters} (bar plot), \code{network} and \code{topics} (named by topic, each
#'   with \code{terms} and \code{genes}). The four redundancy elements are NULL unless
#'   \code{collapse_redundancy = TRUE}. Use \code{as_tibble()} on a results element for the same
#'   table written to CSV.
#'
#'   With \code{collapse_redundancy = TRUE} nothing is printed -- not the over-representation bar
#'   plots either -- so every figure comes back for the caller to place.
#'
#' @details
#' Uses MSigDB pathway collections: Hallmark (MH), BIOCARTA, REACTOME, WIKIPATHWAYS,
#' GO:BP, and Immunologic signatures (M7). Creates separate analyses for genes
#' upregulated in group2 vs group1 and downregulated genes (upregulated in group1).
#'
#' @export
pathway_functional_analysis <- function (results,  grouping_var, path='./', FC_threshold = 0.3, p_value_threshold = 0.05, group1 = '', group2 = '', run_GSEA = FALSE, top_n_genes = NULL, file_suffix = '', collapse_redundancy = FALSE, ...) {

cluster <- grouping_var

####################################### UP ########################################

      local_path <- create_analysis_directory(here::here(path, paste0('Pathway_functional_analysis_UP_in_', group2, '_', cluster, file_suffix)))

      significant_genes <- results |>
            filter((.data$padj < p_value_threshold) & (.data$log2FoldChange > FC_threshold)) |>
            arrange(.data$padj)

      if (!is.null(top_n_genes)) {
            significant_genes <- significant_genes |> slice_head(n = top_n_genes)
      }

      significant_genes <- significant_genes |> pull("genes")
      all_genes <- results |> arrange(.data$padj) |> pull("genes")

      ######################## ORA ########################

      plot_up <- pathway_overrepresentation_analysis(significant_genes, all_genes, local_path, group = group2, collapse_redundancy = collapse_redundancy, ...)
      # With the redundancy collapse on, nothing is printed: the caller gets every plot back and
      # decides where it goes, rather than having figures land wherever the call happens to sit.
      if (!collapse_redundancy) print(plot_up)

      #################### GSEA ####################
     if (run_GSEA) {
      pathway_GSEA_analysis(results, local_path, group = group2, ...)
     }


######################################## DOWN ########################################

      local_path <- create_analysis_directory(here::here(path, paste0('Pathway_functional_analysis_UP_in_', group1, '_', cluster, file_suffix)))

      significant_genes <- results |>
            filter((.data$padj < p_value_threshold) & (.data$log2FoldChange < -1*FC_threshold)) |>
            arrange(.data$padj)

      if (!is.null(top_n_genes)) {
            significant_genes <- significant_genes |> slice_head(n = top_n_genes)
      }

      significant_genes <- significant_genes |> pull("genes")
      all_genes <- results |> arrange(.data$padj) |> pull("genes")

      ######################## ORA ########################

      plot_down <- pathway_overrepresentation_analysis(significant_genes, all_genes, local_path, group = group1, collapse_redundancy = collapse_redundancy, ...)
      if (!collapse_redundancy) print(plot_down)

      #################### GSEA ####################
      if (run_GSEA) {
      pathway_GSEA_analysis(results, local_path, group1, ...)
      }

      # Read the attribute here, before anything adds a layer to the plots: `p + theme(...)` returns
      # a new object and would drop it.
      return(list(plot_up               = plot_up,
                  plot_down             = plot_down,
                  results_up            = attr(plot_up,   'enrichment_results'),
                  results_down          = attr(plot_down, 'enrichment_results'),
                  redundancy_up         = attr(plot_up,   'pathway_clusters'),
                  redundancy_down       = attr(plot_down, 'pathway_clusters'),
                  redundancy_plots_up   = attr(plot_up,   'pathway_redundancy_plots'),
                  redundancy_plots_down = attr(plot_down, 'pathway_redundancy_plots')))
}

#' Pathway Functional Analysis for Cluster Identification using MSigDB
#'
#' Performs pathway enrichment analysis using MSigDB collections on marker genes from
#' multiple clusters to characterize cluster identities. Extracts top marker genes per
#' cluster, runs pathway overrepresentation analysis using clusterProfiler's compareCluster
#' with enricher, and generates a dot plot visualization comparing enriched pathways
#' across clusters.
#'
#' @param scRNAseq Seurat object with RNA assay containing gene expression data
#' @param results Data frame; marker gene results from FindAllMarkers with columns:
#'   cluster, gene, avg_log2FC, p_val_adj
#' @param path Character; base output directory path. Default './'
#' @param object_annotations Character; string to append to output directory name.
#'   Default ''
#' @param top_gene_number Integer; number of top marker genes per cluster to use
#'   for enrichment analysis. Default 50
#' @param per_cluster Logical; if TRUE, runs pathway_overrepresentation_analysis
#'   independently for each cluster and combines individual plots (similar to
#'   Metascape_functional_analysis_cluster_identification). If FALSE (default),
#'   runs all clusters simultaneously via compareCluster. Default FALSE
#' @param ... Additional arguments passed to pathway_overrepresentation_analysis_multiple_lists
#'   or pathway_overrepresentation_analysis (e.g., minGSSize, maxGSSize, nterms_to_plot)
#'
#' @return ggplot or patchwork object; enriched pathways across clusters
#'
#' @details
#' This function:
#' 1. Extracts the top N marker genes per cluster ranked by log2 fold change
#' 2. Creates gene lists for each cluster
#' 3. Runs pathway overrepresentation analysis comparing all clusters simultaneously
#' 4. Creates an output directory: 'Cluster_identification_functional_analysis_Pathway_annotations'
#' 5. Saves enrichment results to CSV files
#' 6. Returns a dot plot for visualization
#'
#' Uses MSigDB pathway collections: Hallmark (MH), BIOCARTA, REACTOME, WIKIPATHWAYS,
#' GO:BP, and Immunologic signatures (M7). The analysis uses all genes in the RNA
#' assay as the background/universe for statistical testing.
#'
#' @export
pathway_functional_analysis_cluster_identification <- function (scRNAseq, results, path='./', object_annotations = '', top_gene_number = 50, per_cluster = FALSE, ...) {

    set_enrichment_color_scale()
     local_path <- create_analysis_directory(here::here(path, paste0('Cluster_identification_functional_analysis_Pathway_', object_annotations)))

     all_genes <- Features(scRNAseq[['RNA']]) |> unique()

    if (per_cluster) {
        # Run enrichment independently for each cluster
        results <- results |>
            mutate(cluster = if (all(!is.na(suppressWarnings(as.numeric(as.character(unique(.data$cluster))))))) {
                fct_inseq(.data$cluster)
            } else {
                factor(.data$cluster)
            })

        plot_list <- list()
        for (cl in levels(results$cluster)) {
            name <- paste0('Cluster_', cl)
            local_path_cluster <- create_analysis_directory(here::here(local_path, name))

            significant_results_cluster <- results |>
                filter(.data$cluster == !!cl) |>
                arrange(.data$p_val_adj, desc(.data$avg_log2FC)) |>
                slice_head(n = top_gene_number) |>
                pull("gene") |>
                unique()

            plot_list[[cl]] <- pathway_overrepresentation_analysis(
                significant_genes = significant_results_cluster,
                all_genes = all_genes,
                local_path = local_path_cluster,
                filename = name,
                group = cl,
                ...
            )
        }

        # Filter out NULL entries from clusters with too few genes
        plot_list <- purrr::compact(plot_list)

        if (length(plot_list) == 0) {
            plots <- create_no_data_plot()
        } else {
            plots <- wrap_plots(plot_list) +
                plot_annotation(title = 'Cluster identification - Pathway functional analysis') &
                theme(plot.title = element_text(size = 9, hjust = 0.5),
                      axis.text.y = element_text(size = 8),
                      axis.text.x = element_text(size = 8),
                      axis.title.x = element_text(size = 8),
                      axis.title.y = element_text(size = 8))
        }
        print(plots)
        return(plots)
    }

    # Default behavior: run all clusters simultaneously with compareCluster
    gene_lists <- results |>
        group_by(.data$cluster) |>
        arrange(.data$p_val_adj, desc(.data$avg_log2FC), .by_group = TRUE) |>
        slice_head(n = top_gene_number)  |>
        ungroup() |>
        select("cluster", "gene")  |>
        group_by(.data$cluster) |>
        mutate(id = row_number()) |>
        ungroup() |>
        pivot_wider(names_from = "cluster", values_from = "gene")  |>
        select(-any_of("id")) |>
        as.list() |>
        map(~ .x[!is.na(.x)])

    overrepresentation_results <- pathway_overrepresentation_analysis_multiple_lists(gene_lists, all_genes = all_genes, local_path = local_path, grouping_var = 'Clusters', ...)

    return(overrepresentation_results$plot)
}

#' Pathway Overrepresentation Analysis for Multiple Gene Lists using MSigDB
#'
#' Performs pathway overrepresentation analysis on multiple gene lists using
#' clusterProfiler's compareCluster with enricher and MSigDB pathway collections.
#' Compares enriched pathways across multiple groups/clusters simultaneously and
#' generates a comparative dotwot visualization.
#'
#' @param gene_list Named list; each element contains gene symbols for a group/cluster
#' @param all_genes Character vector; background/universe gene symbols
#' @param local_path Character; path to save results and plots
#' @param minGSSize Integer; minimum gene set size. Default 5
#' @param maxGSSize Integer; maximum gene set size. Default 400
#' @param filename Character; prefix for output files. Default ''
#' @param nterms_to_plot Integer; number of terms to show per cluster in dot plot. Default 5
#' @param font_size Numeric; font size for plots. Default 8
#' @param grouping_var Character; label for x-axis grouping variable. Default ''
#' @param wrap_length Integer; width at which to wrap pathway description labels. Default 60
#' @param species `"mouse"` or `"human"`; selects the annotation database (`org.Mm.eg.db` /
#'   `org.Hs.eg.db`) and MSigDB collections. Default `getOption("scAnalysisToolkit.species", "mouse")`
#' @param ... Additional arguments (unused)
#'
#' @return List with two elements: plot (ggplot object) and results (enrichment results)
#'
#' @details
#' Uses MSigDB pathway collections: Hallmark (MH), BIOCARTA, REACTOME, WIKIPATHWAYS,
#' GO:BP, and Immunologic signatures (M7). Creates a dot plot comparing enriched
#' pathways across all provided gene lists.
#'
#' @export
pathway_overrepresentation_analysis_multiple_lists <- function (gene_list, all_genes, local_path, minGSSize = 5, maxGSSize = 400, filename = '', nterms_to_plot = 5, font_size = 8, grouping_var = '', wrap_length = 60, species = getOption("scAnalysisToolkit.species", "mouse"), ...)  {
     info <- species_info(species)
     rlang::check_installed(c("clusterProfiler", "enrichplot", "msigdbr", info$orgdb), reason = "to use `pathway_overrepresentation_analysis_multiple_lists()`")

     set_enrichment_color_scale()

     # Convert gene symbols to Entrez IDs for each gene list
     gene_list_entrez <- lapply(gene_list, function(genes) {
          ids <- clusterProfiler::bitr(genes, fromType="SYMBOL", toType=c("ENTREZID"), OrgDb= info$orgdb)
          failed_ids <- setdiff(genes, ids$SYMBOL)
          if (length(failed_ids) > 0) {
               message("Warning: The following gene symbols could not be mapped to Entrez IDs and will be excluded from enrichment analysis:")
               message(failed_ids)
          }
          return(ids$ENTREZID)
     })

     # Convert background genes to Entrez IDs
     all_genes_ids <- clusterProfiler::bitr(all_genes, fromType="SYMBOL", toType=c("ENTREZID"), OrgDb= info$orgdb)
     all_genes_entrez <- all_genes_ids$ENTREZID

     # Create TERM2GENE database from MSigDB pathway collections
     pathway_collections <- info$msigdb_collections
     msigdbr_pathways <- purrr::map_dfr(
          pathway_collections,
          function(pc) {
               if (length(pc) >= 2 && !is.na(pc[2]) && nzchar(pc[2])) {
                    msigdbr::msigdbr(db_species = info$msigdb_db_species, species = info$msigdb_species, collection = pc[1], subcategory = pc[2])
               } else {
                    msigdbr::msigdbr(db_species = info$msigdb_db_species, species = info$msigdb_species, collection = pc[1])
               }
          }
     ) |> select("gs_name", "ncbi_gene")

     enrichment_results <- clusterProfiler::compareCluster(
          geneCluster = gene_list_entrez,
          fun = "enricher",
          universe = all_genes_entrez,
          pAdjustMethod = "BH",
          minGSSize    = minGSSize,
          maxGSSize    = maxGSSize,
          qvalueCutoff = 0.2,
          pvalueCutoff = 0.05,
          TERM2GENE = msigdbr_pathways
     )

     if (is.null(enrichment_results) || nrow(as.data.frame(enrichment_results)) == 0) {
          message("No significant enrichment results found.")
          p1 <- create_no_data_plot()
          print(p1)
          return(list(plot = p1, results = NULL))
     }

     # Convert the geneID column from Entrez IDs back to gene symbols so the
     # genes detected in each pathway are readable in the saved table.
     enrichment_results <- clusterProfiler::setReadable(
          enrichment_results, OrgDb = info$orgdb, keyType = "ENTREZID"
     )

     enrichment_results <- enrichment_results |>
          mutate(Cluster = if (all(!is.na(suppressWarnings(as.numeric(levels(factor(.data$Cluster))))))) {
               fct_inseq(.data$Cluster)
          } else {
               factor(.data$Cluster)
          })

     enrichment_results_table <- as_tibble(enrichment_results)
     write.csv(enrichment_results_table, here::here(local_path, paste0(filename,'Pathway_OverRepresentation_analysis_gene_lists_results.csv')))

     if (nrow(enrichment_results_table) > 1) {
          p1 <- enrichplot::dotplot(enrichment_results,
               showCategory=nterms_to_plot,
               title = paste0(filename,'Pathway Overrepresentation analysis'),
               label_format = wrap_length,
               font.size = font_size) +
               labs(x = grouping_var) +
               theme(axis.text.x = element_text(angle = 45, hjust = 1))
          ggsave(plot = p1, filename = paste0(filename, 'Pathway_overrepresentation_analysis_dotplot.pdf'), width = 10, height = 18, path = local_path)
     } else {
          p1 <- create_no_data_plot()
          print(p1)
     }
     return(list(plot = p1, results = enrichment_results))
}
