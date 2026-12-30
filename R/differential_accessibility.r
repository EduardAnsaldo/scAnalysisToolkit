## Differential Accessibility Analysis Functions
## Functions for ATAC-seq analysis

#' Find Top Differentially Accessible Peaks Per Cluster
#'
#' Identifies differentially accessible chromatin regions for each cluster using
#' Seurat's FindAllMarkers on ATAC-seq data. Maps peaks to nearest genes and
#' optionally performs pathway enrichment analysis. Saves ranked peak lists
#' (top 10, 50, 100) to TSV files.
#'
#' @param seurat Seurat object with ATAC assay and cluster assignments
#' @param n_genes_to_plot Integer; number of top peaks per cluster for visualization.
#'   Default 3
#' @param grouping_var Character; metadata column name for cluster identity.
#'   Default 'seurat_clusters_atac'
#' @param object_annotations Character; string to append to output file names. Default ''
#' @param tables_path Character; path to save output tables. Default 'results/tables/'
#' @param figures_path Character; path to save figures. Default 'results/figures/'
#' @param results_path Character; path for pathway enrichment results. Default 'results/'
#' @param run_pathway_enrichment Logical; run ClusterProfiler (MSigDB) enrichment on the markers.
#'   Default FALSE
#' @param peak_to_gene Data frame; optional peak-to-gene mapping from correlation
#'   analysis (e.g., LinkPeaks). Must contain columns 'PeakRanges' (genomic coordinates)
#'   and 'Gene' (gene symbol). If multiple genes map to the same peak, the one with
#'   highest absolute 'rObs' is used. Peaks mapped via peak_to_gene are flagged as
#'   having a correlated gene; unmapped peaks are excluded from pathway enrichment.
#'   Default NULL (uses Signac::ClosestFeature for all peaks)
#' @param closest_feature_fallback Logical; when peak_to_gene is provided, whether
#'   to use Signac::ClosestFeature to assign gene names to unmapped peaks for
#'   visualization. These peaks are still excluded from pathway enrichment.
#'   Default FALSE (unmapped peaks retain the peak coordinate as their name)
#' @param ... Additional arguments passed to ClusterProfiler analysis
#'
#' @return List with elements:
#'   \item{ClusterProfiler_results}{ClusterProfiler enrichment results or NULL}
#'   \item{topn}{Data frame; top n peaks per cluster}
#'   \item{da_results}{Data frame; all differential accessibility results}
#'
#' @export
top_peaks_per_cluster <- function (seurat, n_genes_to_plot = 3, grouping_var = 'seurat_clusters_atac', object_annotations = '', tables_path = 'results/tables/', figures_path = 'results/figures/', results_path = 'results/', run_pathway_enrichment = FALSE, peak_to_gene = NULL, closest_feature_fallback = FALSE, ...) {

    rlang::check_installed("Signac", reason = "to use `top_peaks_per_cluster()`")

    # Set the identity class for clustering
    Idents(seurat) <- grouping_var
    # Set the default assay to 'ATAC'
    DefaultAssay(seurat) <- 'ATAC'

    da_peaks <- FindAllMarkers(seurat, test.use = 'LR', only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25, latent.vars = 'nCount_ATAC')

    if (!is.null(peak_to_gene)) {
        # Use peak_to_gene dataframe to map peaks to correlated genes
        # If a peak maps to multiple genes, use the one with highest correlation
        # Convert PeakRanges from colon format (chr1:start-end) to dash format (chr1-start-end)
        # to match Seurat's peak naming convention
        peak_gene_map <- peak_to_gene |>
            mutate(PeakRanges = str_replace(.data$PeakRanges, ':', '-')) |>
            arrange(desc(abs(.data$rObs))) |>
            distinct(.data$PeakRanges, .keep_all = TRUE) |>
            select("PeakRanges", "Gene")

        da_peaks <- da_peaks |>
            rename(peak = "gene") |>
            left_join(peak_gene_map, by = c('peak' = 'PeakRanges'))

        # For peaks without a correlated gene, optionally fall back to ClosestFeature
        unmapped_peaks <- da_peaks |> filter(is.na(.data$Gene) | .data$Gene == '')
        if (closest_feature_fallback && nrow(unmapped_peaks) > 0) {
            closest_genes <- Signac::ClosestFeature(seurat, unmapped_peaks$peak)
            da_peaks <- da_peaks |>
                left_join(closest_genes |> select("query_region", "gene_name"),
                          by = c('peak' = 'query_region')) |>
                mutate(
                    has_correlated_gene = !is.na(.data$Gene) & .data$Gene != '',
                    gene = case_when(
                        .data$has_correlated_gene ~ .data$Gene,
                        !is.na(.data$gene_name) ~ .data$gene_name,
                        TRUE ~ .data$peak
                    )
                ) |>
                select(-any_of(c("Gene","gene_name")))
        } else {
            da_peaks <- da_peaks |>
                mutate(
                    has_correlated_gene = !is.na(.data$Gene) & .data$Gene != '',
                    gene = ifelse(.data$has_correlated_gene, .data$Gene, .data$peak)
                ) |>
                select(-any_of("Gene"))
        }
    } else {
        genes <- Signac::ClosestFeature(seurat, rownames(da_peaks))
        da_peaks <- left_join(da_peaks, genes, by = c('gene' = 'query_region'))
        da_peaks <- da_peaks |>
            select(-any_of(c("tx_id","gene_id"))) |>
            rename(peak = "gene", gene = "gene_name") |>
            mutate(has_correlated_gene = TRUE)
    }


    #Add gene annotations:
    da_peaks <- da_peaks |>
                    left_join(y= unique(annotations[,c('gene_name', 'description')]),
                        by = c('gene' = 'gene_name'))   
    
    if (all(is.numeric(unique(da_peaks$cluster)))) {
        da_peaks <- da_peaks |>
            mutate(cluster = fct_inseq(.data$cluster))
    }

    #Top10 markers
    da_peaks |>
        group_by(.data$cluster) |>
        arrange(.data$p_val_adj, desc(.data$avg_log2FC), .by_group = TRUE) |>
        slice_head(n = 10) -> top10

    #Top25 markers
    da_peaks |>
        group_by(.data$cluster) |>
        arrange(.data$p_val_adj, desc(.data$avg_log2FC), .by_group = TRUE) |>
        slice_head(n = 50) -> top50

    #Top100 markers
    da_peaks |>
        group_by(.data$cluster) |>
        arrange(.data$p_val_adj, desc(.data$avg_log2FC), .by_group = TRUE) |>
        slice_head(n = 100) -> top100

    #Topn markers
    da_peaks |>
        group_by(.data$cluster) |>
        arrange(.data$p_val_adj, desc(.data$avg_log2FC), .by_group = TRUE) |>
        slice_head(n = n_genes_to_plot) -> topn

    # Save the top markers to files
    write.table(top100,file=here::here(tables_path, paste0('top100_peaks', '_',object_annotations, ".tsv")), sep="\t",row.names = FALSE)
    # write.table(top25,file=here::where(path,'top25',object_annotations, ".tsv"), sep="\t",row.names = FALSE)
    write.table(top10,file=here::here(tables_path, paste0('top10_peaks', '_',object_annotations, ".tsv")), sep="\t",row.names = FALSE)

    top100_genes_per_cluster <- top100 |>
        ungroup() |>
        filter(.data$has_correlated_gene) |>
        group_by(.data$cluster, .drop = TRUE) |>
        summarise(genes = str_flatten_comma(.data$gene), .groups = 'drop')

    write.table(top100_genes_per_cluster,
                file = here::here(tables_path, paste0('top100_peak_gene_names_per_cluster_', object_annotations, ".tsv")),
                sep = "\t", row.names = TRUE)


    ClusterProfiler_results <- NULL
        # Run pathway enrichment analysis
    if (check_run_enrichment(run_pathway_enrichment)) {
        # Filter out peaks without correlated genes for enrichment
        da_peaks_for_enrichment <- da_peaks |> ungroup() |> filter(.data$has_correlated_gene)
        enrichment <- pathway_functional_analysis_cluster_identification(seurat, da_peaks_for_enrichment, path=results_path, object_annotations = object_annotations, identities = grouping_var, top_gene_number = Inf, ...)
        # The enrichment functions now return a result with `plots` and print nothing; keep this
        # function's plot return, and the per-cluster print it used to get
        ClusterProfiler_results <- enrichment$plots$dotplot %||% enrichment$plots$clusters
        if (isTRUE(list(...)$per_cluster)) print(ClusterProfiler_results)
    }

    # Remove internal tracking column before returning
    da_peaks <- da_peaks |> select(-any_of("has_correlated_gene"))
    topn <- topn |> select(-any_of("has_correlated_gene"))

    return(list(ClusterProfiler_results = ClusterProfiler_results, topn = topn, da_results =  da_peaks ) )

    }


#' Core Differential Accessibility Analysis
#'
#' Performs differential accessibility testing on ATAC-seq data using Seurat's
#' FindMarkers with Logistic regression tests with nCount_ATAC as latent variable. Maps differentially accessible peaks
#' to nearest genes and saves results to CSV files. Requires sufficient cells
#' per comparison group.
#'
#' @param seurat Seurat object with ATAC assay and chromatin accessibility data
#' @param comparison Character; metadata column name for comparison groups
#' @param group1 Character; pattern to match for first group (control)
#' @param group2 Character; pattern to match for second group (treatment)
#' @param cluster Character; cluster or cell type identifier. Default 'all_clusters'
#' @param path Character; output directory path. Default './'
#' @param FC_threshold Numeric; log2 fold change threshold for filtering. Default 0.3
#' @param p_value_threshold Numeric; adjusted p-value threshold. Default 0.05
#' @param min_fraction Numeric; minimum fraction of cells with accessible peak. Default 0.05
#' @param minimum_cell_number Integer; minimum cells required per group. Default 30
#' @param peak_to_gene Data frame; optional peak-to-gene mapping from correlation
#'   analysis (e.g., LinkPeaks). Must contain columns 'PeakRanges' (genomic coordinates)
#'   and 'Gene' (gene symbol). If multiple genes map to the same peak, the one with
#'   highest absolute 'rObs' is used. Peaks mapped via peak_to_gene are flagged as
#'   having a correlated gene; unmapped peaks are excluded from pathway enrichment.
#'   Default NULL (uses Signac::ClosestFeature for all peaks)
#' @param closest_feature_fallback Logical; when peak_to_gene is provided, whether
#'   to use Signac::ClosestFeature to assign gene names to unmapped peaks for
#'   visualization. These peaks are still excluded from pathway enrichment.
#'   Default FALSE (unmapped peaks retain the peak coordinate as their name)
#' @param ... Additional arguments (unused)
#'
#' @return List with elements:
#'   \item{all_count}{Integer; number of significant differentially accessible peaks}
#'   \item{UP_count}{Integer; number of more accessible peaks}
#'   \item{DOWN_count}{Integer; number of less accessible peaks}
#'   \item{results}{Data frame; complete DA results with nearest genes and annotations}
#'
#' @export
run_differential_accessibility_FindMarkers <- function(seurat, comparison, group1, group2,
                                         cluster = 'all_clusters', path = './', FC_threshold = 0.3,
                                         p_value_threshold = 0.05, min_fraction = 0.05,
                                         minimum_cell_number = 30, peak_to_gene = NULL,
                                         closest_feature_fallback = FALSE, ...) {

    rlang::check_installed("Signac", reason = "to use `run_differential_accessibility_FindMarkers()`")

    # Set Paths
    gene_lists_path <- here::here(path, 'gene_lists')
    dir.create(gene_lists_path, showWarnings = FALSE, recursive = TRUE)

    message('Cluster: ', cluster)

    group1 <- fixed(group1)
    group2 <- fixed(group2)

    Idents(seurat) <- comparison

    message('Number of cells in group 1: ', seurat@meta.data |> filter(str_detect(!!as.name(comparison), group1)) |> nrow())
    message('Number of cells in group 2: ', seurat@meta.data |> filter(str_detect(!!as.name(comparison), group2)) |> nrow())

    # Check there are enough cells
    n_group1 <- seurat@meta.data |> filter(str_detect(!!as.name(comparison), group1)) |> nrow()
    n_group2 <- seurat@meta.data |> filter(str_detect(!!as.name(comparison), group2)) |> nrow()

    if (n_group1 < minimum_cell_number | n_group2 < minimum_cell_number) {
        warning('Not enough cells per group (minimum ', minimum_cell_number, ' required)')
        return(list(
            all_count = 'Not enough cells',
            UP_count = 'Not enough cells',
            DOWN_count = 'Not enough cells',
            results = NULL
        ))
    }

    DefaultAssay(seurat) <- 'ATAC'
    # Run Wilcox test
    results <- FindMarkers(object = seurat, ident.1 = group1, ident.2 = group2,
                          assay = 'ATAC', slot = 'data', test.use = 'LR', latent.vars = 'nCount_ATAC', min.pct = min_fraction, only.pos = F, logfc.threshold = FC_threshold)


    if (!is.null(peak_to_gene)) {
        peak_gene_map <- peak_to_gene |>
            mutate(PeakRanges = str_replace(.data$PeakRanges, ':', '-')) |>
            arrange(desc(abs(.data$rObs))) |>
            distinct(.data$PeakRanges, .keep_all = TRUE) |>
            select("PeakRanges", "Gene")

        results <- results |>
            rownames_to_column('peak') |>
            left_join(peak_gene_map, by = c('peak' = 'PeakRanges'))

        unmapped_peaks <- results |> filter(is.na(.data$Gene) | .data$Gene == '')
        if (closest_feature_fallback && nrow(unmapped_peaks) > 0) {
            closest_genes <- Signac::ClosestFeature(seurat, unmapped_peaks$peak)
            results <- results |>
                left_join(closest_genes |> select("query_region", "gene_name"),
                          by = c('peak' = 'query_region')) |>
                mutate(
                    has_correlated_gene = !is.na(.data$Gene) & .data$Gene != '',
                    genes = case_when(
                        .data$has_correlated_gene ~ .data$Gene,
                        !is.na(.data$gene_name) ~ .data$gene_name,
                        TRUE ~ .data$peak
                    )
                ) |>
                select(-any_of(c("Gene","gene_name")))
        } else {
            results <- results |>
                mutate(
                    has_correlated_gene = !is.na(.data$Gene) & .data$Gene != '',
                    genes = ifelse(.data$has_correlated_gene, .data$Gene, .data$peak)
                ) |>
                select(-any_of("Gene"))
        }
    } else {
        closest_genes <- Signac::ClosestFeature(seurat, rownames(results))
        results <- results |>
            rownames_to_column('gene') |>
            left_join(closest_genes, by = c('gene' = 'query_region'))
        results <- results |>
            select(-any_of(c("tx_id","gene_id"))) |>
            rename(peak = "gene", genes = "gene_name") |>
            mutate(has_correlated_gene = TRUE)
    }

    #Add gene annotations:
    results <- results |>
                left_join(y= unique(annotations[,c('gene_name', 'description')]),
                    by = c('genes' = 'gene_name')) |>
                rename(
                    log2FoldChange = "avg_log2FC",
                    padj = "p_val_adj",
                    pvalue = "p_val"
                ) |>
                mutate(log2FoldChange = .data$log2FoldChange * -1)

    # Filter results
    results_filtered <- filter(
        results,
        .data$padj < p_value_threshold &
            (.data$log2FoldChange >= FC_threshold | .data$log2FoldChange <= -1 * FC_threshold)
    ) |>
        arrange(.data$padj)

    results_filtered_UP <- filter(results_filtered, .data$log2FoldChange >= FC_threshold)
    results_filtered_DOWN <- filter(results_filtered, .data$log2FoldChange <= -1 * FC_threshold)

    # Write results to CSV files
    write.csv(results |> arrange(.data$padj),
             file = here::here(gene_lists_path, paste('ALL_PEAKS_DA_Analysis', cluster, 'Wilcox', group2, 'vs', group1, '.csv', sep = '_')))
    write.csv(results_filtered_UP |> arrange(.data$padj, desc(.data$log2FoldChange)),
             file = here::here(gene_lists_path, paste('PEAKS_UP_in', group2, cluster, 'Wilcox', group2, 'vs', group1, '.csv', sep = '_')))
    write.csv(results_filtered_DOWN |> arrange(.data$padj, .data$log2FoldChange),
             file = here::here(gene_lists_path, paste('PEAKS_UP_in_DOWN_in', group2, cluster, 'Wilcox', group2, 'vs', group1, '.csv', sep = '_')))

    # Return counts and results
    list(
        all_count = nrow(results_filtered),
        UP_count = nrow(results_filtered_UP),
        DOWN_count = nrow(results_filtered_DOWN),
        results = results
    )
}


#' Complete Differential Accessibility Analysis Pipeline
#'
#' Orchestrates a full ATAC-seq differential accessibility analysis workflow including
#' statistical testing, volcano plot generation for both peak regions and nearest genes,
#' and optional pathway enrichment analysis. Creates two volcano plots: one labeled
#' with peak coordinates and one with nearest gene names.
#'
#' @param seurat Seurat object with ATAC assay and chromatin accessibility data
#' @param comparison Character; metadata column name for comparison groups
#' @param group1 Character; pattern to match for first group (control)
#' @param group2 Character; pattern to match for second group (treatment)
#' @param is_integrated_subset Logical; currently unused, maintained for consistency.
#'   Default FALSE
#' @param cluster Character; cluster or cell type identifier. Default 'all_clusters'
#' @param path Character; output directory path. Default './'
#' @param FC_threshold Numeric; log2 fold change threshold for filtering. Default 0.3
#' @param p_value_threshold Numeric; adjusted p-value threshold. Default 0.05
#' @param min_fraction Numeric; minimum fraction of cells with accessible peak. Default 0.05
#' @param max_overlaps Integer; maximum label overlaps in plots. Default 15
#' @param label_size Numeric; size of peak/gene labels in plots. Default 5
#' @param label_threshold Numeric; accessibility threshold for labeling peaks. Default 100000
#' @param gene_lists_to_plot Named list; custom gene lists to visualize. Default NULL
#' @param colors Character vector of length 2; colors for DOWN and UP peaks.
#'   Default c('green4', 'darkorchid4')
#' @param minimum_cell_number Integer; minimum cells required per group. Default 30
#' @param run_pathway_enrichment Logical; run ClusterProfiler (MSigDB) enrichment on the genes
#'   linked to differentially accessible peaks. Default FALSE
#' @param peak_to_gene Data frame; optional peak-to-gene mapping from correlation
#'   analysis (e.g., LinkPeaks). Must contain columns 'PeakRanges' (genomic coordinates)
#'   and 'Gene' (gene symbol). If multiple genes map to the same peak, the one with
#'   highest absolute 'rObs' is used. Peaks mapped via peak_to_gene are flagged as
#'   having a correlated gene; unmapped peaks are excluded from pathway enrichment.
#'   Default NULL (uses Signac::ClosestFeature for all peaks)
#' @param closest_feature_fallback Logical; when peak_to_gene is provided, whether
#'   to use Signac::ClosestFeature to assign gene names to unmapped peaks for
#'   visualization. These peaks are still excluded from pathway enrichment.
#'   Default FALSE (unmapped peaks retain the peak coordinate as their name)
#' @param ... Additional arguments passed to core analysis and visualization functions
#'
#' @return List with elements:
#'   \item{all_count}{Integer; number of significant differentially accessible peaks}
#'   \item{UP_count}{Integer; number of more accessible peaks}
#'   \item{DOWN_count}{Integer; number of less accessible peaks}
#'   \item{results}{Data frame; complete DA results}
#'
#' @export
run_differential_accessibility <- function(seurat, comparison, group1, group2, is_integrated_subset = FALSE,
                                      cluster = 'all_clusters', path = './', FC_threshold = 0.3,
                                      p_value_threshold = 0.05, min_fraction = 0.05, max_overlaps = 15, label_size = 5,
                                      label_threshold = 100000,
                                      gene_lists_to_plot = NULL,
                                      colors = c('green4', 'darkorchid4'),
                                      minimum_cell_number = 30, run_pathway_enrichment = FALSE,
                                      peak_to_gene = NULL, closest_feature_fallback = FALSE, ...) {

    local_figures_path <- here::here(path, 'figures')
    dir.create(local_figures_path, showWarnings = FALSE, recursive = TRUE)

    group1 <- fixed(group1)
    group2 <- fixed(group2)

    # Set colors for the plot
    my_colors <- c(colors, "gray")
    names(my_colors) <- c("DOWN", "UP", "NO")

    # Run core DE analysis
    da_results <- run_differential_accessibility_FindMarkers(
        seurat = seurat,
        comparison = comparison,
        group1 = group1,
        group2 = group2,
        cluster = cluster,
        path = path,
        FC_threshold = FC_threshold,
        p_value_threshold = p_value_threshold,
        min_fraction = min_fraction,
        minimum_cell_number = minimum_cell_number,
        peak_to_gene = peak_to_gene,
        closest_feature_fallback = closest_feature_fallback,
        ...
    )

    # Check if analysis was successful
    if (is.null(da_results$results)) {
        return(list(
            all_count = da_results$all_count,
            UP_count = da_results$UP_count,
            DOWN_count = da_results$DOWN_count
        ))
    }

    results_regions <- da_results$results |>
        select(-any_of("genes")) |>
        rename(genes = "peak")

    # Without gene names
    volcanoplot_output <- volcano_plot(
        results = results_regions,
        group1 = group1,
        group2 = group2,
        cluster = cluster,
        my_colors = my_colors,
        local_figures_path = local_figures_path,
        FC_threshold = FC_threshold,
        p_value_threshold = p_value_threshold,
        max_overlaps = 1,
        label_size = label_size,
        label_threshold = label_threshold,
        test_type = 'Wilcox_ATAC',
        ...
    )
    print(volcanoplot_output)

    # With gene names
    volcanoplot_output <- volcano_plot(
        results = da_results$results,
        group1 = group1,
        group2 = group2,
        cluster = cluster,
        my_colors = my_colors,
        local_figures_path = local_figures_path,
        FC_threshold = FC_threshold,
        p_value_threshold = p_value_threshold,
        max_overlaps = max_overlaps,
        label_size = label_size,
        label_threshold = label_threshold,
        test_type = 'Wilcox_ATAC_closest_genes',
        ...
    )
    print(volcanoplot_output)

    # Overrepresentation analysis — use only correlated-gene peaks for enrichment
    results_for_enrichment <- da_results$results |> filter(.data$has_correlated_gene)

    if (check_run_enrichment(run_pathway_enrichment)) {
        enrichment <- pathway_functional_analysis(
            results = results_for_enrichment,
            grouping_var = cluster,
            path = path,
            FC_threshold = FC_threshold,
            p_value_threshold = p_value_threshold,
            group1 = group1,
            group2 = group2,
            ...
        )
        # The enrichment functions no longer print; keep showing what they used to
        directions <- enrichment$plots[c('up', 'down')]
        if (!isTRUE(list(...)$collapse_redundancy)) walk(compact(map(directions, 'bar')), print)
        walk(compact(map(directions, 'gsea')), print)
    }

    # Remove internal tracking column before returning
    da_results$results <- da_results$results |> select(-any_of("has_correlated_gene"))

    return(list(
        all_count = da_results$all_count,
        UP_count = da_results$UP_count,
        DOWN_count = da_results$DOWN_count,
        results = da_results$results
        # volcanoplot = volcanoplot_output
    ))
}


#' Compare Motif Activity Between Two Clusters
#'
#' This function performs pairwise comparison of transcription factor motif activities
#' between two specified clusters using ChromVAR scores. It identifies differentially
#' active motifs and generates visualization plots including volcano plots, motif
#' sequence logos, UMAP feature plots, and violin plots.
#'
#' @param seurat A Seurat object containing chromVAR and ATAC assays
#' @param cluster_id Character or numeric. The primary cluster identifier to compare
#' @param other_cluster_id Character or numeric. The comparison cluster identifier
#' @param cluster_title Character; optional label for the cluster used in plot titles.
#'   When NULL (default), the title is built from the two cluster identifiers.
#' @param figures_path Character; directory where output figures are written.
#' @param identities Character. The metadata column to use for cell identities.
#'   Default is 'seurat_clusters_atac'
#' @param reduction Character. The dimensional reduction to use for feature plots.
#'   Default is 'umap.wnn'
#' @param topn Numeric. Number of top motifs to display for up and down-regulated
#'   activities. Default is 9
#' @param sequential_palette Color palette for feature plots
#' @param ... Additional arguments passed to volcano_plot function
#'
#' @return A data frame of differential motif activities with columns:
#'   \itemize{
#'     \item avg_diff: Average difference in chromVAR scores
#'     \item p_val: P-value from likelihood ratio test
#'     \item p_val_adj: Adjusted p-value
#'     \item pct.1: Percentage of cells in cluster_id
#'     \item pct.2: Percentage of cells in other_cluster_id
#'     \item motif_name: Human-readable motif name from JASPAR
#'   }
#'
#' @details
#' The function performs the following steps:
#' \enumerate{
#'   \item Runs FindMarkers using likelihood ratio test on chromVAR scores,
#'         controlling for ATAC fragment counts
#'   \item Identifies top up-regulated motifs (avg_diff > 0, padj < 0.05)
#'   \item Identifies top down-regulated motifs (avg_diff < 0, padj < 0.05)
#'   \item Generates a volcano plot of all differential motif activities
#'   \item For both up and down-regulated sets:
#'     \itemize{
#'       \item Displays motif sequence logos
#'       \item Creates UMAP feature plots showing motif activity
#'       \item Generates violin plots comparing activity between clusters
#'     }
#'   \item Annotates results with motif names from JASPAR database
#' }
#'
#' @note This function requires the following packages: Seurat, Signac, TFBSTools,
#'   patchwork, dplyr, purrr, scCustomize
#'
#' @examples
#' \dontrun{
#' # Compare motif activities between cluster 1 and cluster 2
#' diff_motifs <- compare_motive_activity_pairwise(
#'   seurat = my_seurat,
#'   cluster_id = 1,
#'   other_cluster_id = 2,
#'   sequential_palette = viridisLite::viridis(100)
#' )
#' }
#'
#' @export

# Custom function, to be incorporated into the package later
compare_motive_activity_pairwise <- function(seurat, cluster_id, other_cluster_id, cluster_title = NULL, figures_path, identities='seurat_clusters_atac', reduction = 'umap.wnn', topn=9, sequential_palette , ...) {

  rlang::check_installed(c("JASPAR2024", "RSQLite", "TFBSTools", "Signac"), reason = "to use `compare_motive_activity_pairwise()`")

  JASPAR2024 <- JASPAR2024::JASPAR2024()
  JASPARConnect <- RSQLite::dbConnect(RSQLite::SQLite(), JASPAR2024::db(JASPAR2024))

  if (is.null(cluster_title)) {
    cluster_title <- paste("Cluster", cluster_id, "vs", other_cluster_id)
  }
  
  # Set the default assay and identities
  DefaultAssay(seurat) <- 'chromvar'
  Idents(seurat) <- identities  
  
  # Check cell counts for both groups
  n_cells_group1 <- sum(seurat@meta.data[[identities]] == cluster_id)
  n_cells_group2 <- sum(seurat@meta.data[[identities]] == other_cluster_id)
  
  if (n_cells_group1 < 3 | n_cells_group2 < 3) {
    warning(sprintf(
      "Insufficient cells for comparison: Cluster %s (%d cells) vs Cluster %s (%d cells). Minimum 3 cells required per group.",
      cluster_id, n_cells_group1, other_cluster_id, n_cells_group2
    ))
    return(NULL)
  }
  
  differential_activity <- FindMarkers(
    object = seurat,
    ident.1 = cluster_id,
    ident.2 = other_cluster_id,
    assay = 'chromvar',
    slot = 'data',
    only.pos = FALSE,
    mean.fxn = rowMeans,
    fc.name = 'avg_diff',
    # latent.vars = 'nCount_ATAC'
  )

  

  top_motif_activities_up <- differential_activity |>
    filter(.data$avg_diff > 0) |>
    filter(.data$p_val_adj < 0.05) |>
    arrange(.data$p_val_adj) |>
    slice_head(n = topn) |>
    rownames_to_column(var = 'gene') |>
    pull("gene") |>
    unique()

  top_motif_activities_down <- differential_activity |>
    filter(.data$avg_diff < 0) |>
    filter(.data$p_val_adj < 0.05) |>
    arrange(.data$p_val_adj) |>
    slice_head(n = topn) |>
    rownames_to_column(var = 'gene') |>
    pull("gene") |>
    unique()

  differential_activity_cluster <- differential_activity |>
    rownames_to_column(var = 'gene') |>
    rename(log2FoldChange = "avg_diff", pvalue = "p_val", padj = "p_val_adj") |>
    mutate(genes = map_chr(.data$gene, ID_to_symbol))


  plot <- volcano_plot(differential_activity_cluster, group1 = other_cluster_id, group2 = cluster_id, cluster = cluster_title, local_figures_path = figures_path, FC_threshold = 0.25, p_value_threshold = 0.05, test_type = 'Wilcox_ChromVar_motif', ...)
  print(plot)

    # Create a list of motif sets to iterate over
    motif_sets <- list(
      up = list(motifs = top_motif_activities_up, label = "UP"),
      down = list(motifs = top_motif_activities_down, label = "DOWN")
    )
    
    # Iterate over both up and down motif sets
    walk(motif_sets, function(motif_set) {
      motifs <- motif_set$motifs
      label <- motif_set$label

    available_motifs <- rownames(seurat@assays$ATAC@motifs@data)
    motifs_to_plot <- intersect(motifs, available_motifs)

    if (length(motifs_to_plot) == 0) {
      warning("No valid motifs found to plot")
      motif_plot <- create_no_data_plot()

    } else {
      # Create motif plot
      motif_plot <- Signac::MotifPlot(
        object = seurat,
        motifs = motifs,
        assay = 'ATAC'
      ) + labs(title = paste0('Top Motif Activities ', label, ' in Cluster ', cluster_id))

      print(motif_plot)

      ggsave(
        filename = here::here(figures_path, paste0('motif_sequences_', label, '_cluster_', cluster_id, '_vs_', other_cluster_id, '.pdf')),
        plot = motif_plot,
        width = 12,
        height = 8
      )

      # Get motif names
      top_motif_names <- map(motifs, function(motif_id) {
        motif_matrix <- TFBSTools::getMatrixByID(
          x = JASPARConnect, 
          ID = motif_id   
        )
        return(motif_matrix@name)
      }) 
      
      seurat_local <- subset(seurat, idents = c(cluster_id, other_cluster_id))
      
      # Create feature plots
      plots <- map2(motifs, top_motif_names, function(TF_ID, TF_name) {
        p <- FeaturePlot_scCustom(seurat, features = TF_ID, reduction = reduction, colors_use = sequential_palette) + 
          labs(title = paste0(TF_name)) + 
          NoAxes() + 
          NoLegend()
        return(p)
      })
    combined_plot <- wrap_plots(plots, axes = 'collect', axis_titles = 'collect', guides = 'auto') + 
        plot_annotation(title = paste0('Top Motif Activities ', label, ' in Cluster ', cluster_id))
    print(combined_plot)
    ggsave(
      filename = here::here(figures_path, paste0('motif_activities_', label, '_cluster_', cluster_id, '_vs_', other_cluster_id, '.pdf')),
      plot = combined_plot,
      width = 12,
      height = 10
    )
      
      # Create violin plots
      violin_plots <- map2(motifs, top_motif_names, function(TF_ID, TF_name) {
        p <- VlnPlot(seurat_local, assay = 'chromvar', features = TF_ID, group.by = identities, pt.size = 0) + 
          labs(title = paste0(TF_name)) + 
          NoLegend() + 
          theme(axis.title.x = element_blank(), axis.title.y = element_blank())
        return(p)
      })
    combined_violin_plot <- wrap_plots(violin_plots, axes = 'collect', axis_titles = 'collect', guides = 'auto') + 
        plot_annotation(title = paste0('Top Motif Activities ', label, ' in Cluster ', cluster_id))
    print(combined_violin_plot)
    ggsave(
      filename = here::here(figures_path, paste0('motif_activities_violin_', label, '_cluster_', cluster_id, '_vs_', other_cluster_id, '.pdf')),
      plot = combined_violin_plot,
      width = 12,
      height = 10
    )
    }
    })
  
    # Update differential_activity rownames with motif names
    differential_activity <- differential_activity |>
      rownames_to_column(var = 'motif_id') |>
      mutate(
        motif_name = map_chr(.data$motif_id, function(motif_id) {
            motif_matrix <- TFBSTools::getMatrixByID(
              x = JASPARConnect,
              ID = motif_id
            )
            return(motif_matrix@name)
          })) |> 
      column_to_rownames(var = 'motif_id')      

  RSQLite::dbDisconnect(JASPARConnect)

  return(differential_activity)
}
