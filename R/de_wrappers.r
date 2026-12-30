## Differential Expression Wrapper Functions
## Each wrapper runs its DE core, then the shared .de_report(): scatter and volcano plots,
## optional pathway enrichment, optional gene-list plots, and one return shape for all of them.

#' Complete Pseudobulk DE Analysis Pipeline
#'
#' Orchestrates a full pseudobulk differential expression analysis workflow including
#' statistical testing with DESeq2, scatter and volcano plot generation, and optional
#' pathway enrichment analysis. Returns both statistical results and visualizations.
#'
#' @param scRNAseq Seurat object containing single-cell RNA-seq data
#' @param comparison Character; metadata column name for comparison groups
#' @param group1 Character; pattern to match for first group (control)
#' @param group2 Character; pattern to match for second group (treatment)
#' @param cluster Character; cluster or cell type identifier. Default 'all_clusters'
#' @param path Character; output directory path. Default './'
#' @param shrink_LFC Logical; if TRUE, performs log fold change shrinkage for more accurate estimates, especially for low count genes. Default FALSE
#' @param design_formula Formula; custom design formula for DESeq2 analysis. Default NULL (uses ~condition)
#' @param parameter_2 Character; name of the second parameter in the design formula, if applicable. Default NULL
#' @param group1_parameter_2 Character; value of the second parameter for the first group. Default NULL
#' @param group2_parameter_2 Character; value of the second parameter for the second group. Default NULL
#' @param contrast Character vector or list; specifies the contrast for DESeq2 results. Default NULL (uses the default contrast based on the default ~condition design) See DESeq2 documentation and ?DESeq2::results for details on specifying contrasts.
#' @param shrink_type Character; shrinkage estimator passed to \code{DESeq2::lfcShrink}, one of
#'   'apeglm', 'ashr' or 'normal'. Default NULL, which selects 'apeglm' when no \code{contrast} is
#'   given and 'ashr' when one is, because \code{lfcShrink} rejects a contrast with 'apeglm'.
#'   Requires the corresponding package to be installed.
#' @param FC_threshold Numeric; log2 fold change threshold for filtering. Default 0.3
#' @param p_value_threshold Numeric; adjusted p-value threshold. Default 0.05
#' @param expression_threshold_for_gene_list Numeric; minimum average normalized counts
#'   for filtering gene lists. Default 20
#' @param minimum_cell_number Integer; minimum cells required per group. Default 10
#' @param genes_to_exclude Character vector of regular expressions; genes matching any
#'   pattern are excluded from analysis. Plain gene names work as literal patterns.
#'   Default c()
#' @param exclude_vdj Logical; if TRUE, also exclude VDJ (immunoglobulin and T-cell
#'   receptor) genes. Default FALSE
#' @param genes_to_plot Character vector; genes to highlight on the scatter and volcano plots.
#'   Default NULL
#' @param gene_lists_to_plot Named list of gene vectors; for each, an extra scatter and volcano
#'   plot highlighting those genes (see [plot_gene_lists()]). Default NULL
#' @param run_pathway_enrichment Logical; run ClusterProfiler (MSigDB) over-representation on
#'   the up- and down-regulated genes via [pathway_functional_analysis()]. Default FALSE
#' @param collapse_redundancy Logical; when pathway enrichment runs, additionally collapse the
#'   enriched terms into non-redundant gene-overlap clusters with
#'   [collapse_pathway_redundancy()] and write the cluster bar plot, the term-overlap network
#'   and both cluster tables into each enrichment output directory. Nothing is printed when this
#'   is TRUE -- not even the over-representation bar plots -- so every figure comes back in the
#'   returned \code{enrichment} element for you to place. For an interactive network, call
#'   [plot_pathway_cluster_map()] with \code{interactive = TRUE} on the returned
#'   \code{redundancy_up} / \code{redundancy_down} object. Default FALSE
#' @param topics Character vector or named list; when \code{collapse_redundancy = TRUE}, also
#'   write a terms plot and a driving-genes plot per topic. Each element of a character vector
#'   is its own topic, and may be either a [pathway_topics()] name such as \code{'lipid'} or
#'   an arbitrary case-insensitive regex such as \code{'^(fatty|lanosterol)'}. Use the named
#'   list form to OR several regexes into one topic and name its output files, e.g.
#'   \code{list(cytokines = c('interleukin', 'chemokine'))}. A topic matching no term in a
#'   given direction writes no file. Default NULL
#' @param run_GSEA Logical; when pathway enrichment runs, also run MSigDB GSEA in both
#'   directions. Default FALSE
#' @param group_column Character or NULL; a metadata column whose values are exactly `group1` /
#'   `group2`. When set, cells are selected and each sample is assigned to a group from this column,
#'   so sample names need not contain the group labels. NULL (default) matches the group labels inside
#'   the `comparison` values.
#' @param species `"mouse"` or `"human"`; selects the gene-description table, the sex-chromosome
#'   genes and the enrichment databases. Default `getOption("scAnalysisToolkit.species", "mouse")`
#' @param ... Plot and enrichment settings, each routed to the functions that accept it; a name
#'   none of them accepts is an error. Plot settings go to [scatterplot()] and [volcano_plot()]
#'   (e.g. \code{max_overlaps}, \code{label_size}, \code{label_threshold},
#'   \code{distance_from_diagonal_threshold}, \code{my_colors}, \code{pt_size}, \code{pval_cap},
#'   \code{y_axis_max}); enrichment settings go to [pathway_overrepresentation_analysis()] and
#'   [pathway_GSEA_analysis()] (e.g. \code{nterms_to_plot}, \code{minGSSize}, \code{maxGSSize},
#'   \code{redundancy_min_sim}). Plot defaults here: \code{max_overlaps = 15},
#'   \code{label_size = 5}, \code{label_threshold = 10000},
#'   \code{distance_from_diagonal_threshold = 0.5}. Arguments the function sets itself (the
#'   plot labels, \code{results}, \code{test_type}, ...) cannot be passed; here (and in
#'   [bulk_analysis()]) that includes \code{file_suffix}, which the contrast sets. In
#'   [DEG_FindMarkers()] \code{file_suffix} may be passed, and is appended to the figure names and the enrichment
#'   directories so several comparisons can share one \code{path}.
#'
#' @section Plot labels:
#' Plot subtitles, the volcano x-axis title and its direction arrows, and the scatterplot axes
#' are derived from \code{design_formula} and \code{contrast}, so they describe the comparison
#' DESeq2 actually performed rather than always reading as \code{group2} vs \code{group1}. Under
#' an interaction design the scatterplot is replaced by a placeholder, since an
#' expression-vs-expression plot cannot represent a difference of fold changes. Contrasts that
#' cannot be classified fall back to neutral, direction-agnostic wording and emit a warning rather
#' than guessing. Output filenames gain a contrast-specific suffix so several contrasts on one
#' cluster do not overwrite each other.
#'
#' @return A `sat_result` list (the same for every DE wrapper; on failure \code{results} and
#'   \code{enrichment} are NULL, \code{plots} is empty and the counts hold the reason). Nothing is
#'   printed: draw figures with [show_plots()] or [report_plots()], list them with [plot_names()].
#'   Set \code{options(scAnalysisToolkit.print_plots = TRUE)} to print the scatter and volcano
#'   plots (and enrichment bar plots) at call time instead.
#'   \item{all_count}{Integer; number of significant DEGs}
#'   \item{UP_count}{Integer; number of upregulated genes}
#'   \item{DOWN_count}{Integer; number of downregulated genes}
#'   \item{results}{Data frame; complete DE results}
#'   \item{dds}{The fitted DESeqDataSet (pseudobulk only)}
#'   \item{contrast_labels}{List; the plot labels describing the comparison the contrast encodes
#'     (pseudobulk only)}
#'   \item{enrichment}{NULL unless \code{run_pathway_enrichment = TRUE}; then the data of
#'     [pathway_functional_analysis()]: results_up, results_down (clusterProfiler
#'     \code{enrichResult} objects, NULL when nothing was enriched), redundancy_up,
#'     redundancy_down (\code{pathway_clusters} objects, NULL unless
#'     \code{collapse_redundancy = TRUE}) and gsea_up, gsea_down (NULL unless \code{run_GSEA})}
#'   \item{plots}{Named list of figures: \code{scatter}, \code{volcano} (NULL if the plot
#'     failed), \code{gene_lists/<list>/\{scatter, volcano\}} and
#'     \code{enrichment/\{up, down\}/\{bar, gsea, redundancy/\{clusters, network,
#'     topics/<topic>/\{terms, genes\}\}\}}. \code{up} is genes up in \code{group2}.}
#'
#' @export
pseudobulk <- function(scRNAseq, comparison, group1, group2, cluster = 'all_clusters',
                       path = './', shrink_LFC = FALSE, design_formula = NULL, parameter_2 = NULL,
                       group1_parameter_2 = NULL, group2_parameter_2 = NULL, contrast = NULL,
                       shrink_type = NULL, FC_threshold = 0.3, p_value_threshold = 0.05,
                       expression_threshold_for_gene_list = 20, minimum_cell_number = 10,
                       genes_to_exclude = c(), exclude_vdj = FALSE, genes_to_plot = NULL,
                       gene_lists_to_plot = NULL, run_pathway_enrichment = FALSE,
                       collapse_redundancy = FALSE, topics = NULL, run_GSEA = FALSE,
                       group_column = NULL,
                       species = getOption("scAnalysisToolkit.species", "mouse"), ...) {
    # Validate the routed arguments and the switch before the (slow) DE fit
    dots <- .route_dots(list(...))
    run_enrichment <- check_run_enrichment(run_pathway_enrichment)

    group1 <- fixed(group1)
    group2 <- fixed(group2)

    de_results <- pseudobulk_de(
        scRNAseq = scRNAseq, comparison = comparison, group1 = group1, group2 = group2,
        cluster = cluster, path = path, shrink_LFC = shrink_LFC, design_formula = design_formula,
        parameter_2 = parameter_2, group1_parameter_2 = group1_parameter_2,
        group2_parameter_2 = group2_parameter_2, contrast = contrast, shrink_type = shrink_type,
        FC_threshold = FC_threshold, p_value_threshold = p_value_threshold,
        expression_threshold_for_gene_list = expression_threshold_for_gene_list,
        minimum_cell_number = minimum_cell_number, genes_to_exclude = genes_to_exclude,
        exclude_vdj = exclude_vdj, group_column = group_column, species = species
    )

    .de_report(
        de_results, test_type = 'Pseudobulk', group1 = group1, group2 = group2, cluster = cluster,
        path = path, FC_threshold = FC_threshold, p_value_threshold = p_value_threshold,
        plot_defaults = list(max_overlaps = 15, label_size = 5, label_threshold = 10000,
                             distance_from_diagonal_threshold = 0.5),
        dots = dots, genes_to_plot = genes_to_plot, gene_lists_to_plot = gene_lists_to_plot,
        run_enrichment = run_enrichment, collapse_redundancy = collapse_redundancy,
        topics = topics, run_GSEA = run_GSEA, species = species,
        contrast_labels = de_results$contrast_labels,
        extra = list(dds = de_results$dds, contrast_labels = de_results$contrast_labels)
    )
}


#' Complete Wilcoxon DE Analysis Pipeline
#'
#' Orchestrates a per-cell Wilcoxon differential expression analysis on the SCT or RNA assay:
#' statistical testing with [DEG_FindMarkers_de()], scatter and volcano plots, optional pathway
#' enrichment and optional gene-list plots. Tests cells, not replicates, so prefer
#' [pseudobulk()] whenever the design allows.
#'
#' @inheritParams pseudobulk
#' @inheritParams DEG_FindMarkers_de
#' @param minimum_cell_number Integer; minimum cells required per group. Default 30
#' @param ... Plot and enrichment settings, routed as described in [pseudobulk()]. Plot defaults
#'   here: \code{max_overlaps = 15}, \code{label_size = 5}, \code{label_threshold = 100000},
#'   \code{distance_from_diagonal_threshold = 0.7}.
#'
#' @return The list described in [pseudobulk()], without \code{dds} and \code{contrast_labels}.
#'
#' @export
DEG_FindMarkers <- function(scRNAseq, comparison, group1, group2, assay = c('SCT', 'RNA'),
                            is_integrated_subset = FALSE, cluster = 'all_clusters', path = './',
                            FC_threshold = 0.3, p_value_threshold = 0.05, min_fraction = 0.01,
                            minimum_cell_number = 30, exclude_sex_chr_genes = FALSE,
                            genes_to_exclude = c(), exclude_vdj = FALSE, genes_to_plot = NULL,
                            gene_lists_to_plot = NULL, run_pathway_enrichment = FALSE,
                            collapse_redundancy = FALSE, topics = NULL, run_GSEA = FALSE,
                            species = getOption("scAnalysisToolkit.species", "mouse"), ...) {
    assay <- match.arg(assay)
    dots <- .route_dots(list(...))
    run_enrichment <- check_run_enrichment(run_pathway_enrichment)

    group1 <- fixed(group1)
    group2 <- fixed(group2)

    de_results <- DEG_FindMarkers_de(
        scRNAseq = scRNAseq, comparison = comparison, group1 = group1, group2 = group2,
        assay = assay, is_integrated_subset = is_integrated_subset, cluster = cluster,
        path = path, FC_threshold = FC_threshold, p_value_threshold = p_value_threshold,
        min_fraction = min_fraction, minimum_cell_number = minimum_cell_number,
        exclude_sex_chr_genes = exclude_sex_chr_genes, genes_to_exclude = genes_to_exclude,
        exclude_vdj = exclude_vdj, species = species
    )

    .de_report(
        de_results, test_type = 'Wilcox', group1 = group1, group2 = group2, cluster = cluster,
        path = path, FC_threshold = FC_threshold, p_value_threshold = p_value_threshold,
        plot_defaults = list(max_overlaps = 15, label_size = 5, label_threshold = 100000,
                             distance_from_diagonal_threshold = 0.7),
        dots = dots, genes_to_plot = genes_to_plot, gene_lists_to_plot = gene_lists_to_plot,
        run_enrichment = run_enrichment, collapse_redundancy = collapse_redundancy,
        topics = topics, run_GSEA = run_GSEA, species = species
    )
}


#' Complete Bulk RNA-seq DE Analysis Pipeline
#'
#' Orchestrates a full bulk RNA-seq differential expression analysis workflow using DESeq2, with
#' the same designs, contrasts, shrinkage, plots, enrichment and return list as [pseudobulk()]:
#' statistical testing with [bulk_analysis_de()], scatter and volcano plots, optional pathway
#' enrichment and optional gene-list plots.
#'
#' @inheritParams bulk_analysis_de
#' @inheritParams pseudobulk
#' @inheritSection pseudobulk Plot labels
#' @param ... Plot and enrichment settings, routed as described in [pseudobulk()]. Plot defaults
#'   here: \code{max_overlaps = 15}, \code{label_size = 5}, \code{label_threshold = 100000},
#'   \code{distance_from_diagonal_threshold = 0.4}.
#'
#' @return The list described in [pseudobulk()], including \code{dds} and \code{contrast_labels}.
#'
#' @export
bulk_analysis <- function(counts_table, group1, group2, cluster = '', path = './',
                         sample_info = NULL, group_column = NULL, shrink_LFC = FALSE,
                         design_formula = NULL, parameter_2 = NULL, group1_parameter_2 = NULL,
                         group2_parameter_2 = NULL, contrast = NULL, shrink_type = NULL,
                         FC_threshold = 0.3, p_value_threshold = 0.05,
                         expression_threshold_for_gene_list = 20, genes_to_exclude = c(),
                         exclude_vdj = FALSE, genes_to_plot = NULL, gene_lists_to_plot = NULL,
                         run_pathway_enrichment = FALSE, collapse_redundancy = FALSE,
                         topics = NULL, run_GSEA = FALSE,
                         species = getOption("scAnalysisToolkit.species", "mouse"), ...) {
    dots <- .route_dots(list(...))
    run_enrichment <- check_run_enrichment(run_pathway_enrichment)

    group1 <- fixed(group1)
    group2 <- fixed(group2)

    de_results <- bulk_analysis_de(
        counts_table = counts_table, group1 = group1, group2 = group2, cluster = cluster,
        path = path, sample_info = sample_info, group_column = group_column,
        shrink_LFC = shrink_LFC, design_formula = design_formula, parameter_2 = parameter_2,
        group1_parameter_2 = group1_parameter_2, group2_parameter_2 = group2_parameter_2,
        contrast = contrast, shrink_type = shrink_type, FC_threshold = FC_threshold,
        p_value_threshold = p_value_threshold,
        expression_threshold_for_gene_list = expression_threshold_for_gene_list,
        genes_to_exclude = genes_to_exclude, exclude_vdj = exclude_vdj, species = species
    )

    .de_report(
        de_results, test_type = 'Bulk', group1 = group1, group2 = group2, cluster = cluster,
        path = path, FC_threshold = FC_threshold, p_value_threshold = p_value_threshold,
        plot_defaults = list(max_overlaps = 15, label_size = 5, label_threshold = 100000,
                             distance_from_diagonal_threshold = 0.4),
        dots = dots, genes_to_plot = genes_to_plot, gene_lists_to_plot = gene_lists_to_plot,
        run_enrichment = run_enrichment, collapse_redundancy = collapse_redundancy,
        topics = topics, run_GSEA = run_GSEA, species = species,
        contrast_labels = de_results$contrast_labels,
        extra = list(dds = de_results$dds, contrast_labels = de_results$contrast_labels)
    )
}


# Arguments the DE wrappers set themselves; passing one through `...` is an error.
.de_reserved_args <- c(
    'results', 'local_figures_path', 'test_type', 'gene_list_name',
    'x_column', 'y_column', 'x_group_label', 'y_group_label', 'plot_subtitle',
    'scatter_applicable', 'x_axis_label', 'up_label', 'down_label',
    'significant_genes', 'all_genes', 'local_path', 'group', 'grouping_var'
)

#' Route a DE wrapper's `...` to the plot and enrichment functions
#'
#' Each named argument goes to every target whose formals include it: plot settings to
#' [scatterplot()] / [volcano_plot()] (and so to [plot_gene_lists()]), enrichment settings to
#' [pathway_functional_analysis()] / [pathway_overrepresentation_analysis()] /
#' [pathway_GSEA_analysis()]. Unnamed, reserved and unknown arguments stop with an error, so a
#' misspelled setting is reported instead of silently ignored.
#'
#' @param dots `list(...)` from the wrapper
#'
#' @return List of `plot` and `enrichment` argument lists
#'
#' @noRd
.route_dots <- function(dots) {
    if (length(dots) == 0) return(list(plot = list(), enrichment = list()))
    arg_names <- names(dots)
    if (is.null(arg_names) || any(!nzchar(arg_names))) {
        stop('Every argument passed through `...` must be named.', call. = FALSE)
    }
    reserved <- intersect(arg_names, .de_reserved_args)
    if (length(reserved) > 0) {
        stop('Set by the function itself, so it cannot be passed: ',
             paste(reserved, collapse = ', '), call. = FALSE)
    }
    formal_names <- \(fns) setdiff(unique(unlist(map(fns, \(f) names(formals(f))))), '...')
    plot_args <- formal_names(list(scatterplot, volcano_plot))
    enrichment_args <- formal_names(list(pathway_functional_analysis,
                                         pathway_overrepresentation_analysis,
                                         pathway_GSEA_analysis))
    unknown <- setdiff(arg_names, c(plot_args, enrichment_args))
    if (length(unknown) > 0) {
        stop('Unknown argument(s): ', paste(unknown, collapse = ', '), '. `...` takes plot ',
             'settings of scatterplot() / volcano_plot() and enrichment settings of ',
             'pathway_overrepresentation_analysis() / pathway_GSEA_analysis().', call. = FALSE)
    }
    list(plot = dots[arg_names %in% plot_args],
         enrichment = dots[arg_names %in% enrichment_args])
}

#' Plots, enrichment and the standard return list for a finished DE core
#'
#' @param de_results List returned by a `*_de` core
#' @param test_type Label passed to the plot functions ('Pseudobulk', 'Wilcox', 'Bulk')
#' @param plot_defaults Wrapper-specific plot settings; routed `...` plot settings override them
#' @param dots Output of `.route_dots()`
#' @param contrast_labels Pseudobulk only: labels, plot columns and file tag for the contrast
#' @param extra Elements inserted after `results` in the returned list (pseudobulk: `dds`,
#'   `contrast_labels`)
#'
#' @return The list documented in [pseudobulk()]
#'
#' @noRd
.de_report <- function(de_results, test_type, group1, group2, cluster, path, FC_threshold,
                       p_value_threshold, plot_defaults, dots, genes_to_plot, gene_lists_to_plot,
                       run_enrichment, collapse_redundancy, topics, run_GSEA, species,
                       contrast_labels = NULL, extra = list()) {
    report <- c(
        de_results[c('all_count', 'UP_count', 'DOWN_count')],
        list(results = de_results$results),
        extra,
        list(enrichment = NULL, plots = list())
    )
    if (is.null(de_results$results)) return(.as_result(report))

    local_figures_path <- here::here(path, 'figures')
    dir.create(local_figures_path, showWarnings = FALSE, recursive = TRUE)

    # file_suffix keeps several comparisons in one path from overwriting each other's figures and
    # enrichment directories. The caller may pass it through `...`, except where a DESeq2 contrast
    # derives it (pseudobulk, bulk).
    file_suffix <- dots$plot$file_suffix
    if (!is.null(contrast_labels) && !is.null(file_suffix)) {
        stop('file_suffix is set from the contrast here; do not pass it.', call. = FALSE)
    }
    plot_args <- utils::modifyList(plot_defaults, dots$plot[setdiff(names(dots$plot), 'file_suffix')])
    enrichment_dots <- dots$enrichment[setdiff(names(dots$enrichment), 'file_suffix')]

    # Under a pseudobulk contrast, the axes, subtitle and direction labels describe the
    # comparison DESeq2 actually performed, and the file tag keeps contrasts on one cluster from
    # overwriting each other. x_column / y_column select which Avg_ columns exist to plot.
    scatter_labels <- list()
    volcano_labels <- list()
    enrichment_groups <- list(group1 = group1, group2 = group2)
    if (!is.null(contrast_labels)) {
        scatter_labels <- list(
            x_column = contrast_labels$x_column, y_column = contrast_labels$y_column,
            x_group_label = contrast_labels$x_group_label,
            y_group_label = contrast_labels$y_group_label,
            plot_subtitle = contrast_labels$subtitle,
            scatter_applicable = contrast_labels$scatter_applicable
        )
        volcano_labels <- list(
            plot_subtitle = contrast_labels$subtitle, x_axis_label = contrast_labels$volcano_x,
            up_label = contrast_labels$up_label, down_label = contrast_labels$down_label
        )
        file_suffix <- contrast_labels$file_tag
        # Label enrichment output with the contrast's own groups, like the plots
        enrichment_groups <- list(
            group1 = if (is.na(contrast_labels$denominator)) group1 else contrast_labels$denominator,
            group2 = if (is.na(contrast_labels$numerator)) group2 else contrast_labels$numerator
        )
    }

    plot_base <- list(
        results = de_results$results, group1 = group1, group2 = group2, cluster = cluster,
        local_figures_path = local_figures_path, FC_threshold = FC_threshold,
        p_value_threshold = p_value_threshold, test_type = test_type, file_suffix = file_suffix
    )
    # A plotting failure must not cost the caller the counts and results
    try_plot <- function(f, args, what) {
        tryCatch(do.call(f, args), error = function(e) {
            warning(what, ' failed for ', cluster, ': ', conditionMessage(e), call. = FALSE)
            NULL
        })
    }

    plots <- list()
    plots$scatter <- try_plot(
        scatterplot, c(plot_base, list(genes_to_plot = genes_to_plot), scatter_labels, plot_args),
        'scatterplot')
    plots$volcano <- try_plot(
        volcano_plot, c(plot_base, list(genes_to_plot = genes_to_plot), volcano_labels, plot_args),
        'volcano_plot')

    if (!is.null(gene_lists_to_plot)) {
        label_args <- c(scatter_labels, volcano_labels[setdiff(names(volcano_labels), names(scatter_labels))])
        plots$gene_lists <- try_plot(
            plot_gene_lists,
            c(plot_base, list(gene_lists_to_plot = gene_lists_to_plot), label_args, plot_args),
            'plot_gene_lists')
    }

    if (run_enrichment) {
        enrichment <- do.call(pathway_functional_analysis, c(
            list(results = de_results$results, grouping_var = cluster, path = path,
                 FC_threshold = FC_threshold, p_value_threshold = p_value_threshold),
            enrichment_groups,
            list(collapse_redundancy = collapse_redundancy, topics = topics,
                 run_GSEA = run_GSEA, species = species),
            if (!is.null(file_suffix)) list(file_suffix = file_suffix),
            enrichment_dots
        ))
        # Data here, figures under plots$enrichment
        report['enrichment'] <- list(unclass(enrichment)[setdiff(names(enrichment), 'plots')])
        plots$enrichment <- enrichment$plots
    }

    .maybe_print(plots$scatter, plots$volcano)
    report$plots <- plots
    .as_result(report)
}
