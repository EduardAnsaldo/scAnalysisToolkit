## Core Differential Expression Analysis Functions
## Functions that perform the statistical analysis without visualization

#' Pseudobulk Differential Expression Analysis
#'
#' Performs differential expression analysis using DESeq2 on aggregated pseudobulk
#' counts from single-cell data. Aggregates counts by biological replicate and
#' uses DESeq2's negative binomial model for statistical testing. Includes PCA
#' visualization for quality control.
#'
#' @param scRNAseq Seurat object containing single-cell RNA-seq data
#' @param comparison Character; metadata column name for comparison groups
#' @param group1 Character; pattern to match for first group (control)
#' @param group2 Character; pattern to match for second group (treatment)
#' @param cluster Character; cluster or cell type identifier. Default 'all_clusters'
#' @param path Character; output directory path. Default './'
#' @param shrink_LFC Logical; if TRUE, performs log fold change shrinkage for more accurate estimates, especially for low count genes. Default FALSE
#' @param shrink_type Character; shrinkage estimator passed to \code{DESeq2::lfcShrink}, one of
#'   'apeglm', 'ashr' or 'normal'. Default NULL, which selects 'apeglm' when no \code{contrast} is
#'   given and 'ashr' when one is, because \code{lfcShrink} rejects a contrast with 'apeglm'.
#'   Requires the corresponding package to be installed.
#' @param design_formula Formula; custom design formula for DESeq2 analysis. Default NULL (uses ~condition)
#' @param parameter_2 Character; name of the second parameter in the design formula, if applicable. Default NULL 
#' @param group1_parameter_2 Character; value of the second parameter for the first group. Default NULL
#' @param group2_parameter_2 Character; value of the second parameter for the second group. Default NULL
#' @param contrast Character vector or list; specifies the contrast for DESeq2 results. Default NULL (uses the default contrast based on the default ~condition design) See DESeq2 documentation and ?DESeq2::results for details on specifying contrasts.
#' @param FC_threshold Numeric; log2 fold change threshold for filtering. Default 0.3
#' @param p_value_threshold Numeric; adjusted p-value threshold. Default 0.05
#' @param expression_threshold_for_gene_list Numeric; minimum average normalized counts
#'   for a gene to be included in filtered gene lists. Default 20
#' @param minimum_cell_number Integer; minimum cells required per group. Default 10
#' @param genes_to_exclude Character vector of regular expressions; genes matching any
#'   pattern are excluded from analysis. Plain gene names work as literal patterns.
#'   Default c()
#' @param exclude_vdj Logical; if TRUE, also exclude VDJ (immunoglobulin and T-cell
#'   receptor) genes. Default FALSE
#' @param group_column Character or NULL; a metadata column whose values are exactly `group1` /
#'   `group2`. When set, cells are selected and each sample is assigned to a group from this column,
#'   so sample names need not contain the group labels. NULL (default) matches the group labels inside
#'   the `comparison` values.
#' @param species `"mouse"` or `"human"`; selects the gene-description table and the sex-chromosome
#'   genes. Default `getOption("scAnalysisToolkit.species", "mouse")`
#'
#' @return List with elements:
#'   \item{all_count}{Integer; number of significant DEGs}
#'   \item{UP_count}{Integer; number of upregulated genes}
#'   \item{DOWN_count}{Integer; number of downregulated genes}
#'   \item{results}{Data frame; complete DE results with gene annotations and counts. With
#'     \code{parameter_2} set, this also carries per-stratum average count columns
#'     (\code{Avg_<stratum>} and \code{Avg_<group>_<stratum>})}
#'   \item{dds}{The fitted DESeqDataSet}
#'   \item{contrast_labels}{List; the plot labels describing the comparison the contrast
#'     encodes, as returned by the internal \code{de_contrast_labels}}
#'
#' @export
pseudobulk_de <- function(scRNAseq, comparison, group1, group2, cluster = 'all_clusters',
                          path = './', shrink_LFC = FALSE, design_formula = NULL, parameter_2 = NULL,
                          group1_parameter_2 = NULL, group2_parameter_2 = NULL, contrast = NULL,
                          shrink_type = NULL, FC_threshold = 0.3, p_value_threshold = 0.05,
                          expression_threshold_for_gene_list = 20, minimum_cell_number = 10,
                          genes_to_exclude = c(), exclude_vdj = FALSE, group_column = NULL,
                          species = getOption("scAnalysisToolkit.species", "mouse")) {
    info <- species_info(species)

    # Keep the two groups' cells: by exact group_column value, or by matching the group labels
    # inside the sample (comparison) values
    if (!is.null(group_column)) {
        in_groups <- as.character(scRNAseq[[group_column, drop = TRUE]]) %in% c(group1, group2)
        scRNAseq <- subset(scRNAseq, cells = colnames(scRNAseq)[in_groups])
    } else {
        scRNAseq <- subset(scRNAseq, subset = (str_detect(!!as.name(comparison), group1) | str_detect(!!as.name(comparison), group2)))
    }

    message('Cluster: ', cluster)

    group1 <- stringr::fixed(group1)
    group2 <- stringr::fixed(group2)

    Idents(scRNAseq) <- comparison

    # Check there are enough cells
    cell_validation <- validate_cell_counts(scRNAseq, group_column %||% comparison, group1, group2,
                                            minimum_cell_number, exact = !is.null(group_column))

    message('Number of cells in group 1: ', cell_validation$n_group1)
    message('Number of cells in group 2: ', cell_validation$n_group2)

    if (!cell_validation$valid) {
        warning(cell_validation$message)
        return(list(
            all_count = cell_validation$message,
            UP_count = cell_validation$message,
            DOWN_count = cell_validation$message,
            results = NULL
        ))
    }

    # Aggregate counts
    counts <- AggregateExpression(scRNAseq, group.by = c(comparison, parameter_2),
                                  assays = 'RNA', slot = 'counts', return.seurat = FALSE)

    counts <- counts$RNA |>
        as.data.frame() |>
        rownames_to_column('genes') |>
        as_tibble()

    # Exclude requested genes (regex patterns and/or VDJ defaults)
    excluded <- match_genes_to_exclude(counts$genes, genes_to_exclude, exclude_vdj)
    if (any(excluded)) {
        message('Excluding ', sum(excluded), ' genes matching exclusion patterns')
    }
    counts <- counts |>
        filter(!excluded) |>
        column_to_rownames('genes')

    # Generate sample level metadata
    colData <- data.frame(samples = colnames(counts))
    colData <- colData |> mutate(samples = fct(.data$samples, levels = colnames(counts)))

    if (!is.null(parameter_2)) {
        colData <- colData  |> separate_wider_delim(cols = 'samples', delim = '_', names = c('samples', parameter_2))
        colData <- colData |> mutate(!!parameter_2 := fct(!!as.name(parameter_2), levels = c(group1_parameter_2, group2_parameter_2)))

        # Remove parameter_2 values from counts column names
        counts <- counts |>
            rename_with(~ str_remove(.x, paste0('_', group1_parameter_2, '$', '|_', group2_parameter_2, '$')), everything())
    }

    if (!is.null(group_column)) {
        # Look each sample's group up in the metadata. AggregateExpression() writes '_' in group
        # names as '-', so normalise the sample values the same way before matching.
        sample_groups <- scRNAseq@meta.data |>
            distinct(sample = str_replace_all(as.character(.data[[comparison]]), '_', '-'),
                     group = as.character(.data[[group_column]]))
        mixed <- unique(sample_groups$sample[duplicated(sample_groups$sample)])
        if (length(mixed) > 0) {
            stop('These samples have cells in both groups of `', group_column, '`: ',
                 paste(mixed, collapse = ', '), call. = FALSE)
        }
        colData <- colData |>
            mutate(condition = sample_groups$group[match(as.character(.data$samples), sample_groups$sample)])
    } else {
        colData <- colData |> mutate(condition = ifelse(grepl(str_replace_all(as.character(group1), '_', '-'), .data$samples), group1, group2))
    }
    colData <- colData |> mutate(condition = fct(.data$condition, levels = c(group1, group2)))

    .deseq2_de(counts, colData, group1, group2, cluster, path, test_label = 'pseudobulk',
               pca_label = 'Pseudobulk', design_formula = design_formula, parameter_2 = parameter_2,
               group1_parameter_2 = group1_parameter_2, group2_parameter_2 = group2_parameter_2,
               contrast = contrast, shrink_LFC = shrink_LFC, shrink_type = shrink_type,
               FC_threshold = FC_threshold, p_value_threshold = p_value_threshold,
               expression_threshold_for_gene_list = expression_threshold_for_gene_list, info = info)
}


#' Wilcoxon Differential Expression Analysis
#'
#' Performs differential expression analysis with Seurat's \code{FindMarkers()} Wilcoxon rank-sum
#' test on the SCT or RNA assay, and adds per-group average expression (CPM) for the plots.
#'
#' @param scRNAseq Seurat object containing single-cell RNA-seq data
#' @param comparison Character; metadata column name for comparison groups
#' @param group1 Character; pattern to match for first group (control)
#' @param group2 Character; pattern to match for second group (treatment)
#' @param assay Character; `'SCT'` (default) or `'RNA'`. SCT tests the SCTransform data and takes
#'   CPMs from the SCT counts; RNA tests the log-normalised RNA data and takes CPMs from the RNA
#'   counts.
#' @param is_integrated_subset Logical; SCT only. If TRUE, skips UMI recorrection
#'   (\code{recorrect_umi = FALSE}) for subsets of an SCT-integrated object. Default FALSE
#' @param cluster Character; cluster or cell type identifier. Default 'all_clusters'
#' @param path Character; output directory path. Default './'
#' @param FC_threshold Numeric; log2 fold change threshold for filtering. Default 0.3
#' @param p_value_threshold Numeric; adjusted p-value threshold. Default 0.05
#' @param min_fraction Numeric; minimum fraction of cells expressing a gene. Default 0.01
#' @param minimum_cell_number Integer; minimum cells required per group. Default 30
#' @param exclude_sex_chr_genes Logical; if TRUE, removes sex chromosome genes (Xist, Ddx3y, ... for
#'   the chosen species) from results to avoid false positives from sex imbalance. Default FALSE
#' @param genes_to_exclude Character vector of regular expressions; genes matching any
#'   pattern are excluded from results. Plain gene names work as literal patterns.
#'   Default c()
#' @param exclude_vdj Logical; if TRUE, also exclude VDJ (immunoglobulin and T-cell
#'   receptor) genes. Default FALSE
#' @param species `"mouse"` or `"human"`; selects the gene-description table and the sex-chromosome
#'   genes. Default `getOption("scAnalysisToolkit.species", "mouse")`
#'
#' @return List with elements:
#'   \item{all_count}{Integer; number of significant DEGs}
#'   \item{UP_count}{Integer; number of upregulated genes}
#'   \item{DOWN_count}{Integer; number of downregulated genes}
#'   \item{results}{Data frame; complete DE results with gene annotations and CPMs}
#'
#' @export
DEG_FindMarkers_de <- function(scRNAseq, comparison, group1, group2, assay = c('SCT', 'RNA'),
                               is_integrated_subset = FALSE, cluster = 'all_clusters', path = './',
                               FC_threshold = 0.3, p_value_threshold = 0.05, min_fraction = 0.01,
                               minimum_cell_number = 30, exclude_sex_chr_genes = FALSE,
                               genes_to_exclude = c(), exclude_vdj = FALSE,
                               species = getOption("scAnalysisToolkit.species", "mouse")) {
    assay <- match.arg(assay)
    info <- species_info(species)

    # Set Paths
    gene_lists_path <- here::here(path, 'gene_lists')
    dir.create(gene_lists_path, showWarnings = FALSE, recursive = TRUE)

    message('Cluster: ', cluster)

    group1 <- stringr::fixed(group1)
    group2 <- stringr::fixed(group2)

    Idents(scRNAseq) <- comparison

    # Check there are enough cells
    cell_validation <- validate_cell_counts(scRNAseq, comparison, group1, group2, minimum_cell_number)

    message('Number of cells in group 1: ', cell_validation$n_group1)
    message('Number of cells in group 2: ', cell_validation$n_group2)

    if (!cell_validation$valid) {
        warning(cell_validation$message)
        return(list(
            all_count = cell_validation$message,
            UP_count = cell_validation$message,
            DOWN_count = cell_validation$message,
            results = NULL
        ))
    }

    # Run the Wilcoxon test. UMI recorrection only exists for SCT.
    results <- if (assay == 'SCT') {
        FindMarkers(object = scRNAseq, ident.1 = group1, ident.2 = group2,
                    assay = 'SCT', slot = 'data', test.use = 'wilcox',
                    recorrect_umi = !is_integrated_subset, min.pct = min_fraction)
    } else {
        FindMarkers(object = scRNAseq, ident.1 = group1, ident.2 = group2,
                    assay = 'RNA', slot = 'data', test.use = 'wilcox',
                    min.pct = min_fraction)
    }

    # Per-group CPMs for the scatterplot axes
    group_cpm <- if (assay == 'SCT') {
        AggregateExpression(scRNAseq, group.by = c(comparison), assays = 'SCT', slot = 'counts')$SCT |>
            as.data.frame() |>
            mutate(across(where(is.numeric), ~ .x / sum(.x) * 1e6))
    } else {
        AggregateExpression(scRNAseq, group.by = c(comparison), assays = 'RNA', return.seurat = TRUE,
                            normalization.method = 'RC', scale.factor = 1e6) |>
            GetAssayData(assay = 'RNA', layer = 'data') |>
            as.data.frame()
    }
    counts_CPM <- group_cpm |>
        rownames_to_column(var = 'genes') |>
        rename(
            !!paste0('Avg_', group2) := all_of(as.character(group2) |> str_replace_all('_', '-')),
            !!paste0('Avg_', group1) := all_of(as.character(group1) |> str_replace_all('_', '-'))
        )

    # Seurat's avg_log2FC is ident.1 (group1) over ident.2; flip it so positive means up in group2
    results <- results |>
        rownames_to_column('genes') |>
        rename(
            log2FoldChange = "avg_log2FC",
            padj = "p_val_adj",
            pvalue = "p_val"
        ) |>
        mutate(log2FoldChange = .data$log2FoldChange * -1) |>
        .annotate_de_results(info, counts_CPM)

    # Remove sex chromosome genes if requested
    if (exclude_sex_chr_genes) {
        n_removed <- sum(results$genes %in% info$sex_chr_genes)
        if (n_removed > 0) {
            message('Removing ', n_removed, ' sex chromosome genes from results')
        }
        results <- results |> filter(!.data$genes %in% info$sex_chr_genes)
    }

    # Exclude requested genes (regex patterns and/or VDJ defaults)
    excluded <- match_genes_to_exclude(results$genes, genes_to_exclude, exclude_vdj)
    if (any(excluded)) {
        message('Removing ', sum(excluded), ' genes matching exclusion patterns from results')
    }
    results <- results |> filter(!excluded)

    counts <- .write_de_tables(results, gene_lists_path, cluster, 'Wilcox', group1, group2,
                               FC_threshold, p_value_threshold)
    c(counts, list(results = results))
}


#' Bulk RNA-seq Differential Expression Analysis
#'
#' Performs differential expression analysis using DESeq2 on bulk RNA-seq count data, with the
#' same engine, designs, contrasts and shrinkage as [pseudobulk_de()]. Includes PCA visualization
#' for quality control. Requires at least 2 biological replicates per group.
#'
#' @inheritParams pseudobulk_de
#' @param counts_table Data frame; count matrix with genes as rows and samples as columns,
#'   must include a 'genes' column
#' @param group1 Character; first group (control). Matched inside the sample names, or equal to a
#'   value of `group_column` when that is set
#' @param group2 Character; second group (treatment), matched like `group1`
#' @param cluster Character; identifier for the dataset. Default ''
#' @param sample_info Data frame or NULL; one row per sample, with a `samples` column matching the
#'   column names of `counts_table` and any covariates (group, sex, batch, ...). Its columns can be
#'   used by `group_column`, `parameter_2`, `design_formula` and `contrast`. Default NULL
#' @param group_column Character or NULL; a `sample_info` column whose values are exactly `group1` /
#'   `group2`. Samples in neither group are dropped. NULL (default) matches the group labels inside
#'   the sample names.
#' @param design_formula Formula; custom design formula. Variables other than `condition` must be
#'   columns of `sample_info`. Default NULL (uses ~condition)
#' @param parameter_2 Character; name of a second factor, a column of `sample_info`. Default NULL
#'
#' @return List with elements:
#'   \item{all_count}{Integer; number of significant DEGs}
#'   \item{UP_count}{Integer; number of upregulated genes}
#'   \item{DOWN_count}{Integer; number of downregulated genes}
#'   \item{results}{Data frame; complete DE results with gene annotations and counts}
#'   \item{dds}{The fitted DESeqDataSet}
#'   \item{contrast_labels}{List; the plot labels describing the comparison the contrast encodes}
#'
#' @export
bulk_analysis_de <- function(counts_table, group1, group2, cluster = '', path = './',
                             sample_info = NULL, group_column = NULL, shrink_LFC = FALSE,
                             design_formula = NULL, parameter_2 = NULL, group1_parameter_2 = NULL,
                             group2_parameter_2 = NULL, contrast = NULL, shrink_type = NULL,
                             FC_threshold = 0.3, p_value_threshold = 0.05,
                             expression_threshold_for_gene_list = 20, genes_to_exclude = c(),
                             exclude_vdj = FALSE,
                             species = getOption("scAnalysisToolkit.species", "mouse")) {
    info <- species_info(species)

    message('Cluster: ', cluster)

    group1 <- stringr::fixed(group1)
    group2 <- stringr::fixed(group2)

    counts <- tibble(counts_table) |> column_to_rownames('genes')

    # Exclude requested genes (regex patterns and/or VDJ defaults)
    excluded <- match_genes_to_exclude(rownames(counts), genes_to_exclude, exclude_vdj)
    if (any(excluded)) {
        message('Excluding ', sum(excluded), ' genes matching exclusion patterns')
    }
    counts <- counts[!excluded, , drop = FALSE]

    # Sample table: covariates from sample_info, group from group_column or the sample names
    colData <- data.frame(samples = colnames(counts))
    if (!is.null(sample_info)) {
        if (!'samples' %in% names(sample_info)) {
            stop('`sample_info` needs a `samples` column matching the count columns.', call. = FALSE)
        }
        sample_info <- sample_info |> mutate(samples = as.character(.data$samples))
        unmatched <- c(setdiff(colData$samples, sample_info$samples), setdiff(sample_info$samples, colData$samples))
        if (length(unmatched) > 0) {
            stop('Samples present in only one of `counts_table` and `sample_info`: ',
                 paste(unmatched, collapse = ', '), call. = FALSE)
        }
        colData <- colData |> left_join(sample_info, by = 'samples')
    } else {
        needs_table <- c(parameter_2, group_column,
                         setdiff(if (!is.null(design_formula)) all.vars(design_formula), 'condition'))
        if (length(needs_table) > 0) {
            stop('`', paste(needs_table, collapse = '`, `'), '` must be a column of `sample_info`; ',
                 'pass a sample table to use it.', call. = FALSE)
        }
    }

    if (!is.null(group_column)) {
        in_groups <- as.character(colData[[group_column]]) %in% c(group1, group2)
        counts <- counts[, in_groups, drop = FALSE]
        colData <- colData[in_groups, , drop = FALSE] |>
            mutate(condition = as.character(.data[[group_column]]))
    } else {
        colData <- colData |> mutate(condition = ifelse(grepl(group1, .data$samples), group1, group2))
    }
    colData <- colData |> mutate(condition = fct(.data$condition, levels = c(group1, group2)))

    .deseq2_de(counts, colData, group1, group2, cluster, path, test_label = 'bulk',
               pca_label = 'Bulk', design_formula = design_formula, parameter_2 = parameter_2,
               group1_parameter_2 = group1_parameter_2, group2_parameter_2 = group2_parameter_2,
               contrast = contrast, shrink_LFC = shrink_LFC, shrink_type = shrink_type,
               FC_threshold = FC_threshold, p_value_threshold = p_value_threshold,
               expression_threshold_for_gene_list = expression_threshold_for_gene_list, info = info)
}


#' Add gene descriptions and per-group average expression to a DE results table
#'
#' @param results Data frame with a `genes` column
#' @param info List from `species_info()`
#' @param expression_table Data frame of per-group averages with a `genes` column
#'
#' @return `results` with `description` and the expression columns joined on
#'
#' @noRd
.annotate_de_results <- function(results, info, expression_table) {
    results |>
        left_join(y = unique(info$gene_annotations[, c('gene_name', 'description')]),
                  by = c('genes' = 'gene_name')) |>
        left_join(y = expression_table, by = 'genes')
}

#' Filter DE results, write the three gene-list CSVs and count the DEGs
#'
#' Shared by the pseudobulk, Wilcoxon and bulk cores. Writes, into `gene_lists_path`:
#' `ALL_GENES_DEG_Analysis_<cluster>_<test>_<g2>_vs_<g1><file_tag>_.csv` (every tested gene),
#' and `DEG_UP_in_<g2>_...` / `DEG_DOWN_in_<g2>_...` (the significant genes in each direction).
#'
#' @param results Annotated DE results (`genes`, `log2FoldChange`, `padj`, ...)
#' @param gene_lists_path Directory for the CSVs
#' @param cluster,test_label,group1,group2 Pieces of the file names
#' @param FC_threshold,p_value_threshold Significance cut-offs
#' @param file_tag Contrast-specific filename suffix (pseudobulk); '' otherwise
#' @param expression_columns,expression_threshold Optional: also require one of these two
#'   average-expression columns to exceed the threshold (DESeq2 paths)
#'
#' @return List of `all_count`, `UP_count`, `DOWN_count`
#'
#' @noRd
.write_de_tables <- function(results, gene_lists_path, cluster, test_label, group1, group2,
                             FC_threshold, p_value_threshold, file_tag = '',
                             expression_columns = NULL, expression_threshold = NULL) {
    results_filtered <- results |>
        filter(.data$padj < p_value_threshold,
               .data$log2FoldChange >= FC_threshold | .data$log2FoldChange <= -1 * FC_threshold)
    if (!is.null(expression_columns)) {
        results_filtered <- results_filtered |>
            filter(.data[[expression_columns[2]]] > expression_threshold |
                   .data[[expression_columns[1]]] > expression_threshold)
    }
    results_filtered <- results_filtered |> arrange(.data$padj)

    results_filtered_UP <- filter(results_filtered, .data$log2FoldChange >= FC_threshold)
    results_filtered_DOWN <- filter(results_filtered, .data$log2FoldChange <= -1 * FC_threshold)

    csv_name <- function(prefix) {
        paste0(paste(c(prefix, cluster, test_label, as.character(group2), 'vs', as.character(group1)),
                     collapse = '_'), file_tag, '_.csv')
    }
    write.csv(results |> arrange(.data$padj),
              file = here::here(gene_lists_path, csv_name('ALL_GENES_DEG_Analysis')))
    write.csv(results_filtered_UP |> arrange(.data$padj, desc(.data$log2FoldChange)),
              file = here::here(gene_lists_path, csv_name(c('DEG_UP_in', as.character(group2)))))
    write.csv(results_filtered_DOWN |> arrange(.data$padj, .data$log2FoldChange),
              file = here::here(gene_lists_path, csv_name(c('DEG_DOWN_in', as.character(group2)))))

    list(
        all_count = nrow(results_filtered),
        UP_count = nrow(results_filtered_UP),
        DOWN_count = nrow(results_filtered_DOWN)
    )
}


#' Shared DESeq2 engine for the pseudobulk and bulk cores
#'
#' Everything after the count matrix and sample table exist: the replicate check, the design and
#' reference levels, the gene filter, contrast labelling, the PCA, `DESeq()`, shrinkage and
#' results, per-group and per-stratum averages, and the gene-list CSVs.
#'
#' @param counts Genes x samples count table (row names are genes), exclusions already applied
#' @param colData Sample table: `samples`, `condition` (factor with levels `group1`, `group2`) and
#'   any covariates, one row per column of `counts`, in the same order
#' @param test_label,pca_label Pieces of the output file names (`'pseudobulk'` / `'Pseudobulk'`,
#'   `'bulk'` / `'Bulk'`)
#' @param info List from `species_info()`
#'
#' @return List of the counts, `results`, `dds` and `contrast_labels`, or the failure list
#'
#' @noRd
.deseq2_de <- function(counts, colData, group1, group2, cluster, path, test_label, pca_label,
                       design_formula, parameter_2, group1_parameter_2, group2_parameter_2,
                       contrast, shrink_LFC, shrink_type, FC_threshold, p_value_threshold,
                       expression_threshold_for_gene_list, info) {
    gene_lists_path <- here::here(path, 'gene_lists')
    dir.create(gene_lists_path, showWarnings = FALSE, recursive = TRUE)

    message('Group 1 replicates: ', nrow(colData |> filter(.data$condition == group1)))
    message('Group 2 replicates: ', nrow(colData |> filter(.data$condition == group2)))

    # Check for sufficient replicates
    if ((length(unique(colData$condition)) != 2) |
        (nrow(colData |> filter(.data$condition == group1)) < 2) |
        (nrow(colData |> filter(.data$condition == group2)) < 2)) {
        warning('Not enough biological replicates per group (minimum 2 per group required)')
        return(list(
            all_count = 'Not enough biological replicates per group',
            UP_count = 'Not enough biological replicates per group',
            DOWN_count = 'Not enough biological replicates per group',
            results = NULL
        ))
    }

    # Create DESeq2 object
    if (!is.null(design_formula)) {
        dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts,
                                      colData = colData,
                                      design = design_formula)    
    } else {
        dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts,
                                  colData = colData,
                                  design = ~condition)
    }

    # Set the order of the condition factor to ensure correct reference level
    dds$condition <- factor(dds$condition, levels = c(group1, group2))

    if (!is.null(parameter_2)) {
        dds[[parameter_2]] <- factor(dds[[parameter_2]], levels = c(group1_parameter_2, group2_parameter_2))
    }

    # Filter genes with less than 10 counts in at least n replicates, where n is the size of the smallest group
    smallestGroupSize <- min(nrow(colData |> filter(.data$condition == group1)),
                             nrow(colData |> filter(.data$condition == group2)))
    keep <- rowSums(DESeq2::counts(dds) >= 10) >= smallestGroupSize
    dds <- dds[keep,]

    # Work out what comparison the contrast actually encodes, for plot labels, the gene-list
    # expression filter, and output filenames. Everything is read off dds: design() gives the
    # terms and colData() gives each variable's levels with the reference first, both available
    # before DESeq() is run.
    contrast_labels <- de_contrast_labels(dds = dds, contrast = contrast)
    file_tag <- contrast_labels$file_tag

    # DESeq2 QC
    rld <- DESeq2::rlog(dds, blind = TRUE)
    local_figures_path <- here::here(path, 'figures')
    dir.create(local_figures_path, showWarnings = FALSE, recursive = TRUE)

    DESeq2::plotPCA(rld, ntop = 500, intgroup = 'condition')
    ggsave(filename = paste0(pca_label, '_PCA_', cluster, file_tag, '.pdf'), path = local_figures_path)

    PCA_table <- DESeq2::plotPCA(rld, ntop = 500, intgroup = 'condition', returnData = TRUE)
    write.csv(PCA_table, file = here::here(path, paste0(paste(paste0('PCA_', test_label), cluster, group2, 'vs', group1, sep = '_'), file_tag, '_.csv')))

    # Run DESeq2
    dds <- DESeq2::DESeq(dds)

    # Now that the coefficients exist, check the contrast actually names some of them. Fails with
    # the available names rather than letting DESeq2 raise a bare error further down.
    validate_contrast_coefs(contrast, dds)

    # Pick the shrinkage estimator. lfcShrink() does accept a contrast, but its type='apeglm'
    # branch refuses one -- "type='apeglm' shrinkage only for use with 'coef'" -- and only ever
    # passes coef through to apeglm::apeglm(). That is DESeq2's own restriction, not a limit of
    # apeglm. ashr takes an arbitrary contrast (including the list form) because it shrinks from
    # the LFC and its standard error; type='normal' refuses interaction designs entirely.
    if (shrink_LFC && is.null(shrink_type)) {
        shrink_type <- if (is.null(contrast)) 'apeglm' else 'ashr'
    }
    if (shrink_LFC) {
        rlang::check_installed(
            if (shrink_type == 'ashr') 'ashr' else shrink_type,
            reason = paste0("for log fold change shrinkage (shrink_LFC = TRUE, type = '",
                            shrink_type, "')")
        )
        if (shrink_type == 'apeglm' && !is.null(contrast)) {
            stop("shrink_type = 'apeglm' cannot be combined with a custom contrast; ",
                 "DESeq2::lfcShrink() rejects it. Use shrink_type = 'ashr' (the default when a ",
                 "contrast is supplied) or 'normal'.", call. = FALSE)
        }
    }

    # Generate results object
    if (!is.null(contrast)) {
        # Optionally, perform log fold change shrinkage for more accurate estimates, especially for low count genes
        if (shrink_LFC) {
            results <- DESeq2::lfcShrink(dds, contrast = contrast, type = shrink_type) |> as.data.frame()
        } else {
            results <- DESeq2::results(dds, contrast = contrast, alpha = p_value_threshold) |> as.data.frame()
        }
    } else {
        # Optionally, perform log fold change shrinkage for more accurate estimates, especially for low count genes
        if (shrink_LFC) {
            # Shrink the condition coefficient by name; a custom design_formula can put something
            # else in position 2, so do not assume coef = 2.
            condition_coef <- make.names(paste0('condition_', as.character(group2), '_vs_',
                                                as.character(group1)))
            coef_to_shrink <- if (condition_coef %in% DESeq2::resultsNames(dds)) condition_coef else 2
            results <- DESeq2::lfcShrink(dds, coef = coef_to_shrink, type = shrink_type) |> as.data.frame()
        } else {
            results <- DESeq2::results(dds, alpha = p_value_threshold) |> as.data.frame()
        }
    }

    # Get Normalized Counts
    normalized_counts_matrix <- DESeq2::counts(dds, normalized = TRUE)
    # Group averages from each sample's condition, so any sample naming works
    group_mean <- function(group) {
        unname(apply(normalized_counts_matrix[, colData$condition == as.character(group), drop = FALSE], 1, mean))
    }
    normalized_counts <- normalized_counts_matrix |>
        as.data.frame() |>
        rownames_to_column('genes') |>
        as_tibble() |>
        mutate(
            !!paste0('Avg_', group2) := group_mean(group2),
            !!paste0('Avg_', group1) := group_mean(group1)
        )

    # Add per-stratum averages so the scatterplot can show the groups the contrast actually
    # compared. Derived from colData rather than from parameter_2, so the columns exist for
    # whichever variable de_contrast_labels() names -- and colData is the only remaining source of
    # the sample -> stratum mapping anyway, since the stratum suffix was stripped off the count
    # column names above.
    # Only discrete columns qualify: as.factor() on a continuous covariate would make one
    # "stratum" per unique value.
    # Only the second factor and the design's own variables: a bulk sample table can carry other
    # columns (the group column, unrelated covariates) whose averages would clutter the results or
    # collide with the Avg_<group> columns.
    stratum_vars <- names(select(colData, where(is.factor) | where(is.character),
                                 -any_of(c('samples', 'condition'))))
    stratum_vars <- intersect(stratum_vars, c(parameter_2, all.vars(DESeq2::design(dds))))
    if (length(stratum_vars)) {
        avg_columns <- list()
        # as.character() matters: samples may be a factor, and indexing a matrix with a factor
        # selects by integer code rather than by column name
        sample_names <- as.character(colData$samples)
        for (v in stratum_vars) {
            strata <- levels(as.factor(colData[[v]]))
            for (stratum in strata) {
                stratum_samples <- sample_names[colData[[v]] == stratum]
                avg_columns[[paste0('Avg_', stratum)]] <-
                    rowMeans(normalized_counts_matrix[, stratum_samples, drop = FALSE])
            }
            for (group in levels(as.factor(colData$condition))) {
                for (stratum in strata) {
                    cell_samples <- sample_names[colData$condition == group &
                                                 colData[[v]] == stratum]
                    if (length(cell_samples) == 0) next
                    avg_columns[[paste0('Avg_', group, '_', stratum)]] <-
                        rowMeans(normalized_counts_matrix[, cell_samples, drop = FALSE])
                    # the other orientation, for a contrast on v stratified by condition
                    avg_columns[[paste0('Avg_', stratum, '_', group)]] <-
                        avg_columns[[paste0('Avg_', group, '_', stratum)]]
                }
            }
        }
        normalized_counts <- bind_cols(normalized_counts, as_tibble(avg_columns))
    }

    # Add gene annotations
    results <- results |>
        rownames_to_column('genes') |>
        .annotate_de_results(info, normalized_counts)

    # Filter on the two groups the contrast actually compared, so the reported counts and gene
    # lists describe the same comparison as the plots. file_tag keeps different contrasts on the
    # same cluster from overwriting each other's CSVs; it is '' for the default design.
    filter_columns <- c(contrast_labels$x_column, contrast_labels$y_column)
    if (!all(filter_columns %in% names(results))) {
        filter_columns <- c(paste0('Avg_', group1), paste0('Avg_', group2))
    }
    counts <- .write_de_tables(results, gene_lists_path, cluster, test_label, group1, group2,
                               FC_threshold, p_value_threshold, file_tag = file_tag,
                               expression_columns = filter_columns,
                               expression_threshold = expression_threshold_for_gene_list)

    c(counts, list(results = results, dds = dds, contrast_labels = contrast_labels))
}
