## Pathway Analysis Dispatcher Functions
## Dispatcher wrappers that the DE and marker functions call when enrichment is requested

#' Run Differential Expression Gene Functional Analysis
#'
#' Dispatcher function that performs functional pathway analysis on differential
#' expression results with ClusterProfiler (MSigDB collections), via
#' \code{pathway_functional_analysis()}.
#'
#' @param results Data frame; differential expression results containing gene names
#'   and statistics (typically from DE analysis functions)
#' @param method Character; `'ClusterProfiler'` to run the analysis, or NULL to skip it.
#'   `'Metascape'` was removed in 0.14.0 and now errors. Default NULL
#' @param ... Additional arguments passed to \code{pathway_functional_analysis()}
#'   (e.g., grouping_var, path, FC_threshold, pathways_of_interest)
#'
#' @return The result of \code{pathway_functional_analysis()}, or invisible(NULL) when
#'   `method` is NULL
#'
#' @export
run_DEG_functional_analysis <- function(results,
                                        method = NULL,
                                        ...) {
  if (is.null(method) || length(method) == 0 || isFALSE(method)) return(invisible(NULL))
  check_enrichment_method(method)
  pathway_functional_analysis(results = results, ...)
}


#' Run Gene List Overrepresentation Analysis
#'
#' Dispatcher function that performs overrepresentation analysis (enrichment) on a
#' gene list with ClusterProfiler (MSigDB collections), via
#' \code{pathway_overrepresentation_analysis()}. Tests which biological pathways/processes
#' are statistically enriched in the gene list compared to a background.
#'
#' @param genes Character vector; gene symbols to test for enrichment
#' @param method Character; `'ClusterProfiler'` to run the analysis, or NULL to skip it.
#'   `'Metascape'` was removed in 0.14.0 and now errors. Default NULL
#' @param ... Additional arguments passed to \code{pathway_overrepresentation_analysis()}
#'   (e.g., all_genes, local_path)
#'
#' @return The result of \code{pathway_overrepresentation_analysis()}, or invisible(NULL)
#'   when `method` is NULL
#'
#' @export
run_overrepresentation_analysis <- function(genes,
                                           method = NULL,
                                           ...) {
  if (is.null(method) || length(method) == 0 || isFALSE(method)) return(invisible(NULL))
  check_enrichment_method(method)
  pathway_overrepresentation_analysis(genes, ...)
}
