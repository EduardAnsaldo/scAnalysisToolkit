## Printing and reporting
## Analysis functions compute, save their files and return every figure under `plots`; they print
## nothing unless options(scAnalysisToolkit.print_plots = TRUE). The notebook decides what is
## shown with show_plots() (one chunk) or report_plots() (headings + chunks for nested results).

#' Print figures only when printing at call time is switched on
#'
#' @param ... Plot objects (NULLs are skipped)
#'
#' @return NULL (invisibly)
#'
#' @noRd
.maybe_print <- function(...) {
    if (isTRUE(getOption('scAnalysisToolkit.print_plots', FALSE))) {
        walk(compact(list(...)), print)
    }
    invisible(NULL)
}

# Results are plain lists with a class, so printing one lists its contents instead of drawing (or
# dumping) every figure it carries
.as_result <- function(x) structure(x, class = c('sat_result', 'list'))

#' Print a summary of an analysis result
#'
#' Lists the data elements of a result and the paths of the figures under its `plots`, rather
#' than drawing them. Draw figures with [show_plots()].
#'
#' @param x A result returned by a figure-producing scAnalysisToolkit function
#' @param ... Unused
#'
#' @return `x`, invisibly
#'
#' @export
print.sat_result <- function(x, ...) {
    data <- setdiff(names(x), 'plots')
    describe <- function(el) {
        if (is.null(el)) return('NULL')
        if (is.data.frame(el)) return(paste0(class(el)[1], ' [', nrow(el), ' x ', ncol(el), ']'))
        if (is.atomic(el) && length(el) <= 6) return(paste(el, collapse = ', '))
        class(el)[1]
    }
    cat('<scAnalysisToolkit result>\n')
    if (length(data)) {
        cat('Data:\n')
        walk(data, \(nm) cat('  $', nm, ': ', describe(x[[nm]]), '\n', sep = ''))
    }
    figures <- plot_names(x)
    cat('Figures (show_plots(x, which)):\n')
    if (length(figures)) cat(paste0('  ', figures, collapse = '\n'), '\n', sep = '') else cat('  none\n')
    invisible(x)
}

.plot_classes <- c('gg', 'ggplot', 'patchwork', 'Heatmap', 'HeatmapList', 'gtable', 'grob',
                   'recordedplot', 'htmlwidget')

.is_plot <- function(x) inherits(x, .plot_classes)

# A node is a result (a leaf for reporting) when it carries `plots` or is an analysis result
# without figures (a failed DE comparison), or when it is itself a plot.
.is_result <- function(x) {
    .is_plot(x) || (is.list(x) && any(c('plots', 'all_count', 'fit_error') %in% names(x)))
}

# Named list of path -> plot for one result: the figures under its `plots`, depth first
.flatten_plots <- function(x, prefix = character()) {
    if (.is_plot(x)) {
        return(setNames(list(x), paste(prefix, collapse = '/')))
    }
    if (!is.list(x) || is.null(names(x))) return(list())
    unlist(unname(purrr::imap(x, \(child, nm) .flatten_plots(child, c(prefix, nm)))), recursive = FALSE)
}

.result_plots <- function(result) {
    if (.is_plot(result)) return(list(plot = result))
    .flatten_plots(result$plots)
}

# Glob patterns -> logical over figure paths. `*` matches within one path level, `**` across
# levels, and a pattern naming a branch selects everything under it ('enrichment' covers
# 'enrichment/up/bar').
.match_paths <- function(paths, patterns) {
    if (is.null(patterns)) return(rep(TRUE, length(paths)))
    regexes <- map_chr(patterns, \(p) {
        p <- gsub('([.+^$(){}|\\[\\]\\\\])', '\\\\\\1', p)
        p <- gsub('\\*\\*', '\001', p)
        p <- gsub('\\*', '[^/]*', p)
        paste0('^', gsub('\001', '.*', p), '(/.*)?$')
    })
    Reduce(`|`, map(regexes, \(r) grepl(r, paths)), rep(FALSE, length(paths)))
}

.select_plots <- function(result, which = NULL, exclude = NULL) {
    all_plots <- .result_plots(result)
    selected <- .match_paths(names(all_plots), which)
    if (!is.null(exclude)) selected <- selected & !.match_paths(names(all_plots), exclude)
    all_plots[selected]
}

#' List the figures an analysis result carries
#'
#' Every figure-producing function in the package returns its figures under a `plots` element.
#' `plot_names()` lists their paths, which is what [show_plots()] and [report_plots()] select on.
#'
#' @param x A result with a `plots` element, a single plot, or a (nested) named list of results,
#'   e.g. `de[[cell_type]][[contrast]]`
#'
#' @return Character vector of figure paths, e.g. `"volcano"`, `"enrichment/up/bar"`,
#'   `"enrichment/up/redundancy/topics/lipid/genes"`. For a list of results the paths are prefixed
#'   with the list names (`"T cells/KO vs WT/volcano"`).
#'
#' @examples
#' \dontrun{
#' res <- pseudobulk(seurat, 'Samples', 'WT', 'KO', run_pathway_enrichment = TRUE)
#' plot_names(res)
#' }
#'
#' @export
plot_names <- function(x) {
    if (.is_result(x)) return(names(.result_plots(x)))
    if (!is.list(x) || is.null(names(x))) return(character())
    unlist(unname(purrr::imap(x, \(child, nm) {
        child_names <- plot_names(child)
        if (length(child_names)) paste(nm, child_names, sep = '/') else character()
    })))
}

#' Print selected figures from analysis results
#'
#' Prints the figures whose paths (see [plot_names()]) match `which` and not `exclude`, in order.
#' Works on one result or on a (nested) named list of results, so one call can show the volcano of
#' every cell type. Use it in an ordinary chunk; set `layout-ncol` on the chunk to tile figures.
#'
#' @param x A result with a `plots` element, a single plot, or a (nested) named list of results
#' @param which Character vector of path patterns, or NULL (default) for every figure. `*` matches
#'   within one path level, `**` across levels, and a branch name selects everything under it:
#'   `"volcano"`, `"enrichment/*/bar"`, `"enrichment/up/redundancy"`, `"**/topics/lipid/*"`.
#' @param exclude Character vector of path patterns to leave out. Default NULL
#' @param interactive Logical; show redundancy networks as interactive plotly widgets instead of
#'   the static ggplot. Widgets are returned (and so rendered) after the static figures of the
#'   chunk. Needs `plotly` and `htmltools`. Default FALSE
#'
#' @return Invisibly, the named list of figures shown; or, when `interactive = TRUE` selected a
#'   network, an `htmltools::tagList` of the widgets (visibly, so the chunk renders them)
#'
#' @examples
#' \dontrun{
#' show_plots(res, 'volcano')
#' show_plots(res, c('volcano', 'enrichment/*/redundancy/clusters'))
#' show_plots(de[c('T cells', 'B cells')], 'volcano')
#' show_plots(res, exclude = 'scatter')
#' }
#'
#' @export
show_plots <- function(x, which = NULL, exclude = NULL, interactive = FALSE) {
    if (!.is_result(x)) {
        if (!is.list(x)) stop('`x` must be an analysis result, a plot, or a list of results.', call. = FALSE)
        shown <- map(x, \(child) show_plots(child, which, exclude, interactive))
        widgets <- purrr::keep(shown, \(s) inherits(s, 'shiny.tag.list'))
        if (length(widgets)) return(do.call(htmltools::tagList, unname(widgets)))
        return(invisible(shown))
    }
    selected <- .select_plots(x, which, exclude)
    is_network <- grepl('redundancy/network$', names(selected))
    as_widget <- interactive & is_network & map_lgl(selected, \(p) !is.null(attr(p, 'pathway_clusters')))
    walk(selected[!as_widget], print)
    if (!any(as_widget)) return(invisible(selected))
    rlang::check_installed(c('plotly', 'htmltools'), reason = 'to show interactive pathway networks.')
    widgets <- map(selected[as_widget], \(p) plot_pathway_cluster_map(attr(p, 'pathway_clusters'),
                                                                      interactive = TRUE))
    do.call(htmltools::tagList, unname(widgets))
}

.slugify <- function(x) gsub('^-+|-+$', '', gsub('[^a-z0-9]+', '-', tolower(x)))

# Per-section setting: a single value applies everywhere; a named list is looked up by the full
# section path ('T cells/KO vs WT'), then by each name in it from the innermost out, then `.default`.
.section_setting <- function(setting, path, default) {
    if (!is.list(setting) || is.null(names(setting))) return(setting %||% default)
    keys <- c(paste(path, collapse = '/'), rev(path), '.default')
    hit <- keys[keys %in% names(setting)]
    if (length(hit)) setting[[hit[1]]] else default
}

#' Report analysis results in a Quarto/R Markdown document
#'
#' Walks a named (nested) list of results and writes one heading per name, then the selected
#' figures of each result in their own chunk, so the figures sit under the right heading and can
#' be tiled with `layout-ncol`. Results that failed (a `fit_error` element, or `results = NULL`)
#' get a callout instead of figures. Call it from a chunk with `#| results: asis`.
#'
#' @param results Named list of results, possibly nested, e.g. `de[[cell_type]][[contrast]]`. A
#'   leaf is anything with a `plots` element, a failed result, or a single plot.
#' @param show Figures to show (path patterns, see [show_plots()]). A character vector applies to
#'   every section; a named list overrides per section, keyed by the section path
#'   (`"T cells/KO vs WT"`), any single name in it (`"KO vs WT"`, `"T cells"`) or `.default`. NULL
#'   (default) shows everything.
#' @param exclude Figures to leave out, with the same per-section lookup as `show`. Default NULL
#' @param layout Columns per figure chunk, with the same per-section lookup. Default 2
#' @param notes Markdown written under a section's heading, looked up like `show`. Default NULL
#' @param level Heading level of the outermost names. Default 2
#' @param interactive Logical; render selected redundancy networks as interactive widgets, in their
#'   own full-width chunk after the section's figures. Default TRUE
#' @param fig_height Optional figure height (inches) for the figure chunks. Default NULL
#' @param id_prefix Prefix for the heading anchors (`#sec-<prefix>-<path>`), keeping them unique
#'   when a document reports several result sets. Default 'res'
#'
#' @return NULL (invisibly); writes markdown to the output
#'
#' @examples
#' \dontrun{
#' # in a chunk with  #| results: asis
#' report_plots(de, show = list(.default = c('volcano', 'enrichment/*/bar'),
#'                              'KO vs WT in females' = 'volcano'))
#' }
#'
#' @export
report_plots <- function(results, show = NULL, exclude = NULL, layout = 2, notes = NULL,
                         level = 2, interactive = TRUE, fig_height = NULL, id_prefix = 'res') {
    rlang::check_installed('knitr', reason = 'to report results in a document.')
    counter <- 0
    emit <- function(node, path) {
        depth <- level + length(path) - 1
        if (length(path)) {
            cat('\n\n', strrep('#', depth), ' ', path[length(path)],
                ' {#sec-', .slugify(paste(c(id_prefix, path), collapse = '-')), '}\n\n', sep = '')
            note <- .section_setting(notes, path, NULL)
            if (!is.null(note)) cat(note, '\n\n', sep = '')
        }
        if (!.is_result(node)) {
            if (is.list(node) && !is.null(names(node))) purrr::iwalk(node, \(child, nm) emit(child, c(path, nm)))
            return(invisible(NULL))
        }
        if (!is.null(node$fit_error)) {
            cat('\n\n::: {.callout-warning}\nThis analysis could not be run: ', node$fit_error, '\n:::\n\n', sep = '')
            return(invisible(NULL))
        }
        if (!.is_plot(node) && 'results' %in% names(node) && is.null(node$results)) {
            cat('\n\n::: {.callout-warning}\nNo results: ', paste(node$all_count, collapse = ' '), '\n:::\n\n', sep = '')
            return(invisible(NULL))
        }
        which <- .section_setting(show, path, NULL)
        drop <- .section_setting(exclude, path, NULL)
        selected <- .select_plots(node, which, drop)
        is_network <- interactive & grepl('redundancy/network$', names(selected)) &
            map_lgl(selected, \(p) !is.null(attr(p, 'pathway_clusters')))
        env <- new.env(parent = globalenv())
        env$.static <- selected[!is_network]
        env$.networks <- function() {
            rlang::check_installed(c('plotly', 'htmltools'), reason = 'to show interactive pathway networks.')
            htmltools::tagList(lapply(unname(selected[is_network]), \(p)
                plot_pathway_cluster_map(attr(p, 'pathway_clusters'), interactive = TRUE)))
        }
        counter <<- counter + 1
        label <- paste0('report-', .slugify(paste(c(id_prefix, path), collapse = '-')), '-', counter)
        ncol <- .section_setting(layout, path, 2)
        chunks <- c(
            if (length(env$.static)) c(
                paste0('```{r ', label, '}'),
                '#| results: markup',
                if (ncol > 1) paste0('#| layout-ncol: ', ncol),
                if (!is.null(fig_height)) paste0('#| fig-height: ', fig_height),
                'invisible(lapply(.static, print))',
                '```', ''),
            if (any(is_network)) c(
                paste0('```{r ', label, '-network}'),
                '#| results: markup',
                '#| fig-height: 9',
                '.networks()',
                '```', '')
        )
        if (length(chunks)) cat(knitr::knit_child(text = chunks, envir = env, quiet = TRUE), sep = '\n')
        invisible(NULL)
    }
    emit(results, character())
    invisible(NULL)
}
