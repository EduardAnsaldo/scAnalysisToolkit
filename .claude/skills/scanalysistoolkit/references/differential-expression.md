# Differential expression

`pseudobulk()` is the default. Use per-cell Wilcoxon only when the design has no biological
replicates. All arguments here are **quoted strings** — nothing in this domain uses `rlang` embrace.

**Shared contract for this file.** `path` is a *root*: every wrapper creates `<path>/figures/` and
`<path>/gene_lists/` under it. Enrichment output also lands under `path`, via
`create_analysis_directory()`, which **calls `unlink()` first** — so two contrasts written into one
`path` with the same cluster and group names delete each other. Vary `cluster`, or pass `file_suffix`.
`log2FoldChange` is positive when a gene is **up in `group2`** throughout, including the Wilcoxon
paths, where Seurat's `avg_log2FC` is sign-flipped to match.

---

## Shared wrapper contract (≥ 0.14.0)

`pseudobulk()`, `DEG_FindMarkers()` and `bulk_analysis()` run their statistics core, then the same
reporting step, and **return the same list**:

`all_count`, `UP_count`, `DOWN_count`, `results`, `enrichment`, `plots` — plus `dds` and
`contrast_labels` (after `results`) from `pseudobulk()` and `bulk_analysis()`. The list has class
`sat_result`; printing it lists the data and the figure paths instead of drawing anything.

- **Nothing is printed** (0.14.0+). Every figure is under `plots`:
  `scatter`, `volcano`, `gene_lists/<list>/{scatter, volcano}`, and
  `enrichment/{up, down}/{bar, gsea, redundancy/{clusters, network, topics/<topic>/{terms, genes}}}`
  (`up` = genes up in `group2`). Draw them with `show_plots(res, 'volcano')` or
  `report_plots()`; list them with `plot_names(res)`. `options(scAnalysisToolkit.print_plots = TRUE)`
  prints the scatter, volcano and enrichment bar plots at call time. (Before 0.14.0: top-level
  `scatterplot`, `volcanoplot`, `gene_list_plots`, and printing.)
- **On failure** (too few cells or replicates) the names are the same: the three counts hold the
  reason as a string, `results` and `enrichment` are `NULL` and `plots` is empty. Test
  `is.null(res$results)`.
- A plot that errors gives a warning and is missing from `plots`; the counts and `results` still
  come back.
- `enrichment` is `NULL` unless `run_pathway_enrichment = TRUE` (see below); it holds data only.

**Explicit arguments common to all three:** `FC_threshold = 0.3`, `p_value_threshold = 0.05`,
`genes_to_exclude = c()`, `exclude_vdj = FALSE`, `genes_to_plot = NULL`, `gene_lists_to_plot = NULL`,
`run_pathway_enrichment = FALSE`, `collapse_redundancy = FALSE`, `topics = NULL`, `run_GSEA = FALSE`,
`species = getOption('scAnalysisToolkit.species', 'mouse')`.

**`...` is routed, not broadcast.** Each name goes to every function that accepts it:

- plot settings → `scatterplot()` / `volcano_plot()` (and the gene-list plots): `max_overlaps`,
  `label_size`, `label_threshold`, `distance_from_diagonal_threshold`, `my_colors`, `pt_size`,
  `pval_cap`, `y_axis_max`, `nudge_x` / `nudge_y`, `label_line_width`, `dashed_line_width`;
- enrichment settings → `pathway_overrepresentation_analysis()` / `pathway_GSEA_analysis()`:
  `nterms_to_plot`, `minGSSize`, `maxGSSize`, `top_n_genes`, `font_size`, `label_length`,
  `wrap_labels`, `filename`, the seven `redundancy_*`, `pvalueCutoff`.

⚠️ **A name nothing accepts is an error** (`Unknown argument(s): …`), not silently ignored — that
includes a core-only argument sent to the wrong wrapper (e.g. `min_fraction` to `pseudobulk()`).
**Reserved names** that the wrapper sets itself also error: `results`, `local_figures_path`,
`test_type`, `x_column`, `y_column`, `x_group_label`, `y_group_label`,
`plot_subtitle`, `scatter_applicable`, `x_axis_label`, `up_label`, `down_label`, `significant_genes`,
`all_genes`, `local_path`, `group`, `grouping_var`. `file_suffix` may be passed to `DEG_FindMarkers()`
— it is appended to the figure names and the enrichment directories — but `pseudobulk()` and
`bulk_analysis()` derive it from the contrast and reject one.

**Plot defaults differ per wrapper** (override through `...`):

| wrapper | `max_overlaps` | `label_size` | `label_threshold` | `distance_from_diagonal_threshold` |
|---|---|---|---|---|
| `pseudobulk` | 15 | 5 | 10000 | 0.5 |
| `DEG_FindMarkers` | 15 | 5 | 100000 | 0.7 |
| `bulk_analysis` | 15 | 5 | 100000 | 0.4 |

**Printing.** Scatter and volcano always print; the enrichment bar plots print unless
`collapse_redundancy = TRUE` (see below); gene-list plots print.

---

## `pseudobulk()` — the default path

```r
pseudobulk(scRNAseq, comparison, group1, group2, cluster = 'all_clusters', path = './',
    shrink_LFC = FALSE, design_formula = NULL, parameter_2 = NULL,
    group1_parameter_2 = NULL, group2_parameter_2 = NULL, contrast = NULL,
    shrink_type = NULL, FC_threshold = 0.3, p_value_threshold = 0.05,
    expression_threshold_for_gene_list = 20, minimum_cell_number = 10,
    genes_to_exclude = c(), exclude_vdj = FALSE, genes_to_plot = NULL,
    gene_lists_to_plot = NULL, run_pathway_enrichment = FALSE,
    collapse_redundancy = FALSE, topics = NULL, run_GSEA = FALSE, group_column = NULL,
    species = getOption('scAnalysisToolkit.species', 'mouse'), ...)
```

Aggregates RNA counts per level of `comparison` — pass `'Samples'`, one column per replicate — then
runs DESeq2, so the **sample** is the unit of replication rather than the cell.

**Preconditions.** An `RNA` assay with a counts layer. ≥ `minimum_cell_number` cells and **≥ 2
pseudobulk samples per group**; below that you get `'Not enough biological replicates per group'`.
`condition` is derived by substring-matching `group1` then `group2` against the aggregated sample
names, so each sample name must contain its group label and **neither label may be a substring of the
other** (`CT` vs `CTKO` labels everything `CT`). **`group_column = 'Groups'` (≥ 0.14.0) avoids both:**
cells are selected and each sample is assigned by the exact value of that metadata column, so sample
names can be anything; a sample with cells in both groups is an error. Gene pre-filter: `rowSums(counts >= 10) >= min(n1, n2)`.

**Writes** under `path`: `gene_lists/ALL_GENES_DEG_Analysis_<cluster>_pseudobulk_<g2>_vs_<g1><tag>_.csv`
plus `DEG_UP_in_…` and `DEG_DOWN_in_…`; `figures/Pseudobulk_PCA_<cluster><tag>.pdf`,
`figures/Pseudobulk_scatter_DEG_in_<cluster><tag>.pdf`,
`figures/Pseudobulk_volcano_in_<cluster><tag>.pdf`; and `PCA_pseudobulk_<cluster>_<g2>_vs_<g1><tag>_.csv`.

### Designs and contrasts

`design_formula = NULL` and `contrast = NULL` fit `~condition` and compare `group2` to `group1`.
For a second factor:

- `parameter_2` names it; `group1_parameter_2` / `group2_parameter_2` give its levels.
  **Reference levels come from these arguments, not from the metadata factor order.**
- A mistyped `contrast` errors after `DESeq()` with the available `resultsNames()` listed.
- `shrink_LFC = TRUE` needs `shrink_type = 'apeglm'` (single coefficient, no `contrast`) or `'ashr'`.
  `shrink_type = 'apeglm'` with a non-`NULL` `contrast` is an explicit `stop()`. Other values fail —
  the guard tries to `check_installed()` a package named after the string itself.

`contrast_labels` reports how the contrast was classified in `$type`: `default`, `main_condition`,
`main_other`, `condition_in_stratum`, `other_in_stratum`, `interaction`, `unknown`. It also carries
`file_tag` (appended to every filename, including the enrichment directories, so several contrasts
coexist in one `path`) and `scatter_applicable`, which is `FALSE` for an interaction — the
"scatterplot" is then a labelled placeholder, because a difference of differences has no meaningful
pair of group means to plot. The plot labels come from `contrast_labels`, which is why they are
reserved names.

### Enrichment

`run_pathway_enrichment = TRUE` runs ClusterProfiler over-representation via
`pathway_functional_analysis()` — the **MSigDB** family, not `GO_*`. Before 0.14.0 it was a string;
`'ClusterProfiler'` or `'Metascape'` now stop with a migration error. `run_GSEA = TRUE` adds MSigDB
GSEA in both directions.

`collapse_redundancy = TRUE` (≥ 0.11.0) additionally collapses enriched terms into gene-overlap
clusters. Data on `$enrichment`, figures under `$plots$enrichment`:

```r
de <- pseudobulk(seurat, comparison = 'Samples', group1 = 'WT', group2 = 'KO',
                 cluster = 'Tcells', path = out,
                 run_pathway_enrichment = TRUE,
                 collapse_redundancy = TRUE, topics = c('lipid', 'immune'))

de$enrichment$results_up                       # clusterProfiler enrichResult (or NULL)
de$enrichment$redundancy_up                    # a pathway_clusters object
de$plots$enrichment$up$bar                     # over-representation bar plot
de$plots$enrichment$up$redundancy$clusters     # bar plot of clusters
de$plots$enrichment$up$redundancy$network      # static term-overlap network
de$plots$enrichment$up$redundancy$topics$lipid$terms
de$plots$enrichment$up$redundancy$topics$lipid$genes   # coloured by each gene's padj
show_plots(de, 'enrichment/up/redundancy/network', interactive = TRUE)   # plotly widget
```

The `redundancy_*` elements are `NULL` unless `collapse_redundancy = TRUE`, `gsea_*` unless
`run_GSEA = TRUE`. The topic genes plots show `redundancy_topic_genes` genes (default 25; routed
through `...`). `minGSSize` routes
through `...` to `pathway_overrepresentation_analysis()`, whose default is **4** (the GSEA and
multiple-lists entry points use 5).

---

## `DEG_FindMarkers()` — Wilcoxon fallback

```r
DEG_FindMarkers(scRNAseq, comparison, group1, group2, assay = c('SCT', 'RNA'),
    is_integrated_subset = FALSE, cluster = 'all_clusters', path = './',
    FC_threshold = 0.3, p_value_threshold = 0.05, min_fraction = 0.01,
    minimum_cell_number = 30, exclude_sex_chr_genes = FALSE, genes_to_exclude = c(),
    exclude_vdj = FALSE, genes_to_plot = NULL, gene_lists_to_plot = NULL,
    run_pathway_enrichment = FALSE, collapse_redundancy = FALSE, topics = NULL,
    run_GSEA = FALSE, species = getOption('scAnalysisToolkit.species', 'mouse'), ...)
```

Replaces `DEG_FindMarkers_SCT_assay()` / `DEG_FindMarkers_RNA_assay()` (removed in 0.14.0). Tests
**cells**, not replicates, so prefer `pseudobulk()` whenever the design allows. Subset the object
to one cell type and pass `cluster = <celltype>`.

- `assay = 'SCT'` (default) tests the SCT `data` layer with `recorrect_umi = !is_integrated_subset`
  and takes CPMs from the SCT counts; set `is_integrated_subset = TRUE` for a subset of an
  SCT-integrated object.
- `assay = 'RNA'` tests the RNA `data` layer and takes CPMs via relative-counts normalisation.

**Preconditions.** The chosen assay; ≥ `minimum_cell_number` (default **30**) cells per group.

`group1`/`group2` must be **exact level values**, not patterns: they go straight to
`FindMarkers(ident.1=, ident.2=)`. Only the cell-count pre-check treats them as patterns.

**Writes** `gene_lists/*_Wilcox_<g2>_vs_<g1>_.csv` (the `ALL_GENES_…` file holds every tested gene
for both assays since 0.14.0) and `figures/Wilcox_{scatter_DEG,volcano}_in_<cluster>.pdf`.
`exclude_sex_chr_genes = TRUE` drops a fixed sex-chromosome list for `species`: 12 mouse genes
(`Xist`, `Ddx3y`, `Uty`, …) or 13 human ones (`XIST`, `DDX3Y`, `RPS4Y1`, …).

⚠️ **No `file_suffix` reaches enrichment here.** Two comparisons sharing `path`, `cluster` and one
group name will delete each other's enrichment directory.

⚠️ `gene_lists_to_plot` reuses the same output filenames for every list, so each saved PDF
overwrites the last (the returned `plots$gene_lists` keep them all).

## `bulk_analysis()` — true bulk

```r
bulk_analysis(counts_table, group1, group2, cluster = '', path = './',
    sample_info = NULL, group_column = NULL, shrink_LFC = FALSE, design_formula = NULL,
    parameter_2 = NULL, group1_parameter_2 = NULL, group2_parameter_2 = NULL,
    contrast = NULL, shrink_type = NULL, FC_threshold = 0.3, p_value_threshold = 0.05,
    expression_threshold_for_gene_list = 20, genes_to_exclude = c(), exclude_vdj = FALSE,
    genes_to_plot = NULL, gene_lists_to_plot = NULL, run_pathway_enrichment = FALSE,
    collapse_redundancy = FALSE, topics = NULL, run_GSEA = FALSE,
    species = getOption('scAnalysisToolkit.species', 'mouse'), ...)
```

Takes a **data frame with a literal `genes` column**, not a Seurat object. Since 0.14.0 it runs on
the **same DESeq2 engine as `pseudobulk()`**: designs, contrasts, `parameter_2`, shrinkage,
`contrast_labels`, contrast-tagged file names, the gene filter (≥ 10 counts in at least as many
samples as the smaller group has) and `results(alpha = p_value_threshold)` — so bulk DEG counts can
differ slightly from 0.13.0. Returns `dds` and `contrast_labels` too.

**Sample table.** `sample_info` is an optional data frame with a `samples` column matching the count
columns (both directions must match, or it errors) plus any covariates. `group_column`,
`parameter_2`, `design_formula` variables and `contrast` refer to its columns; using one without
`sample_info` errors.

**Groups.** With `group_column`, `group1` / `group2` must equal its values and other samples are
dropped. Without it, sample names must contain `group1` / `group2` (no `_`→`-` normalisation), with
the same substring caveat as pseudobulk. Needs ≥ 2 samples per group.

```r
si <- data.frame(samples = c('WT_1','WT_2','WT_3','KO_1','KO_2','KO_3'),
                 genotype = rep(c('WT','KO'), each = 3), sex = c('M','F','M','F','M','F'))
bulk_analysis(counts, group1 = 'WT', group2 = 'KO', sample_info = si, group_column = 'genotype',
              design_formula = ~ sex + condition, parameter_2 = 'sex',
              group1_parameter_2 = 'M', group2_parameter_2 = 'F')
```

---

## The statistics cores

`pseudobulk_de()`, `DEG_FindMarkers_de()` (with the same `assay` argument) and `bulk_analysis_de()`
are what the wrappers call. They return the counts and `results`, write the `gene_lists/` CSVs and
(for pseudobulk/bulk) the PCA, but produce **no scatter, no volcano and no enrichment**. Call one only
when you want the numbers alone. They take no `...`, so an unknown argument errors.

`pseudobulk_de()` additionally returns `dds` and `contrast_labels`.

---

## Plotting

### `volcano_plot()`

```r
volcano_plot(results, group1, group2, cluster, local_figures_path, FC_threshold,
    p_value_threshold, max_overlaps = 15, label_size = 5,
    my_colors = c('#023FA5', '#8E063B', 'gray'),
    test_type = c('Wilcox','Pseudobulk','Bulk','Wilcox_ATAC','Wilcox_DORC',
                  'Wilcox_ATAC_closest_genes','Wilcox_ChromVar_motif'),
    genes_to_plot = NULL, pt_size = 1.5, pval_cap = 300, y_axis_max = NULL,
    nudge_x = NULL, nudge_y = NULL, label_line_width = 0.5, dashed_line_width = 0.5,
    plot_subtitle = NULL, x_axis_label = NULL, up_label = NULL, down_label = NULL,
    file_suffix = NULL, ...)
```

First seven arguments required. `test_type` uses `match.arg()`, so it defaults to `'Wilcox'` safely.
Saves and returns the ggplot; does not print (0.14.0+), so it draws only as a chunk's last value. Writes
`<local_figures_path>/<test_type>_volcano_in_<cluster><file_suffix>.pdf`; the directory must exist.

Silently drops non-significant genes outside the significant range (±3, or ±2 for
`Wilcox_ChromVar_motif`) and messages how many. Keep `pval_cap` below ~307 or `10^-pval_cap`
underflows.

### `scatterplot()`

```r
scatterplot(results, group1, group2, local_figures_path, FC_threshold, p_value_threshold,
    cluster = 'all_clusters', my_colors = c('#023FA5','#8E063B','gray'), max_overlaps = 15,
    label_size = 5, label_threshold = 10000, distance_from_diagonal_threshold = 0.5,
    test_type = c('Wilcox','Pseudobulk','Bulk'), genes_to_plot = NULL, pt_size = 1.3,
    x_column = NULL, y_column = NULL, x_group_label = NULL, y_group_label = NULL,
    plot_subtitle = NULL, file_suffix = NULL, scatter_applicable = TRUE, ...)
```

⚠️ **`test_type` has no `match.arg()`** — leaving it at the default length-3 vector errors with
*"the condition has length > 1"*. Always pass one.

Saves and returns the ggplot, without printing (0.14.0+). Axes default to `Avg_<group1>` / `Avg_<group2>`, log10 with
`limits = c(0.5, max*6)`. `scatter_applicable = FALSE` short-circuits to a saved placeholder.

**Two `Avg_` conventions:** pseudobulk and bulk give DESeq2 **normalised counts**; the Wilcoxon paths
give **CPM**. The axis label follows `test_type`.

### `plot_deg_counts()`

```r
plot_deg_counts(deg_counts_df, figures_path, group2 = NULL, group1 = NULL, title = NULL,
    data_type = c('genes','peaks','motifs','dorcs'), width = 10, height = 6,
    up_color = '#8E063B', down_color = '#023FA5', file_suffix = NULL)
```

`deg_counts_df` must have exactly `cell_type`, `UP_count`, `DOWN_count` or it stops. Saves and
returns the ggplot without printing (0.14.0+); the file path is built with raw `paste0()` — so `figures_path` is relative to `getwd()`, not the project root, and
must exist. Legend labels become "Up in `group2`" / "Up in `group1`" only when **both** are supplied.
(The roxygen text quotes different default colours than the code; the values above are the real ones.)

### `plot_gene_lists()`

```r
plot_gene_lists(results, gene_lists_to_plot, group1, group2, cluster, local_figures_path,
    FC_threshold, p_value_threshold, test_type, max_overlaps = 15, label_size = 5,
    label_threshold = 1e+05, distance_from_diagonal_threshold = 0.7, ...)
```

Scatter + volcano restricted to named gene lists. `gene_lists_to_plot` is a **named list** of symbol
vectors. Returns a named list, one element per gene list, each `list(scatter, volcano)`; `NULL` when
`gene_lists_to_plot` is `NULL`. Prints nothing.

⚠️ Every list writes to the **same filenames** — the list name never reaches the filename — so each
call overwrites the previous. Move or rename between calls.

### `add_gene_labels_layer()`

```r
add_gene_labels_layer(label_column, diffexpressed, label_size = 5, max_overlaps = 15,
    nudge_x = NULL, nudge_y = NULL)
```

Returns the `geom_text_repel` layer the DE plots use, for adding consistent gene labels to a plot you
build yourself.

---

## `validate_cell_counts()`

```r
validate_cell_counts(seurat, comparison, group1, group2, minimum_cell_number, exact = FALSE)
```

`exact = TRUE` compares `group1` / `group2` with `==` instead of matching them as patterns.

Returns `list(valid, n_group1, n_group2, message)`. Use it to decide whether a comparison is worth
running before paying for the DE, especially inside a loop over cell types where some subsets will be
too small.
