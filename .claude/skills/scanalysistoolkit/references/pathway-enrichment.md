# Pathway enrichment

Getting an enrichment result. For what to do with one you already have — collapsing redundant terms,
topics, the cluster plots — see `pathway-redundancy.md`.

All arguments are **quoted strings**; nothing here uses `rlang` embrace.

---

## Two backends

| | engine | gene sets | run by the DE wrappers' `run_pathway_enrichment = TRUE` |
|---|---|---|---|
| `pathway_*` | `clusterProfiler::enricher` / `GSEA` | MSigDB for `species` — mouse: MH, M2:CP:BIOCARTA, M2:CP:REACTOME, M2:CP:WIKIPATHWAYS, M5:GO:BP; human: H, C2:CP:BIOCARTA, C2:CP:REACTOME, C2:CP:WIKIPATHWAYS, C5:GO:BP | yes |
| `GO_*` | `clusterProfiler::enrichGO` / `gseGO` | `org.Mm.eg.db` / `org.Hs.eg.db` by `species`, `keyType = 'SYMBOL'` | **no** |

Two differences that bite:

- **`pathway_*` converts symbols to Entrez internally** (`bitr()`), then back with `setReadable()`.
  **`GO_*` takes gene symbols directly** — do not pre-convert for it.
- **`GO_*` is never run by the DE or marker wrappers** — `run_pathway_enrichment = TRUE` runs the
  *MSigDB* family. To use GO, call it directly.

---

## No dispatchers (≥ 0.14.0)

`run_DEG_functional_analysis()` and `run_overrepresentation_analysis()` were removed in 0.14.0. Call
`pathway_functional_analysis()` (both directions of a DE table) or
`pathway_overrepresentation_analysis()` (one gene list) directly. The DE and marker wrappers switch
enrichment on with the logical `run_pathway_enrichment = TRUE`; a string (`'ClusterProfiler'`,
`'Metascape'`) stops with a migration error.

---

## Over-representation, one gene list

```r
pathway_overrepresentation_analysis(significant_genes, all_genes, local_path,
    minGSSize = 4, maxGSSize = 400, filename = '', group = '', nterms_to_plot = 12,
    font_size = 10, label_length = 60, wrap_labels = FALSE, collapse_redundancy = FALSE,
    topics = NULL, redundancy_padj = 0.05, redundancy_min_sim = 0.25,
    redundancy_resolution = 1, redundancy_seed = 1, redundancy_label_by = 'collection',
    redundancy_n_clusters = 15, redundancy_max_clusters = 12, redundancy_topic_genes = 25,
    gene_padj = NULL, species = getOption('scAnalysisToolkit.species', 'mouse'), ...)

GO_overrepresentation_analysis(significant_genes, all_genes, local_path, ontology = 'ALL',
    minGSSize = 5, maxGSSize = 400, filename = '', group = '', drop_levels = FALSE,
    levels_to_drop = c(), simplify_function = min, simplify_by = 'p.adjust',
    simplify_terms = TRUE, run_network = FALSE, network_n_terms = 100,
    nterms_to_plot = 50, font_size = 8, species = getOption('scAnalysisToolkit.species', 'mouse'), ...)
```

Note `minGSSize` is **4** for the MSigDB entry point and **5** for the others.

**Every function on this page returns a `sat_result` list — data at the top level, figures under
`plots` — and prints nothing** (0.14.0+; before, `pathway_overrepresentation_analysis()` returned a
bare ggplot with the data as attributes, and several GO/GSEA functions printed and returned nothing).

`pathway_overrepresentation_analysis()` returns `results` (a `setReadable`-converted `enrichResult`,
or `NULL`), `redundancy` (the `pathway_clusters` object, with `collapse_redundancy = TRUE`) and
`plots`: `bar`, and `redundancy` (`clusters`, `network`, `topics/<topic>/{terms, genes}`).
`gene_padj` (named per-gene adjusted p-values) colours the topic gene plots;
`pathway_functional_analysis()` passes it from the DE table.

```r
ora <- pathway_overrepresentation_analysis(sig, universe, local_path = out)
ora$results
show_plots(ora, 'bar')
```

It returns `results = NULL` with a no-data `bar`, and writes no CSV, when
`length(significant_genes) <= 4` or when ≤ 4 symbols survive Entrez mapping.

`GO_overrepresentation_analysis()` returns `results` and `plots`: `dotplot`, plus `network` and
`network_filtered` with `run_network = TRUE` (each `NULL` if `emapplot()` fails).

**Files.** All into `local_path`, which must already exist.

| function | writes |
|---|---|
| `pathway_overrepresentation_analysis` | `<filename>Pathway_OverRepresentation_analysis_results.csv`; `<filename>_Pathway_enrichment_analysis.pdf` (6×6) only when `nrow > 1` (named `…_metascape.pdf` in 0.13.0 and earlier) |
| `GO_overrepresentation_analysis` | `<filename>GO_OverRepresentation_analysis_results_<ontology>.csv`; plus `…_filtered_…csv` and `<filename>GO overrepresentation_analysis_dotplot_<ontology>.pdf` (10×18) when `nrow > 1` — **note the literal space** in that filename |

With `collapse_redundancy = TRUE` and `nrow > 1`, `pathway_overrepresentation_analysis` also writes
`<filename>Pathway_redundancy_clusters_barplot.pdf` (8×6),
`…_cluster_network.pdf` (9×7), `…_terms.csv`, `…_terms_summary.csv`, and per topic
`…_topic_<slug>_terms.pdf` (8×7) + `…_genes.pdf` (6×6).

**Gotchas.** `qvalueCutoff` is fixed at 0.25 in the MSigDB path. The bar-plot fill scale is fixed at
`limits = c(0, 20)`. Unmapped symbols are dropped with a `message()`. The redundancy plot title is
always `"<filename>Pathways UP in <group>"` regardless of direction.
`GO_overrepresentation_analysis(run_network = TRUE, simplify_terms = FALSE)` references an object that
is never assigned, so `plots$network` comes back `NULL`.

---

## Over-representation, several lists

```r
pathway_overrepresentation_analysis_multiple_lists(gene_list, all_genes, local_path,
    minGSSize = 5, maxGSSize = 400, filename = '', nterms_to_plot = 5, font_size = 8,
    grouping_var = '', wrap_length = 60,
    species = getOption('scAnalysisToolkit.species', 'mouse'), ...)

GO_overrepresentation_analysis_multiple_lists(gene_list, all_genes, local_path,
    ontology = 'ALL', minGSSize = 5, maxGSSize = 400, filename = '', drop_levels = FALSE,
    levels_to_drop = c(), simplify_function = min, simplify_by = 'p.adjust',
    simplify_terms = FALSE, run_network = FALSE, network_n_terms = 100,
    nterms_to_plot = 5, font_size = 8, grouping_var = '',
    species = getOption('scAnalysisToolkit.species', 'mouse'), ...)
```

`gene_list` is a **named list** of symbol vectors. Both return `results` and `plots$dotplot` and write a
`…_gene_lists_results…csv` plus a dotplot at 10×18 when `nrow > 1`.

⚠️ **Prefer the MSigDB version.** The GO one has two failure modes with no fallback: with ≤ 1
enriched term `p1` is never assigned and it errors with `object 'p1' not found`, and there is no
`NULL` guard on an empty `compareCluster` result. The MSigDB twin returns a no-data placeholder in
both cases.

Note `simplify_terms` defaults to `TRUE` in `GO_overrepresentation_analysis` but `FALSE` in its
multiple-lists variant.

---

## GSEA over a ranked table

```r
pathway_GSEA_analysis(results, local_path, group, minGSSize = 5, maxGSSize = 500,
                      pvalueCutoff = 0.05, species = getOption('scAnalysisToolkit.species', 'mouse'), ...)
GO_GSEA_analysis(results, local_path, ontology = 'ALL', group, minGSSize = 5,
                 maxGSSize = 500, pvalueCutoff = 0.05, species = getOption('scAnalysisToolkit.species', 'mouse'), ...)
```

`results` needs `genes`, `log2FoldChange`, `padj`. Both return `results` (the GSEA result) and
`plots$dotplot` (`NULL` unless `nrow > 1`).

⚠️ In `GO_GSEA_analysis()`, `group` is required but sits **after** `ontology`, so a positional third
argument silently binds to `ontology`. Always name it.

⚠️ Neither CSV filename carries the `filename`/`group` prefix, so running both directions into one
`local_path` overwrites.

---

## Both directions of a DE result

```r
pathway_functional_analysis(results, grouping_var, path = './', FC_threshold = 0.3,
    p_value_threshold = 0.05, group1 = '', group2 = '', run_GSEA = FALSE,
    top_n_genes = NULL, file_suffix = '', collapse_redundancy = FALSE, ...)

GO_functional_analysis(results, grouping_var, path = './', FC_threshold = 0.3,
    p_value_threshold = 0.05, group1 = '', group2 = '', run_GSEA = FALSE,
    top_n_genes = NULL, ...)
```

These split `results` into UP and DOWN by `FC_threshold` and run over-representation on each.

⚠️ **`grouping_var` here is not a column name.** It is free text pasted into the output directory
name — normally the cell type or cluster label.

**`pathway_functional_analysis()` returns** `results_up`, `results_down`, `redundancy_up`,
`redundancy_down`, `gsea_up`, `gsea_down` and `plots$up` / `plots$down`, each with `bar`, `gsea` and
`redundancy` (`clusters`, `network`, `topics/<topic>/{terms, genes}`). `up` is genes up in `group2`.
The redundancy elements are `NULL` unless `collapse_redundancy = TRUE`, the GSEA ones unless
`run_GSEA = TRUE`.

`GO_functional_analysis()` returns `results_up`, `results_down`, `gsea_up`, `gsea_down` and
`plots$up` / `plots$down` (`dotplot`, `network`, `network_filtered`, `gsea`). It has **no
`file_suffix` and no `collapse_redundancy`**.

⚠️ **Directories are recreated destructively** via `create_analysis_directory()`, which calls
`unlink()` first:

| function | directories |
|---|---|
| `pathway_functional_analysis` | `<path>/Pathway_functional_analysis_UP_in_<group2>_<grouping_var><file_suffix>` + `group1` twin |
| `GO_functional_analysis` | `<path>/GO_functional_analysis_UP_in_<group2>_<grouping_var>` + twin — no suffix available |

`topics` is not a formal of `pathway_functional_analysis()` — it rides through `...` into
`pathway_overrepresentation_analysis()`. With `run_GSEA = TRUE`, both directions are handed the whole
`results`, so the two GSEA CSVs are identical apart from their directory.

---

## Cluster-marker identification

```r
pathway_functional_analysis_cluster_identification(scRNAseq, results, path = './',
    object_annotations = '', top_gene_number = 50, per_cluster = FALSE, ...)

GO_functional_analysis_cluster_identification(scRNAseq, results, path = './',
    object_annotations = '', top_gene_number = 50, ...)
```

`results` is `FindAllMarkers()` output — needs `cluster`, `gene`, `avg_log2FC`, `p_val_adj`.
`scRNAseq[['RNA']]` supplies the universe via `Features()`.

Both return the multiple-lists result (`results`, `plots$dotplot`). The MSigDB version with
`per_cluster = TRUE` returns `results` (one `enrichResult` per cluster) and `plots$clusters` (a
patchwork) instead. The GO version has no `per_cluster`.

---

## Pathway gene-expression heatmaps

```r
plot_pathways_heatmap (genes_to_plot, seurat, title,
    color_palette = grDevices::hcl.colors(n = 20, 'RdBu', rev = TRUE), grouping_var = 'Samples')
plot_pathways_heatmap2(genes_to_plot, seurat, title,
    color_palette = grDevices::hcl.colors(n = 20, 'RdBu', rev = TRUE), grouping_var = 'Samples')
```

Z-scored expression of a gene set across groups. Both return a **ggplot** — despite the roxygen title
saying ComplexHeatmap, neither touches it. No disk output, no printing.

The only differences: v1 puts **genes on x** with italic labels; v2 puts **samples on x**. v1's legend
title contains a literal `<br>` that only renders under `ggtext::element_markdown()` — with the plain
theme used here it prints as `z-score<br>expression`. **Prefer v2** unless you want genes on x.

Needs an `RNA` assay (`AggregateExpression`). Genes absent from the object are silently dropped. Gene
order follows your input order — no clustering. Z-scoring is per gene across groups, so a
zero-variance gene renders as an empty row, and with only one group level everything is `NaN`.

---

## Shared helpers

```r
set_enrichment_color_scale()          # sets options(enrichplot.colours = viridis(4, direction = -1))
create_no_data_plot(label = 'N/A', text_size = 24)   # the placeholder returned on empty results
```

`create_no_data_plot()` is what every enrichment function returns when nothing enriched. Note that a
placeholder is **never saved to disk** anywhere in the package — the one exception is
`scatterplot(scatter_applicable = FALSE)`, which deliberately saves it so a figure set stays complete.
