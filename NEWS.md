# scAnalysisToolkit (development version)

* cNMF and Metascape support are removed: `run_cnmf_results()`, `Metascape_overrepresentation_analysis()`,
  `Metascape_functional_analysis()` and `Metascape_functional_analysis_cluster_identification()` are
  gone. Passing `'Metascape'` to `run_pathway_enrichment` or a dispatcher's `method` now stops with an
  error; use `'ClusterProfiler'`. `top_genes_per_cluster()` and `top_peaks_per_cluster()` no longer
  return a `metascape_results` element, and `readxl` is no longer a suggested package.

* The MSigDB enrichment dotplot is now saved as `<filename>_Pathway_enrichment_analysis.pdf`
  (previously `..._Pathway_enrichment_analysis_metascape.pdf`).

* Human data support for the scRNA-seq functions. Set `options(scAnalysisToolkit.species = "human")`
  once, or pass the new `species` argument to a call. This covers DE, GO/MSigDB enrichment, marker
  tables, clustering, SingleR and CellChat. Human GO/MSigDB needs `org.Hs.eg.db`. The default
  is still mouse, and scATAC functions remain mouse-only.

* `annotate_seurat_with_SingleR_Eduard()` accepts `database = "HumanPrimaryCellAtlas"` or
  `"MonacoImmune"`. Its default is now `NULL`, which picks ImmGen for mouse and HumanPrimaryCellAtlas
  for human.

* `perform_seurat_clustering(quiet_vdj = TRUE)` no longer drops genes that merely contain "Tra",
  "Trb", … (e.g. `Trap1`, `Trak2`); it now removes only Ig and TCR V/J/C gene symbols.

# scAnalysisToolkit 0.13.0

* A smaller default install. Pathway enrichment, TCR repertoire plots and scATAC support now need
  extra packages, installed separately. The README lists each group's install command, and each
  function names any package it is missing when called. Pathway enrichment needs clusterProfiler,
  enrichplot, msigdbr and org.Mm.eg.db, plus readxl for Metascape. `calculate_D50()` needs
  ggbeeswarm, and the circos/chord functions need circlize.

* `plot_dorc_genes()` now says FigR is missing instead of failing with "there is no package called".

* `perform_seurat_clustering()` returns `resolution_plot` as a patchwork object instead of a
  gtable. It is still drawn when the function runs.

# scAnalysisToolkit 0.12.1

* `extract_cell_counts()` now counts a cell type absent from a sample as 0% instead of dropping
  that sample. The `plot_grouping = "Samples"` bars and error bars were averaged over only the
  samples containing the type, inflating rare populations; the frequency and count CSVs showed
  `NA` where they now show 0.

* `extract_cell_counts()` gains `title`, which replaces the auto-generated plot title.

# scAnalysisToolkit 0.12.0

* Twelve helpers that had documentation but no `@export` are now callable:
  `gene_to_jaspar()`, `ID_to_symbol()`, `plot_dorc_genes()`, `create_tracks_patchwork()`,
  `create_tracks_patchwork2()`, `create_group_palette()`, `create_analysis_directory()`,
  `validate_cell_counts()`, `plot_gene_lists()`, `add_gene_labels_layer()`,
  `create_no_data_plot()` and `set_enrichment_color_scale()`.

* `create_analysis_directory()` is destructive and its help page now says so: it calls
  `unlink()` before creating the directory, so an existing directory of the same name is
  deleted rather than merged into.

* `run_figr_analysis()` stays unexported — it reads an unassigned variable, and its
  Seurat-v3 slot writes fail on v5 objects. Run FigR's own steps and pass the result to
  `analyze_figr_results()`.

* New agent skill under `.claude/skills/scanalysistoolkit/` covering the calling contract for
  all 77 exports: signatures, return shapes, required Seurat metadata columns, and the
  bare-vs-quoted column-argument rule. It ships with the repository, not the installed package.

# scAnalysisToolkit 0.11.0

* New `collapse_pathway_redundancy()` groups an over-representation result's significant
  terms into non-redundant clusters by gene overlap, which works across the mixed MSigDB
  collections where `clusterProfiler::simplify()` does not.

* New plots for the collapsed result: `plot_pathway_clusters()`,
  `plot_pathway_cluster_map()` and `plot_pathway_overlap()`. Pass `interactive = TRUE` to
  `plot_pathway_cluster_map()` for a plotly network with per-node hover.

* `collapse_pathway_redundancy()` gains `label_by`, controlling how each cluster is named in
  `cluster_name`: `"collection"` (default) takes the member from the most curated collection,
  `"richfactor"` the most specific one, and `"genes"` / `"padj"` the largest and most
  significant. All three plots show `cluster_name`; the tables also keep `cluster_label`, always
  the most significant member. Set it from the DE wrappers with `redundancy_label_by`.

* `plot_pathway_topic()` is now always faceted by cluster. It previously dropped the facet when
  every matching term fell in one cluster, which hid which cluster they were.

* New topic helpers, for whether a theme is one redundant block or several distinct signals:
  `pathway_topic_terms()`, `plot_pathway_topic()`, `plot_pathway_topic_genes()` and
  `pathway_topics()`. A topic is a `pathway_topics()` name such as `"lipid"` or any
  case-insensitive regex.

* `pseudobulk()`, `DEG_FindMarkers_RNA_assay()`, `DEG_FindMarkers_SCT_assay()` and
  `bulk_analysis()` gain `collapse_redundancy` and `topics`.

* With `collapse_redundancy = TRUE` the enrichment path prints nothing, including the
  over-representation bar plots, and returns every plot instead — place them yourself from
  the new `redundancy_plots_up` / `redundancy_plots_down` elements. Figures and tables are
  still written to disk.

* `pathway_overrepresentation_analysis()` lowers its `minGSSize` default from 5 to 4, so smaller
  gene sets are tested. `pathway_GSEA_analysis()` and
  `pathway_overrepresentation_analysis_multiple_lists()` stay at 5.

* `bulk_analysis()` no longer errors on its own defaults: `run_pathway_enrichment` defaulted
  to `FALSE`, which the dispatcher rejected after the DE and plotting had already run. It is
  now `NULL`.

* `DEG_FindMarkers_RNA_assay()` now forwards `...` to pathway enrichment, so its options are
  reachable.

* `igraph` and `plotly` added to `Suggests`; install them to use the new functions.

----

Releases before 0.11.0 predate this file; see the git tags and history.
