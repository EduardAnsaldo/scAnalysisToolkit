
<!-- README.md is generated from README.Rmd. Please edit that file -->

# scAnalysisToolkit

<!-- badges: start -->

<!-- badges: end -->

## Overview

scAnalysisToolkit provides a comprehensive suite of helper functions for
single-cell RNA-seq and ATAC-seq analysis workflows. The package
includes helper tools and wrappers for:

- **Clustering and Annotation**: Seurat-based clustering workflows and
  cell type annotation with SingleR
- **Differential Expression**: Pseudobulk, Wilcoxon, and bulk RNA-seq
  differential expression analysis
- **Differential Accessibility**: ATAC-seq peak accessibility analysis
- **Pathway Enrichment**: MSigDB and GO term enrichment analysis, with
  optional collapse of redundant terms into gene-overlap clusters
- **Repertoire Analysis**: T-cell receptor repertoire analysis and
  visualization
- **Cell Communication**: Cell-cell communication analysis with CellChat
- **Motif Analysis**: Motif enrichment in accessible chromatin regions
- **Visualizations**: Volcano plots, scatterplots, heatmaps, and circos
  diagrams

The package is designed to streamline end-to-end single-cell analysis
with consistent interfaces and automated output generation, enabling
iterative frictionless analysis of datasets. It builds on functionality
provided by packages such as Seurat, Signac, SingleR, DESeq2, and
CellChat.

**Note**: This package operates with Seurat objects in R only (no
support for scran or scanpy).

**Species**: mouse is the default. For human data, set this once at the
top of your analysis:

``` r
options(scAnalysisToolkit.species = "human")
```

or pass `species = "human"` to individual calls. Human support covers
the scRNA-seq functions; the scATAC functions are mouse-only.

## Installation

You can install the development version of scAnalysisToolkit from
[GitHub](https://github.com/) with:

``` r
# install.packages("pak")
pak::pak("EduardAnsaldo/scAnalysisToolkit")
```

This covers the core scRNA-seq workflow: clustering, annotation,
differential expression and plotting. Some feature groups have optional
packages that are not installed by default. Each function names what it
is missing when called, or you can install a whole group up front:

``` r
# Pathway enrichment (the ClusterProfiler GO and MSigDB functions)
pak::pak(c("clusterProfiler", "enrichplot", "msigdbr", "org.Mm.eg.db"))
# ...and "org.Hs.eg.db" for human data

# TCR repertoire (D50, clonotype circos and V-J chord diagrams)
pak::pak(c("scRepertoire", "circlize", "ggbeeswarm", "packcircles"))

# scATAC / multiome (differential accessibility, motifs, coverage tracks, FigR networks)
pak::pak(c(
  "Signac", "GenomicRanges", "GenomeInfoDb", "IRanges", "S4Vectors",
  "SingleCellExperiment", "fastmatch", "TFBSTools", "JASPAR2024", "RSQLite",
  "ggrastr", "ComplexHeatmap",
  "buenrostrolab/FigR", "caleblareau/BuenColors"  # GitHub-only
))
```

## Usage

Section in construction…

The package provides high-level wrapper functions for common single-cell
analysis workflows:

``` r
library(scAnalysisToolkit)

# Clustering workflow
clustering_results <- perform_seurat_clustering(
  seurat_object,
  dimensions = 30,
  resolutions = c(0.1, 0.25, 0.5)
)

# Cell type annotation (returns the annotated object and its plots)
annotation <- annotate_seurat_with_SingleR_Eduard(
  seurat_object,
  local_path = "./results",
  database = "ImmGen",
  annotation_basis = "cluster_coarse"
)
seurat_object <- annotation$seurat

# Differential expression analysis
de_results <- pseudobulk(
  seurat_object,
  comparison = "condition",
  group1 = "WT",
  group2 = "KO",
  cluster = "Tcells"
)

# ...with pathway enrichment, collapsing redundant terms into gene-overlap
# clusters and adding a pair of plots for each topic of interest
de_results <- pseudobulk(
  seurat_object,
  comparison = "condition",
  group1 = "WT",
  group2 = "KO",
  cluster = "Tcells",
  run_pathway_enrichment = TRUE,
  collapse_redundancy = TRUE,
  topics = c("lipid", "immune")
)
```

An enrichment result of a few hundred significant terms is mostly
near-duplicates: the same genes reported under `GOBP_`, `REACTOME_`,
`WP_` and `HALLMARK_` names. `collapse_redundancy` groups those terms by
Jaccard similarity of their enriched genes followed by Louvain
clustering, which works across mixed collections where
`clusterProfiler::simplify()` does not. Each enrichment directory then
also gets a cluster bar plot, a term-overlap network and both cluster
tables. The pieces are usable on their own for interactive work:

``` r
clusters <- collapse_pathway_redundancy(de_results$enrichment$results_up)
clusters
#> 137 terms -> 6 clusters (jaccard >= 0.25, louvain, seed 1)
#>   1. Cholesterol metabolism with bloch and kandutsch... (39 terms, p.adj 5e-24)
#>   2. Defense response to virus (67 terms, p.adj 1.7e-11)

plot_pathway_clusters(clusters)     # one bar per cluster
plot_pathway_cluster_map(clusters)  # terms linked by gene overlap
plot_pathway_overlap(clusters)      # the redundancy itself, as a heatmap


# Is a topic one redundant block or several distinct signals?
plot_pathway_topic(clusters, "lipid")
plot_pathway_topic_genes(clusters, "lipid")
```

Like every figure in the package, these are written to disk and returned
under `plots`, not printed (see [Choosing what the report
shows](#choosing-what-the-report-shows)):

``` r
show_plots(de_results, c(
  "enrichment/up/bar",                        # over-representation bar plot
  "enrichment/up/redundancy/clusters",        # one bar per collapsed cluster
  "enrichment/up/redundancy/network",         # terms linked by gene overlap
  "enrichment/up/redundancy/topics/lipid"     # the topic's terms and driving genes
))
```

`plot_pathway_cluster_map()` can also return an interactive plotly
network, where every node carries its full name, collection, adjusted
p-value, gene count and cluster on hover. That is worth asking for,
because the static version can only label one term per cluster. It has
to be the value of a top-level expression for knitr to embed it:

``` r
show_plots(de_results, "enrichment/up/redundancy/network", interactive = TRUE)
# or directly: plot_pathway_cluster_map(de_results$enrichment$redundancy_up, interactive = TRUE)
```

### Choosing what the report shows

No function prints. Each one writes its figures and tables to disk and
returns every figure under `plots`, so the notebook decides what appears
in the report. `plot_names()` lists what a result carries, and
`show_plots()` draws the figures matching a pattern (`*` matches one
level, `**` any number):

``` r
plot_names(de_results)
#> scatter  volcano  enrichment/up/bar  enrichment/up/redundancy/clusters  ...

show_plots(de_results, "volcano")                         # just the volcano
show_plots(de_results, exclude = "scatter")               # everything but the scatter
show_plots(clustering_results, c("elbow", "resolutions"))
```

For a run over many cell types and contrasts, collect the results in a
nested named list and let `report_plots()` write a heading per cell type
and contrast, each with its own figures, from a chunk with
`#| results: asis`:

``` r
report_plots(
  de,                                           # de[[cell_type]][[contrast]]
  show = list(.default = c("volcano", "enrichment/*/bar"),
              "KO vs WT in females" = "volcano")  # fewer figures for one contrast
)
```

For interactive work, `options(scAnalysisToolkit.print_plots = TRUE)`
prints figures as they are made, as earlier versions did.
