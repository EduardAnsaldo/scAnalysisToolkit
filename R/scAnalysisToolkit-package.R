#' @section Species:
#' The scRNA-seq functions support mouse (the default) and human data. Set
#' `options(scAnalysisToolkit.species = "human")` once per analysis, or pass `species` to an
#' individual call. The species selects the GO/MSigDB databases (`org.Mm.eg.db` / `org.Hs.eg.db`),
#' the gene-description table, the sex-chromosome genes, the cell-cycle genes and the default
#' SingleR reference. The scATAC functions are mouse-only.
#'
#' @keywords internal
"_PACKAGE"

#' @import Seurat
#' @import SeuratObject
#' @import dplyr
#' @import ggplot2
#' @import rlang
#' @import stringr
#' @import tidyr


## usethis namespace: start
#' @importFrom forcats fct
#' @importFrom forcats fct_inorder
#' @importFrom forcats fct_inseq
#' @importFrom forcats fct_reorder
#' @importFrom forcats fct_rev
#' @importFrom ggrepel geom_text_repel
#' @importFrom graphics title
#' @importFrom grDevices dev.cur
#' @importFrom grDevices dev.off
#' @importFrom grDevices hcl.colors
#' @importFrom grDevices png
#' @importFrom grDevices recordPlot
#' @importFrom grid arrow
#' @importFrom methods .hasSlot
#' @importFrom patchwork plot_annotation
#' @importFrom patchwork plot_layout
#' @importFrom patchwork wrap_elements
#' @importFrom patchwork wrap_plots
#' @importFrom purrr compact
#' @importFrom purrr list_c
#' @importFrom purrr map
#' @importFrom purrr map2
#' @importFrom purrr map_chr
#' @importFrom purrr map_dfr
#' @importFrom purrr map_lgl
#' @importFrom purrr walk
#' @importFrom scales alpha
#' @importFrom scales breaks_width
#' @importFrom scCustomize DimPlot_scCustom
#' @importFrom scCustomize DotPlot_scCustom
#' @importFrom scCustomize FeaturePlot_scCustom
#' @importFrom stats as.dist
#' @importFrom stats complete.cases
#' @importFrom stats cor
#' @importFrom stats dist
#' @importFrom stats hclust
#' @importFrom stats setNames
#' @importFrom tibble as_tibble
#' @importFrom tibble as.tibble
#' @importFrom tibble column_to_rownames
#' @importFrom tibble rownames_to_column
#' @importFrom tibble tibble
#' @importFrom utils head
#' @importFrom utils read.csv
#' @importFrom utils tail
#' @importFrom utils write.csv
#' @importFrom utils write.table
## usethis namespace: end
NULL
