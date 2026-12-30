## Gene annotation tables stored in R/sysdata.rda
##
## `annotations` (mouse) predates this script and is kept as-is: 57,180 Ensembl mouse genes with
## columns X (a leftover row index), gene_id, gene_name, seq_name, gene_biotype and description.
## Its source release was not recorded. It includes scaffold contigs and 176 symbols that carry
## more than one description.
##
## `annotations_human` is built here from the Ensembl 113 human EnsDb, with the same columns minus
## the row index. Only gene_name and description are read by the package; they label DE and marker
## tables (see species_info() in R/shared_utilities.r).
##
## Run from the package root:  Rscript data-raw/gene_annotations.R

library(AnnotationHub)
library(ensembldb)

ah <- AnnotationHub(ask = FALSE)
edb <- ah[["AH119325"]] # Ensembl 113 EnsDb for Homo sapiens

annotations_human <- genes(
    edb,
    columns = c("gene_id", "gene_name", "seq_name", "gene_biotype", "description"),
    return.type = "data.frame"
) |>
    # Primary assembly only: drops LRG records and alternate-haplotype copies, which repeat symbols
    dplyr::filter(.data$gene_name != "",
                  .data$seq_name %in% c(1:22, "X", "Y", "MT")) |>
    dplyr::select("gene_id", "gene_name", "seq_name", "gene_biotype", "description") |>
    # One row per symbol, so the description join cannot duplicate DE rows
    dplyr::distinct(.data$gene_name, .keep_all = TRUE)

# Keep the existing mouse table untouched
sysdata <- new.env()
load("R/sysdata.rda", envir = sysdata)
annotations <- sysdata$annotations

usethis::use_data(annotations, annotations_human, internal = TRUE, overwrite = TRUE,
                  compress = "xz")
