# Import aligned expression, cell metadata and embeddings. Keep graphs distinct.
suppressPackageStartupMessages(library(Seurat))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, !file.exists(args[[2]]))
sce <- zellkonverter::readH5AD(args[[1]], reader = "R")
counts <- SummarizedExperiment::assay(sce, "counts")
expression <- SummarizedExperiment::assay(sce, "X")
stopifnot(identical(dimnames(counts), dimnames(expression)))
object <- CreateSeuratObject(counts = counts, meta.data = as.data.frame(SummarizedExperiment::colData(sce)))
stopifnot(identical(dimnames(object), dimnames(sce)))
LayerData(object, layer = "data") <- expression
for (key in SingleCellExperiment::reducedDimNames(sce)) {
    name <- tolower(sub("^X_", "", key))
    if (!name %in% c("umap", "pca", "tsne")) next
    coords <- SingleCellExperiment::reducedDim(sce, key)
    stopifnot(identical(rownames(coords), colnames(object)))
    prefix <- paste0(toupper(name), "_")
    colnames(coords) <- paste0(prefix, seq_len(ncol(coords)))
    object[[name]] <- CreateDimReducObject(embeddings = coords, key = prefix, assay = "RNA")
}
saveRDS(object, args[[2]])
