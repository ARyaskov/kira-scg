# Independent Seurat reference from the original 10x matrix and identifiers.
root <- commandArgs(trailingOnly = TRUE)[[1]]
source_dir <- file.path(root, "filtered_gene_bc_matrices", "hg19")
counts <- Seurat::Read10X(source_dir, gene.column = 1L)
stopifnot(identical(dim(counts), c(32738L, 2700L)))
counts <- counts[Matrix::rowSums(counts) > 0, ]
stopifnot(nrow(counts) == 16634L)
reference <- Seurat::CreateSeuratObject(counts)
reference <- Seurat::NormalizeData(reference, scale.factor = 10000, verbose = FALSE)
reference <- Seurat::FindVariableFeatures(
    reference, selection.method = "vst", nfeatures = 2000L, verbose = FALSE
)
output <- zellkonverter::readH5AD(file.path(root, "seurat-v3.h5ad"), reader = "R")
stopifnot(identical(dimnames(output), dimnames(counts)))
stopifnot(Matrix::nnzero(counts - SummarizedExperiment::assay(output, "counts")) == 0)
delta <- SeuratObject::LayerData(reference, layer = "data") - SummarizedExperiment::assay(output, "X")
error <- max(abs(delta))
stopifnot(error < 2e-6)
observed <- as.data.frame(SummarizedExperiment::rowData(output))
selected <- rownames(output)[observed$highly_variable]
expected <- SeuratObject::VariableFeatures(reference)
shared <- length(intersect(selected, expected))
message(sprintf("Seurat shared HVGs %d/2000, max absolute log1p error %.8g", shared, error))
stopifnot(length(selected) == 2000L, length(expected) == 2000L, shared >= 1900L)
