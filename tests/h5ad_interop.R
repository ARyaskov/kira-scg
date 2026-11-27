binary <- commandArgs(trailingOnly = TRUE)[[1]]
scratch <- tempfile()
dir.create(scratch)
h5ad <- file.path(scratch, "counts.h5ad")
report <- file.path(scratch, "report.json")
status <- system2(binary, c(
    "qc", "--input", "tests/fixtures/dirty_10x", "--out", shQuote(report),
    "--min-genes", "2", "--min-cells", "1", "--max-mt", "1",
    "--normalize", "--export-h5ad", shQuote(h5ad)
))
stopifnot(status == 0L)

sce <- zellkonverter::readH5AD(h5ad, reader = "R", X_name = "logcounts")
counts <- matrix(c(4, 1, 0, 0, 1, 1), nrow = 3)
normalized <- log1p(sweep(counts, 2, 10000 / colSums(counts), "*"))
stopifnot(identical(colnames(sce), c("dirty-1", "dirty-2")))
stopifnot(all(as.matrix(SummarizedExperiment::assay(sce, "counts")) == counts))
stopifnot(isTRUE(all.equal(
    unname(as.matrix(SummarizedExperiment::assay(sce, "logcounts"))),
    normalized, tolerance = 1e-6
)))

seurat <- Seurat::as.Seurat(sce, counts = "counts", data = "logcounts")
stopifnot(identical(colnames(seurat), colnames(sce)))
stopifnot(all(as.matrix(SeuratObject::LayerData(seurat, layer = "counts")) == counts))
stopifnot(isTRUE(all.equal(
    unname(as.matrix(SeuratObject::LayerData(seurat, layer = "data"))),
    normalized, tolerance = 1e-6
)))
unlink(scratch, recursive = TRUE)
