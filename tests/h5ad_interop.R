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

sce <- zellkonverter::readH5AD(h5ad, reader = "R")
counts <- matrix(c(4, 1, 0, 0, 1, 1), nrow = 3)
normalized <- log1p(sweep(counts, 2, 10000 / colSums(counts), "*"))
stopifnot(identical(colnames(sce), c("dirty-1", "dirty-2")))
stopifnot(all(as.matrix(SummarizedExperiment::assay(sce, "counts")) == counts))
stopifnot(isTRUE(all.equal(
    unname(as.matrix(SummarizedExperiment::assay(sce, "X"))),
    normalized, tolerance = 1e-6
)))

seurat <- Seurat::as.Seurat(sce, counts = "counts", data = "X")
stopifnot(identical(colnames(seurat), colnames(sce)))
stopifnot(all(as.matrix(SeuratObject::LayerData(seurat, layer = "counts")) == counts))
stopifnot(isTRUE(all.equal(
    unname(as.matrix(SeuratObject::LayerData(seurat, layer = "data"))),
    normalized, tolerance = 1e-6
)))
# Compare both aggregate groups against explicit totals and Seurat.
bulk_dir <- file.path(scratch, "pseudobulk")
bulk_input <- file.path(scratch, "bulk_input")
dir.create(bulk_input)
fixture <- "tests/fixtures/dirty_10x"
metadata_files <- c("genes.tsv", "barcodes.tsv")
stopifnot(all(file.copy(file.path(fixture, metadata_files), bulk_input)))
writeLines(
    sub("^1 1 4$", "1 1 16777217", readLines(file.path(fixture, "matrix.mtx"))),
    file.path(bulk_input, "matrix.mtx")
)
metadata_path <- file.path(scratch, "pseudobulk_metadata.tsv")
bulk_counts <- matrix(
    c(16777217, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0),
    nrow = 3,
    dimnames = list(c("MT-CO1", "ENSG100002", "ENSG100003"), paste0("dirty-", 1:4))
)
bulk_metadata <- data.frame(
    barcode = colnames(bulk_counts),
    cell_type = c("typeA", "typeA", "typeB", "typeB"),
    sample_id = c("sampleA", "sampleA", "sampleB", "sampleB"),
    donor_id = c("donorA", "donorA", "donorB", "donorB"),
    condition = c("control", "control", "treated", "treated")
)
write.table(
    bulk_metadata[c(4L, 2L, 1L, 3L), ], metadata_path,
    sep = "\t", quote = FALSE, row.names = FALSE
)
bulk_status <- system2(binary, c(
    "pseudobulk", "--input", shQuote(bulk_input),
    "--metadata", shQuote(metadata_path), "--group-by", "cell_type,sample_id",
    "--min-cells", "2", "--format", "both", "--out", shQuote(bulk_dir)
))
stopifnot(bulk_status == 0L)

table_counts <- read.delim(
    file.path(bulk_dir, "counts.tsv"), row.names = "gene_id", check.names = FALSE
)
samples <- read.delim(file.path(bulk_dir, "samples.tsv"), check.names = FALSE)
stopifnot(identical(colnames(table_counts), samples$pseudobulk_id))
stopifnot(identical(samples$group_cell_type, c("typeA", "typeB")))
stopifnot(identical(samples$group_sample_id, c("sampleA", "sampleB")))
stopifnot(identical(samples$library_size, c(16777220L, 2L)))
stopifnot(identical(samples$n_cells, c(2L, 2L)))
stopifnot(identical(rownames(table_counts), rownames(bulk_counts)))
expected_bulk <- matrix(c(16777217, 2, 1, 1, 0, 1), nrow = 3)
stopifnot(all(as.matrix(table_counts) == expected_bulk))
stopifnot(all(as.matrix(Matrix::readMM(file.path(bulk_dir, "counts.mtx"))) == expected_bulk))

bulk_seurat <- Seurat::CreateSeuratObject(bulk_counts)
bulk_seurat$sample_group <- paste(bulk_metadata$cell_type, bulk_metadata$sample_id, sep = "-")
aggregate <- Seurat::AggregateExpression(
    bulk_seurat, assays = "RNA", group.by = "sample_group", verbose = FALSE
)$RNA
aggregate_groups <- paste(samples$group_cell_type, samples$group_sample_id, sep = "-")
stopifnot(setequal(colnames(aggregate), aggregate_groups))
stopifnot(all(as.matrix(aggregate[rownames(table_counts), aggregate_groups]) == as.matrix(table_counts)))

unlink(scratch, recursive = TRUE)
