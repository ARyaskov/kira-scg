check_hvg <- function(binary) {
    set.seed(568)
    scratch <- tempfile()
    dir.create(scratch)
    on.exit(unlink(scratch, recursive = TRUE))
    input <- file.path(scratch, "mex")
    dir.create(input)

    cells <- 96L
    genes <- 149L
    means <- exp(seq(log(0.8), log(120), length.out = genes))
    counts <- vapply(means, function(mu) rpois(cells, lambda = mu), integer(cells))
    varying <- c(34L, 61L, 90L, 122L)
    for (gene in varying) {
        counts[, gene] <- rnbinom(cells, mu = means[gene], size = 0.3)
        counts[1L, gene] <- 8L * max(counts[, gene])
    }
    features <- sprintf("gene%03d", seq_len(genes))
    barcodes <- sprintf("cell%03d", seq_len(cells))
    dimnames(counts) <- list(barcodes, features)
    genes_by_cells <- Matrix::Matrix(t(counts), sparse = TRUE)
    invisible(Matrix::writeMM(genes_by_cells, file.path(input, "matrix.mtx")))
    writeLines(sprintf("%s\t%s\tGene Expression", features, features), file.path(input, "features.tsv"))
    writeLines(barcodes, file.path(input, "barcodes.tsv"))
    output <- file.path(scratch, "vst.h5ad")
    status <- system2(binary, c(
        "qc", "--input", shQuote(input), "--out", shQuote(file.path(scratch, "report.json")),
        "--export-h5ad", shQuote(output), "--min-genes", "0", "--min-cells", "0",
        "--max-mt", "1", "--hvg-mode", "seurat-v3", "--hvg-top", "4"
    ))
    stopifnot(status == 0L)
    sce <- zellkonverter::readH5AD(output, reader = "R")
    observed <- as.data.frame(SummarizedExperiment::rowData(sce))
    stopifnot(identical(rownames(sce), features))

    means <- colMeans(counts)
    variances <- apply(counts, 2L, var)
    fit <- stats::loess(
        log10(variances) ~ log10(means), span = 0.3, degree = 2,
        control = stats::loess.control(surface = "direct")
    )
    deviations <- sweep(sweep(counts, 2L, means), 2L, 10 ^ (fit$fitted / 2), "/")
    stopifnot(max(deviations) > sqrt(cells))
    expected <- colSums(pmin(deviations, sqrt(cells)) ^ 2) / (cells - 1L)
    stopifnot(isTRUE(all.equal(observed$means, unname(means), tolerance = 1e-6)))
    stopifnot(isTRUE(all.equal(observed$variances, unname(variances), tolerance = 1e-6)))
    stopifnot(isTRUE(all.equal(observed$variances_norm, unname(expected), tolerance = 2e-5)))

    reference <- Seurat::FindVariableFeatures(
        SeuratObject::CreateAssayObject(counts = genes_by_cells),
        selection.method = "vst", nfeatures = 4, verbose = FALSE
    )
    selected <- features[observed$highly_variable]
    stopifnot(setequal(selected, SeuratObject::VariableFeatures(reference)))
    stopifnot(setequal(selected, features[varying]))
    vst <- reference[[]][features, "vst.variance.standardized"]
    relative <- abs(observed$variances_norm / vst - 1)
    stopifnot(all(relative <= 0.1))
    message(sprintf("Seurat VST: %d selected, max relative deviation %.6f", length(selected), max(relative)))
}

check_hvg(commandArgs(trailingOnly = TRUE)[[1]])
