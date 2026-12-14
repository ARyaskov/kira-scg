check_markers <- function(binary) {
    scratch <- tempfile()
    dir.create(scratch)
    on.exit(unlink(scratch, recursive = TRUE))

    metadata <- file.path(scratch, "metadata.tsv")
    output <- file.path(scratch, "markers")
    counts <- matrix(
        c(4, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0),
        nrow = 3,
        dimnames = list(c("MT-CO1", "ENSG100002", "ENSG100003"), paste0("dirty-", 1:4))
    )
    group <- factor(c("A", "A", "B", "B"))
    annotations <- data.frame(barcode = colnames(counts), cluster = group)
    write.table(
        annotations[c(3L, 1L, 4L, 2L), ], metadata,
        sep = "\t", quote = FALSE, row.names = FALSE
    )
    status <- system2(binary, c(
        "markers", "--input", "tests/fixtures/dirty_10x",
        "--metadata", shQuote(metadata), "--group-by", "cluster",
        "--group", "A", "--reference", "B", "--method", "wilcoxon",
        "--continuity-correction", "--pvalue-method", "asymptotic", "--out", shQuote(output)
    ))
    stopifnot(status == 0L)
    table <- read.delim(file.path(output, "markers.tsv"), row.names = "gene_id")
    stopifnot(setequal(rownames(table), rownames(counts)))
    table <- table[rownames(counts), ]
    stopifnot(all(table$group == "A"), all(table$reference == "B"), all(table$status == "ok"))

    # The fixture distinguishes the U orientation and includes tied zeros.
    stopifnot(isTRUE(all.equal(table$u_statistic, c(2.5, 4, 2), tolerance = 1e-12)))
    stopifnot(isTRUE(all.equal(table$auroc, c(0.625, 1, 0.5), tolerance = 1e-12)))

    # Base R gives an additional oracle for tie and continuity corrections.
    base_p <- apply(counts, 1, function(feature) {
        stats::wilcox.test(
            feature[group == "A"], feature[group == "B"],
            exact = FALSE, correct = TRUE
        )$p.value
    })
    stopifnot(isTRUE(all.equal(table$p_value, unname(base_p), tolerance = 1e-12)))
    stopifnot(isTRUE(all.equal(table$p_adjusted, unname(p.adjust(base_p, "BH")), tolerance = 1e-12)))
    message("Base R Wilcoxon and BH checks passed.")

    reference <- presto::wilcoxauc(Matrix::Matrix(counts, sparse = TRUE), group)
    reference <- reference[reference$group == "A", ]
    reference <- reference[match(rownames(counts), reference$feature), ]
    stopifnot(identical(reference$feature, rownames(counts)))
    stopifnot(isTRUE(all.equal(table$u_statistic, reference$statistic, tolerance = 1e-12)))
    stopifnot(isTRUE(all.equal(table$auroc, reference$auc, tolerance = 1e-12)))
    stopifnot(isTRUE(all.equal(table$p_value, reference$pval, tolerance = 1e-12)))
    message("Presto Wilcoxon U, AUROC, and p-value checks passed.")

    normalized_output <- file.path(scratch, "markers-normalized")
    status <- system2(binary, c(
        "markers", "--input", "tests/fixtures/dirty_10x",
        "--metadata", shQuote(metadata), "--group-by", "cluster",
        "--group", "A", "--reference", "B", "--method", "wilcoxon",
        "--normalize", "--fold-change", "seurat", "--adjust-method", "bonferroni",
        "--pvalue-method", "asymptotic", "--continuity-correction",
        "--out", shQuote(normalized_output)
    ))
    stopifnot(status == 0L)
    table <- read.delim(file.path(normalized_output, "markers.tsv"), row.names = "gene_id")
    stopifnot(setequal(rownames(table), rownames(counts)))
    object <- Seurat::CreateSeuratObject(counts)
    object$cluster <- group
    object <- Seurat::NormalizeData(object, verbose = FALSE)
    seurat <- Seurat::FindMarkers(
        object, group.by = "cluster", ident.1 = "A", ident.2 = "B",
        test.use = "wilcox", min.pct = 0, logfc.threshold = 0,
        min.cells.group = 2, min.cells.feature = 1, verbose = FALSE
    )
    stopifnot(setequal(rownames(seurat), rownames(counts)))
    seurat <- seurat[rownames(table), ]
    stopifnot(isTRUE(all.equal(table$log2_fold_change, seurat$avg_log2FC, tolerance = 2e-6)))
    stopifnot(isTRUE(all.equal(table$p_value, seurat$p_val, tolerance = 1e-12)))
    stopifnot(isTRUE(all.equal(table$p_adjusted, seurat$p_val_adj, tolerance = 1e-12)))
    message("Seurat FindMarkers log fold change, Wilcoxon, and Bonferroni checks passed.")
}

check_markers(commandArgs(trailingOnly = TRUE)[[1]])
