# Export Seurat results independently of the native expression and labels.
suppressPackageStartupMessages(library(Seurat))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, as.character(packageVersion("Seurat")) == "6.0.1")
options(Seurat.nthreads = 1L)
if (args[[1]] == "--cluster") {
    # Symmetric SNN produced by the native analysis, before any grouping.
    input <- Matrix::readMM(args[[2]])
    graph <- as(as(input, "CsparseMatrix"), "dgCMatrix")
    rownames(graph) <- colnames(graph) <- as.character(seq_len(nrow(graph)))
    groups <- FindClusters(graph, resolution = 0.5, algorithm = 1, n.start = 10,
                           n.iter = 10, random.seed = 42, verbose = FALSE)
    writeLines(as.character(groups[[1]]), paste0(args[[2]], ".labels"))
    quit(status = 0L)
}
mex <- args[[1]]
root <- args[[2]]
out <- tempfile("seurat-")
dir.create(out)
dest <- function(name) file.path(out, name)
write_sparse <- function(x, stem) {
    x <- as(x, "dgCMatrix")
    writeBin(x@p, dest(paste0(stem, ".p")), size = 4L, endian = "little")
    writeBin(x@i, dest(paste0(stem, ".i")), size = 4L, endian = "little")
    writeBin(x@x, dest(paste0(stem, ".x")), size = 8L, endian = "little")
}
table_out <- function(x, name) {
    write.table(x, dest(name), sep = "\t", row.names = FALSE, quote = FALSE)
}
set.seed(42)
genes <- read.delim(file.path(mex, "genes.tsv"), header = FALSE, stringsAsFactors = FALSE)
mt <- genes[[1]][startsWith(genes[[2]], "MT-")]
counts <- Read10X(mex, gene.column = 1L)
stopifnot(identical(dim(counts), c(32738L, 2700L)))
obj <- CreateSeuratObject(counts, min.cells = 3L, min.features = 200L)
obj[["mt_fraction"]] <- PercentageFeatureSet(obj, features = intersect(mt, rownames(obj))) / 100
obj <- subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & mt_fraction < 0.05)
print(dim(obj))
stopifnot(nrow(obj) == 13714L, ncol(obj) == 2638L)
write_sparse(LayerData(obj, layer = "counts"), "counts")
obj <- NormalizeData(obj, scale.factor = 10000, verbose = FALSE)
write_sparse(LayerData(obj, layer = "data"), "normalized")
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000L, verbose = FALSE)
hvg <- VariableFeatures(obj)
writeLines(rownames(obj), dest("genes.txt"))
writeLines(hvg, dest("hvg.txt"))
hvf <- HVFInfo(obj)
stopifnot(identical(rownames(hvf), rownames(obj)))
write.table(hvf, dest("hvf.tsv"), sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)
writeLines(colnames(obj), dest("cells.txt"))
obj <- ScaleData(obj, features = hvg, scale.max = 10, verbose = FALSE)
writeBin(as.numeric(LayerData(obj, layer = "scale.data")[hvg, ]), dest("scaled.f64"),
         size = 8L, endian = "little")
obj <- RunPCA(obj, npcs = 50, seed.use = 42, verbose = FALSE)
pcs <- Embeddings(obj, "pca")
stopifnot(identical(rownames(pcs), colnames(obj)))
table_out(data.frame(id = rownames(pcs), pcs), "pca.tsv")
obj <- FindNeighbors(obj, dims = 1:10, nn.method = "rann", nn.eps = 0,
                     k.param = 20, prune.SNN = 1/15, verbose = FALSE)
write_sparse(t(obj[["RNA_nn"]]), "knn")
write_sparse(t(obj[["RNA_snn"]]), "snn")
obj <- FindClusters(obj, resolution = 0.5, algorithm = 1, n.start = 10,
                    random.seed = 42, verbose = FALSE)
print(table(Idents(obj)))
table_out(data.frame(barcode = colnames(obj), cluster = Idents(obj),
                     mt_fraction = obj$mt_fraction), "clusters.tsv")
obj <- RunUMAP(obj, dims = 1:10, n.neighbors = 30, min.dist = 0.3,
               metric = "cosine", seed.use = 42, verbose = FALSE)
table_out(data.frame(barcode = colnames(obj), cluster = Idents(obj), Embeddings(obj, "umap")),
          "seurat_layout.tsv")
reference <- FindAllMarkers(obj, test.use = "wilcox", only.pos = TRUE, min.pct = 0.1,
                            logfc.threshold = 0.25, return.thresh = 1, verbose = FALSE)
stopifnot(setequal(as.character(reference$cluster), as.character(Idents(obj))))
# Keep the original Seurat p-values and effect-based tie break. The base R
# two-sided normal approximation can round the upper tail to zero when
# evaluating 1 - p. Recompute log probabilities from the Seurat data alone
# with midranks, tie correction and no continuity adjustment for comparison.
data <- LayerData(obj, layer = "data")
membership <- as.character(Idents(obj))
stopifnot(identical(colnames(data), names(Idents(obj))))
log_wilcox <- function(gene, group) {
    y <- as.numeric(data[gene, ])
    inside <- membership == group
    n <- length(y)
    a <- sum(inside)
    b <- n - a
    r <- rank(y)
    ties <- tabulate(as.integer(2 * r))
    variance <- a * b / 12 * (n + 1 - sum(ties^3 - ties) / (n * (n - 1)))
    z <- (sum(r[inside]) - a * (n + 1) / 2) / sqrt(variance)
    log(2) + pnorm(-abs(z), log.p = TRUE)
}
reference$log_p_no_continuity <- mapply(log_wilcox, reference$gene,
                                        as.character(reference$cluster))
stopifnot(all(is.finite(reference$log_p_no_continuity)))
reference <- reference[order(reference$p_val, -reference$avg_log2FC), ]
table_out(reference, "seurat_markers.tsv")
i <- 0:5
design <- cbind(1, i, 3 * i, i >= 3)
x <- matrix(c(0,1,0,2, 4,1,0,1, 0,1,0,2, 0,1,6,0, 1,1,0,4, 1,1,0,0), nrow = 6, byrow = TRUE)
fit <- lm.fit(design, x)
expected <- cbind(c(-13,32,-19,-5,4,1)/12, rep(0, 6), c(-1.5,0,1.5,2.5,-2,-0.5),
                  c(1,-2,1,-4,8,-4)/3)
stopifnot(fit$rank == 3L, max(abs(fit$residuals - expected)) < 1e-12)
writeLines(capture.output(sessionInfo()), dest("session.txt"))

# Keep the small reference products. The temporary CSC buffers are consumed
# by the independent AnnData reader before this R session exits.
for (name in c("seurat_markers.tsv", "seurat_layout.tsv", "session.txt")) {
    to <- if (name == "session.txt") "seurat_session.txt" else name
    stopifnot(file.copy(dest(name), file.path(root, to), overwrite = TRUE))
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
status <- system2(Sys.getenv("PYTHON", "python3"),
                  c("-B", shQuote(file.path(dirname(script), "analysis_seurat.py")),
                    shQuote(out), shQuote(root)))
stopifnot(status == 0L)
