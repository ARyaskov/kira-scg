# Independent PBMC3k workflow. Uses Ensembl IDs on both axes throughout.
suppressPackageStartupMessages(library(Seurat))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, as.character(packageVersion("Seurat")) == "6.0.1")
mex <- args[[1]]
out <- args[[2]]
set.seed(42)
genes <- read.delim(file.path(mex, "genes.tsv"), header = FALSE, stringsAsFactors = FALSE)
mt <- genes[[1]][startsWith(genes[[2]], "MT-")]
counts <- Read10X(mex, gene.column = 1L)
stopifnot(ncol(counts) == 2700L)
obj <- CreateSeuratObject(counts, min.cells = 3L, min.features = 200L)
obj[["mt_fraction"]] <- PercentageFeatureSet(obj, features = intersect(mt, rownames(obj))) / 100
obj <- subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & mt_fraction < 0.05)
rust <- zellkonverter::readH5AD(file.path(out, "analysis.h5ad"), reader = "R")
stopifnot(identical(dimnames(obj), dimnames(rust)))
stopifnot(Matrix::nnzero(LayerData(obj, layer = "counts") -
                           SummarizedExperiment::assay(rust, "counts")) == 0L)
obj <- NormalizeData(obj, scale.factor = 10000, verbose = FALSE)
err <- max(abs(LayerData(obj, layer = "data") - SummarizedExperiment::assay(rust, "X")))
stopifnot(err < 1e-5)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000L, verbose = FALSE)
hvgs <- rownames(rust)[SummarizedExperiment::rowData(rust)$highly_variable]
obj <- ScaleData(obj, features = VariableFeatures(obj), scale.max = 10, verbose = FALSE)
obj <- RunPCA(obj, npcs = 50, seed.use = 42, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:10, nn.method = "rann", nn.eps = 0,
                     k.param = 20, prune.SNN = 1/15, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.5, algorithm = 1, n.start = 10,
                    random.seed = 42, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:10, n.neighbors = 30, min.dist = 0.3,
               metric = "cosine", seed.use = 42, verbose = FALSE)
reference <- FindAllMarkers(obj, test.use = "wilcox", only.pos = TRUE, min.pct = 0.1,
                            logfc.threshold = 0.25, return.thresh = 1, verbose = FALSE)
reference <- reference[order(reference$p_val, -reference$avg_log2FC), ]
observed <- read.delim(file.path(out, "markers", "markers.tsv"), stringsAsFactors = FALSE)
cross <- table(as.character(Idents(obj)), as.character(SummarizedExperiment::colData(rust)$louvain))
pairs <- function(x) sum(x * (x - 1) / 2)
a <- pairs(rowSums(cross))
b <- pairs(colSums(cross))
expected <- a * b / pairs(sum(cross))
ari <- (pairs(cross) - expected) / ((a + b) / 2 - expected)
# Mutual largest intersection. Count unmatched reference groups as zero overlap.
overlaps <- vapply(seq_len(nrow(cross)), function(i) {
    j <- which.max(cross[i, ])
    if (which.max(cross[, j]) != i) return(0)
    target <- head(reference$gene[reference$cluster == rownames(cross)[i]], 20)
    query <- head(observed$gene_id[observed$cluster == colnames(cross)[j]], 20)
    length(intersect(target, query)) / 20
}, numeric(1))
print(sessionInfo())
print(dim(obj))
print(cross)
print(list(max_normalization_error = err, shared_hvg = length(intersect(hvgs, VariableFeatures(obj))),
           ari = ari, mean_top20_marker_overlap = mean(overlaps), top20_by_cluster = overlaps))
write.table(reference, file.path(out, "seurat_markers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(barcode = colnames(obj), cluster = Idents(obj), Embeddings(obj, "umap")),
            file.path(out, "seurat_layout.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# Compare ordinary least squares on the rank-deficient fixture used in scale_pca.rs.
i <- 0:5
design <- cbind(1, i, 3 * i, i >= 3)
x <- matrix(c(0,1,0,2, 4,1,0,1, 0,1,0,2, 0,1,6,0, 1,1,0,4, 1,1,0,0), nrow = 6, byrow = TRUE)
fit <- lm.fit(design, x)
stopifnot(fit$rank == 3L)
print(fit$residuals)
print(apply(fit$residuals, 2, var))
stopifnot(length(intersect(hvgs, VariableFeatures(obj))) >= 1980L,
          ari >= 0.90, mean(overlaps) >= 0.80)
