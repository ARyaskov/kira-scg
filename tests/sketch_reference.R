# Run the Seurat in-memory reference on the same full sparse input.
suppressPackageStartupMessages(library(Seurat))
stopifnot(as.character(packageVersion("Seurat")) == "6.0.1")
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(2L, 3L))
input <- args[1]
out <- args[2]
dir.create(out, recursive=TRUE,showWarnings=FALSE)
tab <- function(x,file) write.table(x,file.path(out,file),sep="\t",quote=FALSE,row.names=FALSE)
x <- as(Matrix::readMM(file.path(input,"matrix.mtx")), "CsparseMatrix")
dimnames(x) <- list(read.delim(file.path(input,"genes.tsv"),header=FALSE)[[1]],
                    readLines(file.path(input,"barcodes.tsv")))
set.seed(42)
obj <- FindVariableFeatures(NormalizeData(CreateSeuratObject(x),verbose=FALSE),verbose=FALSE)
if (length(args) == 3L) {
    native <- read.delim(args[3], colClasses="character", quote="", comment.char="")
    stopifnot(identical(native$barcode, colnames(obj)), all(native$selected %in% c("true", "false")))
    selected <- native$barcode[native$selected=="true"]
    stopifnot(length(selected) > 20L)
    obj[["sketch"]] <- subset(obj[["RNA"]], cells=selected)
    stopifnot(identical(colnames(obj[["sketch"]]), selected))
} else {
    obj <- SketchData(obj, ncells=600, method="LeverageScore", seed=42,verbose=FALSE)
}
scores <- data.frame(id=colnames(obj), selected=colnames(obj) %in% colnames(obj[["sketch"]]))
if (length(args) == 2L) scores$leverage <- obj$leverage.score
tab(scores,"scores.tsv")
DefaultAssay(obj) <- "sketch"
obj <- FindVariableFeatures(obj,verbose=FALSE)
obj <- RunPCA(ScaleData(obj,verbose=FALSE),npcs=20,verbose=FALSE)
obj <- FindClusters(FindNeighbors(obj,dims=1:10,verbose=FALSE),resolution=0.5,verbose=FALSE)
obj <- RunUMAP(obj,dims=1:10,return.model=TRUE,verbose=FALSE)
obj <- ProjectData(obj,assay="RNA",sketched.assay="sketch",sketched.reduction="pca",
                  full.reduction="fullpca",dims=1:10,refdata=list(group="seurat_clusters"),
                  umap.model="umap",verbose=FALSE)
tab(data.frame(id=colnames(obj),cluster=obj$group,Embeddings(obj,"fullpca")),"projected.tsv")
