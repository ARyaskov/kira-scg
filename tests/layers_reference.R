# Check actual Seurat layer operations against a native split and join.
suppressPackageStartupMessages(library(Seurat))
stopifnot(as.character(packageVersion("Seurat"))=="6.0.1")
args <- commandArgs(TRUE)
input <- args[1]
out <- args[2]
read_matrix <- function(path,features) {
  x <- as(Matrix::readMM(file.path(path,"matrix.mtx")), "CsparseMatrix")
  dimnames(x) <- list(read.delim(file.path(path,features),header=FALSE)[[1]],
                      readLines(file.path(path,"barcodes.tsv")))
  x
}
original <- read_matrix(input,"genes.tsv")
obj <- CreateSeuratObject(original)
groups <- read.delim(file.path(out,"groups.tsv"),colClasses="character")
f <- groups$group[match(colnames(obj),groups$barcode)]
stopifnot(!anyNA(f))
obj[["RNA"]] <- split(obj[["RNA"]], f=f)
compare <- function(layer) {
  x <- LayerData(obj,assay="RNA",layer=layer)
  y <- read_matrix(file.path(out,layer),"features.tsv")
  stopifnot(identical(dimnames(x),dimnames(y)), Matrix::nnzero(x-y)==0)
  cat(layer, nrow(x),ncol(x),Matrix::nnzero(x),sum(x),"\n")
}
for (layer in Layers(obj[["RNA"]])) compare(layer)
obj <- JoinLayers(obj,assay="RNA")
compare("counts")
