# Reference calculations for the native SCT model and common-depth correction.
suppressPackageStartupMessages(library(Seurat))
stopifnot(as.character(packageVersion("Seurat")) == "6.0.1")
args <- commandArgs(TRUE)
input <- args[1]
out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
x <- as(Matrix::readMM(file.path(input,"matrix.mtx")), "CsparseMatrix")
dimnames(x) <- list(read.delim(file.path(input,"genes.tsv"),header=FALSE)[[1]],
                    readLines(file.path(input,"barcodes.tsv")))
write_mex <- function(x, path) {
  dir.create(path,recursive=TRUE,showWarnings=FALSE)
  Matrix::writeMM(x, file.path(path,"matrix.mtx"))
  writeLines(paste(rownames(x),rownames(x),sep="\t"),file.path(path,"genes.tsv"))
  writeLines(colnames(x),file.path(path,"barcodes.tsv"))
}
fit <- function(x) SCTransform(CreateSeuratObject(x),vst.flavor="v2",
                               variable.features.n=2000,seed.use=42,verbose=FALSE)
if (args[3] == "fit") {
  obj <- fit(x)
  write_mex(LayerData(obj,assay="SCT",layer="counts"),file.path(out,"corrected"))
  z <- LayerData(obj,assay="SCT",layer="scale.data")
  writeLines(rownames(z),file.path(out,"residual_ids.txt"))
  writeBin(as.numeric(z),file.path(out,"residuals.bin"),endian="little")
} else {
  batches <- lapply(1:2, function(k) {
    part <- x[,seq(k,ncol(x),by=2)]
    write_mex(part, file.path(out,paste0("source",k)))
    fit(part)
  })
  combined <- merge(batches[[1]], batches[[2]])
  combined <- PrepSCTFindMarkers(combined,verbose=TRUE)
  write_mex(LayerData(combined,assay="SCT",layer="counts"),file.path(out,"prepared"))
}
