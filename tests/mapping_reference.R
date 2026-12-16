# Compare two anchor strategies and a projected reference manifold on held-out donors.
suppressPackageStartupMessages(library(Seurat))
stopifnot(as.character(packageVersion("Seurat")) == "6.0.1")
args <- commandArgs(TRUE)
src <- args[1]
out <- args[2]
method <- args[3]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
tab <- function(x,file) write.table(x,file.path(out,file),sep="\t",quote=FALSE,row.names=FALSE)
truth <- read.delim(file.path(src,"truth.tsv"),colClasses="character")
train <- truth$batch_id == args[4]
stopifnot(length(unique(truth$batch_id))==2, any(train), any(!train))
dir <- file.path(src,"pancreas")
x <- as(Matrix::readMM(file.path(dir,"matrix.mtx.gz")),"CsparseMatrix")
dimnames(x) <- list(read.delim(file.path(dir,"genes.tsv"),header=FALSE)[[1]],
                    readLines(file.path(dir,"barcodes.tsv")))
stopifnot(identical(colnames(x),truth$id))
make <- function(z,name) {
  path <- file.path(out,name)
  dir.create(path,showWarnings=FALSE)
  Matrix::writeMM(z,file.path(path,"matrix.mtx"))
  writeLines(paste(rownames(z),rownames(z),sep="\t"),file.path(path,"genes.tsv"))
  writeLines(colnames(z),file.path(path,"barcodes.tsv"))
  FindVariableFeatures(NormalizeData(CreateSeuratObject(z),verbose=FALSE),verbose=FALSE)
}
set.seed(42)
ref <- make(x[,train],"reference")
q <- make(x[,!train],"query")
ref$label <- truth$label[train]
ref <- RunPCA(ScaleData(ref,verbose=FALSE),npcs=30,verbose=FALSE)
ref <- RunUMAP(ref,dims=1:20,return.model=TRUE,verbose=FALSE)
tab(data.frame(id=colnames(ref),label=ref$label,depth=log1p(ref$nCount_RNA)),"metadata.tsv")
tab(data.frame(id=colnames(ref),Embeddings(ref,"umap")),"reference-umap.tsv")
if (method=="map") {
  anchors <- FindTransferAnchors(reference=ref,query=q,reduction="pcaproject",
                                 reference.reduction="pca",dims=1:20,verbose=FALSE)
  mapped <- MapQuery(anchorset=anchors,query=q,reference=ref,refdata=list(label="label"),
                     reference.reduction="pca",reduction.model="umap",verbose=FALSE)
  tab(data.frame(id=colnames(mapped),Embeddings(mapped,"ref.umap"),
                 label=mapped$predicted.label),"mapped.tsv")
  quit(save="no")
}
anchors <- FindTransferAnchors(reference=ref,query=q,reduction=method,
                 dims=1:20,npcs=30,verbose=FALSE)
saveRDS(anchors,file.path(out,"anchors.rds"))
weights <- if (method=="cca") "cca" else "pcaproject"
label <- TransferData(anchorset=anchors,refdata=setNames(ref$label,colnames(ref)),
                      weight.reduction=weights,dims=1:20,verbose=FALSE)
tab(data.frame(id=rownames(label),label=label$predicted.id),"predictions.tsv")
depth <- matrix(log1p(ref$nCount_RNA),nrow=1,dimnames=list("depth",colnames(ref)))
pred <- TransferData(anchorset=anchors,refdata=depth,weight.reduction=weights,
                     dims=1:20,verbose=FALSE)
tab(data.frame(id=colnames(pred),depth=as.numeric(LayerData(pred,layer="data"))),"depth.tsv")
