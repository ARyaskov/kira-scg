# Run one independent reference at a time to bound peak resident memory.
suppressPackageStartupMessages(library(Seurat))
stopifnot(as.character(packageVersion("Seurat")) == "6.0.1")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 3L)
mode <- args[1]
dir <- args[2]
out <- args[3]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
save_table <- function(x, name) {
    write.table(x, file.path(out, name), sep="\t", quote=FALSE, row.names=FALSE)
}
features <- read.delim(file.path(dir, "genes.tsv"), header=FALSE, colClasses="character",
                       na.strings=NULL, quote="", comment.char="")
ids <- readLines(file.path(dir, "barcodes.tsv"))
file <- file.path(dir, "matrix.mtx")
if (!file.exists(file)) file <- paste0(file, ".gz")
counts <- as(Matrix::readMM(file), "CsparseMatrix")
if (!inherits(counts,"dgCMatrix")) counts <- as(counts, "dMatrix")
rownames(counts) <- features[[1]]
colnames(counts) <- ids
stopifnot(!anyDuplicated(rownames(counts)), !anyDuplicated(ids))
set.seed(42)
writeLines(capture.output(sessionInfo()), file.path(out,"session.txt"))

if (mode == "sct") {
    obj <- CreateSeuratObject(counts)
    notes <- character()
    obj <- withCallingHandlers(
        SCTransform(obj, vst.flavor="v2", variable.features.n=2000, seed.use=42, verbose=FALSE),
        warning=function(w) {
            notes <<- c(notes, conditionMessage(w))
        })
    writeLines(capture.output(print(table(notes))), file.path(out, "warnings.txt"))
    z <- LayerData(obj, assay="SCT", layer="scale.data")
    stopifnot(identical(colnames(z), ids))
    writeLines(rownames(z), file.path(out,"sct_ids.txt"))
    writeLines(colnames(z), file.path(out,"sct_cells.txt"))
    writeBin(as.numeric(z), file.path(out,"residuals.bin"), endian="little")
    print(dim(z))
} else if (mode %in% c("transfer", "transfer-reverse")) {
    truth <- read.delim(file.path(dirname(dir),"truth.tsv"), colClasses="character")
    stopifnot(identical(truth$id, ids))
    reference <- if (mode == "transfer") "human1" else "human2"
    train <- truth$batch_id == reference
    ref <- CreateSeuratObject(counts[,train])
    query <- CreateSeuratObject(counts[,!train])
    ref <- FindVariableFeatures(NormalizeData(ref,verbose=FALSE),verbose=FALSE)
    query <- NormalizeData(query,verbose=FALSE)
    ref <- RunPCA(ScaleData(ref,verbose=FALSE),npcs=30,verbose=FALSE)
    anchors <- FindTransferAnchors(reference=ref,query=query,reference.reduction="pca",
                                   dims=1:20,verbose=FALSE)
    pred <- TransferData(anchorset=anchors,refdata=setNames(truth$label[train],ids[train]),
                         dims=1:20,verbose=FALSE)
    stopifnot(setequal(rownames(pred),ids[!train]))
    save_table(data.frame(id=rownames(pred),label=pred$predicted.id,
                          score=pred$prediction.score.max), "predictions.tsv")
} else {
    initial <- endsWith(mode, "-initial")
    moderate <- endsWith(mode, "-moderate")
    mode <- sub("-(initial|moderate)$", "", mode)
    stopifnot(mode %in% c("pbmc3k","pbmc10k","pbmc68k"))
    obj <- CreateSeuratObject(counts, min.cells=3, min.features=200)
    mt <- intersect(rownames(obj),features[[1]][startsWith(features[[2]],"MT-")])
    stopifnot(length(mt)>0)
    obj[["percent.mt"]] <- PercentageFeatureSet(obj, features=mt)
    if (moderate) {
        obj <- subset(obj, subset=nFeature_RNA>200 & nFeature_RNA<5000 & percent.mt<10)
    } else if (!initial) {
        obj <- subset(obj, subset=nFeature_RNA>200 & nFeature_RNA<2500 & percent.mt<5)
    }
    obj <- FindVariableFeatures(NormalizeData(obj,verbose=FALSE),nfeatures=2000,verbose=FALSE)
    obj <- RunPCA(ScaleData(obj,verbose=FALSE),npcs=50,verbose=FALSE)
    obj <- FindNeighbors(obj,dims=1:10,verbose=FALSE)
    obj <- FindClusters(obj,resolution=0.5,verbose=FALSE)
    save_table(data.frame(id=colnames(obj),group=Idents(obj),counts=obj$nCount_RNA,
                          genes=obj$nFeature_RNA,mt=obj$percent.mt), "groups.tsv")
    writeLines(VariableFeatures(obj),file.path(out,"variable.txt"))
    writeLines(rownames(obj),file.path(out,"genes.txt"))
    if (!moderate && !initial && mode=="pbmc3k") {
        obj <- RunUMAP(obj,dims=1:10,verbose=FALSE)
        save_table(data.frame(id=colnames(obj),Embeddings(obj,"umap")), "umap.tsv")
        contrast <- FindMarkers(obj,ident.1=5,ident.2=c(0,3),verbose=FALSE)
        save_table(data.frame(id=rownames(contrast),contrast),"contrast.tsv")
    }
    if (initial && mode=="pbmc3k") {
        # Hold PCA fixed while changing the clustering seed and neighbor search independently.
        controls <- data.frame(id=colnames(obj))
        for (method in c("annoy","rann")) {
            graph <- if (method=="annoy") obj else FindNeighbors(
                obj,dims=1:10, nn.method=method, nn.eps=0, verbose=FALSE)
            for (seed in c(0L,42L)) {
                alt <- FindClusters(graph,resolution=0.5,random.seed=seed,verbose=FALSE)
                controls[[paste(method,seed,sep="_")]] <- as.character(Idents(alt))
            }
        }
        save_table(controls, "controls.tsv")
    }
    print(table(Idents(obj)))
}
