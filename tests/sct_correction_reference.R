suppressPackageStartupMessages(library(sctransform))
args <- commandArgs(TRUE)
manifest_path <- args[1]
native <- args[2]
batches <- jsonlite::fromJSON(manifest_path)
read_counts <- function(path) {
    if(!file.exists(path)) path <- paste0(path,".gz")
    as(Matrix::readMM(path), "CsparseMatrix")
}
stopifnot(nrow(batches)>0)
batch_results <- lapply(seq_len(nrow(batches)),function(i) {
    batch <- batches[i,]
    x <- read_counts(file.path(batch$input,"matrix.mtx"))
    axis <- if (file.exists(file.path(batch$input,"features.tsv"))) "features.tsv" else "genes.tsv"
    features <- read.delim(file.path(batch$input,axis),header=FALSE)
    if(ncol(features) > 2L) {
      keep <- features[[3]] == "Gene Expression"
      x <- x[keep,,drop=FALSE]
      features <- features[keep,,drop=FALSE]
    }
    dimnames(x) <- list(as.character(features[[1]]),readLines(file.path(batch$input,"barcodes.tsv")))
    depths <- Matrix::colSums(x)
    model <- jsonlite::fromJSON(batch$model)
    pars <- cbind(theta=1/model$genes$overdispersion,
                  "(Intercept)"=log(model$genes$rate),log_umi=log(10))
    rownames(pars) <- model$genes$id
    cells <- data.frame(log_umi=log10(depths),row.names=colnames(x))
    params <- list(model_str="y ~ log_umi",cell_attr=cells,
                   arguments=list(latent_var="log_umi",bin_size=500),model_pars_fit=pars)
    list(x=x,params=params)
})
target <- jsonlite::fromJSON(file.path(native,"summary.json"))$correction_depth
counts <- read_counts(file.path(native,"corrected","matrix.mtx"))
dimnames(counts) <- list(as.character(read.delim(file.path(native,"corrected","features.tsv"),header=FALSE)[[1]]),
                        readLines(file.path(native,"corrected","barcodes.tsv")))
differences <- 0
for(run in batch_results) {
    oracle <- correct_counts(run$params,run$x,scale_factor=target,verbosity=0)
    actual <- counts[rownames(oracle),colnames(oracle),drop=FALSE]
    differences <- differences + Matrix::nnzero(actual-oracle)
}
cat("sctransform correction disagreements",differences,"\n")
stopifnot(differences == 0)
