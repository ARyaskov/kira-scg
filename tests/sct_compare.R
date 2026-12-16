suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(TRUE)
r <- args[1]
rust <- args[2]
read_mex <- function(dir) {
  g <- if(file.exists(file.path(dir, "features.tsv"))) "features.tsv" else "genes.tsv"
  path <- file.path(dir,"matrix.mtx")
  if (!file.exists(path)) path <- paste0(path,".gz")
  x <- as(readMM(path), "CsparseMatrix")
  dimnames(x) <- list(as.character(read.delim(file.path(dir,g),header=FALSE)[[1]]),
                      readLines(file.path(dir,"barcodes.tsv")))
  x
}
compare <- function(a,b) {
  genes <- intersect(rownames(a),rownames(b))
  cells <- intersect(colnames(a),colnames(b))
  stopifnot(length(cells)>0,length(genes)>0,length(cells)==ncol(a),length(cells)==ncol(b),
            length(genes)==nrow(a),length(genes)==nrow(b))
  cat("Gene counts, reference and native",nrow(a),nrow(b),"\n")
  b <- b[genes,cells,drop=FALSE]
  a <- a[genes,cells,drop=FALSE]
  difference <- a-b
  union_nnz <- nnzero(a+b)
  cat("Changed entries among positions nonzero in either matrix",nnzero(difference),union_nnz,"\n")
  cat(sprintf("%d genes across %d cells. Identical %.9f. RMSE %.9f. Maximum %.9f.\n",nrow(a),ncol(a),
              1-nnzero(difference)/length(a),sqrt(sum(difference^2)/length(a)),max(abs(difference))))
}
sub <- if(length(args)>2 && args[3]=="prepare") "prepared" else "corrected"
compare(read_mex(file.path(r,sub)),read_mex(file.path(rust,"corrected")))
if(sub!="corrected") quit()
ref_ids <- readLines(file.path(r,"residual_ids.txt"))
path <- file.path(rust,"residuals.tsv")
if (!file.exists(path)) path <- paste0(path,".gz")
native <- as.matrix(read.delim(path,check.names=FALSE,row.names=1))
path <- file.path(r,"residuals.bin")
con <- if(file.exists(path)) file(path,"rb") else gzfile(paste0(path,".gz"),"rb")
values <- readBin(con,"double",n=length(ref_ids)*ncol(native),size=8,endian="little")
close(con)
r_cells <- readLines(file.path(r,"corrected","barcodes.tsv"))
stopifnot(length(values)==length(ref_ids)*ncol(native), !anyDuplicated(ref_ids),
          !anyDuplicated(r_cells), setequal(colnames(native),r_cells))
reference <- matrix(values,nrow=length(ref_ids),dimnames=list(ref_ids,r_cells))
genes <- intersect(ref_ids,rownames(native))
stopifnot(length(genes)>0, all(is.finite(reference)), all(is.finite(native)))
reference <- reference[genes,colnames(native),drop=FALSE]
native <- native[genes,,drop=FALSE]
cors <- vapply(seq_along(genes), function(i) cor(reference[i,],native[i,]), numeric(1))
cat(sprintf("Residual shared genes %d. Pearson p50 %.9f. Pearson p05 %.9f. RMSE %.9f.\n",
            length(genes),median(cors,na.rm=TRUE),quantile(cors,.05,na.rm=TRUE),sqrt(mean((reference-native)^2))))
