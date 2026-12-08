# Read one exported matrix and the GWAS rows aligned to that matrix.
# root is the extracted LDLR_SMARCA4_inputs_rep001 directory.
read_ldlr_panel <- function(root, panel='reference_500') {
  info <- read.delim(file.path(root,'matrix_index.tsv'),stringsAsFactors=FALSE)
  m <- info[info$label==panel,,drop=FALSE]
  if(nrow(m)!=1L) stop('Unknown or duplicated panel')
  p <- as.integer(m$p)
  k <- if(m$layout=='upper_row_major_including_diagonal') p*(p+1)/2 else p*p
  con <- file(file.path(root,m$matrix_file),'rb')
  on.exit(close(con))
  x <- readBin(con,'double',n=k,size=8L,endian='little')
  if(length(x)!=k || length(readBin(con,'raw',n=1L))) stop('Incorrect matrix file size')
  if(m$layout=='full_row_major') {
    R <- matrix(x,nrow=p,byrow=TRUE)
  } else if(m$layout=='upper_row_major_including_diagonal') {
    R <- matrix(0,p,p);offset<-0L
    for(i in seq_len(p)) {
      j<-i:p;values<-x[offset+seq_along(j)]
      R[i,j]<-values;R[j,i]<-values;offset<-offset+length(j)
    }
  } else stop('Unknown matrix layout')
  variants <- read.delim(file.path(root,m$variants_file),stringsAsFactors=FALSE)
  a <- read.delim(file.path(root,'associations.tsv'),stringsAsFactors=FALSE)
  idx<-match(variants$variant_id,a$variant_id)
  stopifnot(nrow(variants)==p,!anyDuplicated(variants$variant_id),!anyNA(idx))
  a<-a[idx,,drop=FALSE]
  stopifnot(all(a$n==m$n_gwas),all(is.finite(R)),max(abs(diag(R)-1))<1e-8)
  dimnames(R)<-list(variants$variant_id,variants$variant_id)
  list(R=R,v=a$v,n_gwas=m$n_gwas,n_reference=m$n_reference,
       variants=variants,associations=a,panel=panel,replication=m$replication)
}

# Example:
# d <- read_ldlr_panel('LDLR_SMARCA4_inputs_rep001','reference_500')
# R <- d$R; v <- d$v; N <- d$n_gwas
# Use the full GWAS N, not d$n_reference, in the IW likelihood.
# Other panel labels: in_sample_adjusted, reference_5000, reference_1500.
