# Read the unzipped LPA_in_sample_inputs directory.
read_lpa_inputs <- function(root='LPA_in_sample_inputs') {
  m <- read.delim(file.path(root,'matrix_index.tsv'),stringsAsFactors=FALSE)
  p <- as.integer(m$p);k <- if(m$layout=='upper_row_major_including_diagonal')p*(p+1)/2 else p*p
  con <- file(file.path(root,m$file),'rb');on.exit(close(con))
  x <- readBin(con,'double',n=k,size=8,endian='little')
  stopifnot(length(x)==k,length(readBin(con,'raw',n=1L))==0)
  if(m$layout=='full_row_major') R <- matrix(x,p,p,byrow=TRUE) else {
    R <- matrix(0,p,p);offset<-0
    for(i in seq_len(p)) {
      j<-i:p;values<-x[offset+seq_along(j)]
      R[i,j]<-values;R[j,i]<-values;offset<-offset+length(j)
    }
  }
  a <- read.delim(file.path(root,'associations.tsv'),stringsAsFactors=FALSE)
  stopifnot(nrow(a)==p,!anyDuplicated(a$variant_id),all(is.finite(R)),
    max(abs(diag(R)-1))<1e-8,all(is.finite(a$v)),all(a$n_gwas==m$n_gwas),
    max(abs(a$z-sqrt(m$n_gwas)*a$v))<1e-9,
    identical(as.integer(a$study_variant_index),seq_len(p)-1L))
  dimnames(R)<-list(a$variant_id,a$variant_id)
  list(R=R,v=a$v,z=a$z,N=m$n_gwas,associations=a)
}
# Example:
# source('LPA_in_sample_inputs/read_lpa_inputs.R')
# d <- read_lpa_inputs('LPA_in_sample_inputs')
# R <- d$R; v <- d$v; N <- d$N
# z = sqrt(N)*v, matching the Gaussian-score convention used in these fits.
