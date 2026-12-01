source('fit_finimom.R')
cfg <- jsonlite::read_json('config.json',simplifyVector=TRUE)$finimom
# A fast deterministic equivalence test; production iteration counts stay unchanged.
cfg$niter <- 400L; cfg$burnin <- 100L
p <- 30L; N <- 200000
R <- outer(seq_len(p),seq_len(p),function(i,j) .4^abs(i-j))
R[2,] <- R[1,];R[,2] <- R[,1];R[2,2] <- 1
v <- drop(R %*% replace(numeric(p),c(1,20),c(.05,.04))) + seq(-.001,.001,length.out=p)
for (insample in c(TRUE,FALSE)) {
  actual <- fit_finimom(v,R,N,insample,1234L,cfg)
  expected <- finimom::finimom(beta=v,se=rep(1/sqrt(N),p),eaf=NULL,R=R,n=N,
    insampleLD=insample,standardize=FALSE,maxsize=10,niter=400L,burnin=100L,seed=1234L,
    pip=TRUE,cs=TRUE,cs_level=.95,clump=TRUE,clump_r2=.99^2,
    check_ld=!insample,ala=FALSE,purity=NULL,verbose=FALSE)
  stopifnot(identical(actual,expected))
  check <- summarize_native(actual,p)
  stopifnot(check$diagnostics$retained_samples==300L,
            all(unlist(check$sets)>=0),all(unlist(check$sets)<p))
}
# Explicitly check the author's formal defaults we rely on.
f <- formals(finimom::finimom)
stopifnot(f$niter==12500,f$burnin==2500,f$maxsize==10,is.null(f$u),is.null(f$tau),is.null(f$purity))
cat('Native wrapper exactly matches direct FiniMOM calls (both LD modes), including clumping/PIP mapping.\n')
