check_r_environment <- function() {
  parent <- Sys.getenv('RCC_SOURCE_BUNDLE')
  if(!nzchar(parent)) stop('Activate setup.sh --activate first')
  old <- getwd();on.exit(setwd(old));setwd(parent)
  e <- new.env(parent=globalenv());sys.source('r_environment.R',envir=e)
  e$check_r_environment()
  stopifnot(as.character(packageVersion('susieR'))=='0.16.6')
}
