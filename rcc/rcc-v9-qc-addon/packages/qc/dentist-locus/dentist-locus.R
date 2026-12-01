# Run the original DENTIST algorithm on one pre-specified locus.
# z and R0 must have identical variant order and effect-allele orientation.
dentist_locus <- function(z, R0, N_ref, ids = names(z),
                         output_prefix = tempfile("dentist-locus-"),
                         n_iter = 10L, svd_prop = 0.5, threads = 1L,
                         p_threshold = 5e-8, timeout = 600,
                         executable = file.path(.dentist_locus_dir, "bin", "dentist-locus")) {
  validate_dentist_locus(z, R0, N_ref, ids, n_iter, svd_prop, threads,
                        p_threshold, timeout)
  if (is.null(ids)) ids <- as.character(seq_along(z))
  if (!file.exists(executable)) stop("Build the adapter first: python3 dentist-locus/build.py")
  executable <- normalizePath(executable, mustWork = TRUE)
  if (length(output_prefix) != 1L || is.na(output_prefix) || !nzchar(output_prefix))
    stop("output_prefix must be a nonempty path")
  dir.create(dirname(output_prefix), recursive = TRUE, showWarnings = FALSE)
  output_prefix <- file.path(normalizePath(dirname(output_prefix)), basename(output_prefix))
  paths <- paste0(output_prefix, c(".R.bin", ".z.bin", ".tsv", ".log", ".rds"))
  if (any(file.exists(paths))) stop("Output prefix already exists; choose a new prefix")

  # Symmetric R0 has identical row/column-major bytes. C++ reads it row-major.
  writeBin(as.double(R0), paths[1L], size = 8L, endian = .Platform$endian)
  writeBin(as.double(z), paths[2L], size = 8L, endian = .Platform$endian)
  on.exit(unlink(paths[1:2]), add = TRUE)
  args <- c(length(z), N_ref, paths[1L], paths[2L], paths[3L],
            n_iter, svd_prop, threads)
  started <- proc.time()[[3L]]
  status <- system2(executable, vapply(as.character(args), shQuote, character(1)),
                    stdout = paths[4L], stderr = paths[4L], timeout = timeout)
  if (status != 0L) stop("DENTIST failed (exit ", status, "); inspect ", paths[4L])
  statistics <- read.delim(paths[3L], check.names = FALSE)
  if (!identical(statistics$index, seq_along(z)) ||
      any(!is.finite(statistics$statistic)) || any(statistics$statistic < 0))
    stop("DENTIST did not return valid statistics for every input variant")
  statistics$id <- ids
  statistics$p_value <- pchisq(statistics$statistic, df = 1, lower.tail = FALSE)
  statistics$minus_log10_p <- -pchisq(statistics$statistic, df = 1,
                                     lower.tail = FALSE, log.p = TRUE) / log(10)
  statistics$removed <- statistics$minus_log10_p > -log10(p_threshold)
  statistics$duplicate <- as.logical(statistics$duplicate)
  result <- list(statistics = statistics, keep = which(!statistics$removed),
    removed = which(statistics$removed),
    settings = list(N_ref = N_ref, n_iter = n_iter, svd_prop = svd_prop,
      threads = threads, p_threshold = p_threshold,
      internal_p_threshold = 5.0369e-8, GWAS_group_p = .01,
      duplicate_r2 = .99, genomic_control = FALSE,
      partition_seeds = "upstream fixed seeds: 10 initially, then 20000 + 20000*t"),
    diagnostics = list(window = c(first = 1L, last = length(z)),
      tested = nrow(statistics), seconds = unname(proc.time()[[3L]] - started),
      executable = executable, executable_md5 = unname(tools::md5sum(executable)),
      log = paths[4L], output = paths[3L]))
  saveRDS(result, paths[5L])
  result
}

validate_dentist_locus <- function(z, R0, N_ref, ids, n_iter, svd_prop,
                                  threads, p_threshold, timeout) {
  integer_scalar <- function(x, minimum) is.numeric(x) && length(x) == 1L &&
    is.finite(x) && x >= minimum && x <= .Machine$integer.max && x == floor(x)
  if (!is.numeric(z) || !is.null(dim(z)) || length(z) < 20L || any(!is.finite(z)))
    stop("z must be a finite numeric vector with at least 20 variants")
  if (!is.matrix(R0) || !is.numeric(R0) || !identical(dim(R0), rep(length(z), 2L)) ||
      any(!is.finite(R0)) || max(abs(R0 - t(R0))) > 1e-10 ||
      max(abs(diag(R0) - 1)) > 1e-10 || max(abs(R0)) > 1 + 1e-10)
    stop("R0 must be a finite symmetric correlation matrix matching z")
  if (!integer_scalar(N_ref, 20L) || !integer_scalar(n_iter, 1L) ||
      !integer_scalar(threads, 1L)) stop("N_ref, n_iter and threads must be valid integers")
  if (length(svd_prop) != 1L || !is.finite(svd_prop) || svd_prop <= 0 || svd_prop > 1 ||
      length(p_threshold) != 1L || !is.finite(p_threshold) || p_threshold <= 0 || p_threshold >= 1 ||
      length(timeout) != 1L || !is.finite(timeout) || timeout <= 0)
    stop("Invalid svd_prop, p_threshold or timeout")
  if (!is.null(ids) && (length(ids) != length(z) || anyNA(ids) ||
                       anyDuplicated(ids) || any(!nzchar(as.character(ids)))))
    stop("ids must identify every variant uniquely")
  if (!is.null(rownames(R0)) && !is.null(colnames(R0)) &&
      !identical(rownames(R0), colnames(R0))) stop("R0 row and column names differ")
  for (matrix_ids in list(rownames(R0), colnames(R0)))
    if (!is.null(matrix_ids) && !is.null(ids) &&
        !identical(matrix_ids, as.character(ids))) stop("Variant order differs between ids and R0")
  if (!is.null(names(z)) && !is.null(ids) && !identical(names(z), as.character(ids)))
    stop("Variant order differs between ids and z")
}

# Resolve the binary relative to this file, regardless of the caller's directory.
.dentist_locus_dir <- local({
  files <- lapply(sys.frames(), function(frame) frame$ofile)
  files <- Filter(Negate(is.null), files)
  if (!length(files)) stop("Load dentist-locus.R using source()")
  dirname(normalizePath(tail(files, 1L)[[1L]], mustWork = TRUE))
})
