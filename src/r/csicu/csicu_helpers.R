# ==============================================================================
# Shared helpers for the CSICU external-validation R layer
# Script: src/r/csicu/csicu_helpers.R
#
# `source_functions_only()` evaluates ONLY top-level `name <- function(...)` definitions of an
# existing MIMIC-IV pipeline script (never its `main()` call), so that the CSICU layer re-uses the
# exact frozen-pipeline implementations (feature engineering, entropy, kappa, C-index, DCA ...)
# instead of re-implementing them.
# ==============================================================================

source_functions_only <- function(path, keep = NULL, envir = globalenv()) {
  exprs <- parse(file = path, keep.source = FALSE)
  loaded <- character(0)
  for (e in exprs) {
    if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
        is.name(e[[2]]) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) {
      nm <- as.character(e[[2]])
      if (is.null(keep) || nm %in% keep) {
        eval(e, envir = envir)
        loaded <- c(loaded, nm)
      }
    }
  }
  if (!is.null(keep)) {
    miss <- setdiff(keep, loaded)
    if (length(miss) > 0L) stop(sprintf("Functions not found in %s: %s", path, paste(miss, collapse = ", ")))
  }
  invisible(loaded)
}

read_pq_any <- function(path) {
  if (requireNamespace("nanoparquet", quietly = TRUE)) return(as.data.frame(nanoparquet::read_parquet(path)))
  if (requireNamespace("arrow", quietly = TRUE)) return(as.data.frame(arrow::read_parquet(path)))
  stop("Either `nanoparquet` or `arrow` is required for Parquet I/O.")
}

# Privacy red line in R: patient-level data frames may never be printed / head()-ed.
install_r_print_guard <- function() {
  blocker <- function(...) stop("PRIVACY RED LINE: printing / head() / tail() of patient-level data is disabled in the CSICU pipeline.")
  assign("head", blocker, envir = globalenv())
  assign("tail", blocker, envir = globalenv())
  assign("View", blocker, envir = globalenv())
  assign("print.data.frame", blocker, envir = globalenv())
  assign("print.tbl_df", blocker, envir = globalenv())
  invisible(TRUE)
}

sha256_of_file <- function(path) {
  out <- tryCatch(system2("shasum", c("-a", "256", shQuote(path)), stdout = TRUE, stderr = FALSE), error = function(e) "")
  if (length(out) == 0L || !nzchar(out[1])) return(NA_character_)
  strsplit(out[1], "\\s+")[[1]][1]
}
