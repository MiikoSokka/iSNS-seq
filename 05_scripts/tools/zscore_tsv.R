#!/usr/bin/env Rscript

main <- function() {
  suppressWarnings(suppressPackageStartupMessages({}))
  options(echo = FALSE, warn = 1)  # no echoing; warnings -> stderr
  
  cat_err <- function(...) cat(paste0(..., collapse = ""), file = stderr())
  
  # -------------------- Parse args --------------------
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2) {
    cat_err("Usage: Rscript zscore_tsv_noheader_drop_nonpositive.R [input.tsv|-] [col_index]\n",
            "  input.tsv : Path to TSV file or '-' for stdin (default: stdin)\n",
            "  col_index: 1-based column index (default: 7)\n",
            "Output: TSV to stdout with rows having <=0 in the chosen column removed, then that column log2+Z-scored.\n")
    quit(status = 2, save = "no", runLast = FALSE)
  }
  infile  <- if (length(args) >= 1 && args[[1]] != "-") args[[1]] else "stdin"
  col_idx <- if (length(args) >= 2) as.integer(args[[2]]) else 7L
  if (is.na(col_idx) || col_idx < 1L) {
    cat_err("Error: col_index must be a positive integer.\n")
    quit(status = 2, save = "no", runLast = FALSE)
  }
  
  # -------------------- Read input --------------------
  lines <- if (infile == "stdin") readLines(file("stdin"), warn = FALSE) else readLines(infile, warn = FALSE)
  if (length(lines) == 0L) { cat_err("Error: No input data.\n"); quit(status = 2, save = "no", runLast = FALSE) }
  
  # Keep all lines, including empties inside; drop only *trailing* empties
  while (length(lines) > 0L && !nzchar(lines[length(lines)])) lines <- lines[-length(lines)]
  
  # -------------------- Build matrix (no header) --------------------
  split_rows <- strsplit(lines, "\t", fixed = TRUE)
  max_cols <- max(vapply(split_rows, length, integer(1)))
  pad_row <- function(v, n) { length(v) <- n; v[is.na(v)] <- ""; v }
  mat <- do.call(rbind, lapply(split_rows, pad_row, n = max_cols))
  
  if (col_idx > ncol(mat)) {
    cat_err(sprintf("Error: requested col_index=%d but file appears to have only %d columns.\n", col_idx, ncol(mat)))
    quit(status = 2, save = "no", runLast = FALSE)
  }
  
  # -------------------- Filter rows (drop <=0 / non-numeric) --------------------
  suppressWarnings({ x_num_all <- as.numeric(mat[, col_idx]) })
  # Keep strictly positive, finite numeric values
  keep_rows <- is.finite(x_num_all) & x_num_all > 0
  dropped <- sum(!keep_rows)
  if (dropped > 0) cat_err(sprintf("Info: Dropping %d row(s) with non-positive or non-numeric values in column %d.\n", dropped, col_idx))
  
  mat <- mat[keep_rows, , drop = FALSE]
  if (nrow(mat) == 0L) {
    cat_err("Error: No rows remain after filtering for positive values; nothing to log-transform.\n")
    quit(status = 2, save = "no", runLast = FALSE)
  }
  
  # -------------------- Transform target column (log2 then Z) --------------------
  suppressWarnings({ x_num <- as.numeric(mat[, col_idx]) })  # all >0 by construction
  logv <- log2(x_num)
  mu <- mean(logv[is.finite(logv)], na.rm = TRUE)
  sdv <- sd(logv[is.finite(logv)], na.rm = TRUE)
  
  if (!is.finite(sdv) || sdv == 0) {
    # All equal after log2 -> Z-scores undefined; set to 0 for finite entries
    z <- ifelse(is.finite(logv), 0, NA_real_)
  } else {
    z <- (logv - mu) / sdv
  }
  
  fmt_num <- function(v) {
    out <- formatC(v, format = "g", digits = 10)
    out[!is.finite(v)] <- "NA"
    out
  }
  mat[, col_idx] <- fmt_num(z)
  
  # ---- drop fully empty rows (paranoia) ----
  if (!is.null(dim(mat))) {
    keep <- rowSums(mat != "") > 0
    if (any(!keep)) mat <- mat[keep, , drop = FALSE]
  }
  
  # ---- write to stdout ----
  write.table(mat, file = stdout(), sep = "\t",
              row.names = FALSE, col.names = FALSE, quote = FALSE)
  flush(stdout())
  
  invisible(NULL)
}

# Run main invisibly so its return value is not printed
invisible(main())
quit(save = "no", status = 0, runLast = FALSE)