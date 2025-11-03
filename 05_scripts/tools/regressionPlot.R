#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(MASS)   # rlm (MASS has a select() that can mask dplyr::select)
  library(tools)  # file_path_sans_ext
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("Usage: zsregress.R <zs_file_1> <zs_file_2> <output_dir>\n", file = stderr())
  quit(status = 1)
}

zs_file_1 <- args[1]
zs_file_2 <- args[2]
output_dir <- args[3]

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Reader for already Z-scored, headerless files: col1=geneID, col2=Zscore
read_zs_file <- function(path) {
  if (!file.exists(path)) stop(sprintf("File not found: %s", path))
  df <- tryCatch(
    read.table(path, header = FALSE, sep = "\t", quote = "", comment.char = "", fill = TRUE, check.names = FALSE),
    error = function(e) stop(sprintf("Failed to read %s: %s", path, e$message))
  )
  if (ncol(df) < 2L)
    stop(sprintf("File %s must have at least two columns: geneID and Zscore.", path))
  
  df <- df[, 1:2, drop = FALSE]
  names(df) <- c("geneID", "Zscore")
  
  df$geneID <- as.character(df$geneID)
  df$Zscore <- suppressWarnings(as.numeric(df$Zscore))
  
  bad <- is.na(df$geneID) | !is.finite(df$Zscore)
  if (any(bad)) {
    message(basename(path), ": removed ", sum(bad), " rows with missing geneID or non-finite Zscore")
    df <- df[!bad, , drop = FALSE]
  }
  if (nrow(df) < 2)
    stop(sprintf("%s: fewer than 2 valid rows after filtering.", basename(path)))
  
  v <- stats::sd(df$Zscore, na.rm = TRUE)
  if (!is.finite(v) || v == 0)
    stop(sprintf("%s: zero variance in Zscore column.", basename(path)))
  
  df
}

# Load both Z-score tables
df1 <- read_zs_file(zs_file_1)
df2 <- read_zs_file(zs_file_2)
name1 <- file_path_sans_ext(basename(zs_file_1))
name2 <- file_path_sans_ext(basename(zs_file_2))

# Match by gene
j1 <- dplyr::rename(df1, Z1 = Zscore)
j2 <- dplyr::rename(df2, Z2 = Zscore)

merged <- dplyr::inner_join(j1, j2, by = "geneID") %>%
  dplyr::select(geneID, Z1, Z2) %>%
  dplyr::filter(is.finite(Z1), is.finite(Z2))

if (nrow(merged) < 4) {
  cat(sprintf("Not enough matched genes (n=%d).\n", nrow(merged)), file = stderr())
  write.table(data.frame(
    Sample = paste0(name1, "_vs_", name2),
    Intercept = NA, Slope = NA, R_squared = NA, P_value = NA,
    Spearman_Rho = NA, Spearman_P = NA, N = nrow(merged)
  ), file.path(output_dir, "regression_results.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  quit(status = 0)
}

message("# Rows after join: ", nrow(merged))
message("# sd(Z1)=", sd(merged$Z1), " sd(Z2)=", sd(merged$Z2))
if (sd(merged$Z1) == 0 || sd(merged$Z2) == 0) {
  stop("Insufficient variability after join — one of the Z-score columns has zero variance.")
}

# Robust regression (rlm)
regression_results <- data.frame(
  Sample = character(), Intercept = double(), Slope = double(), R_squared = double(),
  P_value = double(), Spearman_Rho = double(), Spearman_P = double(), N = integer(),
  stringsAsFactors = FALSE
)

model <- tryCatch(rlm(Z1 ~ Z2, data = merged), error = function(e) NULL)
if (!is.null(model) && length(coef(model)) >= 2) {
  intercept <- unname(coef(model)[1])
  slope <- unname(coef(model)[2])
  r_squared <- 1 - sum(model$residuals^2, na.rm = TRUE) /
    sum((merged$Z1 - mean(merged$Z1, na.rm = TRUE))^2, na.rm = TRUE)
  
  spearman_test <- suppressWarnings(tryCatch(
    cor.test(merged$Z2, merged$Z1, method = "spearman", exact = FALSE),
    error = function(e) NULL
  ))
  rho  <- if (!is.null(spearman_test)) unname(spearman_test$estimate) else NA
  pval <- if (!is.null(spearman_test)) unname(spearman_test$p.value) else NA
  
  regression_results <- rbind(regression_results, data.frame(
    Sample = paste0(name1, "_vs_", name2),
    Intercept = intercept, Slope = slope, R_squared = r_squared,
    P_value = NA, Spearman_Rho = rho, Spearman_P = pval, N = nrow(merged)
  ))
  
  # Plot (scatter + LOESS)
  X_MIN <- -4; X_MAX <- 4; Y_MIN <- -10; Y_MAX <- 10; TICK_STEP <- 2
  plt <- ggplot(merged, aes(x = Z2, y = Z1)) +
    geom_point(alpha = 0.1) +
    geom_smooth(method = "loess", formula = y ~ x, se = TRUE, span = 0.75, color = "red") +
    scale_x_continuous(limits = c(X_MIN, X_MAX), breaks = seq(X_MIN, X_MAX, TICK_STEP)) +
    scale_y_continuous(limits = c(Y_MIN, Y_MAX), breaks = seq(Y_MIN, Y_MAX, TICK_STEP)) +
    labs(
      title = paste("LOESS regression of", name1, "on", name2),
      x = paste0("Z-score ", name2),
      y = paste0("Z-score ", name1),
      caption = sprintf("y = %.3f + %.3f x | Spearman rho=%.3f (p=%.3g) | N=%d",
                        intercept, slope, rho, pval, nrow(merged))
    ) +
    theme_classic()
  
  png_file <- file.path(output_dir, sprintf("scatter_%s_vs_%s.png", name1, name2))
  ggsave(png_file, plt, width = 5, height = 5, dpi = 300)
} else {
  regression_results <- rbind(regression_results, data.frame(
    Sample = paste0(name1, "_vs_", name2),
    Intercept = NA, Slope = NA, R_squared = NA, P_value = NA,
    Spearman_Rho = NA, Spearman_P = NA, N = nrow(merged)
  ))
  warning("Could not fit robust regression model.")
}

# Write results
write.table(regression_results,
            file.path(output_dir, sprintf("regressionResults_%s_vs_%s.tsv", name1, name2)),
            sep = "\t", row.names = FALSE, quote = FALSE)