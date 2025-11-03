#!/usr/bin/env Rscript

# -------------------- Libraries --------------------
suppressWarnings(suppressPackageStartupMessages({
  library(ggplot2)
  library(optparse)
  library(tools)
}))

# -------------------- Argument parsing --------------------
option_list <- list(
  make_option(c("-i", "--input"), type="character", default=NULL,
              help="Input table file (two columns with headers, X and Y)"),
  make_option(c("-o", "--output"), type="character", default=NULL,
              help="Output file path for plot (e.g., plot.png or plot.pdf)")
)

opt <- parse_args(OptionParser(option_list=option_list))

if (is.null(opt$input) || is.null(opt$output)) {
  cat("Usage: Rscript scatter_plot_regression.R -i input.tsv -o output.png\n", file=stderr())
  quit(status=1)
}

# -------------------- Detect delimiter --------------------
ext <- tolower(file_ext(opt$input))
if (ext %in% c("csv")) {
  sep <- ","
} else {
  sep <- "\t"
}

# -------------------- Read data --------------------
data <- read.table(opt$input, header=TRUE, sep=sep, stringsAsFactors=FALSE)

if (ncol(data) < 2) {
  stop("Error: Input file must have at least two columns with headers.")
}

x_col <- names(data)[1]
y_col <- names(data)[2]

# -------------------- Plot --------------------
p <- ggplot(data, aes_string(x=x_col, y=y_col)) +
  geom_point(color="steelblue", size=2, alpha=0.7) +
  geom_smooth(method="lm", color="red", se=TRUE, formula=y~x) +
  theme_minimal(base_size=14) +
  labs(
    title=paste(y_col, "vs", x_col),
    x=x_col,
    y=y_col
  )

# -------------------- Save --------------------
ggsave(opt$output, plot=p, width=6, height=6, dpi=300)
cat("Plot saved to:", opt$output, "\n")