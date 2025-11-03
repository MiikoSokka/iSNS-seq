#!/usr/bin/env Rscript
# ================================================================
# plot_spikeins.R
# Usage: Rscript plot_spikeins.R <input_tsv> <output_plot>
# Input TSV columns (no header): filename, chromosome, sum_signal
# ================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
  library(dplyr)
  library(scales)
})

# ---- Parse arguments ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript plot_spikeins.R <input_tsv> <output_plot>")
}
input_tsv   <- args[1]
output_plot <- args[2]

message("Reading data from: ", input_tsv)

# ---- Read the TSV ----
df <- read_tsv(input_tsv,
               col_names = c("filename", "chromosome", "sum_signal"),
               show_col_types = FALSE)

df <- df %>%
  mutate(filename = as.factor(filename),
         chromosome = as.factor(chromosome),
         sum_signal = as.numeric(sum_signal))

# ---- Plot function ----
get_plot <- function(ct_data, y_max = NA_real_) {
  if (!is.finite(y_max)) {
    ymax_calc <- max(ct_data$sum_signal, na.rm = TRUE)
    y_max <- ifelse(is.finite(ymax_calc), ymax_calc * 1.1, 1)
  }
  ggplot(ct_data, aes(x = chromosome, y = sum_signal, fill = filename)) +
    geom_col(position = position_dodge(0.9), color = "black") +
    theme_classic(base_size = 14) +
    scale_y_continuous(limits = c(0, y_max), breaks = pretty_breaks(n = 8)) +
    labs(x = "", y = "Summed Signal") +
    theme(
      legend.title = element_blank(),
      axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust = 1)
    )
}

# ---- Make the plot ----
p <- get_plot(df) + facet_grid(. ~ filename)

# ---- Save ----
ggsave(output_plot, plot = p, width = 10, height = 4, units = "in")
message("Plot saved to: ", output_plot)
