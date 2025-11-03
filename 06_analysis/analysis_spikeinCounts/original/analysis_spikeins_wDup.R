
library(tidyverse)

df <- read_tsv(file.path("/Users/miikosokka/Library/CloudStorage/Dropbox/gerbi/sequencing/lane-3/data/analysis_spikein/withDuplicates/spike_CPM.tsv"),
                col_types = "ffd", col_names = c("sample", "spikein", "CPM"))
head(df)
df


######################################## PLOT
get_plot <- function(ct_data) {
  df <- ct_data
  FE.plot <- ggplot(df, mapping = aes(x = spikein, y = CPM)) +
    theme_classic(14) +
    geom_col(position = position_dodge(0.9), color = "black") +
    scale_y_continuous(limits = c(0, 4e+05), breaks = seq(0,4e+05,0.5e+05)) +
    #geom_point(position = position_dodge(0.9), color = "black") +
    labs(x="", y="CPM") +
    theme(text = element_text(size = 14),
          legend.title = element_blank(),
          plot.title = element_text(size = 12),
          axis.text.x = element_text(angle = 90, vjust = 0.6, hjust = ))
  return(FE.plot)
}

FE.plot <- get_plot(df)
FE.plot + facet_grid(.~sample)

