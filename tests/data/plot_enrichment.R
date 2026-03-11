# Load required libraries
library(ggplot2)
library(scales) # Needed for the 'trans' argument to handle log + reverse

# 1. Load the data
# Use fill=TRUE because the "yes" and "Group_ratio" lines have different column counts
df <- fread("all_ihsfreqabs_ranks_noDANN", 
                 header = FALSE, 
                 fill = TRUE, 
                 stringsAsFactors = FALSE,sep=' ')
colnames(df)[1:8] <- c("Rank", "Pop", "Ratio", "Observed", "Expected", "Low_CI", "Up_CI", "Pvalue")
df$Pop <- gsub(":", "", df$Pop)

df$Rank <- as.numeric(df$Rank)
df$Ratio <- as.numeric(df$Ratio)

target_groups <- c("AFR", "AMR", "EAS", "EUR", "SAS", "All")
plot_df <- df[df$Pop %in% target_groups, ]
plot_df <- plot_df[!is.na(plot_df$Rank) & plot_df$Ratio > 0, ]

ggplot(plot_df, aes(x = Rank, y = Ratio, color = Pop, group = Pop)) +
  geom_line(linewidth = 1) +
  geom_point() +
  scale_x_continuous(trans = c("log10")) + 
  scale_y_continuous(trans = c("log10")) + 
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  theme_minimal() +
  labs(
    title = "Selective Sweep Enrichment at VIPs",
    subtitle = "Rank Threshold vs. Enrichment Ratio",
    x = "Rank Threshold",
    y = "Enrichment Ratio (Obs/Exp)",
    color = "Population"
  )