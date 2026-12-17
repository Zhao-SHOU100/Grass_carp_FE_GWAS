library(pheatmap)
library(RColorBrewer)
library(ggplot2)

setwd("C:/Users/zhaohengquan/Desktop/")

# ============================================================
# 1. Read original Kinship matrix
# ============================================================

kin <- as.matrix(read.table(
  "Cid_emmax_ALT_effect.aBN.kinf",
  header = FALSE,
  check.names = FALSE
))

stopifnot(nrow(kin) == 104, ncol(kin) == 104)

sample_names <- c(
  paste0("P", 1:72),
  paste0("R", 1:32)
)

rownames(kin) <- sample_names
colnames(kin) <- sample_names


# ============================================================
# 2. Sample annotation
# ============================================================

annotation <- data.frame(
  Population = factor(
    c(rep("Population P", 72), rep("Population R", 32)),
    levels = c("Population P", "Population R")
  )
)

rownames(annotation) <- sample_names

annotation_colors <- list(
  Population = c(
    "Population P" = "#4C91C6",
    "Population R" = "#E6A15C"
  )
)


# ============================================================
# 3. Color palette
# ============================================================

my_colors <- colorRampPalette(
  c("#2166AC", "#67A9CF", "#D1E5F0",
    "#F7F7F7",
    "#FDDBC7", "#EF8A62", "#B2182B")
)(100)


# ============================================================
# 4. Kinship heatmap
# ============================================================

pheatmap(
  kin,
  
  color = my_colors,
  
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  
  annotation_row = annotation,
  annotation_col = annotation,
  annotation_colors = annotation_colors,
  
  show_rownames = FALSE,
  show_colnames = FALSE,
  
  border_color = NA,
  cellwidth = 5,
  cellheight = 5,
  
  legend = TRUE,
  annotation_legend = TRUE,
  
  main = "Genomic relationship matrix",
  
  gaps_row = 72,
  gaps_col = 72,
  
  filename = "Kinship_heatmap.pdf",
  width = 9,
  height = 9
)


# ============================================================
# 5. Extract pairwise kinship values
# ============================================================

# Population P: P-P
# Use upper triangle only, excluding diagonal
kin_PP <- kin[1:72, 1:72]
kin_PP_values <- kin_PP[upper.tri(kin_PP)]

# Population R: R-R
# Use upper triangle only, excluding diagonal
kin_RR <- kin[73:104, 73:104]
kin_RR_values <- kin_RR[upper.tri(kin_RR)]

# Between populations: P-R
# Use all cross-population pairs
kin_PR <- kin[1:72, 73:104]
kin_PR_values <- as.vector(kin_PR)


# ============================================================
# 6. Combine data
# ============================================================

kinship_data <- data.frame(
  Group = factor(
    c(
      rep("P-P", length(kin_PP_values)),
      rep("R-R", length(kin_RR_values)),
      rep("P-R", length(kin_PR_values))
    ),
    levels = c("P-P", "R-R", "P-R")
  ),
  
  Kinship = c(
    kin_PP_values,
    kin_RR_values,
    kin_PR_values
  )
)

# Remove missing values if present
kinship_data <- kinship_data[!is.na(kinship_data$Kinship), ]


# ============================================================
# 7. Descriptive statistics
# ============================================================

summary_stats <- do.call(
  rbind,
  lapply(
    split(kinship_data$Kinship, kinship_data$Group),
    function(x) {
      data.frame(
        N = length(x),
        Mean = mean(x),
        Median = median(x),
        SD = sd(x),
        Min = min(x),
        Max = max(x),
        Q1 = quantile(x, 0.25),
        Q3 = quantile(x, 0.75)
      )
    }
  )
)

summary_stats$Group <- rownames(summary_stats)
rownames(summary_stats) <- NULL

summary_stats <- summary_stats[
  , c("Group", "N", "Mean", "Median", "SD",
      "Min", "Max", "Q1", "Q3")
]

print(summary_stats)

write.csv(
  summary_stats,
  "Kinship_summary_statistics.csv",
  row.names = FALSE
)


# ============================================================
# 8. Violin plot + boxplot
# ============================================================

p <- ggplot(
  kinship_data,
  aes(x = Group, y = Kinship, fill = Group)
) +
  
  geom_violin(
    trim = FALSE,
    alpha = 0.65,
    color = "grey30",
    linewidth = 0.4
  ) +
  
  geom_boxplot(
    width = 0.15,
    outlier.shape = NA,
    fill = "white",
    color = "black",
    linewidth = 0.5
  ) +
  
  scale_fill_manual(
    values = c(
      "P-P" = "#4C91C6",
      "R-R" = "#E6A15C",
      "P-R" = "#8E79B8"
    )
  ) +
  
  labs(
    title = "Pairwise genomic relatedness",
    x = NULL,
    y = "Kinship coefficient"
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    legend.position = "none",
    axis.text = element_text(color = "black"),
    axis.title.y = element_text(face = "bold")
  )

print(p)

ggsave(
  "Kinship_distribution.pdf",
  plot = p,
  width = 6,
  height = 5
)
