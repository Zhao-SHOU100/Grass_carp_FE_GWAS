library(pheatmap)
library(RColorBrewer)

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
# 4. Heatmap
# ============================================================

pheatmap(
  kin,
  
  # Color
  color = my_colors,
  
  # Keep original sample order
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  
  # Population annotation
  annotation_row = annotation,
  annotation_col = annotation,
  annotation_colors = annotation_colors,
  
  # Remove dense sample labels
  show_rownames = FALSE,
  show_colnames = FALSE,
  
  # Matrix appearance
  border_color = NA,
  cellwidth = 5,
  cellheight = 5,
  
  # Legend
  legend = TRUE,
  annotation_legend = TRUE,
  
  # Main title
  main = "Genomic relationship matrix",
  
  # Separators between P and R
  gaps_row = 72,
  gaps_col = 72,
  
  # Output
  filename = "Kinship_heatmap.pdf",
  width = 9,
  height = 9
)
