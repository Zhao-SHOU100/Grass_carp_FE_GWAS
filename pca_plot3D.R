#!/usr/bin/env Rscript
library(plot3D)

args <- commandArgs(trailingOnly = TRUE)

if(length(args) != 4){
  stop("Usage: Rscript pca_plot.R [.eigenvec] [.eigenval] [group_info.txt] [prefix_output]")
}

eigenvec_file <- args[1]
eigenval_file <- args[2]
group_file <- args[3]
prefix_outputfile <- args[4]

output_pdf2 <- paste0(prefix_outputfile, "_3d.pdf")
output_pdf2_png <- paste0(prefix_outputfile, "_3d.png")

pca_data <- read.table(eigenvec_file,
                       header = FALSE,
                       stringsAsFactors = FALSE)

colnames(pca_data)[1:2] <- c("FID", "IID")
pc_cols <- 3:ncol(pca_data)
colnames(pca_data)[pc_cols] <- paste0("PC", 1:length(pc_cols))

rownames(pca_data) <- pca_data$IID

dfGroup <- read.delim(group_file,
                      header = TRUE,
                      stringsAsFactors = FALSE)

rownames(dfGroup) <- dfGroup$IID

common_samples <- intersect(rownames(pca_data), rownames(dfGroup))
pca_data <- pca_data[common_samples, ]
dfGroup <- dfGroup[common_samples, , drop = FALSE]

df <- pca_data[, pc_cols]

colors <- c("red", "blue")
myColors <- colors[as.numeric(as.factor(dfGroup$Group))]

eigenval <- read.table(eigenval_file, header = FALSE)
pVar <- eigenval$V1 / sum(eigenval$V1)
pVar <- round(pVar, 3)

xName <- paste0("PC1 (", round(pVar[1] * 100, 2), "%)")
yName <- paste0("PC2 (", round(pVar[2] * 100, 2), "%)")
zName <- paste0("PC3 (", round(pVar[3] * 100, 2), "%)")

x_range <- range(df$PC1)
y_range <- range(df$PC2)
z_range <- range(df$PC3)

x_margin <- diff(x_range) * 0.1
y_margin <- diff(y_range) * 0.1
z_margin <- diff(z_range) * 0.1

pdf(output_pdf2, width = 10, height = 10)

with(data.frame(df[, 1:3]), plot3D::scatter3D(
  x = PC1,
  y = PC2,
  z = PC3,
  pch = 21,
  cex = 1.5,
  col = NA,
  bg = myColors,
  xlab = xName,
  ylab = yName,
  zlab = zName,
  xlim = c(min(PC1) - x_margin, max(PC1) + x_margin),
  ylim = c(min(PC2) - y_margin, max(PC2) + y_margin),
  zlim = c(min(PC3) - z_margin, max(PC3) + z_margin),
  ticktype = "detailed",
  bty = "b2",
  box = TRUE,
  theta = 45,
  phi = 25,
  d = 10,
  colkey = FALSE,
  main = "PCA of Samples"
))

legend("bottom",
       title = "Group",
       legend = unique(dfGroup$Group),
       pch = 21,
       pt.cex = 1.5,
       cex = 0.8,
       pt.bg = unique(myColors),
       bg = "white",
       bty = "n",
       horiz = TRUE,
)

#with(data.frame(df[, 1:3]), 
#     plot3D::text3D(
#       x = PC1,
#       y = PC2,
#       z = PC3 + 0.05,
#       colkey = FALSE,
#       add = TRUE,
#       labels = rownames(pca_data),
#       col = "gray30",
#       cex = 0.5
#     )
#)

dev.off()

png(output_pdf2_png, width = 1000, height = 1000, res = 120)

with(data.frame(df[, 1:3]), plot3D::scatter3D(
  x = PC1,
  y = PC2,
  z = PC3,
  pch = 21,
  cex = 1.5,
  col = NA,
  bg = myColors,
  xlab = xName,
  ylab = yName,
  zlab = zName,
  xlim = c(min(PC1) - x_margin, max(PC1) + x_margin),
  ylim = c(min(PC2) - y_margin, max(PC2) + y_margin),
  zlim = c(min(PC3) - z_margin, max(PC3) + z_margin),
  ticktype = "detailed",
  bty = "b2",
  box = TRUE,
  theta = 45,
  phi = 25,
  d = 10,
  colkey = FALSE,
  main = "PCA of Samples"
))

legend("bottom",
       title = "Group",
       legend = unique(dfGroup$Group),
       pch = 21,
       pt.cex = 1.5,
       cex = 0.8,
       pt.bg = unique(myColors),
       bg = "white",
       bty = "n",
       horiz = TRUE,
)

dev.off()
