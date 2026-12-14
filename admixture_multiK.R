
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Usage: Rscript plot_admixture.R <input_dir> <max_K>")
}

input_dir <- args[1]
max_K <- as.integer(args[2])

if (is.na(max_K) || max_K < 1 || max_K > 10) {
  stop("max_K must be an integer between 1 and 10")
}

library(ggplot2)
library(patchwork)

my_colors <- c(
  "#4DBBD5", "#E64B35", "#00A087", "#3C5488",
  "#F39B7F", "#8491B4", "#91D1C2", "#DC0000",
  "#7E6148", "#B09C85"
)

files <- paste0(input_dir, "Cid_pruned.", 1:max_K, ".Q")

plot_list <- list()
for (i in 1:max_K) {

  file <- files[i]

  plot_label <- paste0("K = ", i)

  data <- read.table(file, header = FALSE)

  data$Individual <- 1:nrow(data)

  data_long <- reshape(
    data,
    direction = "long",
    varying = list(1:(ncol(data) - 1)),
    v.names = "Ancestry",
    timevar = "Group",
    times = 1:(ncol(data) - 1),
    idvar = "Individual"
  )

  p <- ggplot(
    data_long,
    aes(x = Individual, y = Ancestry, fill = factor(Group))
  ) +
    geom_bar(stat = "identity", width = 1) +
    scale_fill_manual(values = my_colors[1:i]) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(
      expand = c(0, 0),
      limits = c(0, 1)
    ) +
    labs(title = plot_label, x = NULL, y = NULL) +
    theme_void() +
    theme(
      plot.title = element_text(
        size = 10,
        hjust = 0,
        face = "bold"
      ),
      legend.position = "none",
      plot.margin = margin(2, 5, 2, 5)
    )

  plot_list[[i]] <- p
}

p_all <- wrap_plots(plot_list, ncol = 1)

ggsave(
  paste0("ADMIXTURE_K1-", max_K, "_barplot.pdf"),
  p_all,
  width = 10,
  height = 1.6 * max_K
)
