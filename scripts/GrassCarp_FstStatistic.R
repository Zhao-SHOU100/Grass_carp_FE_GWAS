setwd("C:/Users/zhaohengquan/Desktop/")

fst <- read.table(
  "Cid_P_vs_R.weir.fst",
  header = TRUE
)

fst <- fst[is.finite(fst$WEIR_AND_COCKERHAM_FST), ]
#dim(fst)

summary(fst$WEIR_AND_COCKERHAM_FST)

mean(fst$WEIR_AND_COCKERHAM_FST)
median(fst$WEIR_AND_COCKERHAM_FST)

quantile(
  fst$WEIR_AND_COCKERHAM_FST,
  probs = c(0.50, 0.75, 0.90, 0.95, 0.99)
)

library(ggplot2)

p <- ggplot(fst, aes(x = WEIR_AND_COCKERHAM_FST)) +
  geom_histogram(
    bins = 100,
    fill = "steelblue",
    color = "white"
  ) +
  theme_classic() +
  labs(
    x = expression(F[ST]),
    y = "Number of SNPs",
    title = "Genome-wide FST distribution"
  )

ggsave("Genome_wide_FST.pdf", p, width = 6, height = 4)

candidate <- read.table(
  "candidate_SNP.txt",
  header = FALSE,
  col.names = c("CHROM", "POS")
)

# 合并全基因组 FST
candidate_fst <- merge(
  candidate,
  fst,
  by = c("CHROM", "POS"),
  all.x = TRUE
)

candidate_fst

candidate_fst$Percentile <- ecdf(
  fst$WEIR_AND_COCKERHAM_FST
)(
  candidate_fst$WEIR_AND_COCKERHAM_FST
) * 100


write.table(
  candidate_fst,
  "Candidate_SNP_FST.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
