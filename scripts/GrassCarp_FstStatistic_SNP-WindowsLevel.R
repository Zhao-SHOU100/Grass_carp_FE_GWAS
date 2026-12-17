library(data.table)
library(ggplot2)
library(karyoploteR)

setwd("C:/Users/zhaohengquan/Desktop/")

# ============================================================
# 1. Input files and parameters
# ============================================================

fst_file <- "Cid_P_vs_R.weir.fst"
length_file <- "Cid.fa.length.list"
candidate_file <- "candidate_SNP.txt"

window_size <- 100000
step_size <- 20000
min_snps <- 10

reported_genome_mean <- 0.02482526

stopifnot(window_size %% step_size == 0)

n_bins <- window_size / step_size

# Normalize chromosome names for matching.
# For example: Chr1, chr1 and 1 will all become 1.
norm_chr <- function(x) {
  x <- as.character(x)
  x <- sub("^chr", "", x, ignore.case = TRUE)
  x
}


# ============================================================
# 2. Read chromosome lengths
# ============================================================

chr_len <- fread(
  length_file,
  header = FALSE
)

setnames(
  chr_len,
  c("CHR", "CHR_Length")
)

chr_len[, CHR := as.character(CHR)]
chr_len[, CHR_KEY := norm_chr(CHR)]
chr_len[, CHR_Length := as.numeric(CHR_Length)]

chr_len <- chr_len[
  !is.na(CHR_KEY) &
    !is.na(CHR_Length) &
    CHR_Length > 0
]

if (anyDuplicated(chr_len$CHR_KEY)) {
  stop("Duplicated chromosome names in Cid.fa.length.list.")
}

# Keep the chromosome order given in the length file.
chr_order <- chr_len$CHR

cat("Number of chromosomes:", nrow(chr_len), "\n")


# ============================================================
# 3. Read genome-wide single-SNP FST
# ============================================================

fst <- fread(fst_file)

required_cols <- c(
  "CHROM",
  "POS",
  "WEIR_AND_COCKERHAM_FST"
)

if (!all(required_cols %in% names(fst))) {
  stop("The required columns were not found in the FST file.")
}

fst <- fst[
  ,
  .(
    CHR = as.character(CHROM),
    POS = as.numeric(POS),
    FST = as.numeric(WEIR_AND_COCKERHAM_FST)
  )
]

fst[, CHR_KEY := norm_chr(CHR)]

fst <- fst[
  !is.na(CHR_KEY) &
    !is.na(POS) &
    !is.na(FST)
]

# Retain chromosomes present in the length file.
fst <- fst[CHR_KEY %in% chr_len$CHR_KEY]

# Match chromosome names to the names in the length file.
chr_map <- setNames(
  chr_len$CHR,
  chr_len$CHR_KEY
)

fst[, CHR_PLOT := unname(chr_map[CHR_KEY])]

# Check that SNP positions are within chromosome boundaries.
fst <- merge(
  fst,
  chr_len[, .(CHR, CHR_Length)],
  by.x = "CHR_PLOT",
  by.y = "CHR",
  all = FALSE
)

fst <- fst[
  POS >= 1 & POS <= CHR_Length
]

setorder(fst, CHR_PLOT, POS)

# Calculate genome-wide mean from the input file.
genome_mean <- mean(fst$FST)

cat("Number of genome-wide SNPs:", nrow(fst), "\n")
cat("Calculated mean FST:", genome_mean, "\n")
cat("Previously reported mean FST:", reported_genome_mean, "\n")
cat("Minimum FST:", min(fst$FST), "\n")
cat("Maximum FST:", max(fst$FST), "\n")

if (abs(genome_mean - reported_genome_mean) > 1e-6) {
  warning(
    "The calculated genome-wide mean differs from the previously reported value. ",
    "Please check whether the same SNP set and filtering criteria were used."
  )
}


# ============================================================
# 4. Read 31 GWAS candidate SNPs
# ============================================================

candidate <- fread(
  candidate_file,
  header = FALSE
)

if (ncol(candidate) != 2) {
  stop("candidate_SNP.txt should contain exactly two columns: CHR and POS.")
}

setnames(
  candidate,
  c("CHR", "POS")
)

candidate[, CHR := as.character(CHR)]
candidate[, CHR_KEY := norm_chr(CHR)]
candidate[, POS := as.numeric(POS)]

candidate <- candidate[
  !is.na(CHR_KEY) & !is.na(POS)
]

candidate[, CHR_PLOT := unname(chr_map[CHR_KEY])]

# Match candidate SNPs with the original genome-wide FST data.
# This obtains their FST values directly from the VCFtools output.
candidate <- merge(
  candidate,
  fst[, .(CHR_KEY, POS, FST)],
  by = c("CHR_KEY", "POS"),
  all.x = TRUE,
  sort = FALSE
)

# Report candidate SNPs not found in the FST file.
missing_candidate <- candidate[is.na(FST)]

if (nrow(missing_candidate) > 0) {
  warning(
    nrow(missing_candidate),
    " candidate SNP(s) were not found in the genome-wide FST file."
  )
  print(missing_candidate[, .(CHR, POS)])
}

candidate <- candidate[
  !is.na(FST) & !is.na(CHR_PLOT)
]

candidate[, SNP := paste0("Chr", CHR_KEY, ":", POS)]

cat("Number of candidate SNPs in input:", nrow(fread(candidate_file, header = FALSE)), "\n")
cat("Number of candidate SNPs matched to FST:", nrow(candidate), "\n")


# ============================================================
# 5. Figure A: Genome-wide single-SNP FST distribution
# ============================================================

p1 <- ggplot(fst, aes(x = FST)) +
  
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 150,
    fill = "#A9B7C6",
    color = "white",
    linewidth = 0.15
  ) +
  
  geom_vline(
    xintercept = genome_mean,
    color = "#2166AC",
    linewidth = 0.9,
    linetype = "dashed"
  ) +
  
  geom_rug(
    data = candidate,
    aes(x = FST),
    inherit.aes = FALSE,
    sides = "b",
    color = "#C43C39",
    alpha = 0.9,
    linewidth = 0.9
  ) +
  
  annotate(
    "text",
    x = genome_mean,
    y = Inf,
    label = paste0(
      "Genome-wide mean = ",
      round(genome_mean, 4)
    ),
    color = "#2166AC",
    hjust = -0.05,
    vjust = 1.5,
    size = 3.5
  ) +
  
  labs(
    title = "Genome-wide distribution of FST",
    subtitle = "Red ticks indicate GWAS candidate SNPs",
    x = "Weir and Cockerham's FST",
    y = "Density"
  ) +
  
  theme_classic(base_size = 13) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      color = "grey35"
    ),
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold")
  )

ggsave(
  "Figure_A_Genome_wide_FST_distribution.pdf",
  p1,
  width = 8,
  height = 5
)


# ============================================================
# 6. Calculate sliding-window FST
#
# Window size: 100 kb
# Step size:    20 kb
# Minimum SNPs: 10
#
# Windows are generated using chromosome lengths.
# Cumulative sums are used to calculate window means.
# ============================================================

window_list <- lapply(
  seq_len(nrow(chr_len)),
  function(i) {
    
    chr <- chr_len$CHR[i]
    chr_key <- chr_len$CHR_KEY[i]
    chr_length <- chr_len$CHR_Length[i]
    
    # Number of complete 20-kb bins across this chromosome.
    n_chr_bins <- ceiling(chr_length / step_size)
    
    # SNPs on the current chromosome.
    d <- fst[CHR_PLOT == chr]
    
    if (nrow(d) == 0) {
      return(NULL)
    }
    
    # Assign SNPs to 20-kb bins.
    d[, BIN := floor((POS - 1) / step_size) + 1L]
    
    # Summarize SNP count and FST sum in each bin.
    bin_summary <- d[
      ,
      .(
        SUM_FST = sum(FST),
        N_SNP = .N
      ),
      by = BIN
    ]
    
    # Include empty bins.
    bins <- data.table(
      BIN = seq_len(n_chr_bins)
    )
    
    bins <- merge(
      bins,
      bin_summary,
      by = "BIN",
      all.x = TRUE,
      sort = TRUE
    )
    
    bins[is.na(SUM_FST), SUM_FST := 0]
    bins[is.na(N_SNP), N_SNP := 0L]
    
    # Cumulative sums.
    cum_fst <- c(0, cumsum(bins$SUM_FST))
    cum_n <- c(0, cumsum(bins$N_SNP))
    
    # Only generate complete 100-kb windows.
    max_start <- floor(
      (chr_length - window_size) / step_size
    )
    
    if (max_start < 0) {
      return(NULL)
    }
    
    # Window start positions in 20-kb bin units.
    starts <- 0:max_start
    
    # Convert to 1-based bin indices.
    start_idx <- starts + 1L
    
    # Each window contains five consecutive 20-kb bins.
    end_idx <- start_idx + n_bins
    
    # Window SNP counts and FST sums.
    window_n <- cum_n[end_idx] - cum_n[start_idx]
    window_sum <- cum_fst[end_idx] - cum_fst[start_idx]
    
    # Retain windows containing at least min_snps SNPs.
    keep <- window_n >= min_snps
    
    if (!any(keep)) {
      return(NULL)
    }
    
    start_bp <- starts[keep] * step_size + 1
    end_bp <- start_bp + window_size - 1
    
    data.table(
      CHR = chr,
      CHR_KEY = chr_key,
      START = start_bp,
      END = end_bp,
      MID = (start_bp + end_bp) / 2,
      N_SNP = window_n[keep],
      MEAN_FST = window_sum[keep] / window_n[keep]
    )
  }
)

window_fst <- rbindlist(
  window_list,
  use.names = TRUE,
  fill = TRUE
)

if (nrow(window_fst) == 0) {
  stop("No valid sliding windows were generated. Check chromosome lengths and SNP positions.")
}

cat("Number of valid sliding windows:", nrow(window_fst), "\n")

fwrite(
  window_fst,
  "Genome_wide_100kb_window_FST.tsv",
  sep = "\t"
)


# ============================================================
# 7. Figure B: Karyotype-based genome-wide window FST
# ============================================================

# Construct a custom genome from chromosome lengths.
# No cytoband information is available for this custom genome.
genome_info <- Seqinfo(
  seqnames = chr_len$CHR,
  seqlengths = chr_len$CHR_Length
)

ymin_plot <- 0
ymax_plot <- 0.15

# Export as PDF.
pdf(
  "Figure_B_KaryoploteR_Window_FST.pdf",
  width = 9,
  height = 7,
  useDingbats = FALSE
)

plot.params <- getDefaultPlotParams(plot.type = 1)
plot.params$ideogramheight <- 0.03

kp <- plotKaryotype(
  genome = genome_info,
  chromosomes = chr_len$CHR,
  plot.type = 1,
  cytobands = GenomicRanges::GRanges(),
  plot.params = plot.params,
  main = "Genome-wide window-based FST"
)

# Data panel background.
kpDataBackground(
  kp,
  data.panel = 1,
  color = NA
)

# Y-axis.
kpAxis(
  kp,
  ymin = ymin_plot,
  ymax = ymax_plot,
  numticks = 4,
  cex = 0.5
)

# X-axis
kpAddBaseNumbers(
  kp,
  tick.dist = 5e6,
  add.units = FALSE,
  cex = 0.4,
  digits = 1
)

# Sliding-window FST.
kpPoints(
  kp,
  chr = window_fst$CHR,
  x = window_fst$MID,
  y = window_fst$MEAN_FST,
  ymin = ymin_plot,
  ymax = ymax_plot,
  pch = 16,
  cex = 0.3,
  col = "#8DA0AE"
)

# Genome-wide mean FST.
kpAbline(
  kp,
  h = genome_mean,
  ymin = ymin_plot,
  ymax = ymax_plot,
  col = "#2166AC",
  lty = 2,
  lwd = 1.2
)

# GWAS candidate SNPs.
kpPoints(
  kp,
  chr = candidate$CHR_PLOT,
  x = candidate$POS,
  y = -0.03,
  ymin = ymin_plot,
  ymax = ymax_plot,
  pch = 17,
  cex = 0.7,
  col = "#C43C39"
)

# Y-axis label.
mtext(
  "Weir and Cockerham's FST",
  side = 2,
  line = 2.5,
  cex = 0.9
)

# Legend.
legend(
  "bottomright",
  legend = c(
    "100-kb window mean FST",
    "Genome-wide mean FST",
    "GWAS candidate SNP"
  ),
  col = c(
    "#8DA0AE",
    "#2166AC",
    "#C43C39"
  ),
  pch = c(16, NA, 17),
  lty = c(NA, 2, NA),
  lwd = c(NA, 1.2, NA),
  bty = "n",
  cex = 0.8
)

dev.off()


# ============================================================
# 8. Export candidate SNP FST values
# ============================================================

fwrite(
  candidate[
    ,
    .(CHR, POS, SNP, FST)
  ],
  "GWAS_candidate_SNP_FST.tsv",
  sep = "\t"
)


# ============================================================
# 9. Summary of candidate SNP FST
# ============================================================

candidate_summary <- candidate[
  ,
  .(
    N = .N,
    Mean_FST = mean(FST),
    Median_FST = median(FST),
    SD = sd(FST),
    Min = min(FST),
    Max = max(FST),
    Above_genome_mean = sum(FST > genome_mean),
    Proportion_above_mean = mean(FST > genome_mean)
  )
]

print(candidate_summary)

fwrite(
  candidate_summary,
  "GWAS_candidate_FST_summary.tsv",
  sep = "\t"
)

cat(
  "Genome-wide proportion above mean:",
  mean(fst$FST > genome_mean),
  "\n"
)

cat(
  "Candidate SNP proportion above mean:",
  mean(candidate$FST > genome_mean),
  "\n"
)

