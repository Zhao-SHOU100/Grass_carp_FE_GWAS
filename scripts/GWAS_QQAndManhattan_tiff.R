args <- commandArgs(trailingOnly = TRUE)

if(length(args) != 3){
  stop("Usage: Rscript args[0] [emmax.ps] [emmax.map] [prefix_output]")
}

ps_file <- args[1]
map_file <- args[2]
prefix_outputfile <- args[3]
output_pdf1 <- paste0(prefix_outputfile, "_GWAS_manhattan.pdf")
output_pdf1.1 <- paste0(prefix_outputfile, "_GWAS_manhattan.png")
output_pdf2 <- paste0(prefix_outputfile, "_GWAS_qq.pdf")
output_pdf2.1 <- paste0(prefix_outputfile, "_GWAS_qq.png")
output_pdf3 <- paste0(prefix_outputfile, "")
output_pdf4 <- paste0(prefix_outputfile, "")
output_pdf5 <- paste0(prefix_outputfile, "")


#library(qqman)
library(dplyr)

gwas <- read.table(ps_file, header = FALSE, col.names = c("SNP", "V2", "V3", "P"))
map <- read.table(map_file, header = FALSE, 
                  col.names = c("CHR", "SNP", "V3", "POS"))

gwas_pos <- inner_join(gwas, map, by = "SNP")
gwas_pos <- gwas_pos[, c("SNP", "CHR", "POS", "P")] 
gwas_pos <- gwas_pos[!is.na(gwas_pos$CHR), ]
gwas_pos <- gwas_pos[gwas_pos$P > 0 & gwas_pos$P < 1 & !is.na(gwas_pos$P), ]
print(nrow(gwas_pos))

# Calculate lambda GC
df <- gwas_pos
df$ChiSq <- qchisq(1 - gwas_pos$P, df = 1)
lambda_gc <- median(df$ChiSq) / qchisq(0.5, df = 1)
print(lambda_gc)

if(FALSE){

pdf(output_pdf1, width = 12, height = 6)

manhattan(gwas_pos, chr = "CHR", bp = "POS", p = "P",
          ylim = c(0,10),
          col = c(rainbow(25)),
          suggestiveline = F, 
          genomewideline = F,
          main = "GWAS Manhattan Plot")
dev.off()

png(output_pdf1.1, width = 4000, height = 2000, res = 300)
manhattan(gwas_pos, chr = "CHR", bp = "POS", p = "P",
          ylim = c(0,10),
          col = c(rainbow(25)),
          suggestiveline = F,
          genomewideline = F,
          main = "GWAS Manhattan Plot")
dev.off()

pdf(output_pdf2, width = 6, height = 6)
qq(gwas_pos$P, main = "QQ Plot", 
   xlim = c(0,10),
   ylim = c(0,10),
   pch = 18)
dev.off()

png(output_pdf2.1, width = 1000, height = 1000, res = 300)
qq(gwas_pos$P, main = "QQ Plot",
   xlim = c(0,10),
   ylim = c(0,10),
   pch = 18)
dev.off()
}

##CMplot
library(CMplot)
CMplot(gwas_pos, plot.type = "m",
       r = 0.5,
       outward = TRUE,
       chr.den.col = c("darkgreen","yellow","red"), bin.size = 1e6,
       threshold = c(1, 0.05) / nrow(gwas_pos),
       threshold.lty = c(1, 2),
       threshold.col = c("red", "blue"),
       amplify = TRUE, signal.cex = 1.2,
       ylim = c(0, 10),
       dpi = 300,
       file = "tiff",
       file.name = output_pdf3,
       main = "GWAS Manhattan Plot")

CMplot(gwas_pos, plot.type = "q", threshold = 0.05,
       conf.int = TRUE, conf.int.col = "grey",
       dpi = 300,
       ylim = c(0, 10),
       cex = 0.5,
       signal.cex = 0.5,
       main = paste0("QQ Plot (Lambda_GC = ", round(lambda_gc, 3), ")"),
       file = "tiff",
       file.name = output_pdf4)

CMplot(gwas_pos, plot.type = "c",
       chr.labels = paste0("Chr", c(1:24)),
       r = 0.5,
       outward = TRUE,
       cir.chr.h = 1.3,
       chr.den.col = c("darkgreen", "yellow", "red"), bin.size = 1e6,
       dpi = 300,
       ylim = c(0, 10),
       threshold = c(1, 0.05) / nrow(gwas_pos), 
       threshold.lty = c(1, 2),
       threshold.col = c("red", "blue"),
       amplify = FALSE, signal.cex = 1.2, signal.line = 1, signal.col = c("red","green"),
       file = "tiff",
       file.name = output_pdf5,
       file.output = TRUE,
       verbose = TRUE)

#sig_snps <- gwas_pos %>% filter(P < 5e-8)
#write.table(sig_snps, "significant_snps.txt", row.names = FALSE, quote = FALSE, sep = "\t")
#cat("Done! Significant SNPs:", nrow(sig_snps), "\n")
