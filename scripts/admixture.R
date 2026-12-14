args <- commandArgs(trailingOnly = TRUE)

if(length(args) != 2){
  stop("Usage: Rscript args[0] [Q] [prefix_output]")
}

p_file <- args[1]
prefix_outputfile <- args[2]
output_pdf <- paste0(prefix_outputfile, "_admixture.pdf")
output_png <- paste0(prefix_outputfile, "_admixture.png")

data= read.table(p_file);
head(data)
pdf(output_pdf, width = 9, height = 3)
barplot(t(as.matrix(data)), col = rainbow(6),
        xlab = "Individual",
        ylab = "Ancestry",
        border = NA)
dev.off()

png(output_png, width = 4000, height = 2000)
barplot(t(as.matrix(data)), col = rainbow(6),
        xlab = "Individual",
        ylab = "Ancestry",
        border = NA)
dev.off()
