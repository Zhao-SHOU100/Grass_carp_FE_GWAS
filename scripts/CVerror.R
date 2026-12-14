args <- commandArgs(trailingOnly = TRUE)

if(length(args) != 1){
  stop("Usage: Rscript args[0] <CV_error.txt>")
}

CV_errot_file <- args[1]

cv <- read.table(CV_errot_file, header = FALSE, col.names = c("K", "CV_error"))

pdf("Admixture_CV_error.pdf", width = 6, height = 4)
plot(cv$K, cv$CV_error, 
     type = "b",           
     pch = 19,             
     col = "steelblue",
     xlab = "K", 
     ylab = "CV error",
     main = "ADMIXTURE Cross-Validation Error",
     xaxt = "n")           
axis(1, at = cv$K)         
dev.off()
