#conda activate RrMVP
library(rMVP)

args <- commandArgs(trailingOnly = TRUE)

if(length(args) != 3){
  cat("Usage: Rscript args[0] [sample.pheno] [prefix of plink.bed] [plink.map]\n")
  cat("[sample.pheno] requires a header and at least 2 columns.\n")
  cat("IID\tpheno1\nind1\t0.557\nind2\t0.572\n")
  cat("[plink.map] requires a header and total 3 columns.\n")
  cat("SNP\tCHROM\tPOS\n1:11015:A:C\t1\t11015\n")
  stop("check the input file carefully!")
}

pheno_file <- args[1]
bed_file <- args[2]
map_file <- args[3]

MVP.Data(fileBed=bed_file,
         filePhe=pheno_file,
         fileKin=TRUE,
         filePC=TRUE,       
         #maxLine=10000,
         out="mvp.plink"  # prefix output
         )

genotype <- attach.big.matrix("mvp.plink.geno.desc")
#K <- attach.big.matrix("mvp.plink.kin.desc")
#PC <- attach.big.matrix("mvp.plink.pc.desc")

genotype <- attach.big.matrix("mvp.plink.geno.desc")
phenotype <- read.table(pheno_file, head=TRUE)
map <- read.table(map_file, head = TRUE)

imMVP <- MVP(
    phe=phenotype,          #NA is acceptable in phenotype
    geno=genotype,
    map=map,
    #K=Kinship,             #if you have pre-computed GRM, please keep there open, otherwise rMVP will compute it automatically
    #CV.GLM=Covariates,     #if you have environmental covariates, please keep all 'CV.*' open
    #CV.MLM=Covariates,
    #CV.FarmCPU=Covariates,
    nPC.GLM=5,              #if you have added PCs into covariates, please keep there closed
    nPC.MLM=3,              #if you don't want to add PCs as covariates, please comment out the parameter instead of setting it to 0.
    nPC.FarmCPU=3,
    maxLine=10000,          #smaller value would reduce the memory cost
    ncpus=10,
    vc.method="BRENT",      #only works for MLM
    method.bin="static",    # "FaST-LMM", "static" (#only works for FarmCPU)
    threshold=0.05,
    method=c("GLM", "MLM", "FarmCPU"),
    file.output=c("pmap", "pmap.signal", "plot", "log")
)

