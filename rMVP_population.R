library(rMVP)
library(bigmemory)

args <- commandArgs(trailingOnly = TRUE)

if(length(args) != 4){
  cat("Usage: Rscript rMVP_population.R [sample.pheno] [prefix of plink.bed] [plink.map] [Population.covar]\n")
  stop("Please check the input files!")
}

pheno_file <- args[1]
bed_file   <- args[2]
map_file   <- args[3]
pop_file   <- args[4]

# ============================================================
# 1. Prepare genotype, phenotype and map
# ============================================================

MVP.Data(
  fileBed = bed_file,
  filePhe = pheno_file,
  fileKin = TRUE,
  filePC = TRUE,
  out = "mvp_population"
)

genotype <- attach.big.matrix("mvp_population.geno.desc")

phenotype <- read.table(
  pheno_file,
  header = TRUE,
  stringsAsFactors = FALSE
)

map <- read.table(
  map_file,
  header = TRUE,
  stringsAsFactors = FALSE
)

population <- read.table(
  pop_file,
  header = TRUE,
  stringsAsFactors = FALSE
)

# ============================================================
# 2. Match Population covariate with phenotype IID
# ============================================================

if(anyDuplicated(phenotype$IID)){
  stop("Duplicated IID in phenotype file!")
}

if(anyDuplicated(population$IID)){
  stop("Duplicated IID in Population file!")
}

idx <- match(phenotype$IID, population$IID)

if(anyNA(idx)){
  stop("Some phenotype IID cannot be matched in Population file!")
}

population <- population[idx, , drop = FALSE]

if(!identical(phenotype$IID, population$IID)){
  stop("Sample order mismatch!")
}

if(anyNA(population$Population)){
  stop("Missing Population values!")
}

# Population as a numeric covariate: P=0, R=1
Population_CV <- data.frame(
  Population = as.numeric(population$Population)
)

# ============================================================
# 3. Run rMVP with Population covariate
# ============================================================

imMVP <- MVP(
  phe = phenotype,
  geno = genotype,
  map = map,

  CV.GLM = Population_CV,
  CV.MLM = Population_CV,
  CV.FarmCPU = Population_CV,

  nPC.GLM = 5,
  nPC.MLM = 3,
  nPC.FarmCPU = 3,

  maxLine = 10000,
  ncpus = 10,
  vc.method = "BRENT",
  method.bin = "static",

  threshold = 0.05,
  method = c("GLM", "MLM", "FarmCPU"),

  file.output = c("pmap", "pmap.signal", "plot", "log")
)
