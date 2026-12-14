library(dplyr)
library(tidyr)


df <- read.table("New_Cid_GLM-MLM-FarmCPU.tab", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

N <- 104

#formulate: PVE = (2 * Beta^2 * MAF * (1-MAF)) / (2 * Beta^2 * MAF * (1-MAF) + SE^2 * 2 * N * MAF * (1-MAF))

#FarmCPU
df <- df %>%
  mutate(
    PVE_FarmCPU = (2 * (FarmCPU_Beta^2) * FarmCPU_MAF * (1 - FarmCPU_MAF)) / 
                  (2 * (FarmCPU_Beta^2) * FarmCPU_MAF * (1 - FarmCPU_MAF) + 
                   (FarmCPU_SE^2) * 2 * N * FarmCPU_MAF * (1 - FarmCPU_MAF))
  )

#MLM
df <- df %>%
  mutate(
    PVE_MLM = (2 * (MLM_BETA^2) * FarmCPU_MAF * (1 - FarmCPU_MAF)) / 
              (2 * (MLM_BETA^2) * FarmCPU_MAF * (1 - FarmCPU_MAF) + 
               (MLM_SE^2) * 2 * N * FarmCPU_MAF * (1 - FarmCPU_MAF))
  )

#GLM
df <- df %>%
  mutate(
    PVE_GLM = (2 * (GLM_Beta^2) * FarmCPU_MAF * (1 - FarmCPU_MAF)) / 
              (2 * (GLM_Beta^2) * FarmCPU_MAF * (1 - FarmCPU_MAF) + 
               (GLM_SE^2) * 2 * N * FarmCPU_MAF * (1 - FarmCPU_MAF))
  )

#convert float to percent
df <- df %>%
  mutate(
    PVE_FarmCPU_pct = paste0(round(PVE_FarmCPU * 100, 2), "%"),
    PVE_MLM_pct = paste0(round(PVE_MLM * 100, 2), "%"),
    PVE_GLM_pct = paste0(round(PVE_GLM * 100, 2), "%")
  )

#
write.table(df, "gwas_with_PVE_results.txt", sep = "\t", quote = FALSE, row.names = FALSE)
print("Done! The result was saved to file: gwas_with_PVE_results.txt")
