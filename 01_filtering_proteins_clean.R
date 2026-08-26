# ------------------------------------------------------------
# 01. Filtering proteins 
# written by B Deslandes 
# reviewed 26/8/2026 
# ------------------------------------------------------------

library(data.table)
setwd("")

# protein data in supplementary material: https://www.nature.com/articles/s41598-023-47030-x
proteins<-fread("data/direct_proteins.csv")
nrow(proteins)
# [1] 4601

proteins <- proteins[proteins$P <= 2.1e-5, ] #filter by fdr p val
nrow(proteins)
# [1] 216
fwrite(proteins, "filtered_proteins.csv")
