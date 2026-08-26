# ------------------------------------------------------------
# 02. Selecting genetic instruments
# written by B Deslandes, L Goudswaard, M Lee  
# reviewed 26/8/2026 
# ------------------------------------------------------------

library(dplyr)
library(tidyr)
library(stringr)

setwd("")

#instruments finemapped by M Lee (not publicly available) 
finemap_instruments <- read.table(paste0("./data/instruments.txt"), header = T)

# removing studies that we are not using + clean 
finemap_instruments_edited <- finemap_instruments %>%
  separate(exposure, into = c("exposure_study", "exposure_population", "exposure_sex", "exposure", "exposure_cohort", "exposure_finemap"), sep = ";", remove = FALSE) %>%
  mutate(
    SeqId = case_when(
      exposure_study == "ferkingstad_2021_PMID34857953" ~ sub("^([A-Za-z0-9]+_[A-Za-z0-9]+).*", "\\1", exposure),
      exposure_study == "zhang_2022_PMID35501419" ~ sub("^SeqId_(.*)", "\\1", exposure),
      exposure_study == "pietzner_2021_PMID34648354" ~ sub(".*_([^_]+_[^_]+)$", "\\1", exposure),
      TRUE ~ NA_character_
    ),
    UniProt = case_when(
      exposure_study == "sun_2023_PMID37794186" ~ sub("^[^_]+_([^_]+)_.*", "\\1", exposure),
      TRUE ~ NA_character_
    )
  ) %>%
  mutate(SeqId = str_replace_all(SeqId, "_", "-")) %>%
  filter(
    exposure_finemap != "Finimom"
  )

proteins<-read.csv("filtered_proteins.csv") #proteins filtered in script 1 

# filter to instruments in Ferkingstad et al, 2021 + European pop + proteins we are interested in
instruments<- finemap_instruments_edited %>%
  filter(exposure_study == "ferkingstad_2021_PMID34857953") %>%
  filter(exposure_population == "EUR")  %>%
  filter(SeqId %in% proteins$Protein)

# get gene info for each protein 
library(biomaRt)
ensembl <- useEnsembl(
  biomart = "ensembl",
  dataset = "hsapiens_gene_ensembl",
  GRCh = 38
)

# query Ensembl
gene_info <- getBM(
  attributes = c("uniprotswissprot", "hgnc_symbol", "chromosome_name", "start_position", "end_position", "strand"),
  filters = c("uniprotswissprot", "chromosome_name"),
  values = list(proteins$UniProt, c(as.character(1:22), "X", "Y", "MT")),
  mart = ensembl
)

# merge finemapped instruments with map
proteins <- proteins %>%
  left_join(gene_info, by = c("UniProt" = "uniprotswissprot"))
instruments <- instruments %>%
  left_join(proteins, by = c("SeqId" = "Protein"))

# cleaning 
cols_to_remove <- c(
  "UniProt.y", 
  "Intervention.and.visit.interaction.beta.coefficient",
  "Intervention.and.visit.interaction.SE",
  "Intervention.and.visit.interaction.t.statistic",
  "X95...Confidence.interval",
  "Upper.95..confidence.interval",
  "Lower.95..confidence.interval",
  "N",
  "P",
  "Subject.variance",
  "Subject.SD"
)

instruments <- instruments[ , !(names(instruments) %in% cols_to_remove)]

# prioritise by ld 0.001 and p value priority, then by coloc
instruments_filtered <- instruments %>%
  # Step 1: filter out palindromic snps 
  filter(
    !((
      (effect_allele.exposure %in% c("C", "G") & other_allele.exposure %in% c("C", "G")) |
        (effect_allele.exposure %in% c("A", "T") & other_allele.exposure %in% c("A", "T"))
    ) & eaf.exposure > 0.4 & eaf.exposure < 0.6)
  ) %>%
  # Step 2: filter based on finemapping method & significance threshold
  group_by(exposure) %>%
  filter(
    (any(exposure_finemap == "p_ld-0.001" & pval.exposure < 5e-8) & #only keep this method and any snp is fine to use 
       exposure_finemap == "p_ld-0.001" & pval.exposure < 5e-8) |
      (!any(exposure_finemap == "p_ld-0.001" & pval.exposure < 5e-8) & 
         exposure_finemap == "coloc.abf" & pval.exposure < 5e-8) #if there isnt a snp for a protein 
  ) %>%
  ungroup() %>%
  # dont need this: Step 3: filter snps within ±500kb window of gene boundaries, same chromosome
  filter(
    !is.na(start_position) & !is.na(end_position) & !is.na(chr.exposure) & !is.na(pos.exposure),
    chr.exposure == chromosome_name,
    pos.exposure >= (start_position - 500000),
    pos.exposure <= (end_position + 500000)
  )

instruments_filtered <- instruments_filtered %>%
  group_by(exposure) %>%
  slice_min(pval.exposure, n = 1, with_ties = FALSE) %>%
  ungroup()

write.csv(instruments_filtered, "instruments_final.csv")