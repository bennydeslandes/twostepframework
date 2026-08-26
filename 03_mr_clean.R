# ------------------------------------------------------------
# 03. Mendelian randomisation analysis (protein -> T2D)
# written by B Deslandes 
# reviewed 26/8/2026 
# ------------------------------------------------------------

setwd("")

library("TwoSampleMR")

exp<-read_exposure_data("instruments_final.csv",
                        sep = ",",
                        snp_col = "SNP",
                        beta_col = "beta.exposure",
                        se_col = "se.exposure",
                        eaf_col = "eaf.exposure",
                        effect_allele_col = "effect_allele.exposure",
                        other_allele_col = "other_allele.exposure",
                        pval_col = "pval.exposure",
                        chr_col = "chr.exposure",
                        pos_col = "pos.exposure",
                        samplesize_col = "samplesize.exposure",
                        phenotype_col = "exposure")

# T2D gwas obtained from: https://diagram-consortium.org/downloads.html
out<-read_outcome_data("./data/DIAMANTE-EUR.sumstat.txt",
                       snps = exp$SNP,
                       sep = " ",
                       snp_col = "rsID",
                       beta_col = "Fixed-effects_beta",
                       se_col = "Fixed-effects_SE",
                       eaf_col = "effect_allele_frequency",
                       effect_allele_col = "effect_allele",
                       other_allele_col = "other_allele",
                       pval_col = "Fixed-effects_p-value",
                       chr_col = "chromosome(b37)",
                       pos_col = "position(b37)")

#harmonising datasets 
dat <- harmonise_data(exposure_dat = exp, outcome_dat = out)

res <- mr(dat, method_list=c("mr_wald_ratio"))

# confidence intervals 
res$LCI<-res$b-(1.96*res$se)
res$UCI<-res$b+(1.96*res$se)

# transform to log odds (only for binary outcome - so in this case yes/no T1D)
res$OR<-exp(res$b)
res$LCI<-exp(res$LCI)
res$UCI<-exp(res$UCI)

library(dplyr)
# FDR pval 
res <- res %>% 
  mutate(FDR_correction = p.adjust(pval, method = "BH"))

#remove/add as needed 
#write.csv(res, "full_mr_results.csv")
#res<-read.csv("full_mr_results.csv")

# FDR sig MR results
library(stringr)
fdr <- res %>%
  filter(FDR_correction <= 0.05) %>%
  mutate(
    Protein = str_extract(exposure, "^[^_]+_[^_]+"),
    protein_label = sapply(strsplit(exposure, "_"), `[`, 3)
  ) %>%
  rename(beta_mr = b)

# intervention results
int_res <- read.csv("filtered_proteins.csv") %>%
  mutate(Protein = str_replace_all(Protein, "-", "_")) %>%
  rename(beta_og = Intervention.and.visit.interaction.beta.coefficient)

# join and align MR effect with intervention direction
fdr_ord <- fdr %>%
  left_join(int_res, by = "Protein") %>%
  mutate(
    beta_mr_aligned = if_else(beta_og < 0, -beta_mr, beta_mr),
    og_direction = case_when(
      beta_og > 0 ~ "Increased post-intervention",
      beta_og < 0 ~ "Decreased post-intervention",
      beta_og == 0 ~ "Zero",
      TRUE ~ "Unknown"
    )
  ) %>%
  arrange(beta_mr_aligned) %>%
  mutate(
    protein_label = factor(protein_label, levels = protein_label)
  )

# Figure 5
library(ggplot2)
ggforestplot::forestplot(
  df = fdr_ord,
  name = protein_label,
  estimate = beta_mr_aligned,
  se = se,
  pvalue = FDR_correction,
  psignif = 0.05,
  xlab = "Odds ratio (95% CI)",
  title = "Two-step framework: effect of protein level on type 2 diabetes risk",
  logodds = TRUE,
  colour = og_direction,
  shape = og_direction,
  size = 1
) +
  scale_colour_manual(
    values = c(
      "Increased post-intervention" = "royalblue",
      "Decreased post-intervention" = "orangered",
      "Unknown" = "grey60",
      "Zero" = "grey80"
    )
  ) +
  scale_shape_manual(
    values = c(
      "Increased post-intervention" = 16,  # filled circle
      "Decreased post-intervention" = 17,  # filled triangle
      "Unknown" = 15,                      # filled square
      "Zero" = 18                          # diamond
    )
  ) +
  labs(
    colour = "Intervention effect",
    shape = "Intervention effect"
  )
