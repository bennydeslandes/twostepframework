# ------------------------------------------------------------
# 04. Integrated score 
# written by B Deslandes & G Richenberg 
# reviewed 26/8/2026 
# ------------------------------------------------------------

setwd("")
library(dplyr)
library(stringr)
library(ggplot2)

# read results
mr_res <- read.csv("full_mr_results.csv") # MR results
int_res <- read.csv("filtered_proteins.csv") # intervention results 

# cleaning intervention df 
int_clean <- int_res %>%
  mutate(
    Protein = str_replace_all(Protein, "-", "_")
  ) %>%
  rename(
    beta_int = Intervention.and.visit.interaction.beta.coefficient,
    se_int = Intervention.and.visit.interaction.SE
  ) %>%
  select(
    Protein,
    beta_int,
    se_int
  )

# cleaning mr df and only keeping fdr sig 
mr_clean <- mr_res %>%
  filter(FDR_correction <= 0.05) %>%
  mutate(
    Protein = str_extract(exposure, "^[^_]+_[^_]+"),
    protein_label = sapply(strsplit(exposure, "_"), `[`, 3)
  ) %>%
  rename(
    beta_mr = b,
    se_mr = se
  ) %>%
  select(
    Protein,
    protein_label,
    exposure,
    beta_mr,
    se_mr,
    FDR_correction
  )

# join MR and intervention results
# calculate product and delta method SE
score_df <- mr_clean %>%
  inner_join(int_clean, by = "Protein") %>%
  mutate(
    # product of intervention and MR effects
    product = beta_mr * beta_int,
    
    # delta method standard error of the product
    se_product = sqrt(
      (beta_int^2 * se_mr^2) +
        (beta_mr^2 * se_int^2)
    ),
    
    # inverse variance weight 
    weight = 1 / (se_product^2)
  )

# calculate full integrated score
full_score <- score_df %>%
  summarise(
    aggregate_score = sum(weight * product) / sum(weight),
    aggregate_se = sqrt(1 / sum(weight)),
    z_score = aggregate_score / aggregate_se,
    p_value = 2 * pnorm(-abs(z_score)),
    ci_lower = aggregate_score - 1.96 * aggregate_se,
    ci_upper = aggregate_score + 1.96 * aggregate_se
  )

full_score
# aggregate_score aggregate_se  z_score    p_value    ci_lower      ci_upper
# 1     -0.01550165  0.007440591 -2.08339 0.03721569 -0.03008521 -0.0009180946


# sensitivity analysis
# leave-one--out analysis
# take one protein out at a time and re calculate integrated score 
loo_results <- lapply(
  unique(score_df$protein_label),
  function(p) {
    
    temp <- score_df %>%
      filter(protein_label != p)
    
    temp %>%
      summarise(
        Protein_removed = p,
        aggregate_score = sum(weight * product) / sum(weight),
        aggregate_se = sqrt(1 / sum(weight)),
        z_score = aggregate_score / aggregate_se,
        p_value = 2 * pnorm(-abs(z_score)),
        ci_lower = aggregate_score - 1.96 * aggregate_se,
        ci_upper = aggregate_score + 1.96 * aggregate_se
      )
  }
) %>%
  bind_rows()

# calculate results
loo_results <- loo_results %>%
  mutate(
    full_score = full_score$aggregate_score,
    change = aggregate_score - full_score,
    abs_change = abs(change),
    percent_change = 100 * change / abs(full_score)
  )

loo_results

# order proteins by influence on integrated score
loo_plot <- loo_results %>%
  arrange(abs_change)

# add the full integrated score as the first row
full_row <- tibble(
  Protein_removed = "Integrated score",
  aggregate_score = full_score$aggregate_score,
  aggregate_se    = full_score$aggregate_se,
  z_score         = full_score$z_score,
  p_value         = full_score$p_value,
  ci_lower        = full_score$ci_lower,
  ci_upper        = full_score$ci_upper,
  full_score      = full_score$aggregate_score,
  change          = 0,
  abs_change      = 0,
  percent_change  = 0,
  row_type        = "Integrated score"
)

# Supplementary figure 1 
loo_plot <- loo_plot %>%
  mutate(row_type = "Leave-one-out") %>%
  bind_rows(full_row, .) %>%
  mutate(
    # Put integrated score at the top, followed by proteins
    # from most to least influential
    Protein_removed = factor(
      Protein_removed,
      levels = rev(c(
        "Integrated score",
        loo_results %>%
          arrange(desc(abs_change)) %>%
          pull(Protein_removed)
      ))
    )
  )

row_df <- tibble(
  Protein_removed = levels(loo_plot$Protein_removed),
  y = seq_along(levels(loo_plot$Protein_removed))
) %>%
  mutate(
    fill = rep(c("white", "grey90"), length.out = n())
  )

p_loo <- ggplot(
  loo_plot,
  aes(
    x = aggregate_score,
    y = Protein_removed
  )
) +
  
  geom_rect(
    data = row_df,
    aes(
      xmin = -Inf,
      xmax = Inf,
      ymin = y - 0.5,
      ymax = y + 0.5,
      fill = fill
    ),
    inherit.aes = FALSE,
    colour = NA
  ) +
  
  scale_fill_identity() +
  
  # Null value
  geom_vline(
    xintercept = 0,
    linewidth = 0.6,
    colour = "grey60"
  ) +
  
  # 95% confidence intervals
  geom_errorbarh(
    aes(
      xmin = ci_lower,
      xmax = ci_upper
    ),
    height = 0,
    linewidth = 0.8,
    colour = "#0072B2"
  ) +
  
  # Leave-one-out estimates
  geom_point(
    data = loo_plot %>%
      filter(row_type == "Leave-one-out"),
    size = 4,
    shape = 16,
    colour = "#0072B2"
  ) +
  
  # Integrated score - diamond
  geom_point(
    data = loo_plot %>%
      filter(row_type == "Integrated score"),
    size = 5,
    shape = 18,
    colour = "#D55E00"
  ) +
  
  labs(
    x = "Integrated score (95% CI)",
    y = NULL,
    title = "Leave-one-out analysis"
  ) +
  
  theme_classic(base_size = 13) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 16
    ),
    
    plot.subtitle = element_text(
      size = 11,
      colour = "grey30"
    ),
    
    axis.title.x = element_text(
      face = "bold"
    ),
    
    axis.text.y = element_text(
      size = 11
    ),
    
    axis.text.x = element_text(
      size = 10
    ),
    
    axis.line.y = element_blank(),
    
    axis.ticks.y = element_blank(),
    
    plot.margin = margin(
      t = 10,
      r = 20,
      b = 10,
      l = 10
    )
  )

p_loo

