# ------------------------------------------------------------
# 06. Validity analysis (linear regression between MR and PAA)
# written by B Deslandes
# reviewed 26/8/2026
# ------------------------------------------------------------

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(ggforestplot)

# load PAA results
setwd("")
obs_all <- readRDS("results_prot_all3models.rds")

# read in filtered proteins from script 1
filtered_p <- read.csv("filtered_proteins.csv")

# read in protein names
names_map <- read.csv("data/direct_proteins.csv") %>%
  select(
    Protein,
    TargetFullName,
    Target,
    UniProt,
    EntrezGeneID,
    EntrezGeneSymbol,
    SomaId
  )

# read in MR results
mr_raw <- read.csv("full_mr_results.csv")

# harmonise protein IDs across datasets
# PAA: SeqId.4929-55 -> 4929_55
# MR:  4929_55 -> 4929_55

make_protein_key <- function(x){
  x %>%
    gsub("^SeqId\\.", "", .) %>%
    gsub("-", "_", .)
}

# filtered proteins
filtered_p <- filtered_p %>%
  mutate(protein_key = make_protein_key(Protein))

# protein names
names_map <- names_map %>%
  mutate(protein_key = make_protein_key(Protein)) %>%
  select(
    protein_key,
    EntrezGeneSymbol,
    Target,
    EntrezGeneID,
    SomaId
  )

# MR results
mr <- mr_raw %>%
  mutate(
    protein = sub("^([^_]*_[^_]*).*", "\\1", exposure),
    protein_key = make_protein_key(protein)
  )


# prepare MR results
# flip MR beta using intervention beta lookup
# if protein increased during diet, MR beta stays the same
# if protein decreased during diet, MR beta is flipped

beta_lookup <- filtered_p$Intervention.and.visit.interaction.beta.coefficient
names(beta_lookup) <- filtered_p$protein_key

matched_beta <- beta_lookup[mr$protein_key]

mr <- mr %>%
  mutate(
    b = ifelse(matched_beta < 0, -b, b)
  ) %>%
  filter(FDR_correction <= 0.05)


# prepare PAA results
# overall model, no adjustment 
obs <- obs_all %>%
  filter(mode == "overall_no_treat") %>%
  mutate(
    protein_key = make_protein_key(protein)
  ) %>%
  
  # keep only proteins included in the MR analysis
  inner_join(
    filtered_p %>% select(protein_key),
    by = "protein_key"
  ) %>%
  
  # add protein annotations
  left_join(
    names_map,
    by = "protein_key"
  ) %>%
  
  mutate(
    fdr.pval = p.adjust(p.value, method = "BH"),
    label = ifelse(
      is.na(EntrezGeneSymbol) | EntrezGeneSymbol == "",
      protein_key,
      EntrezGeneSymbol
    )
  )



# combine PAA and MR results
combined <- obs %>%
  inner_join(mr, by = "protein_key")


# figure 6: PAA volcano plot
volcano_df <- obs %>%
  mutate(
    # cap p-values to avoid Inf
    p_plot = pmax(p.value, 1e-300),
    neg_log10_p = -log10(p_plot),
    sig_fdr = fdr.pval < 0.05
  )

# label top significant proteins
top_n <- 15

top_labels <- volcano_df %>%
  filter(sig_fdr) %>%
  arrange(fdr.pval, p.value) %>%
  slice_head(n = top_n)

# cap y-axis for plotting
ymax <- max(
  volcano_df$neg_log10_p[is.finite(volcano_df$neg_log10_p)],
  na.rm = TRUE
)

ymax <- min(ymax, 12)

p_volcano <- ggplot(
  volcano_df,
  aes(x = estimate, y = neg_log10_p)
) +
  geom_point(
    aes(colour = sig_fdr),
    alpha = 0.9,
    size = 2.5
  ) +
  geom_text_repel(
    data = top_labels,
    aes(label = label),
    colour = "black",
    size = 3,
    max.overlaps = 50
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  scale_colour_manual(
    name = "Significance",
    values = c(
      `TRUE` = "#4169E1",
      `FALSE` = "grey80"
    ),
    labels = c(
      `TRUE` = "FDR < 0.05",
      `FALSE` = "FDR ≥ 0.05"
    )
  ) +
  scale_y_continuous(
    limits = c(0, ymax)
  ) +
  labs(
    x = expression("Effect size (" * beta * ")"),
    y = expression(-log[10](p)),
    title = "Proteins associated with diabetes remission (PAA)"
  ) +
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.line.x = element_line(colour = "black"),
    axis.line.y = element_line(colour = "black"),
    axis.ticks.x = element_line(colour = "black"),
    axis.ticks.y = element_line(colour = "black"),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )

p_volcano



# figure 7: MR vs PAA scatter plot
make_scatter <- function(combined){
  
  reg_df <- combined %>%
    filter(
      !is.na(estimate),
      !is.na(b)
    )
  
  model <- lm(b ~ estimate, data = reg_df)
  
  r2 <- summary(model)$r.squared
  
  pearson_r <- cor(
    reg_df$estimate,
    reg_df$b,
    method = "pearson"
  )
  
  ggplot(
    combined,
    aes(
      x = estimate,
      y = b,
      colour = -log10(fdr.pval)
    )
  ) +
    geom_point(size = 3) +
    geom_smooth(
      method = "lm",
      se = FALSE,
      linetype = "dashed",
      colour = "black"
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      colour = "grey50"
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "grey50"
    ) +
    geom_text_repel(
      aes(label = label),
      colour = "black",
      max.overlaps = 50
    ) +
    annotate(
      "text",
      x = Inf,
      y = Inf,
      label = paste0(
        "R² = ", round(r2, 3),
        "\nr = ", round(pearson_r, 3),
        "\nN = ", nrow(reg_df)
      ),
      hjust = 1.1,
      vjust = 1.5,
      size = 5
    ) +
    labs(
      title = "MR vs PAA",
      x = expression(
        "PAA " * beta *
          ": log-odds(remission) per 1 SD delta-protein"
      ),
      y = expression(
        "MR " * beta *
          ": log-odds(T2D risk) per 1 SD protein"
      ),
      colour = expression(
        -log[10] ~ "(PAA FDR-p)"
      )
    ) +
    theme_minimal() +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.line = element_line(colour = "black"),
      axis.ticks = element_line(colour = "black")
    ) +
    scale_colour_gradientn(
      colours = c(
        "#A7C7E7",
        "#2F7FB6",
        "#08306B"
      )
    ) +
    scale_x_continuous(
      breaks = seq(-2, 2, by = 0.5),
      minor_breaks = seq(-2, 2, by = 0.2)
    )
}

p_scatter <- make_scatter(combined)
p_scatter



# supplementary figure 2: forest plot
forest_order <- c(
  "NCAN",
  "NEGR1",
  "DUSP13",
  "ADH1B",
  "SHBG",
  "CDON",
  "CCDC126",
  "BDH2",
  "APOA4",
  "HTRA1"
)

make_forest <- function(combined, forest_order){
  
  plot_df <- combined %>%
    mutate(
      label = ifelse(
        is.na(EntrezGeneSymbol) | EntrezGeneSymbol == "",
        protein_key,
        EntrezGeneSymbol
      ),
      obs_beta = estimate,
      obs_se = std.error,
      obs_p = fdr.pval,
      mr_beta = b,
      mr_se = se,
      mr_p = FDR_correction
    ) %>%
    filter(label %in% forest_order) %>%
    transmute(
      label,
      obs_beta,
      obs_se,
      obs_p,
      mr_beta,
      mr_se,
      mr_p
    ) %>%
    pivot_longer(
      cols = c(obs_beta, mr_beta),
      names_to = "source",
      values_to = "beta"
    ) %>%
    mutate(
      source = recode(
        source,
        obs_beta = "PAA: diabetes remission",
        mr_beta = "MR: diabetes risk"
      ),
      se = ifelse(
        source == "PAA: diabetes remission",
        obs_se,
        mr_se
      ),
      p_plot = ifelse(
        source == "PAA: diabetes remission",
        obs_p,
        mr_p
      ),
      label = factor(
        label,
        levels = forest_order,
        ordered = TRUE
      )
    ) %>%
    arrange(label)
  
  p <- ggforestplot::forestplot(
    df = plot_df,
    name = label,
    estimate = beta,
    se = se,
    pvalue = p_plot,
    psignif = 0.05,
    xlab = "Odds ratio (95% CI)",
    title = "Type 2 diabetes: MR vs PAA",
    logodds = TRUE,
    colour = source
  ) +
    scale_colour_manual(
      values = c(
        "PAA: diabetes remission" = "royalblue",
        "MR: diabetes risk" = "orangered"
      )
    ) +
    labs(colour = "Estimate")
  
  # add significance legend
  legend_df <- data.frame(
    x = c(0, 0),
    y = c(Inf, Inf),
    signif_lab = factor(
      c(
        "FDR-P < 0.05",
        "FDR-P > 0.05"
      ),
      levels = c(
        "FDR-P < 0.05",
        "FDR-P > 0.05"
      )
    )
  )
  
  p +
    geom_point(
      data = legend_df,
      aes(
        x = x,
        y = y,
        shape = signif_lab
      ),
      inherit.aes = FALSE,
      alpha = 0
    ) +
    scale_shape_manual(
      name = "Significance",
      values = c(
        "FDR-P < 0.05" = 16,
        "FDR-P > 0.05" = 1
      )
    ) +
    guides(
      shape = guide_legend(
        override.aes = list(
          alpha = 1,
          colour = "black",
          size = 3
        )
      )
    )
}

p_forest <- make_forest(combined, forest_order)
p_forest
