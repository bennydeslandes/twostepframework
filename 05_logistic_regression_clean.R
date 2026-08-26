# ------------------------------------------------------------
# 05. Logistic regression (proteins -> remission, using DiRECT data)
# written by B Deslandes 
# reviewed 26/8/2026 
# ------------------------------------------------------------

library(dplyr)
library(tidyr)
library(lme4)         
library(broom.mixed)  
library(data.table)
library(psych)
library(openxlsx)
library(metaboprep)

#load data
data <- readRDS("") # participant-level phenotypes
soma2 <- readRDS("") # proteomics (rows=samples)
colinfo <- read.csv("") # protein metadata (mapping/labels)

# cleaning 
data <- data %>%
  mutate(
    id        = as.character(id),
    sex       = factor(sex),
    treat     = factor(treat),
    site      = factor(site),
    centre    = factor(centre),
    list.size = factor(list.size)
  )

protein_cols <- setdiff(
  colnames(soma2),
  c("PlateId","PlateRunDate","ScannerID","PlatePosition","SlideId","SampleId","SampleMatrix",
    "Barcode","Barcode2d","SampleName","SampleNotes","AliquotingNotes", "SampleDescription",
    "AssayNotes","TimePoint","ExtIdentifier","SsfExtId","SampleGroup","SiteId","SubjectID",
    "CLI","RMA","HybControlNormScale","RowCheck","NormScale_20","NormScale_0_005",
    "NormScale_0_5","ANMLFractionUsed_20","ANMLFractionUsed_0_005","ANMLFractionUsed_0_5",
    "Subarray", "SampleType", "PercentDilution", "id", "visit")
)

names(soma2) <- make.unique(names(soma2))

#k eep only participants with both v1 and v2 
have_both <- soma2 %>%
  count(id, visit) %>%
  tidyr::complete(id, visit, fill = list(n = 0)) %>%
  group_by(id) %>%
  summarise(n_visits = sum(n > 0), .groups = "drop") %>%
  filter(n_visits == 2) %>%
  pull(id)

soma2 <- soma2 %>%
  filter(id %in% have_both, visit %in% c("v1","v2"))

# create matrix
dat_mat <- soma2 %>%
  mutate(sample_id = paste0(id, "_", visit)) %>%
  arrange(sample_id) %>%
  select(sample_id, all_of(protein_cols)) %>%
  as.data.frame()

rownames(dat_mat) <- dat_mat$sample_id
dat_mat <- dat_mat %>% select(-sample_id)

# QC
# exclude proteins >30% missingness
feat_missing <- colMeans(is.na(dat_mat))
keep_features <- names(feat_missing[feat_missing <= 0.3])

# exclude samples >50% missingness
samples_missing <- rowMeans(is.na(dat_mat[, keep_features, drop = FALSE]))
keep_samples <- names(samples_missing[samples_missing <= 0.5])

qc_dat <- dat_mat[keep_samples, keep_features, drop = FALSE]

# remove 0-variance proteins
qc_dat <- qc_dat[, sapply(qc_dat, function(x) var(x, na.rm = TRUE) > 0), drop = FALSE]

# rank based inverse normal transform (RINT)
rnt <- function(x) qnorm((rank(x, na.last = "keep") - 0.5) / sum(!is.na(x)))
qc_dat_rint <- as.data.frame(apply(qc_dat, 2, rnt))
rownames(qc_dat_rint) <- rownames(qc_dat)

# sample metadata for merg
qc_samples <- soma2 %>%
  mutate(sample_id = paste0(id, "_", visit)) %>%
  filter(sample_id %in% rownames(qc_dat_rint)) %>%
  select(sample_id, id, visit)

# make deltas (v2 - v1) 
long_df <- qc_dat_rint %>%
  tibble::rownames_to_column("sample_id") %>%
  left_join(qc_samples, by = "sample_id") %>%
  filter(visit %in% c("v1", "v2"))

wide_df <- long_df %>%
  pivot_wider(id_cols = id, names_from = visit, values_from = all_of(colnames(qc_dat_rint)))

prot_names <- colnames(qc_dat_rint)

delta_mat <- lapply(prot_names, function(p) {
  v1 <- wide_df[[paste0(p, "_v1")]]
  v2 <- wide_df[[paste0(p, "_v2")]]
  v2 - v1
}) %>% as.data.frame()

colnames(delta_mat) <- paste0("delta__", prot_names)
delta_mat$id <- wide_df$id

# Z-score deltas (so effects are per 1 SD delta change)
delta_mat <- delta_mat %>%
  mutate(across(starts_with("delta__"), ~ as.numeric(scale(.x))))

# merge covariates + outcome 
analysis_df <- data %>%
  select(id, reversal, treat, sex, age, list.size, centre, site) %>%
  mutate(id = as.character(id)) %>%
  inner_join(delta_mat, by = "id") %>%
  mutate(
    treat = droplevels(treat),
    sex = droplevels(sex),
    centre = droplevels(centre),
    list.size = droplevels(list.size),
    site = droplevels(site)
  )

delta_cols <- grep("^delta__", colnames(analysis_df), value = TRUE)

# model runner function 
# here we ran the model in 3 different ways
# 1) overall_no_treat = both control + treatment groups, no adjustment  
# 2) overall_with_treat = both control + treatment groups, but adjusted for treat 
# 3) overall_with_treat = just treatment group
fit_one <- function(df, outcome, delta_col, mode = c("overall_no_treat","overall_with_treat","intervention_only")) {
  mode <- match.arg(mode)
  
  df_use <- df
  if (mode == "intervention_only") {
    df_use <- df_use %>% filter(treat == "Intervention") %>% droplevels()
  }
  
  rhs <- switch(
    mode,
    overall_no_treat   = paste0("`", delta_col, "` + age + sex + list.size + centre + (1|site)"),
    overall_with_treat = paste0("`", delta_col, "` + treat + age + sex + list.size + centre + (1|site)"),
    intervention_only  = paste0("`", delta_col, "` + age + sex + list.size + centre + (1|site)")
  )
  
  fml <- as.formula(paste0(outcome, " ~ ", rhs))
  
  fit <- tryCatch(
    suppressWarnings(
      glmer(
        fml,
        data = df_use,
        family = binomial(),
        control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
      )
    ),
    error = function(e) return(NULL)
  )
  if (is.null(fit)) return(NULL)
  
  broom.mixed::tidy(fit, effects = "fixed") %>%
    mutate(
      mode = mode,
      delta = delta_col,
      n = nobs(fit)
    )
}

run_all <- function(df, outcome, modes = c("overall_no_treat","overall_with_treat","intervention_only")) {
  res <- lapply(modes, function(m) {
    lapply(delta_cols, function(dc) fit_one(df, outcome, dc, mode = m)) %>%
      bind_rows()
  }) %>% bind_rows()
  
  # keep only the delta term row for each model
  res %>%
    mutate(term_clean = gsub("`", "", term)) %>%
    filter(term_clean == gsub("`", "", delta)) %>%
    transmute(
      protein = gsub("^delta__", "", delta),  
      delta = delta,
      mode = mode,
      estimate = estimate,
      std.error = std.error,
      statistic = statistic,
      p.value = p.value,
      n = n
    ) %>%
    arrange(mode, p.value)
}

results_all3 <- run_all(analysis_df, outcome = "reversal")

results_overall_no_treat   <- results_all3 %>% filter(mode == "overall_no_treat")
results_overall_with_treat <- results_all3 %>% filter(mode == "overall_with_treat")
results_intervention_only  <- results_all3 %>% filter(mode == "intervention_only")

#for this analysis we only care about the first model, the others were ran out of curiosity 
saveRDS(results_overall_no_treat, "results_prot_overall_no_treat.rds")
#saveRDS(results_overall_with_treat, "results_prot_overall_with_treat.rds")
#saveRDS(results_intervention_only, "results_prot_intervention_only.rds")