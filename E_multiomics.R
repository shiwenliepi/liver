# ================================
# MASLD multi-omics pipeline (refined & cleaned, CHS-focused limma)
# ================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(dplyr)
  library(mixOmics)
  library(Matrix)
  library(pROC)
  library(PRROC)
  library(limma)
})


## Optional but recommended: make RNG + BLAS single-threaded
suppressPackageStartupMessages({
  library(RhpcBLASctl)   # install.packages("RhpcBLASctl") once
})

RNGkind(kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rounding")
set.seed(20241125)  # single global seed for everything stochastic

blas_set_num_threads(1)
omp_set_num_threads(1)


# --------------------
# 1) Load & define MASLD: SOLAR + CHS
# --------------------

# Paths
sol_path <- "/Users/shiwenli/Library/CloudStorage/OneDrive-UniversityofSouthernCalifornia/Sarah Rock's files - Env Chem SOL-CHS/Analysis/1_analysis_ready_data/SOL_exposure_outcome_data_v4.rds"
chs_path <- "/Users/shiwenli/Library/CloudStorage/OneDrive-UniversityofSouthernCalifornia/Sarah Rock's files - Env Chem SOL-CHS/Analysis/1_analysis_ready_data/CHS MetaAir MetaChem Cleaned Redcap and Exposures Outcome Data wide V3.rds"

# Load raw SOL & CHS data
sol_data1 <- readRDS(sol_path)
chs_data1 <- readRDS(chs_path)

# ---- SOLAR: MASLD_final ----
sol_data1$fast_glu <- ifelse(is.na(sol_data1$fast_glu), sol_data1$og_glu_5, sol_data1$fast_glu)

sol_data2 <- sol_data1 %>%
  mutate(
    # Steatosis: assign NA if cov_hff is missing
    steatosis = case_when(
      is.na(cov_hff) ~ NA_real_,
      cov_hff > 5.5 ~ 1,
      TRUE ~ 0
    ),
    # Age-specific BMI risk
    bmi_risk = case_when(
      age >= 18 & !is.na(bmi_og) ~ as.numeric(bmi_og >= 25),
      age < 18 & !is.na(bmiz)   ~ as.numeric(bmiz >= qnorm(0.85)),
      TRUE ~ NA_real_
    ),
    # Fasting glucose risk
    glucose_risk = case_when(
      is.na(fast_glu) ~ NA_real_,
      fast_glu >= 100 ~ 1,
      TRUE ~ 0
    ),
    # Blood pressure risk
    bp_risk = case_when(
      is.na(sbp_ave_og_iv) & is.na(dbp_ave_og_iv) ~ NA_real_,
      (!is.na(sbp_ave_og_iv) & sbp_ave_og_iv >= 130) |
        (!is.na(dbp_ave_og_iv) & dbp_ave_og_iv >= 85) ~ 1,
      TRUE ~ 0
    ),
    # Triglyceride risk
    tg_risk = case_when(
      is.na(tag) ~ NA_real_,
      tag >= 150 ~ 1,
      TRUE ~ 0
    ),
    # HDL cholesterol risk
    hdl_risk = case_when(
      is.na(hdl_chol) ~ NA_real_,
      sex == "Male"   & hdl_chol < 40 ~ 1,
      sex == "Female" & hdl_chol < 50 ~ 1,
      TRUE ~ 0
    ),
    # Count risk factors
    met_risk_count   = rowSums(across(c(bmi_risk, glucose_risk, bp_risk, tg_risk, hdl_risk)), na.rm = TRUE),
    met_risk_missing = rowSums(is.na(across(c(bmi_risk, glucose_risk, bp_risk, tg_risk, hdl_risk)))),
    met_risk_flag    = ifelse(met_risk_count >= 1, 1, 0),
    # Final MASLD classification
    MASLD_final = case_when(
      is.na(steatosis) ~ NA_real_,
      met_risk_missing == 5 ~ NA_real_,
      steatosis == 1 & met_risk_flag == 1 ~ 1,
      steatosis == 1 & met_risk_flag == 0 ~ 0,
      steatosis == 0 ~ 0,
      TRUE ~ NA_real_
    )
  )

sol_masld <- sol_data2[, c("subvisit_id", "MASLD_final")]

# ---- CHS: MASLD_final ----
chs_data2 <- chs_data1 %>%
  mutate(
    # Steatosis
    steatosis = case_when(
      is.na(ma_mri_hff) ~ NA_real_,
      ma_mri_hff > 5.5 ~ 1,
      TRUE ~ 0
    ),
    # BMI risk (all adults here)
    bmi_risk = case_when(
      !is.na(ma_bmi) ~ as.numeric(ma_bmi >= 25),
      TRUE ~ NA_real_
    ),
    # Fasting glucose risk
    glucose_risk = case_when(
      is.na(ma_og_glu_5) ~ NA_real_,
      ma_og_glu_5 >= 100 ~ 1,
      TRUE ~ 0
    ),
    # Blood pressure risk
    bp_risk = case_when(
      is.na(ma_systolicbp) & is.na(ma_diastolicbp) ~ NA_real_,
      (!is.na(ma_systolicbp) & ma_systolicbp >= 130) |
        (!is.na(ma_diastolicbp) & ma_diastolicbp >= 85) ~ 1,
      TRUE ~ 0
    ),
    # Triglyceride risk
    tg_risk = case_when(
      is.na(ma_triglycerides_dori) ~ NA_real_,
      ma_triglycerides_dori >= 150 ~ 1,
      TRUE ~ 0
    ),
    # HDL risk
    hdl_risk = case_when(
      is.na(ma_hdl_dori) ~ NA_real_,
      ma_sex == "Male"   & ma_hdl_dori < 40 ~ 1,
      ma_sex == "Female" & ma_hdl_dori < 50 ~ 1,
      TRUE ~ 0
    ),
    # Counts
    met_risk_count   = rowSums(across(c(bmi_risk, glucose_risk, bp_risk, tg_risk, hdl_risk)), na.rm = TRUE),
    met_risk_missing = rowSums(is.na(across(c(bmi_risk, glucose_risk, bp_risk, tg_risk, hdl_risk)))),
    met_risk_flag    = ifelse(met_risk_count >= 1, 1, 0),
    # MASLD
    MASLD_final = case_when(
      is.na(steatosis) ~ NA_real_,
      met_risk_missing == 5 ~ NA_real_,
      steatosis == 1 & met_risk_flag == 1 ~ 1,
      steatosis == 1 & met_risk_flag == 0 ~ 0,
      steatosis == 0 ~ 0,
      TRUE ~ NA_real_
    )
  )

chs_masld <- chs_data2[, c("id", "MASLD_final")]

# ---------------------------------
# 2) Load CHS full data & omics
# ---------------------------------
chs_data <- readRDS(chs_path)
chs_data <- merge(chs_data, chs_masld, by = "id")
chs_data <- chs_data[!is.na(chs_data$MASLD_final), ]

omics <- read_rds("/Users/shiwenli/Library/CloudStorage/OneDrive-UniversityofSouthernCalifornia/Archive/Sleep/1_analysis_ready_data/CHS MetaAir MetaChem Cleaned Exposures Outcome Metabolomics and Proteomics data.RDS")

# Keep id + omics columns (drop earlier metadata cols)
omics <- omics[, -2:-2365]

filtered_omics <- omics %>%
  dplyr::select(-starts_with("mc_"), -ma_study) %>%
  mutate(across(-id, as.numeric)) %>%
  filter(if_all(-id, ~ !is.na(.))) %>%
  filter(id %in% chs_data$id)

chs_data <- chs_data[chs_data$id %in% filtered_omics$id, ]

newrow <- filtered_omics$id
filtered_omics <- filtered_omics[, -1]
filtered_omics <- as.data.frame(filtered_omics)
rownames(filtered_omics) <- newrow

target_row_order <- chs_data$id
filtered_omics <- filtered_omics[match(target_row_order, rownames(filtered_omics)), ]

ma_columns <- colnames(filtered_omics)[startsWith(colnames(filtered_omics), "ma_")]
protein_matrix <- filtered_omics[, ma_columns, drop = FALSE]
metabo_matrix  <- filtered_omics[, !startsWith(colnames(filtered_omics), "ma_"), drop = FALSE]

colnames(protein_matrix) <- sub("^ma_", "", colnames(protein_matrix))

proteomics_CHS <- protein_matrix
metabo_CHS     <- metabo_matrix

# ---------------------------------
# 3) Load SOLAR omics and align
# ---------------------------------
sol_data <- readRDS(sol_path)
sol_data <- merge(sol_data, sol_masld, by = "subvisit_id")
sol_data <- sol_data[!is.na(sol_data$MASLD_final), ]

# keep first visit per participant
sol_data <- sol_data %>%
  arrange(id, visit) %>%
  group_by(id) %>%
  slice_head(n = 1) %>%
  ungroup()

# Confirmed metabolite annotations
solar_metabo <- read.csv("/Users/shiwenli/Library/CloudStorage/OneDrive-UniversityofSouthernCalifornia/Archive/Sleep part 2/1_analysis_ready_data/metabolomics/sol_batch_cor_scaled_confirmed_metabolites V3.csv")
solar_metabo$id <- paste0(solar_metabo$mz, "_", solar_metabo$time)

solar_metabo2 <- read_rds("/Users/shiwenli/Library/CloudStorage/OneDrive-UniversityofSouthernCalifornia/Archive/Sleep part 2/1_analysis_ready_data/metabolomics/sol_chs_batch_cor_scaled_untargeted_fts.rds")
solar_metabo2 <- solar_metabo2[["solar"]]
solar_metabo2_c18neg   <- solar_metabo2[["c18neg"]]
solar_metabo2_c18pos   <- solar_metabo2[["c18pos"]]
solar_metabo2_hilicneg <- solar_metabo2[["hilicneg"]]
solar_metabo2_hilicpos <- solar_metabo2[["hilicpos"]]

process_names <- function(name) {
  parts <- unlist(strsplit(name, "_", fixed = TRUE))
  if (length(parts) == 2) {
    rounded_first  <- round(as.numeric(parts[1]), 5)
    rounded_second <- round(as.numeric(parts[2]), 1)
    paste(rounded_first, rounded_second, sep = "_")
  } else name
}

for (obj in c("solar_metabo2_c18neg", "solar_metabo2_c18pos",
              "solar_metabo2_hilicneg", "solar_metabo2_hilicpos")) {
  nm <- colnames(get(obj))[-1]
  new_names <- sapply(nm, process_names, USE.NAMES = FALSE)
  colnames_tmp <- colnames(get(obj))
  colnames_tmp[-1] <- new_names
  assign(obj, `colnames<-`(get(obj), colnames_tmp))
}

solar_metabo_c18neg   <- solar_metabo[solar_metabo$mode == "c18neg", ]
solar_metabo_c18pos   <- solar_metabo[solar_metabo$mode == "c18pos", ]
solar_metabo_hilicneg <- solar_metabo[solar_metabo$mode == "hilicneg", ]
solar_metabo_hilicpos <- solar_metabo[solar_metabo$mode == "hilicpos", ]

solar_metabo2_c18neg_1   <- solar_metabo2_c18neg[,   colnames(solar_metabo2_c18neg)   %in% c("id", solar_metabo_c18neg$id)]
solar_metabo2_c18pos_1   <- solar_metabo2_c18pos[,   colnames(solar_metabo2_c18pos)   %in% c("id", solar_metabo_c18pos$id)]
solar_metabo2_hilicneg_1 <- solar_metabo2_hilicneg[, colnames(solar_metabo2_hilicneg) %in% c("id", solar_metabo_hilicneg$id)]
solar_metabo2_hilicpos_1 <- solar_metabo2_hilicpos[, colnames(solar_metabo2_hilicpos) %in% c("id", solar_metabo_hilicpos$id)]

solar_all_metabo <- merge(solar_metabo2_c18neg_1,   solar_metabo2_c18pos_1,   by = "id")
solar_all_metabo <- merge(solar_all_metabo,         solar_metabo2_hilicneg_1, by = "id")
solar_all_metabo <- merge(solar_all_metabo,         solar_metabo2_hilicpos_1, by = "id")

# Solar proteomics
solar_proteomics <- read.csv("/Users/shiwenli/Library/CloudStorage/OneDrive-UniversityofSouthernCalifornia/Archive/Sleep part 2/1_analysis_ready_data/proteomics/SOL_screened_proteomics.csv")

# Filter solar omics to matched IDs
filtered_metabo <- solar_all_metabo %>%
  filter(id %in% sol_data$id) %>%
  mutate(across(-id, as.numeric)) %>%
  filter(if_all(-id, ~ !is.na(.)))

rownames(filtered_metabo) <- filtered_metabo$id
filtered_metabo <- filtered_metabo[, -1, drop = FALSE]

rownames(sol_data) <- sol_data$id
target_row_order <- rownames(sol_data)
filtered_metabo <- filtered_metabo[match(target_row_order, rownames(filtered_metabo)), ]

rownames(solar_proteomics) <- solar_proteomics$id
solar_proteomics <- solar_proteomics[, -1, drop = FALSE]

filtered_proteo <- solar_proteomics %>%
  mutate(across(everything(), as.numeric)) %>%
  filter(rownames(solar_proteomics) %in% rownames(sol_data)) %>%
  filter(if_all(everything(), ~ !is.na(.)))

filtered_proteo <- filtered_proteo[match(target_row_order, rownames(filtered_proteo)), ]

proteomics_sol <- filtered_proteo
metabo_sol     <- filtered_metabo

# ---------------------------------
# 4) Build harmonized covariate frames
# ---------------------------------
rownames(sol_data) <- NULL
rownames(chs_data) <- NULL
sol_data <- sol_data %>% column_to_rownames("id")
chs_data <- chs_data %>% column_to_rownames("id")

# SOLAR covariates
sol_data$edu_house_2cat <- ifelse(sol_data$edu_house == "Did not graduate high school", 0, 1)
sol_data$race           <- 1
sol_data$sex_new        <- ifelse(sol_data$sex == "Male", 1, 2)
solar_cov <- sol_data[, c("MASLD_final", "age", "sex_new", "edu_house_2cat", "race")]

# CHS covariates (harmonized names)
chs_data$edu_house_2cat <- ifelse(chs_data$ma_parental_edu_5cat == "Did not graduate high school", 0, 1)
chs_data$sex_new        <- ifelse(chs_data$ma_sex == "male", 1, 2)

cov_chs <- chs_data[, c("MASLD_final", "ma_age", "sex_new", "edu_house_2cat", "ma_race_eth")]
colnames(cov_chs) <- colnames(solar_cov)

# ── 5) Helper functions ────────────────────────────────────────────

# Numerically stable residualization
residualize_matrix <- function(Y, cov_df, covars) {
  stopifnot(nrow(Y) == nrow(cov_df))
  X <- model.matrix(as.formula(paste0("~ ", paste(covars, collapse = "+"))), data = cov_df)
  beta <- qr.coef(qr(X), as.matrix(Y))
  fit  <- X %*% beta
  resid <- as.matrix(Y) - fit
  colnames(resid) <- colnames(Y)
  rownames(resid) <- rownames(Y)
  resid
}

zscore <- function(M) {
  M <- as.matrix(M)
  mu <- matrix(colMeans(M, na.rm = TRUE), nrow = 1)
  sdv <- matrix(apply(M, 2, sd, na.rm = TRUE), nrow = 1)
  sweep(sweep(M, 2, mu, "-"), 2, sdv, "/")
}

best_oriented_scores <- function(y, scores) {
  r1 <- pROC::roc(y, scores, quiet = TRUE)
  r2 <- pROC::roc(y, -scores, quiet = TRUE)
  if (as.numeric(pROC::auc(r2)) > as.numeric(pROC::auc(r1))) return(-scores)
  scores
}

pr_curve_safe <- function(scores, labels) {
  fg  <- scores[labels == 1]
  bg  <- scores[labels == 0]
  pr1 <- PRROC::pr.curve(scores.class0 = fg, scores.class1 = bg, curve = TRUE)
  pr2 <- PRROC::pr.curve(scores.class0 = bg, scores.class1 = fg, curve = TRUE)
  if (pr2$auc.integral > pr1$auc.integral) pr2 else pr1
}

pr_auc <- function(scores, labels) {
  pr <- pr_curve_safe(scores, labels)
  as.numeric(pr$auc.integral)
}

# ---------------------------------
# 6) Align rows & drop missing covariates
# ---------------------------------

# Make sure covariates align with omics rows by rownames
solar_cov <- solar_cov[rownames(proteomics_sol), ]
cov_chs   <- cov_chs[rownames(proteomics_CHS), ]

keep_sol <- complete.cases(solar_cov)
keep_chs <- complete.cases(cov_chs)

proteomics_sol <- proteomics_sol[keep_sol, , drop = FALSE]
metabo_sol     <- metabo_sol[keep_sol,     , drop = FALSE]
solar_cov      <- solar_cov[keep_sol,      , drop = FALSE]

proteomics_CHS <- proteomics_CHS[keep_chs, , drop = FALSE]
metabo_CHS     <- metabo_CHS[keep_chs,     , drop = FALSE]
cov_chs        <- cov_chs[keep_chs,        , drop = FALSE]

# Harmonize column names and intersect features
colnames(proteomics_sol) <- tolower(colnames(proteomics_sol))
colnames(proteomics_CHS) <- tolower(colnames(proteomics_CHS))
colnames(metabo_sol)     <- tolower(colnames(metabo_sol))
colnames(metabo_CHS)     <- tolower(colnames(metabo_CHS))
colnames(solar_cov)      <- tolower(colnames(solar_cov))
colnames(cov_chs)        <- tolower(colnames(cov_chs))

common_prot <- intersect(colnames(proteomics_sol), colnames(proteomics_CHS))
common_met  <- intersect(colnames(metabo_sol),     colnames(metabo_CHS))

proteomics_sol <- proteomics_sol[, common_prot, drop = FALSE]
proteomics_CHS <- proteomics_CHS[, common_prot, drop = FALSE]
metabo_sol     <- metabo_sol[,     common_met,  drop = FALSE]
metabo_CHS     <- metabo_CHS[,     common_met,  drop = FALSE]

clean_prot <- make.names(common_prot, unique = TRUE)
clean_met  <- make.names(common_met,  unique = TRUE)
colnames(proteomics_sol) <- clean_prot
colnames(proteomics_CHS) <- clean_prot
colnames(metabo_sol)     <- clean_met
colnames(metabo_CHS)     <- clean_met

# Residualize omics on covariates + scale
covars_sol <- c("age", "sex_new", "edu_house_2cat")            # race constant in SOL
covars_chs <- c("age", "sex_new", "edu_house_2cat", "race")

prot_sol_res <- residualize_matrix(proteomics_sol, solar_cov, covars_sol)
met_sol_res  <- residualize_matrix(metabo_sol,     solar_cov, covars_sol)
prot_chs_res <- residualize_matrix(proteomics_CHS, cov_chs,   covars_chs)
met_chs_res  <- residualize_matrix(metabo_CHS,     cov_chs,   covars_chs)

prot_sol_res <- zscore(prot_sol_res)
met_sol_res  <- zscore(met_sol_res)
prot_chs_res <- zscore(prot_chs_res)
met_chs_res  <- zscore(met_chs_res)

common_prot2 <- intersect(colnames(prot_sol_res), colnames(prot_chs_res))
common_met2  <- intersect(colnames(met_sol_res),  colnames(met_chs_res))

prot_sol_res <- prot_sol_res[, common_prot2, drop = FALSE]
prot_chs_res <- prot_chs_res[, common_prot2, drop = FALSE]
met_sol_res  <- met_sol_res[,  common_met2,  drop = FALSE]
met_chs_res  <- met_chs_res[,  common_met2,  drop = FALSE]

# Final sanity checks on row alignment
stopifnot(
  identical(rownames(prot_sol_res), rownames(met_sol_res)),
  identical(rownames(prot_chs_res), rownames(met_chs_res)),
  identical(rownames(prot_sol_res), rownames(solar_cov)),
  identical(rownames(prot_chs_res), rownames(cov_chs))
)

Y_train <- factor(solar_cov$masld_final, levels = c(0, 1))
Y_test  <- factor(cov_chs$masld_final,   levels = c(0, 1))

# ---------------------------------
# 8) DIABLO training & tuning on SOLAR (with fixed seed)
# ---------------------------------

seed_diablo <- 20241125  # same as global, but explicit
set.seed(seed_diablo)

data_train <- list(
  proteomics   = prot_sol_res,
  metabolomics = met_sol_res
)

design <- matrix(
  0.1,
  nrow = 2, ncol = 2,
  dimnames = list(names(data_train), names(data_train))
)
diag(design) <- 0

## 8.1 Basic model
basic.diablo <- block.splsda(
  X     = data_train,
  Y     = Y_train,
  ncomp = 5,
  design = design
)

## 8.2 Choose ncomp via perf()
perf.diablo <- perf(
  basic.diablo,
  validation = "Mfold",
  folds      = 5,
  nrepeat    = 5,
  dist       = "centroids.dist"
)
ncomp_opt <- perf.diablo$choice.ncomp$WeightedVote["Overall.BER", "centroids.dist"]

## 8.3 Tune keepX
test.keepX <- list(
  proteomics   = c(5:9, seq(10, 18, 2), seq(20, 30, 5)),
  metabolomics = c(5:9, seq(10, 18, 2), seq(20, 30, 5))
)

tune.diablo <- tune.block.splsda(
  X          = data_train,
  Y          = Y_train,
  ncomp      = ncomp_opt,
  test.keepX = test.keepX,
  design     = design,
  validation = "Mfold",
  folds      = 10,
  nrepeat    = 1,
  dist       = "centroids.dist"
)
keepX_opt <- tune.diablo$choice.keepX

## 8.4 Final DIABLO model
final.diablo <- block.splsda(
  X     = data_train,
  Y     = Y_train,
  ncomp = ncomp_opt,
  keepX = keepX_opt,
  design = design
)

## 8.5 Optional final perf (uses same RNG stream)
perf.final <- perf(
  final.diablo,
  validation = "Mfold",
  M          = 10,
  nrepeat    = 50,
  dist       = "centroids.dist"
)

# ---------------------------------
# 9) Extract signatures & limma differential analysis (CHS-based)
# ---------------------------------

sig_prot <- selectVar(final.diablo, block = "proteomics",   comp = 1)$proteomics$name
sig_met  <- selectVar(final.diablo, block = "metabolomics", comp = 1)$metabolomics$name

# saveRDS(
#   list(sig_prot = sig_prot, sig_met = sig_met),
#   file = "diablo_signature_SOLAR_to_CHS_v1.rds"
# )

sig_list <- readRDS("diablo_signature_SOLAR_to_CHS_v1.rds")
sig_prot <- sig_list$sig_prot
sig_met  <- sig_list$sig_met

# Map metabolite IDs to names (CHS confirmed metabolite file)
meta_anno <- read.csv("/Users/shiwenli/Library/CloudStorage/OneDrive-UniversityofSouthernCalifornia/Sarah Rock's files - Env Chem SOL-CHS/Analysis/1_analysis_ready_data/metabolomics/chs_batch_cor_scaled_confirmed_metabolites V3.csv")
meta_anno$id <- paste0(meta_anno$mz, "_", meta_anno$time)
meta_anno <- meta_anno[, c("id", "Name")]

# For sig_met, strip leading X and backticks, then merge to annotation
new <- sub("^X", "", sig_met)
new <- gsub("`", "", new)
new_df <- data.frame(feature_id = new, stringsAsFactors = FALSE)

meta_anno_tmp <- meta_anno
colnames(meta_anno_tmp)[1] <- "feature_id"
new_df <- left_join(new_df, meta_anno_tmp, by = "feature_id")

# CHS-based limma: residualized CHS omics vs Y_test (MASLD in CHS)
design_lim <- model.matrix(~ Y_test)

# Proteomics (CHS)
mat_prot <- t(as.matrix(prot_chs_res[, sig_prot, drop = FALSE]))
fit_prot <- eBayes(lmFit(mat_prot, design_lim))
res_prot <- topTable(fit_prot, coef = "Y_test1", number = Inf, sort.by = "none") %>%
  rownames_to_column("feature") %>%
  dplyr::select(feature, logFC, P.Value, Adj.P.Val = adj.P.Val)

# Metabolomics (CHS)
mat_met <- t(as.matrix(met_chs_res[, sig_met, drop = FALSE]))
fit_met <- eBayes(lmFit(mat_met, design_lim))
res_met <- topTable(fit_met, coef = "Y_test1", number = Inf, sort.by = "none") %>%
  rownames_to_column("feature") %>%
  dplyr::select(feature, logFC, P.Value, Adj.P.Val = adj.P.Val)

# Attach CHS metabolite names to res_met
res_met <- res_met %>%
  mutate(feature_id = gsub("`", "", sub("^X", "", feature))) %>%
  left_join(meta_anno_tmp, by = "feature_id")

# ---------------------------------
# 10) External prediction on CHS + metrics
# ---------------------------------
data_test <- list(
  proteomics   = prot_chs_res,
  metabolomics = met_chs_res
)

pred_test <- predict(final.diablo, newdata = data_test)

# Multi-omics DIABLO prediction via WeightedVote (centroids.dist)
pred_class_diablo <- pred_test$WeightedVote$centroids.dist[, ncomp_opt]
conf_mat_diablo <- get.confusion_matrix(
  truth     = Y_test,
  predicted = pred_class_diablo
)
ber_diablo <- get.BER(conf_mat_diablo)

# Optional: block-specific confusion matrices for diagnostics
pred_class_prot <- pred_test$class$centroids.dist$proteomics
conf_mat_prot <- get.confusion_matrix(
  truth     = Y_test,
  predicted = pred_class_prot
)
ber_prot <- get.BER(conf_mat_prot)

pred_class_meta <- pred_test$class$centroids.dist$metabolomics
conf_mat_meta <- get.confusion_matrix(
  truth     = Y_test,
  predicted = pred_class_meta
)
ber_meta <- get.BER(conf_mat_meta)

# AUC using averaged block variates on comp 1
score_avg <- rowMeans(cbind(
  pred_test$variates$proteomics[, 1],
  pred_test$variates$metabolomics[, 1]
))

true_binary <- as.numeric(as.character(Y_test))  # 0/1

score_avg <- best_oriented_scores(true_binary, score_avg)

roc_obj <- pROC::roc(response = true_binary, predictor = score_avg)
auc_val <- as.numeric(pROC::auc(roc_obj))

prauc_val <- pr_auc(scores = score_avg, labels = true_binary)

# Calibration curve data (for plotting elsewhere, if desired)
cal_df <- tibble(score = score_avg, y = true_binary) %>%
  mutate(bin = ntile(score, 10)) %>%
  group_by(bin) %>%
  summarise(p_hat = mean(score), y_bar = mean(y), n = n(), .groups = "drop")

# ---------------------------------
# 11) Single-omics baselines + metrics (external AUC/PR only)
# ---------------------------------

# Use same DIABLO seed to keep single-omics models reproducible
set.seed(seed_diablo)
prot_only <- splsda(
  X     = prot_sol_res, Y = Y_train,
  ncomp = ncomp_opt,
  keepX = keepX_opt$proteomics
)

set.seed(seed_diablo)
met_only <- splsda(
  X     = met_sol_res, Y = Y_train,
  ncomp = ncomp_opt,
  keepX = keepX_opt$metabolomics
)

pred_prot <- predict(prot_only, newdata = prot_chs_res)
pred_met  <- predict(met_only,  newdata = met_chs_res)

score_prot <- pred_prot$variates[, 1]
score_met  <- pred_met$variates[, 1]

score_prot <- best_oriented_scores(true_binary, score_prot)
score_met  <- best_oriented_scores(true_binary, score_met)

roc_prot <- pROC::roc(true_binary, score_prot)
roc_met  <- pROC::roc(true_binary, score_met)

auc_prot   <- as.numeric(pROC::auc(roc_prot))
auc_met    <- as.numeric(pROC::auc(roc_met))
prauc_prot <- pr_auc(score_prot, true_binary)
prauc_met  <- pr_auc(score_met,  true_binary)

bench_df <- tibble(
  model = c("DIABLO (multi-omics)", "Proteomics only", "Metabolomics only"),
  AUC   = c(auc_val, auc_prot, auc_met),
  PRAUC = c(prauc_val, prauc_prot, prauc_met)
)

# ---------------------------------
# 12) Permutation test for external AUC (SOL label shuffle)
# ---------------------------------
set.seed(1001)  # separate seed for permutation null; does not affect DIABLO tuning
B <- 200
auc_perm <- numeric(B)
for (b in seq_len(B)) {
  Y_perm <- sample(Y_train)
  m_perm <- block.splsda(
    X     = data_train,
    Y     = Y_perm,
    ncomp = ncomp_opt,
    keepX = keepX_opt,
    design = design
  )
  p_perm <- predict(m_perm, newdata = data_test)
  s_perm <- rowMeans(cbind(
    p_perm$variates$proteomics[, 1],
    p_perm$variates$metabolomics[, 1]
  ))
  s_perm <- best_oriented_scores(true_binary, s_perm)
  auc_perm[b] <- as.numeric(pROC::auc(pROC::roc(true_binary, s_perm)))
}
p_perm <- mean(auc_perm >= auc_val)


