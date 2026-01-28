## ============================================
## Table S1 – extract DIABLO tuning settings
## ============================================

# 1) Extract ncomp selected
ncomp_opt <- ncomp_opt  # already computed earlier

# 2) Extract distance metric used
dist_metric <- "centroids.dist"

# 3) Extract CV parameters
perf_folds  <- 5
perf_reps   <- 5

tune_folds  <- 10
tune_reps   <- 1

# 4) Extract keepX grids & selected keepX
grid_prot <- test.keepX$proteomics
grid_met  <- test.keepX$metabolomics

keepX_prot <- keepX_opt$proteomics
keepX_met  <- keepX_opt$metabolomics

# 5) Design matrix
design_df <- tibble(
  Block1 = rep(c("proteomics", "metabolomics"), each = 2),
  Block2 = rep(c("proteomics", "metabolomics"), times = 2),
  Weight = c(
    design["proteomics", "proteomics"],
    design["proteomics", "metabolomics"],
    design["metabolomics", "proteomics"],
    design["metabolomics", "metabolomics"]
  )
)

# 6) Cross-validated BER by component
# perf.diablo$error.rate has: $proteomics and $metabolomics
ber_prot <- as.numeric(perf.diablo$error.rate$proteomics)

# keep only first ncomp_opt components
ber_comp <- round(ber_prot[1:ncomp_opt], 3)

ber_df <- tibble(
  Component = paste("Component", seq_len(ncomp_opt)),
  BER       = ber_comp
)


## Convert design weights & BER to character
design_df2 <- tibble(
  Section = "Design matrix",
  Item    = paste(design_df$Block1, design_df$Block2, sep = "–"),
  Value   = as.character(design_df$Weight)
)

ber_df2 <- tibble(
  Section = "Cross-validated BER by component",
  Item    = ber_df$Component,
  Value   = as.character(ber_df$BER)
)

## Build Table S1 safely (all Value columns are character)
table_s1 <- bind_rows(
  
  # Settings
  tibble(
    Section = "Settings",
    Item    = c(
      "Design: modest cross-block correlation",
      "ncomp (selected)",
      "Distance metric",
      "CV for perf() (folds × repeats)",
      "CV for tune() (folds × repeats)"
    ),
    Value   = as.character(c(
      "Design weights shown below",
      ncomp_opt,
      dist_metric,
      paste0(perf_folds, " × ", perf_reps),
      paste0(tune_folds, " × ", tune_reps)
    ))
  ),
  
  # keepX block settings
  tibble(
    Section = "keepX per block",
    Item    = c("proteomics (selected)", "metabolomics (selected)"),
    Value   = c(
      paste0(keepX_prot, " | grid: [", paste(grid_prot, collapse = ", "), "]"),
      paste0(keepX_met,  " | grid: [", paste(grid_met, collapse = ", "), "]")
    )
  ),
  
  # Design matrix
  design_df2,
  
  # BER by component
  ber_df2
)






## --- Extract DIABLO loadings (component 1) ---
load_prot <- final.diablo$loadings$proteomics[, 1, drop = FALSE]
load_met  <- final.diablo$loadings$metabolomics[, 1, drop = FALSE]

## Selected variables
sig_prot <- selectVar(final.diablo, block = "proteomics",   comp = 1)$proteomics$name
sig_met  <- selectVar(final.diablo, block = "metabolomics", comp = 1)$metabolomics$name

## --- Annotate metabolite names ---
new_ids <- gsub("`", "", sub("^X", "", sig_met))
meta_anno_tmp <- meta_anno
colnames(meta_anno_tmp)[1] <- "feature_id"

met_names <- tibble(feature_id = new_ids) %>%
  left_join(meta_anno_tmp, by = "feature_id") %>%
  pull(Name)

names(met_names) <- sig_met

## --- Build tables ---
tab_met <- tibble(
  Block   = "Metabolomics",
  Feature = met_names,
  Loading = as.numeric(load_met[sig_met, 1])
)

tab_prot <- tibble(
  Block   = "Proteomics",
  Feature = sig_prot,
  Loading = as.numeric(load_prot[sig_prot, 1])
)

## --- Combine ---
table_S2 <- bind_rows(tab_met, tab_prot) %>%
  arrange(Block, desc(abs(Loading)))

table_S2







library(pROC)
library(purrr)
library(dplyr)
library(tibble)

# ---------------------------------------------------------------
# 0. Outcome (CHS)
# ---------------------------------------------------------------
y_bin <- as.numeric(as.character(Y_test))  # convert factor 0/1 to numeric


# ---------------------------------------------------------------
# 1. Function to compute AUC + CI for a single feature
# ---------------------------------------------------------------
get_auc_feature <- function(x, y) {
  roc_obj <- pROC::roc(y, x, quiet = TRUE)
  ci <- pROC::ci.auc(roc_obj)
  tibble(
    AUC     = as.numeric(roc_obj$auc),
    AUC_lo  = as.numeric(ci[1]),
    AUC_hi  = as.numeric(ci[3])
  )
}


# ---------------------------------------------------------------
# 2. PROTEOMICS: only DIABLO-selected features
# sig_prot should be a vector of selected protein names
# ---------------------------------------------------------------

tbl_prot <- map_dfr(sig_prot, function(f) {
  out <- get_auc_feature(prot_chs_res[, f], y_bin)
  tibble(
    Block  = "Proteomics",
    Label  = f,
    AUC    = out$AUC,
    AUC_lo = out$AUC_lo,
    AUC_hi = out$AUC_hi
  )
})


# ---------------------------------------------------------------
# 3. METABOLOMICS: only DIABLO-selected features
# Need to map feature IDs (X123.456) to metabolite names
# meta_anno_tmp must contain: feature_id + Name
# ---------------------------------------------------------------

# Extract numeric ID from metabolite column names
feat_ids <- gsub("`", "", sub("^X", "", sig_met))

meta_map <- tibble(
  feature_id = feat_ids,
  Label_raw  = sig_met
) %>%
  left_join(meta_anno_tmp, by = "feature_id") %>%
  mutate(Label_name = ifelse(!is.na(Name), Name, Label_raw))

# Compute AUC
tbl_met <- map2_dfr(
  .x = sig_met,
  .y = meta_map$Label_name,
  .f = function(f, lname) {
    out <- get_auc_feature(met_chs_res[, f], y_bin)
    tibble(
      Block  = "Metabolomics",
      Label  = lname,
      AUC    = out$AUC,
      AUC_lo = out$AUC_lo,
      AUC_hi = out$AUC_hi
    )
  }
)


# ---------------------------------------------------------------
# 4. Combine & rank
# ---------------------------------------------------------------

table_S3 <- bind_rows(tbl_prot, tbl_met) %>%
  arrange(desc(AUC)) %>%
  mutate(Rank = row_number())




table_S4 <- tibble::tibble(
  B            = B,
  Observed_AUC = auc_val,
  Empirical_p  = p_perm,
  Null_Mean    = mean(auc_perm),
  Null_SD      = sd(auc_perm),
  Null_2.5    = quantile(auc_perm, 0.025),
  Null_50     = quantile(auc_perm, 0.50),
  Null_97.5   = quantile(auc_perm, 0.975)
)



