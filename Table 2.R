# ---------------------------------
# 10) External prediction on CHS + metrics (mixOmics-consistent)
# ---------------------------------

data_train <- list(
  proteomics   = prot_sol_res,
  metabolomics = met_sol_res
)

data_test <- list(
  proteomics   = prot_chs_res,
  metabolomics = met_chs_res
)

# Predict from final DIABLO model using same distance as perf()
pred_test <- predict(
  final.diablo,
  newdata = data_test,
  dist    = "centroids.dist"
)

# Predicted probabilities for MASLD = 1 from DIABLO (overall multi-omics)
# Dimensions: n_samples x n_classes x ncomp
score_diablo <- as.numeric(pred_test$WeightedPredict[, "1", ncomp_opt])

# Predicted class via WeightedVote (for confusion matrix / BER via your helpers)
pred_class_diablo <- pred_test$WeightedVote$centroids.dist[, ncomp_opt]
conf_mat_diablo <- get.confusion_matrix(
  truth     = Y_test,
  predicted = pred_class_diablo
)
ber_diablo <- get.BER(conf_mat_diablo)

# Optional: block-specific class predictions for diagnostics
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

# True binary outcome (0/1)
true_binary <- as.numeric(as.character(Y_test))

# Helper: PR AUC with correct orientation (positives = MASLD = 1)
pr_auc_prroc <- function(score, truth_binary) {
  pr_obj <- PRROC::pr.curve(
    scores.class0 = score[truth_binary == 1],  # positives
    scores.class1 = score[truth_binary == 0],  # negatives
    curve         = FALSE
  )
  as.numeric(pr_obj$auc.integral)
}

# Helper: summarise performance for one model (AUC, PR AUC, confusion matrix, etc.)
summarise_model <- function(model_name, score, truth_binary) {
  roc_obj <- pROC::roc(
    response  = truth_binary,
    predictor = score,
    quiet     = TRUE
  )
  auc_val <- as.numeric(pROC::auc(roc_obj))
  ci_auc  <- as.numeric(pROC::ci.auc(roc_obj))
  
  coords_best <- pROC::coords(
    roc_obj,
    x           = "best",
    best.method = "youden",
    ret         = c("threshold", "sensitivity", "specificity"),
    transpose   = FALSE
  )
  thr <- as.numeric(coords_best["threshold"])
  
  pred_bin <- ifelse(score >= thr, 1, 0)
  cm <- table(truth = truth_binary, pred = pred_bin)
  
  # Ensure full 2x2 structure
  if (!all(c(0, 1) %in% rownames(cm))) {
    full_cm <- matrix(
      0, nrow = 2, ncol = 2,
      dimnames = list(truth = c("0", "1"), pred = c("0", "1"))
    )
    full_cm[rownames(cm), colnames(cm)] <- cm
    cm <- full_cm
  }
  
  TN <- cm["0", "0"]
  FP <- cm["0", "1"]
  FN <- cm["1", "0"]
  TP <- cm["1", "1"]
  
  PPV <- if ((TP + FP) > 0) TP / (TP + FP) else NA_real_
  NPV <- if ((TN + FN) > 0) TN / (TN + FN) else NA_real_
  
  sens <- if ((TP + FN) > 0) TP / (TP + FN) else NA_real_
  spec <- if ((TN + FP) > 0) TN / (TN + FP) else NA_real_
  BER  <- 0.5 * ((1 - sens) + (1 - spec))
  
  pr_auc <- pr_auc_prroc(score, truth_binary)
  
  tibble::tibble(
    model        = model_name,
    AUC          = auc_val,
    PRAUC        = pr_auc,
    AUC_CI_low   = ci_auc[1],
    AUC_CI_high  = ci_auc[3],
    threshold    = thr,
    TN           = as.integer(TN),
    FP           = as.integer(FP),
    FN           = as.integer(FN),
    TP           = as.integer(TP),
    PPV          = PPV,
    NPV          = NPV,
    BER          = BER
  )
}

# Calibration curve data for DIABLO (probability scale)
roc_diablo <- pROC::roc(response = true_binary, predictor = score_diablo)
auc_diablo <- as.numeric(pROC::auc(roc_diablo))

cal_df <- tibble::tibble(score = score_diablo, y = true_binary) %>%
  dplyr::mutate(bin = dplyr::ntile(score, 10)) %>%
  dplyr::group_by(bin) %>%
  dplyr::summarise(
    p_hat = mean(score),
    y_bar = mean(y),
    n     = dplyr::n(),
    .groups = "drop"
  )

# ---------------------------------
# 11) Single-omics baselines + metrics (external AUC/PR based on predict())
# ---------------------------------

# Use same DIABLO seed to keep single-omics models reproducible
set.seed(seed_diablo)
prot_only <- splsda(
  X     = prot_sol_res,
  Y     = Y_train,
  ncomp = ncomp_opt,
  keepX = keepX_opt$proteomics
)

set.seed(seed_diablo)
met_only <- splsda(
  X     = met_sol_res,
  Y     = Y_train,
  ncomp = ncomp_opt,
  keepX = keepX_opt$metabolomics
)

# Predict class probabilities for MASLD = 1
pred_prot <- predict(
  prot_only,
  newdata = prot_chs_res,
  dist    = "centroids.dist"
)
pred_met  <- predict(
  met_only,
  newdata = met_chs_res,
  dist    = "centroids.dist"
)

score_prot <- as.numeric(pred_prot$predict[, "1", 1])
score_met  <- as.numeric(pred_met$predict[,  "1", 1])

# ---------------------------------
# 12) Covariate-only model + full performance table (Table 2 backbone)
# ---------------------------------

# Fit covariate-only logistic model on SOLAR, predict in CHS
cov_train <- as.data.frame(solar_cov)
cov_test  <- as.data.frame(cov_chs)

cov_train$masld_final <- as.numeric(as.character(cov_train$masld_final))

fit_cov <- glm(
  masld_final ~ age + sex_new + edu_house_2cat + race,
  data   = cov_train,
  family = binomial
)

score_cov <- as.numeric(predict(fit_cov, newdata = cov_test, type = "response"))

# Summarise all four models into a performance table
perf_diablo <- summarise_model("DIABLO (multi-omics)", score_diablo, true_binary)
perf_prot   <- summarise_model("Proteomics only",       score_prot,   true_binary)
perf_meta   <- summarise_model("Metabolomics only",     score_met,    true_binary)
perf_cov    <- summarise_model("Covariates only",       score_cov,    true_binary)

perf_table <- dplyr::bind_rows(perf_diablo, perf_prot, perf_meta, perf_cov)

perf_table

# ---------------------------------
# 13) Permutation test for external AUC (SOL label shuffle; same DIABLO score)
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
  p_perm <- predict(
    m_perm,
    newdata = data_test,
    dist    = "centroids.dist"
  )
  
  # Use the same DIABLO probability score definition
  score_perm <- as.numeric(p_perm$WeightedPredict[, "1", ncomp_opt])
  
  roc_perm <- pROC::roc(response = true_binary, predictor = score_perm)
  auc_perm[b] <- as.numeric(pROC::auc(roc_perm))
}

p_perm <- mean(auc_perm >= auc_diablo)
p_perm
