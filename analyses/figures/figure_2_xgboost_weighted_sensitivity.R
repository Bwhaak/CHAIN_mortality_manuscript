## Figure 2 - weighted XGBoost sensitivity analyses
## CHAIN mortality manuscript

source(file.path("R", "setup_paths.R"))

## ===========================================
## CHAIN mortality – XGBoost models for Figure 2
## Minimal clinical vs microbiome (30-day + 180-day)
## WITH NCC weights (DMatrix weight), weighted AUC + bootstrap CI,
## weighted calibration, weighted Brier, weighted OOF risk scores (180d),
## and sensitivity analyses:
##   1) alternative feature-selection thresholds
##   2) stratified bootstrap resampling (1,000 replicates)
## ===========================================

## ============================
## Libraries
## ============================
suppressPackageStartupMessages({
  library(tidyverse)
  library(caret)
  library(pROC)
  library(PRROC)
  library(Hmisc)
  library(boot)
  library(xgboost)
  library(ggplot2)
})

## ============================
## Load data
## ============================
load(file.path(rdata_dir, "final_species_CHAIN_mortality_data_v3.RData"))

species_df <- as.data.frame(otu_clr_0_breadth)

## ============================
## Prepare metadata
## ============================
metadata <- samp %>%
  mutate(
    log_age  = log(age_adm),
    log_muac = log(muac),
    
    dead_30 = if_else(
      study_time < 31 & dead == 1, "Dead",
      if_else(ltfu == 1 & study_time < 31, "Lost to follow up", "Not dead")
    ),
    dead_30_num  = if_else(dead_30 == "Dead", 1L, 0L),
    dead_180_num = if_else(study_time < 181 & dead == 1, 1L, 0L),
    
    circulat = if_else(
      circulat_adm == "Normal", 1L,
      if_else(circulat_adm == "Some", 2L, 3L)
    ),
    
    ## NCC weights
    weights_180 = case_when(
      dead_180_num == 1 & group_adm == 3 ~ 1.00,
      dead_180_num == 1 & group_adm == 2 ~ 0.40,
      dead_180_num == 1 & group_adm == 1 ~ 0.39,
      dead_180_num == 0 & group_adm == 3 ~ 4.17,
      dead_180_num == 0 & group_adm == 2 ~ 1.67,
      dead_180_num == 0 & group_adm == 1 ~ 1.63,
      TRUE ~ NA_real_
    ),
    weights_30 = case_when(
      dead_30_num == 1 & group_adm == 3 ~ 1.00,
      dead_30_num == 1 & group_adm == 2 ~ 0.40,
      dead_30_num == 1 & group_adm == 1 ~ 0.39,
      dead_30_num == 0 & group_adm == 3 ~ 4.17,
      dead_30_num == 0 & group_adm == 2 ~ 1.67,
      dead_30_num == 0 & group_adm == 1 ~ 1.63,
      TRUE ~ NA_real_
    ),
    
    site = factor(site),
    HIV = if_else(hiv_stat == "neg", 0L, 1L),
    malaria = diag_malaria_adm,
    sex_num = if_else(sex == "Male", 1L, 0L),
    abx7d = med_last7days_antibiotic_adm,
    impaired_consciousness = complaints_altered_consciousness_adm
  ) %>%
  filter(dead_30 != "Lost to follow up") %>%
  filter(!is.na(weights_30), !is.na(weights_180)) %>%
  dplyr::select(
    lane_id, muac, haz_adm, sex, age_adm, sex_num,
    log_age, log_muac, site, country, africa, HIV, breast_feeding_adm, circulat,
    malaria, impaired_consciousness, hypoxia_adm, diarrhoea_adm, dehydration_adm, abx7d,
    dead_30, dead_30_num, dead_180_num,
    adm_dead, dead, ltfu, study_time, kwash_adm, breast_feeding_adm,
    weights_30, weights_180
  )

## ============================
## Align microbiome with metadata
## ============================
species_df_aligned <- species_df[match(metadata$lane_id, species_df$lane_id), ]
stopifnot(all(metadata$lane_id == species_df_aligned$lane_id))

## ============================
## Outcomes
## ============================
y_30 <- factor(metadata$dead_30, levels = c("Not dead", "Dead"))
y30_n <- metadata$dead_30_num

y_180 <- factor(
  ifelse(metadata$dead_180_num == 1, "Dead", "Not dead"),
  levels = c("Not dead", "Dead")
)

w30 <- as.numeric(metadata$weights_30)
w180 <- as.numeric(metadata$weights_180)

## ============================
## Predictor sets
## ============================

## 1) Minimal clinical set
X_clin_min_raw <- metadata %>%
  dplyr::select(muac, log_age, HIV, sex_num, site, abx7d, kwash_adm, breast_feeding_adm)

X_clin_min <- model.matrix(
  ~ muac + log_age + HIV + sex_num + site + kwash_adm + breast_feeding_adm + abx7d - 1,
  data = X_clin_min_raw
) %>% as.data.frame()

## 2) Microbiome-only (top 500 variance species)
X_micro_full <- species_df_aligned %>%
  dplyr::select(-lane_id) %>%
  as.data.frame()

num_feat <- 500
variances <- sapply(X_micro_full, var, na.rm = TRUE)
sorted_idx <- order(variances, decreasing = TRUE)
top_names <- names(variances)[sorted_idx[1:num_feat]]
X_micro_top <- X_micro_full[, top_names, drop = FALSE]

## 3) Combined matrix
X_micro_clin <- cbind(X_micro_top, X_clin_min)

## ============================
## Helpers: weighted CV XGBoost
## ============================
run_xgb_cv_weighted <- function(X, y,
                                w = NULL,
                                Z = NULL,
                                residualize = FALSE,
                                folds = 10,
                                repeats = 10,
                                seed = 1,
                                nrounds = 300,
                                max_depth = 3,
                                eta = 0.05,
                                subsample = 0.8,
                                colsample_bytree = 0.8) {
  
  set.seed(seed)
  y <- factor(y, levels = c("Not dead", "Dead"))
  y_bin <- ifelse(y == "Dead", 1, 0)
  
  n <- length(y)
  if (!is.null(w)) {
    stopifnot(length(w) == n)
    w <- as.numeric(w)
  } else {
    w <- rep(1, n)
  }
  
  fold_indices_list <- replicate(
    n = repeats,
    expr = createFolds(y, k = folds, list = TRUE),
    simplify = FALSE
  )
  
  all_true <- c()
  all_prob <- c()
  all_w <- c()
  auc_vec <- c()
  
  for (r in seq_len(repeats)) {
    fold_indices <- fold_indices_list[[r]]
    
    for (k in seq_along(fold_indices)) {
      test_idx <- fold_indices[[k]]
      train_idx <- unlist(fold_indices[-k])
      
      y_train <- y[train_idx]
      y_test  <- y[test_idx]
      y_bin_train <- y_bin[train_idx]
      y_bin_test  <- y_bin[test_idx]
      
      w_train <- w[train_idx]
      w_test  <- w[test_idx]
      
      if (!residualize) {
        X_train <- as.matrix(X[train_idx, , drop = FALSE])
        X_test  <- as.matrix(X[test_idx,  , drop = FALSE])
      } else {
        if (is.null(Z)) stop("Z must be provided when residualize = TRUE")
        Z_train <- as.data.frame(Z[train_idx, , drop = FALSE])
        Z_test  <- as.data.frame(Z[test_idx,  , drop = FALSE])
        
        resid_mat_train <- matrix(NA_real_, nrow = length(train_idx), ncol = ncol(X))
        resid_mat_test  <- matrix(NA_real_, nrow = length(test_idx),  ncol = ncol(X))
        colnames(resid_mat_train) <- colnames(X)
        colnames(resid_mat_test)  <- colnames(X)
        
        for (j in seq_len(ncol(X))) {
          feat_train <- X[train_idx, j]
          df_train <- cbind(feat = feat_train, Z_train)
          fit_lm <- lm(feat ~ ., data = as.data.frame(df_train))
          
          resid_mat_train[, j] <- resid(fit_lm)
          
          pred_test <- predict(fit_lm, newdata = as.data.frame(Z_test))
          resid_mat_test[, j] <- X[test_idx, j] - pred_test
        }
        
        X_train <- as.matrix(resid_mat_train)
        X_test  <- as.matrix(resid_mat_test)
      }
      
      dtrain <- xgboost::xgb.DMatrix(
        data = X_train,
        label = y_bin_train,
        weight = w_train
      )
      dtest <- xgboost::xgb.DMatrix(
        data = X_test,
        label = y_bin_test,
        weight = w_test
      )
      
      fit <- xgboost::xgb.train(
        data = dtrain,
        nrounds = nrounds,
        max_depth = max_depth,
        eta = eta,
        subsample = subsample,
        colsample_bytree = colsample_bytree,
        objective = "binary:logistic",
        eval_metric = "logloss",
        verbose = 0
      )
      
      prob_dead <- predict(fit, newdata = dtest)
      
      roc_obj <- pROC::roc(
        response = y_test,
        predictor = prob_dead,
        direction = "<",
        levels = c("Not dead", "Dead"),
        weights = w_test
      )
      auc_vec <- c(auc_vec, as.numeric(pROC::auc(roc_obj)))
      
      all_true <- c(all_true, as.character(y_test))
      all_prob <- c(all_prob, prob_dead)
      all_w <- c(all_w, w_test)
    }
  }
  
  overall_roc <- pROC::roc(
    response = factor(all_true, levels = c("Not dead", "Dead")),
    predictor = all_prob,
    direction = "<",
    levels = c("Not dead", "Dead"),
    weights = all_w
  )
  
  list(
    mean_auc    = mean(auc_vec),
    sd_auc      = sd(auc_vec),
    overall_roc = overall_roc,
    y_true      = factor(all_true, levels = c("Not dead", "Dead")),
    y_prob_dead = all_prob,
    weights     = as.numeric(all_w)
  )
}

## ============================
## Weighted bootstrap AUC CI
## ============================
bootstrap_auc_weighted <- function(y, probs, w, R = 1000, seed = 1) {
  set.seed(seed)
  y <- factor(y, levels = c("Not dead", "Dead"))
  stopifnot(length(y) == length(probs), length(w) == length(probs))
  
  auc_fun <- function(data, indices) {
    d <- data[indices, ]
    roc_obj <- pROC::roc(
      response = d$y,
      predictor = d$probs,
      direction = "<",
      levels = c("Not dead", "Dead"),
      weights = d$w
    )
    as.numeric(pROC::auc(roc_obj))
  }
  
  dat <- data.frame(y = y, probs = probs, w = as.numeric(w))
  b <- boot::boot(dat, statistic = auc_fun, R = R)
  ci <- boot::boot.ci(b, type = "perc")
  
  list(
    boot_obj = b,
    auc_mean = mean(b$t),
    ci_low   = ci$percent[4],
    ci_high  = ci$percent[5]
  )
}

## ============================
## Weighted calibration, Brier
## ============================
get_calibration_weighted <- function(y, probs, w, n_bins = 10) {
  y_fac <- factor(y, levels = c("Not dead", "Dead"))
  y_num <- ifelse(y_fac == "Dead", 1, 0)
  
  df <- data.frame(y = y_num, probs = probs, w = as.numeric(w))
  df$bin <- Hmisc::cut2(df$probs, g = n_bins)
  
  calib_df <- df %>%
    group_by(bin) %>%
    summarise(
      mean_pred = weighted.mean(probs, w),
      mean_obs  = weighted.mean(y, w),
      n         = n(),
      w_sum     = sum(w),
      .groups   = "drop"
    )
  
  eps <- 1e-6
  logit_p <- qlogis(pmin(pmax(df$probs, eps), 1 - eps))
  fit_cal <- glm(y ~ logit_p, family = binomial(), weights = w)
  
  list(
    calib_df  = calib_df,
    intercept = coef(fit_cal)[1],
    slope     = coef(fit_cal)[2]
  )
}

get_brier_weighted <- function(y, probs, w) {
  y_num <- ifelse(y == "Dead", 1, 0)
  weighted.mean((probs - y_num)^2, as.numeric(w))
}

## Unweighted AUPRC (PRROC has no weights arg)
get_auprc_unweighted <- function(y, probs) {
  y_fac <- factor(y, levels = c("Not dead", "Dead"))
  y_num <- ifelse(y_fac == "Dead", 1, 0)
  
  pr <- PRROC::pr.curve(
    scores.class0 = probs[y_num == 1],
    scores.class1 = probs[y_num == 0],
    curve = FALSE
  )
  pr$auc.integral
}

## ============================
## Run models: 30-day (weighted)
## ============================
set.seed(1)

xgb_clin_30 <- run_xgb_cv_weighted(X = X_clin_min, y = y_30, w = w30, seed = 11)
xgb_micro_30 <- run_xgb_cv_weighted(X = X_micro_top, y = y_30, w = w30, seed = 12)
xgb_resid_30 <- run_xgb_cv_weighted(
  X = X_micro_top, y = y_30, w = w30,
  Z = X_clin_min, residualize = TRUE, seed = 13
)
xgb_miclin_30 <- run_xgb_cv_weighted(X = X_micro_clin, y = y_30, w = w30, seed = 14)

boot_clin_30   <- bootstrap_auc_weighted(xgb_clin_30$y_true,   xgb_clin_30$y_prob_dead,   xgb_clin_30$weights, seed = 21)
boot_micro_30  <- bootstrap_auc_weighted(xgb_micro_30$y_true,  xgb_micro_30$y_prob_dead,  xgb_micro_30$weights, seed = 22)
boot_resid_30  <- bootstrap_auc_weighted(xgb_resid_30$y_true,  xgb_resid_30$y_prob_dead,  xgb_resid_30$weights, seed = 23)
boot_miclin_30 <- bootstrap_auc_weighted(xgb_miclin_30$y_true, xgb_miclin_30$y_prob_dead, xgb_miclin_30$weights, seed = 24)

cal_clin_30   <- get_calibration_weighted(xgb_clin_30$y_true,   xgb_clin_30$y_prob_dead,   xgb_clin_30$weights)
cal_micro_30  <- get_calibration_weighted(xgb_micro_30$y_true,  xgb_micro_30$y_prob_dead,  xgb_micro_30$weights)
cal_resid_30  <- get_calibration_weighted(xgb_resid_30$y_true,  xgb_resid_30$y_prob_dead,  xgb_resid_30$weights)
cal_miclin_30 <- get_calibration_weighted(xgb_miclin_30$y_true, xgb_miclin_30$y_prob_dead, xgb_miclin_30$weights)

auprc_clin_30   <- get_auprc_unweighted(xgb_clin_30$y_true,   xgb_clin_30$y_prob_dead)
auprc_micro_30  <- get_auprc_unweighted(xgb_micro_30$y_true,  xgb_micro_30$y_prob_dead)
auprc_resid_30  <- get_auprc_unweighted(xgb_resid_30$y_true,  xgb_resid_30$y_prob_dead)
auprc_miclin_30 <- get_auprc_unweighted(xgb_miclin_30$y_true, xgb_miclin_30$y_prob_dead)

brier_clin_30   <- get_brier_weighted(xgb_clin_30$y_true,   xgb_clin_30$y_prob_dead,   xgb_clin_30$weights)
brier_micro_30  <- get_brier_weighted(xgb_micro_30$y_true,  xgb_micro_30$y_prob_dead,  xgb_micro_30$weights)
brier_resid_30  <- get_brier_weighted(xgb_resid_30$y_true,  xgb_resid_30$y_prob_dead,  xgb_resid_30$weights)
brier_miclin_30 <- get_brier_weighted(xgb_miclin_30$y_true, xgb_miclin_30$y_prob_dead, xgb_miclin_30$weights)

metrics_xgb_30 <- tibble(
  Model = c(
    "Minimal clinical (muac + log_age + HIV + sex + site + abx7d)",
    "Microbiome only (top 500 var)",
    "Residualized microbiome (top 500 var, adj. clinical)",
    "Microbiome + minimal clinical"
  ),
  Mean_AUC = c(xgb_clin_30$mean_auc, xgb_micro_30$mean_auc, xgb_resid_30$mean_auc, xgb_miclin_30$mean_auc),
  SD_AUC   = c(xgb_clin_30$sd_auc,   xgb_micro_30$sd_auc,   xgb_resid_30$sd_auc,   xgb_miclin_30$sd_auc),
  AUC_boot_mean = c(boot_clin_30$auc_mean, boot_micro_30$auc_mean, boot_resid_30$auc_mean, boot_miclin_30$auc_mean),
  AUC_LCL = c(boot_clin_30$ci_low, boot_micro_30$ci_low, boot_resid_30$ci_low, boot_miclin_30$ci_low),
  AUC_UCL = c(boot_clin_30$ci_high, boot_micro_30$ci_high, boot_resid_30$ci_high, boot_miclin_30$ci_high),
  AUPRC = c(auprc_clin_30, auprc_micro_30, auprc_resid_30, auprc_miclin_30),
  Cal_intercept = c(cal_clin_30$intercept, cal_micro_30$intercept, cal_resid_30$intercept, cal_miclin_30$intercept),
  Cal_slope = c(cal_clin_30$slope, cal_micro_30$slope, cal_resid_30$slope, cal_miclin_30$slope),
  Brier = c(brier_clin_30, brier_micro_30, brier_resid_30, brier_miclin_30)
)

print(metrics_xgb_30)

## ============================
## Run models: 180-day (weighted)
## ============================
set.seed(1)

xgb_clin_180 <- run_xgb_cv_weighted(X = X_clin_min, y = y_180, w = w180, seed = 101)
xgb_micro_180 <- run_xgb_cv_weighted(X = X_micro_top, y = y_180, w = w180, seed = 102)
xgb_resid_180 <- run_xgb_cv_weighted(
  X = X_micro_top, y = y_180, w = w180,
  Z = X_clin_min, residualize = TRUE, seed = 103
)
xgb_miclin_180 <- run_xgb_cv_weighted(X = X_micro_clin, y = y_180, w = w180, seed = 104)

boot_clin_180   <- bootstrap_auc_weighted(xgb_clin_180$y_true,   xgb_clin_180$y_prob_dead,   xgb_clin_180$weights, seed = 31)
boot_micro_180  <- bootstrap_auc_weighted(xgb_micro_180$y_true,  xgb_micro_180$y_prob_dead,  xgb_micro_180$weights, seed = 32)
boot_resid_180  <- bootstrap_auc_weighted(xgb_resid_180$y_true,  xgb_resid_180$y_prob_dead,  xgb_resid_180$weights, seed = 33)
boot_miclin_180 <- bootstrap_auc_weighted(xgb_miclin_180$y_true, xgb_miclin_180$y_prob_dead, xgb_miclin_180$weights, seed = 34)

cal_clin_180   <- get_calibration_weighted(xgb_clin_180$y_true,   xgb_clin_180$y_prob_dead,   xgb_clin_180$weights)
cal_micro_180  <- get_calibration_weighted(xgb_micro_180$y_true,  xgb_micro_180$y_prob_dead,  xgb_micro_180$weights)
cal_resid_180  <- get_calibration_weighted(xgb_resid_180$y_true,  xgb_resid_180$y_prob_dead,  xgb_resid_180$weights)
cal_miclin_180 <- get_calibration_weighted(xgb_miclin_180$y_true, xgb_miclin_180$y_prob_dead, xgb_miclin_180$weights)

auprc_clin_180   <- get_auprc_unweighted(xgb_clin_180$y_true,   xgb_clin_180$y_prob_dead)
auprc_micro_180  <- get_auprc_unweighted(xgb_micro_180$y_true,  xgb_micro_180$y_prob_dead)
auprc_resid_180  <- get_auprc_unweighted(xgb_resid_180$y_true,  xgb_resid_180$y_prob_dead)
auprc_miclin_180 <- get_auprc_unweighted(xgb_miclin_180$y_true, xgb_miclin_180$y_prob_dead)

brier_clin_180   <- get_brier_weighted(xgb_clin_180$y_true,   xgb_clin_180$y_prob_dead,   xgb_clin_180$weights)
brier_micro_180  <- get_brier_weighted(xgb_micro_180$y_true,  xgb_micro_180$y_prob_dead,  xgb_micro_180$weights)
brier_resid_180  <- get_brier_weighted(xgb_resid_180$y_true,  xgb_resid_180$y_prob_dead,  xgb_resid_180$weights)
brier_miclin_180 <- get_brier_weighted(xgb_miclin_180$y_true, xgb_miclin_180$y_prob_dead, xgb_miclin_180$weights)

metrics_xgb_180 <- tibble(
  Model = c(
    "Minimal clinical (muac + log_age + HIV + sex + site + abx7d) – 180d",
    "Microbiome only (top 500 var) – 180d",
    "Residualized microbiome (top 500 var, adj. clinical) – 180d",
    "Microbiome + minimal clinical – 180d"
  ),
  Mean_AUC = c(xgb_clin_180$mean_auc, xgb_micro_180$mean_auc, xgb_resid_180$mean_auc, xgb_miclin_180$mean_auc),
  SD_AUC   = c(xgb_clin_180$sd_auc,   xgb_micro_180$sd_auc,   xgb_resid_180$sd_auc,   xgb_miclin_180$sd_auc),
  AUC_boot_mean = c(boot_clin_180$auc_mean, boot_micro_180$auc_mean, boot_resid_180$auc_mean, boot_miclin_180$auc_mean),
  AUC_LCL = c(boot_clin_180$ci_low, boot_micro_180$ci_low, boot_resid_180$ci_low, boot_miclin_180$ci_low),
  AUC_UCL = c(boot_clin_180$ci_high, boot_micro_180$ci_high, boot_resid_180$ci_high, boot_miclin_180$ci_high),
  AUPRC = c(auprc_clin_180, auprc_micro_180, auprc_resid_180, auprc_miclin_180),
  Cal_intercept = c(cal_clin_180$intercept, cal_micro_180$intercept, cal_resid_180$intercept, cal_miclin_180$intercept),
  Cal_slope = c(cal_clin_180$slope, cal_micro_180$slope, cal_resid_180$slope, cal_miclin_180$slope),
  Brier = c(brier_clin_180, brier_micro_180, brier_resid_180, brier_miclin_180)
)

print(metrics_xgb_180)

## ============================
## ROC plots: 30-day + 180-day
## ============================
my_cols <- c(
  "Clinical" = "#0072B2",
  "Microbiome only" = "#E69F00",
  "Residualized microbiome" = "#D55E00",
  "Microbiome + clinical" = "#009E73"
)

roc_df_from_fit <- function(fit_obj, model_name) {
  data.frame(
    FPR = 1 - fit_obj$overall_roc$specificities,
    TPR = fit_obj$overall_roc$sensitivities,
    Model = model_name
  )
}

## 30-day ROC data
roc_all_30 <- bind_rows(
  roc_df_from_fit(xgb_clin_30,   "Clinical"),
  roc_df_from_fit(xgb_micro_30,  "Microbiome only"),
  roc_df_from_fit(xgb_resid_30,  "Residualized microbiome"),
  roc_df_from_fit(xgb_miclin_30, "Microbiome + clinical")
)

auc_labels_30 <- tibble(
  Model = c("Clinical", "Microbiome only", "Residualized microbiome", "Microbiome + clinical"),
  AUC   = c(boot_clin_30$auc_mean, boot_micro_30$auc_mean, boot_resid_30$auc_mean, boot_miclin_30$auc_mean),
  LCL   = c(boot_clin_30$ci_low, boot_micro_30$ci_low, boot_resid_30$ci_low, boot_miclin_30$ci_low),
  UCL   = c(boot_clin_30$ci_high, boot_micro_30$ci_high, boot_resid_30$ci_high, boot_miclin_30$ci_high)
) %>%
  mutate(Label = sprintf("%s (AUC %.3f, 95%% CI %.3f–%.3f)", Model, AUC, LCL, UCL))

fig_2A <- ggplot(roc_all_30, aes(x = FPR, y = TPR, colour = Model)) +
  geom_line(linewidth = 1.1) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  scale_x_continuous(limits = c(0, 1.01), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.01), expand = c(0, 0)) +
  scale_colour_manual(
    values = my_cols,
    breaks = auc_labels_30$Model,
    labels = auc_labels_30$Label
  ) +
  theme_bw(base_size = 14) +
  labs(
    title = "ROC curves – 30-day mortality (weighted)",
    x = "False positive rate (1 - specificity)",
    y = "True positive rate (sensitivity)",
    colour = NULL
  ) +
  theme(
    legend.position = c(0.98, 0.02),
    legend.justification = c(1, 0),
    legend.key = element_blank(),
    legend.background = element_rect(fill = scales::alpha("white", 0.7), colour = NA),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 15, face = "bold")
  )

## 180-day ROC data
roc_all_180 <- bind_rows(
  roc_df_from_fit(xgb_clin_180,   "Clinical"),
  roc_df_from_fit(xgb_micro_180,  "Microbiome only"),
  roc_df_from_fit(xgb_resid_180,  "Residualized microbiome"),
  roc_df_from_fit(xgb_miclin_180, "Microbiome + clinical")
)

auc_labels_180 <- tibble(
  Model = c("Clinical", "Microbiome only", "Residualized microbiome", "Microbiome + clinical"),
  AUC   = c(boot_clin_180$auc_mean, boot_micro_180$auc_mean, boot_resid_180$auc_mean, boot_miclin_180$auc_mean),
  LCL   = c(boot_clin_180$ci_low, boot_micro_180$ci_low, boot_resid_180$ci_low, boot_miclin_180$ci_low),
  UCL   = c(boot_clin_180$ci_high, boot_micro_180$ci_high, boot_resid_180$ci_high, boot_miclin_180$ci_high)
) %>%
  mutate(Label = sprintf("%s (AUC %.3f, 95%% CI %.3f–%.3f)", Model, AUC, LCL, UCL))

fig_2B <- ggplot(roc_all_180, aes(x = FPR, y = TPR, colour = Model)) +
  geom_line(linewidth = 1.1) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  scale_x_continuous(limits = c(0, 1.01), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.01), expand = c(0, 0)) +
  scale_colour_manual(
    values = my_cols,
    breaks = auc_labels_180$Model,
    labels = auc_labels_180$Label
  ) +
  theme_bw(base_size = 14) +
  labs(
    title = "ROC curves – 180-day mortality (weighted)",
    x = "False positive rate (1 - specificity)",
    y = "True positive rate (sensitivity)",
    colour = NULL
  ) +
  theme(
    legend.position = c(0.98, 0.02),
    legend.justification = c(1, 0),
    legend.key = element_blank(),
    legend.background = element_rect(fill = scales::alpha("white", 0.7), colour = NA),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 15, face = "bold")
  )

print(fig_2A)
print(fig_2B)

## ============================
## Calibration plots
## ============================
calib_all_30 <- bind_rows(
  cal_clin_30$calib_df   %>% mutate(Model = "Clinical"),
  cal_micro_30$calib_df  %>% mutate(Model = "Microbiome only"),
  cal_resid_30$calib_df  %>% mutate(Model = "Residualized microbiome"),
  cal_miclin_30$calib_df %>% mutate(Model = "Microbiome + clinical")
)

S_Fig_calib_30 <- ggplot(calib_all_30, aes(x = mean_pred, y = mean_obs, colour = Model)) +
  geom_point() +
  geom_line() +
  scale_colour_manual(values = my_cols) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  theme_bw(base_size = 12) +
  labs(
    title = "Calibration – 30-day mortality (weighted)",
    x = "Predicted risk (bin mean)",
    y = "Observed event rate"
  )

calib_all_180 <- bind_rows(
  cal_clin_180$calib_df   %>% mutate(Model = "Clinical"),
  cal_micro_180$calib_df  %>% mutate(Model = "Microbiome only"),
  cal_resid_180$calib_df  %>% mutate(Model = "Residualized microbiome"),
  cal_miclin_180$calib_df %>% mutate(Model = "Microbiome + clinical")
)

S_Fig_calib_180 <- ggplot(calib_all_180, aes(x = mean_pred, y = mean_obs, colour = Model)) +
  geom_point() +
  geom_line() +
  scale_colour_manual(values = my_cols) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  theme_bw(base_size = 12) +
  labs(
    title = "Calibration – 180-day mortality (weighted)",
    x = "Predicted risk (bin mean)",
    y = "Observed event rate"
  )

## ============================
## Microbiome-only out-of-fold risk scores – 180-day (weighted) 
## ============================
set.seed(3030)
folds_micro_180 <- createFolds(y_180, k = 10, list = TRUE)

risk_180_micro_only <- rep(NA_real_, length(y_180))

for (k in seq_along(folds_micro_180)) {
  test_idx  <- folds_micro_180[[k]]
  train_idx <- setdiff(seq_along(y_180), test_idx)
  
  y_train_bin_180 <- ifelse(y_180[train_idx] == "Dead", 1, 0)
  
  X_train <- as.matrix(X_micro_top[train_idx, , drop = FALSE])
  X_test  <- as.matrix(X_micro_top[test_idx,  , drop = FALSE])
  
  w_train <- w180[train_idx]
  
  dtrain <- xgboost::xgb.DMatrix(data = X_train, label = y_train_bin_180, weight = w_train)
  dtest  <- xgboost::xgb.DMatrix(data = X_test)
  
  fit_micro_180 <- xgboost::xgb.train(
    data = dtrain,
    nrounds = 300,
    max_depth = 3,
    eta = 0.05,
    subsample = 0.8,
    colsample_bytree = 0.8,
    objective = "binary:logistic",
    eval_metric = "logloss",
    verbose = 0
  )
  
  risk_180_micro_only[test_idx] <- predict(fit_micro_180, newdata = dtest)
}

stopifnot(all(!is.na(risk_180_micro_only)))

taxumap_risk_micro_180 <- metadata %>%
  dplyr::select(lane_id, dead_30, dead_180_num) %>%
  mutate(
    risk_180d_micro_only = risk_180_micro_only
  )

## ============================
## Sensitivity analyses
## 1) Alternative feature-selection thresholds
## 2) Stratified bootstrap resampling (1,000 replicates)
## ============================

## Helper: select top variance features
select_top_variance_features <- function(X_micro_full, n_feat) {
  variances <- sapply(X_micro_full, var, na.rm = TRUE)
  sorted_idx <- order(variances, decreasing = TRUE)
  keep_n <- min(n_feat, ncol(X_micro_full))
  top_names <- names(variances)[sorted_idx[seq_len(keep_n)]]
  X_micro_full[, top_names, drop = FALSE]
}

## Helper: residualize train/test
residualize_train_test <- function(X_train, X_test, Z_train, Z_test) {
  resid_mat_train <- matrix(NA_real_, nrow = nrow(X_train), ncol = ncol(X_train))
  resid_mat_test  <- matrix(NA_real_, nrow = nrow(X_test),  ncol = ncol(X_test))
  colnames(resid_mat_train) <- colnames(X_train)
  colnames(resid_mat_test)  <- colnames(X_train)
  
  Z_train <- as.data.frame(Z_train)
  Z_test  <- as.data.frame(Z_test)
  
  for (j in seq_len(ncol(X_train))) {
    feat_train <- X_train[, j]
    df_train <- cbind(feat = feat_train, Z_train)
    fit_lm <- lm(feat ~ ., data = as.data.frame(df_train))
    
    resid_mat_train[, j] <- resid(fit_lm)
    pred_test <- predict(fit_lm, newdata = as.data.frame(Z_test))
    resid_mat_test[, j] <- X_test[, j] - pred_test
  }
  
  list(
    X_train = resid_mat_train,
    X_test  = resid_mat_test
  )
}

## Helper: fit one weighted XGBoost model
fit_predict_xgb_weighted <- function(X_train, y_train, w_train,
                                     X_test,
                                     nrounds = 300,
                                     max_depth = 3,
                                     eta = 0.05,
                                     subsample = 0.8,
                                     colsample_bytree = 0.8) {
  
  y_bin_train <- ifelse(y_train == "Dead", 1, 0)
  
  dtrain <- xgboost::xgb.DMatrix(
    data = as.matrix(X_train),
    label = y_bin_train,
    weight = as.numeric(w_train)
  )
  
  dtest <- xgboost::xgb.DMatrix(
    data = as.matrix(X_test)
  )
  
  fit <- xgboost::xgb.train(
    data = dtrain,
    nrounds = nrounds,
    max_depth = max_depth,
    eta = eta,
    subsample = subsample,
    colsample_bytree = colsample_bytree,
    objective = "binary:logistic",
    eval_metric = "logloss",
    verbose = 0
  )
  
  predict(fit, newdata = dtest)
}

## Helper: weighted AUC
get_weighted_auc <- function(y, probs, w) {
  roc_obj <- pROC::roc(
    response = factor(y, levels = c("Not dead", "Dead")),
    predictor = probs,
    direction = "<",
    levels = c("Not dead", "Dead"),
    weights = as.numeric(w)
  )
  as.numeric(pROC::auc(roc_obj))
}

## 1) Sensitivity analysis: alternative feature thresholds
run_feature_threshold_sensitivity <- function(
    X_micro_full,
    X_clin_min,
    y,
    w,
    feature_grid = c(100, 250, 500, 750, 1000),
    folds = 10,
    repeats = 10,
    seed_base = 5000) {
  
  out <- vector("list", length(feature_grid))
  
  for (i in seq_along(feature_grid)) {
    n_feat <- feature_grid[i]
    message("Running feature-threshold sensitivity: n_feat = ", n_feat)
    
    X_micro_top_i <- select_top_variance_features(X_micro_full, n_feat)
    X_micro_clin_i <- cbind(X_micro_top_i, X_clin_min)
    
    fit_micro_i <- run_xgb_cv_weighted(
      X = X_micro_top_i,
      y = y,
      w = w,
      residualize = FALSE,
      folds = folds,
      repeats = repeats,
      seed = seed_base + i
    )
    
    fit_resid_i <- run_xgb_cv_weighted(
      X = X_micro_top_i,
      y = y,
      w = w,
      Z = X_clin_min,
      residualize = TRUE,
      folds = folds,
      repeats = repeats,
      seed = seed_base + 100 + i
    )
    
    fit_miclin_i <- run_xgb_cv_weighted(
      X = X_micro_clin_i,
      y = y,
      w = w,
      residualize = FALSE,
      folds = folds,
      repeats = repeats,
      seed = seed_base + 200 + i
    )
    
    boot_micro_i <- bootstrap_auc_weighted(
      fit_micro_i$y_true, fit_micro_i$y_prob_dead, fit_micro_i$weights,
      R = 1000, seed = seed_base + 300 + i
    )
    
    boot_resid_i <- bootstrap_auc_weighted(
      fit_resid_i$y_true, fit_resid_i$y_prob_dead, fit_resid_i$weights,
      R = 1000, seed = seed_base + 400 + i
    )
    
    boot_miclin_i <- bootstrap_auc_weighted(
      fit_miclin_i$y_true, fit_miclin_i$y_prob_dead, fit_miclin_i$weights,
      R = 1000, seed = seed_base + 500 + i
    )
    
    out[[i]] <- tibble(
      n_features = n_feat,
      Model = c("Microbiome only", "Residualized microbiome", "Microbiome + clinical"),
      Mean_AUC = c(fit_micro_i$mean_auc, fit_resid_i$mean_auc, fit_miclin_i$mean_auc),
      SD_AUC = c(fit_micro_i$sd_auc, fit_resid_i$sd_auc, fit_miclin_i$sd_auc),
      AUC_boot_mean = c(boot_micro_i$auc_mean, boot_resid_i$auc_mean, boot_miclin_i$auc_mean),
      AUC_LCL = c(boot_micro_i$ci_low, boot_resid_i$ci_low, boot_miclin_i$ci_low),
      AUC_UCL = c(boot_micro_i$ci_high, boot_resid_i$ci_high, boot_miclin_i$ci_high)
    )
  }
  
  bind_rows(out)
}

## 2) Sensitivity analysis: stratified bootstrap with OOB evaluation
run_stratified_bootstrap_oob <- function(
    X_micro_full,
    X_clin_min,
    y,
    w,
    n_feat = 500,
    R = 100,
    seed = 7000,
    nrounds = 300,
    max_depth = 3,
    eta = 0.05,
    subsample = 0.8,
    colsample_bytree = 0.8) {
  
  set.seed(seed)
  
  y <- factor(y, levels = c("Not dead", "Dead"))
  w <- as.numeric(w)
  
  idx_dead <- which(y == "Dead")
  idx_alive <- which(y == "Not dead")
  
  n_dead <- length(idx_dead)
  n_alive <- length(idx_alive)
  
  res_list <- vector("list", R)
  
  for (b in seq_len(R)) {
    if (b %% 50 == 0) message("Bootstrap replicate: ", b, "/", R)
    
    boot_dead  <- sample(idx_dead,  size = n_dead,  replace = TRUE)
    boot_alive <- sample(idx_alive, size = n_alive, replace = TRUE)
    train_idx  <- c(boot_dead, boot_alive)
    
    oob_idx <- setdiff(seq_along(y), unique(train_idx))
    
    if (length(oob_idx) < 20) next
    if (length(unique(y[oob_idx])) < 2) next
    
    ## Re-do feature selection inside each bootstrap sample
    X_micro_train_full <- X_micro_full[train_idx, , drop = FALSE]
    X_micro_top_train  <- select_top_variance_features(X_micro_train_full, n_feat)
    selected_feats     <- colnames(X_micro_top_train)
    
    X_micro_train <- X_micro_full[train_idx, selected_feats, drop = FALSE]
    X_micro_oob   <- X_micro_full[oob_idx,   selected_feats, drop = FALSE]
    
    X_clin_train <- X_clin_min[train_idx, , drop = FALSE]
    X_clin_oob   <- X_clin_min[oob_idx,   , drop = FALSE]
    
    y_train <- y[train_idx]
    y_oob   <- y[oob_idx]
    
    w_train <- w[train_idx]
    w_oob   <- w[oob_idx]
    
    ## Clinical only
    prob_clin <- fit_predict_xgb_weighted(
      X_train = X_clin_train,
      y_train = y_train,
      w_train = w_train,
      X_test  = X_clin_oob,
      nrounds = nrounds,
      max_depth = max_depth,
      eta = eta,
      subsample = subsample,
      colsample_bytree = colsample_bytree
    )
    
    ## Microbiome only
    prob_micro <- fit_predict_xgb_weighted(
      X_train = X_micro_train,
      y_train = y_train,
      w_train = w_train,
      X_test  = X_micro_oob,
      nrounds = nrounds,
      max_depth = max_depth,
      eta = eta,
      subsample = subsample,
      colsample_bytree = colsample_bytree
    )
    
    ## Residualized microbiome
    resid_obj <- residualize_train_test(
      X_train = X_micro_train,
      X_test  = X_micro_oob,
      Z_train = X_clin_train,
      Z_test  = X_clin_oob
    )
    
    prob_resid <- fit_predict_xgb_weighted(
      X_train = resid_obj$X_train,
      y_train = y_train,
      w_train = w_train,
      X_test  = resid_obj$X_test,
      nrounds = nrounds,
      max_depth = max_depth,
      eta = eta,
      subsample = subsample,
      colsample_bytree = colsample_bytree
    )
    
    ## Microbiome + clinical
    X_miclin_train <- cbind(X_micro_train, X_clin_train)
    X_miclin_oob   <- cbind(X_micro_oob,   X_clin_oob)
    
    prob_miclin <- fit_predict_xgb_weighted(
      X_train = X_miclin_train,
      y_train = y_train,
      w_train = w_train,
      X_test  = X_miclin_oob,
      nrounds = nrounds,
      max_depth = max_depth,
      eta = eta,
      subsample = subsample,
      colsample_bytree = colsample_bytree
    )
    
    res_list[[b]] <- tibble(
      replicate = b,
      Model = c("Clinical", "Microbiome only", "Residualized microbiome", "Microbiome + clinical"),
      AUC = c(
        get_weighted_auc(y_oob, prob_clin,   w_oob),
        get_weighted_auc(y_oob, prob_micro,  w_oob),
        get_weighted_auc(y_oob, prob_resid,  w_oob),
        get_weighted_auc(y_oob, prob_miclin, w_oob)
      ),
      n_oob = length(oob_idx)
    )
  }
  
  bind_rows(res_list)
}

## ============================
## Run sensitivity analysis: alternative feature thresholds
## ============================
feature_grid <- c(100, 250, 500, 750, 1000)

sens_threshold_30 <- run_feature_threshold_sensitivity(
  X_micro_full = X_micro_full,
  X_clin_min   = X_clin_min,
  y            = y_30,
  w            = w30,
  feature_grid = feature_grid,
  folds        = 10,
  repeats      = 10,
  seed_base    = 8000
)

sens_threshold_180 <- run_feature_threshold_sensitivity(
  X_micro_full = X_micro_full,
  X_clin_min   = X_clin_min,
  y            = y_180,
  w            = w180,
  feature_grid = feature_grid,
  folds        = 10,
  repeats      = 10,
  seed_base    = 9000
)

print(sens_threshold_30)
print(sens_threshold_180)

plot_thresh_30 <- ggplot(sens_threshold_30, aes(x = n_features, y = AUC_boot_mean, colour = Model)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = AUC_LCL, ymax = AUC_UCL), width = 30) +
  theme_bw(base_size = 12) +
  labs(
    title = "30-day mortality: sensitivity to feature-selection threshold",
    x = "Number of top-variance microbiome features",
    y = "Weighted bootstrap AUC"
  )

plot_thresh_180 <- ggplot(sens_threshold_180, aes(x = n_features, y = AUC_boot_mean, colour = Model)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = AUC_LCL, ymax = AUC_UCL), width = 30) +
  theme_bw(base_size = 12) +
  labs(
    title = "180-day mortality: sensitivity to feature-selection threshold",
    x = "Number of top-variance microbiome features",
    y = "Weighted bootstrap AUC"
  )

print(plot_thresh_30)
print(plot_thresh_180)

## ============================
## Run sensitivity analysis: 1,000 stratified bootstrap replicates
## ============================
## For testing, set R = 100 first. For final, use R = 1000.

boot_sens_30_1000 <- run_stratified_bootstrap_oob(
  X_micro_full = X_micro_full,
  X_clin_min   = X_clin_min,
  y            = y_30,
  w            = w30,
  n_feat       = 500,
  R            = 1000,
  seed         = 10000
)

boot_sens_180 <- run_stratified_bootstrap_oob(
  X_micro_full = X_micro_full,
  X_clin_min   = X_clin_min,
  y            = y_180,
  w            = w180,
  n_feat       = 500,
  R            = 1000,
  seed         = 11000
)

boot_sens_summary_30 <- boot_sens_30_1000 %>%
  group_by(Model) %>%
  summarise(
    n_reps = sum(!is.na(AUC)),
    mean_auc = mean(AUC, na.rm = TRUE),
    median_auc = median(AUC, na.rm = TRUE),
    lcl_2.5 = quantile(AUC, 0.025, na.rm = TRUE),
    ucl_97.5 = quantile(AUC, 0.975, na.rm = TRUE),
    .groups = "drop"
  )

boot_sens_summary_180 <- boot_sens_180 %>%
  group_by(Model) %>%
  summarise(
    n_reps = sum(!is.na(AUC)),
    mean_auc = mean(AUC, na.rm = TRUE),
    median_auc = median(AUC, na.rm = TRUE),
    lcl_2.5 = quantile(AUC, 0.025, na.rm = TRUE),
    ucl_97.5 = quantile(AUC, 0.975, na.rm = TRUE),
    .groups = "drop"
  )

print(boot_sens_summary_30)
print(boot_sens_summary_180)

plot_boot_30 <- ggplot(boot_sens_30_1000, aes(x = AUC, fill = Model)) +
  geom_density(alpha = 0.3) +
  theme_bw(base_size = 12) +
  labs(
    title = "30-day mortality: stratified bootstrap OOB AUC distributions",
    x = "Weighted AUC",
    y = "Density"
  )

plot_boot_180 <- ggplot(boot_sens_180, aes(x = AUC, fill = Model)) +
  geom_density(alpha = 0.3) +
  theme_bw(base_size = 12) +
  labs(
    title = "180-day mortality: stratified bootstrap OOB AUC distributions",
    x = "Weighted AUC",
    y = "Density"
  )

print(plot_boot_30)
print(plot_boot_180)

## ============================
## Save outputs
## ============================
outdir <- models_dir

saveRDS(
  taxumap_risk_micro_180,
  file.path(outdir, "taxumap_risk_scores_micro_only_180d.rds")
)

readr::write_csv(
  taxumap_risk_micro_180,
  file.path(outdir, "taxumap_risk_scores_micro_only_180d.csv")
)

save.image(file.path(outdir, "XGBoost_environment_weighted_sensitivities.RData"))

readr::write_csv(metrics_xgb_30,  file.path(outdir, "xgb_metrics_weighted_30d.csv"))
readr::write_csv(metrics_xgb_180, file.path(outdir, "xgb_metrics_weighted_180d.csv"))

readr::write_csv(sens_threshold_30,  file.path(outdir, "sensitivity_feature_thresholds_30d.csv"))
readr::write_csv(sens_threshold_180, file.path(outdir, "sensitivity_feature_thresholds_180d.csv"))

readr::write_csv(boot_sens_30, file.path(outdir, "sensitivity_bootstrap_oob_30d.csv"))
readr::write_csv(boot_sens_180, file.path(outdir, "sensitivity_bootstrap_oob_180d.csv"))

readr::write_csv(boot_sens_summary_30, file.path(outdir, "sensitivity_bootstrap_oob_summary_30d.csv"))
readr::write_csv(boot_sens_summary_180, file.path(outdir, "sensitivity_bootstrap_oob_summary_180d.csv"))

ggsave(file.path(outdir, "Fig2A_ROC_30d_weighted.png"), fig_2A, width = 7, height = 6, dpi = 300)
ggsave(file.path(outdir, "Fig2B_ROC_180d_weighted.png"), fig_2B, width = 7, height = 6, dpi = 300)
ggsave(file.path(outdir, "sensitivity_feature_thresholds_30d.png"), plot_thresh_30, width = 7, height = 5, dpi = 300)
ggsave(file.path(outdir, "sensitivity_feature_thresholds_180d.png"), plot_thresh_180, width = 7, height = 5, dpi = 300)
ggsave(file.path(outdir, "sensitivity_bootstrap_oob_30d.png"), plot_boot_30, width = 7, height = 5, dpi = 300)
ggsave(file.path(outdir, "sensitivity_bootstrap_oob_180d.png"), plot_boot_180, width = 7, height = 5, dpi = 300)

# Optional:
# ggsave(file.path(outdir, "SFig_calib_30d_weighted.png"),  S_Fig_calib_30,  width = 7, height = 6, dpi = 300)
# ggsave(file.path(outdir, "SFig_calib_180d_weighted.png"), S_Fig_calib_180, width = 7, height = 6, dpi = 300)