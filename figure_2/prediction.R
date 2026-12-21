# Figure 2A-C. Weighted elastic net at 30 and 180 days.
# Same fold, feature-ranking, penalty and bootstrap settings as the final analysis.
# Site is omitted in leave-one-site-out validation. No clinical residualisation.
source("R/paths.R")
source("R/weights.R")
suppressPackageStartupMessages({library(dplyr); library(tibble); library(readr)})
DATA_PATH <- study_file
RESULT_DIR <- output_dir("figure_2")
N_FEATURES <- 500L
K_FOLDS <- 10L
N_REPEATS <- 10L
SEED <- 20260918L
BOOT_R <- 1000L
EN_ALPHA <- 0.5
EN_INNER_FOLDS <- 5L
clinical_basic_vars <- c("muac", "log_age", "HIV", "sex_num", "site", "abx7d",
                         "kwash_adm", "breast_feeding_adm")
specs <- tibble(Stem = c("Clinical", "Microbiome", "Combined"),
                Model = paste0(Stem, "_ENet"), Tier = "core", Algorithm = "Elastic net")

seed_for <- function(...) {
  # Stable model-specific RNG: inserting a sensitivity cannot change another fit.
  key <- paste(SEED, ..., collapse = "|")
  as.integer(strtoi(substr(digest::digest(key, algo = "xxhash32"), 1L, 7L), 16L)) + 1L
}
with_seed <- function(seed, expr) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  set.seed(seed)
  force(expr)
}
assert_predictions <- function(y, p, w) {
  if (!length(y) || length(y) != length(p) || length(y) != length(w) ||
      anyNA(y) || any(!y %in% 0:1) || any(!is.finite(p)) ||
      any(p < 0 | p > 1) || any(!is.finite(w) | w <= 0))
    stop("Invalid outcome/probability/weight vector; no silent row deletion.")
  invisible(TRUE)
}
assert_columns <- function(data, columns, label) {
  absent <- setdiff(columns, names(data))
  if (length(absent)) stop(label, " missing required columns: ", paste(absent, collapse = ", "))
}
make_hiv_three_level <- function(hiv_stat, hivexposed) {
  inf <- tolower(trimws(as.character(hiv_stat)))
  exp <- tolower(trimws(as.character(hivexposed)))
  out <- rep(NA_character_, length(inf))
  neg <- inf %in% c("neg", "negative", "0")
  out[neg & exp %in% c("0", "false", "no")] <- "HIV unexposed"
  out[neg & exp %in% c("1", "true", "yes")] <- "HIV exposed uninfected"
  out[inf %in% c("pos", "positive", "1")] <- "HIV infected"
  factor(out, levels = c("HIV unexposed", "HIV exposed uninfected", "HIV infected"))
}

# Weighted AUC with tied scores grouped.
score_groups <- function(y, p, w, decreasing = FALSE) {
  assert_predictions(y, p, w)
  ord <- order(p, decreasing = decreasing)
  groups <- cumsum(c(TRUE, diff(p[ord]) != 0))
  list(ord = ord, group = groups,
       pos = as.numeric(rowsum(w[ord] * (y[ord] == 1L), groups, reorder = FALSE)),
       neg = as.numeric(rowsum(w[ord] * (y[ord] == 0L), groups, reorder = FALSE)))
}
weighted_auc <- function(y, p, w) {
  g <- score_groups(y, p, w)
  den <- sum(g$pos) * sum(g$neg)
  if (den <= 0) return(NA_real_)
  sum(g$pos * (cumsum(g$neg) - 0.5 * g$neg)) / den
}
stratified_indices <- function(strata) {
  groups <- split(seq_along(strata), as.character(strata), drop = TRUE)
  # sample(ii) is wrong when ii is a single integer; use sample.int on positions.
  unlist(lapply(groups, function(ii) ii[sample.int(length(ii), length(ii), replace = TRUE)]),
         use.names = FALSE)
}
make_auc_cache <- function(y, p, w) {
  g <- score_groups(y, p, w)
  list(ord = g$ord, group = g$group, wp = w[g$ord] * (y[g$ord] == 1L),
       wn = w[g$ord] * (y[g$ord] == 0L))
}
auc_from_counts <- function(cache, counts) {
  cc <- counts[cache$ord]
  pos <- as.numeric(rowsum(cache$wp * cc, cache$group, reorder = FALSE))
  neg <- as.numeric(rowsum(cache$wn * cc, cache$group, reorder = FALSE))
  den <- sum(pos) * sum(neg)
  if (den <= 0) return(NA_real_)
  sum(pos * (cumsum(neg) - 0.5 * neg)) / den
}
bootstrap_auc_matrix <- function(pred, models, validation, R = BOOT_R, seed = SEED) {
  caches <- lapply(models, function(m) make_auc_cache(pred$y, pred[[m]], pred$w))
  strata <- if (validation == "LOSO") {
    interaction(pred$site, pred$y, drop = TRUE)
  } else factor(pred$y)
  with_seed(seed, {
    vals <- matrix(NA_real_, R, length(models), dimnames = list(NULL, models))
    for (b in seq_len(R)) {
      counts <- tabulate(stratified_indices(strata), nbins = nrow(pred))
      vals[b, ] <- vapply(caches, auc_from_counts, numeric(1), counts = counts)
    }
    vals
  })
}
ci_pair <- function(x) {
  if (any(!is.finite(x))) stop("Non-finite bootstrap AUC. Check outcome/site strata.")
  unname(quantile(x, c(0.025, 0.975), names = FALSE))
}

# Training-only preprocessing
select_top_variance <- function(X_train, n_feat = N_FEATURES) {
  v <- apply(X_train, 2L, var)
  eligible <- which(is.finite(v) & v > 0)
  if (!length(eligible)) stop("No variable microbial features in training split.")
  # Original order is retained as deterministic tie-breaker.
  ranked <- eligible[order(v[eligible], decreasing = TRUE)]
  colnames(X_train)[head(ranked, min(n_feat, length(ranked)))]
}
encode_clinical_train_test <- function(meta_train, meta_test, vars) {
  # Use training-set levels and medians for both partitions.
  # No missingness-indicator predictor is added. Unknown HIV labels stay NA in metadata.
  tr <- list(); te <- list(); audit <- list()
  for (nm in vars) {
    x <- meta_train[[nm]]; z <- meta_test[[nm]]
    categorical <- is.factor(x) || is.character(x) || is.logical(x)
    if (categorical) {
      lev <- unique(as.character(x[!is.na(x)]))
      if (is.factor(x)) lev <- levels(x)[levels(x) %in% lev]
      if (length(lev) < 2L) {
        audit[[nm]] <- tibble(Variable = nm, Encoded_columns = 0L,
                              Training_missing = sum(is.na(x)), Test_missing = sum(is.na(z)),
                              Unseen_test_levels = sum(!is.na(z) & !as.character(z) %in% lev),
                              Note = "Omitted: fewer than two observed training levels")
        next
      }
      xt <- as.character(x); zt <- as.character(z)
      unseen <- !is.na(zt) & !zt %in% lev
      zt[unseen] <- NA_character_
      tx <- vapply(lev[-1L], function(ll) as.numeric(xt == ll), numeric(length(x)))
      tz <- vapply(lev[-1L], function(ll) as.numeric(zt == ll), numeric(length(z)))
      tx <- matrix(tx, nrow = length(x)); tz <- matrix(tz, nrow = length(z))
      cn <- paste0(nm, "__", lev[-1L])
    } else {
      if (!is.numeric(x)) stop("Unsupported clinical class in ", nm)
      tx <- matrix(as.numeric(x), ncol = 1L); tz <- matrix(as.numeric(z), ncol = 1L)
      cn <- nm; unseen <- rep(FALSE, length(z))
    }
    for (j in seq_len(ncol(tx))) {
      med <- median(tx[is.finite(tx[, j]), j])
      if (!is.finite(med)) med <- 0
      tx[!is.finite(tx[, j]), j] <- med
      tz[!is.finite(tz[, j]), j] <- med
    }
    keep <- apply(tx, 2L, function(v) is.finite(sd(v)) && sd(v) > 0)
    tx <- tx[, keep, drop = FALSE]; tz <- tz[, keep, drop = FALSE]
    colnames(tx) <- colnames(tz) <- make.names(cn[keep], unique = TRUE)
    tr[[nm]] <- tx; te[[nm]] <- tz
    audit[[nm]] <- tibble(Variable = nm, Encoded_columns = ncol(tx),
                          Training_missing = sum(is.na(x)), Test_missing = sum(is.na(z)),
                          Unseen_test_levels = sum(unseen),
                          Note = if (ncol(tx)) "Training-derived encoding/medians" else
                            "Omitted: no training variance after imputation")
  }
  Xtr <- if (length(tr)) do.call(cbind, tr) else matrix(numeric(0), nrow(meta_train), 0)
  Xte <- if (length(te)) do.call(cbind, te) else matrix(numeric(0), nrow(meta_test), 0)
  if (!identical(colnames(Xtr), colnames(Xte))) stop("Clinical design columns differ.")
  list(train = Xtr, test = Xte, audit = bind_rows(audit))
}
inner_foldid <- function(y, participant_ids, seed) {
  # Keep each participant in one inner fold.
  unique_id <- unique(participant_ids)
  yy <- y[match(unique_id, participant_ids)]
  min_class <- min(table(factor(yy, levels = 0:1)))
  k <- min(EN_INNER_FOLDS, as.integer(min_class))
  if (k < 3L) stop("Fewer than three unique participants in an inner-CV outcome class.")
  unique_folds <- with_seed(seed, caret::createFolds(factor(yy, levels = 0:1),
                                                   k = k, list = FALSE))
  as.integer(unique_folds[match(participant_ids, unique_id)])
}
fit_predict_enet <- function(X_train, y_train, w_train, X_test, foldid, seed) {
  # glmnet needs >=2 matrix columns; add a harmless zero column only when needed.
  if (!ncol(X_train)) stop("No model columns remain in training data.")
  if (ncol(X_train) == 1L) {
    X_train <- cbind(X_train, .zero_padding = 0); X_test <- cbind(X_test, .zero_padding = 0)
  }
  fit <- with_seed(seed, glmnet::cv.glmnet(
    x = X_train, y = y_train, family = "binomial", alpha = EN_ALPHA,
    weights = w_train, foldid = foldid, type.measure = "deviance",
    standardize = TRUE, parallel = FALSE))
  list(p = as.numeric(predict(fit, newx = X_test, s = "lambda.min", type = "response")),
       lambda = fit$lambda.min)
}

# Endpoints and splits
get_endpoint_data <- function(horizon = 30L) {
  if (horizon == 30L) {
    eligible <- metadata_all$eligible_30; y <- metadata_all$dead_30_num
    w <- metadata_all$weights_30; tag <- "30d"
  } else if (horizon == 180L) {
    eligible <- metadata_all$eligible_180; y <- metadata_all$dead_180_num
    w <- metadata_all$weights_180; tag <- "180d"
  } else stop("Unknown endpoint.")
  idx <- which(eligible & !is.na(y) & !is.na(w))
  if (!length(idx) || any(w[idx] <= 0) || anyNA(metadata_all$site[idx]))
    stop("Invalid endpoint weights or missing site: ", tag)
  list(endpoint = tag, horizon = horizon,
       meta = metadata_all[idx, , drop = FALSE], micro = X_micro_all[idx, , drop = FALSE],
       y = as.integer(y[idx]), w = as.numeric(w[idx]), id = metadata_all$lane_id[idx],
       site = as.character(metadata_all$site[idx]))
}
make_outer_splits <- function(dat, validation) {
  if (validation == "LOSO") {
    sites <- sort(unique(dat$site))
    if (length(sites) < 2L) stop("LOSO needs at least two sites.")
    return(lapply(seq_along(sites), function(s) {
      list(test = which(dat$site == sites[s]), Repeat = 1L, Fold = s,
           Held_out_site = sites[s],
           key = sprintf("%s_LOSO_s%02d", dat$endpoint, s))
    }))
  }
  if (min(table(factor(dat$y, levels = 0:1))) < K_FOLDS)
    stop("Too few events/non-events for requested outer folds: ", dat$endpoint)
  # Repeated folds are fixed for all models within a horizon.
  with_seed(SEED + dat$horizon, {
    splits <- list(); counter <- 0L
    for (r in seq_len(N_REPEATS)) {
      folds <- caret::createFolds(factor(dat$y, levels = 0:1), k = K_FOLDS, list = TRUE)
      for (k in seq_along(folds)) {
        counter <- counter + 1L
        splits[[counter]] <- list(test = folds[[k]], Repeat = r, Fold = k,
                                  Held_out_site = NA_character_,
                                  key = sprintf("%s_internal_r%02d_k%02d", dat$endpoint, r, k))
      }
    }
    splits
  })
}

fit_split <- function(dat, train_idx, test_idx, specs, n_features, split_key, validation) {
  if (length(intersect(unique(dat$id[train_idx]), dat$id[test_idx])))
    stop("Training/test participant leakage in ", split_key)
  ytr <- dat$y[train_idx]; wtr <- dat$w[train_idx]
  feats <- select_top_variance(dat$micro[train_idx, , drop = FALSE], n_features)
  Mtr <- dat$micro[train_idx, feats, drop = FALSE]
  Mte <- dat$micro[test_idx, feats, drop = FALSE]

  vars <- if (validation == "LOSO") setdiff(clinical_basic_vars, "site") else clinical_basic_vars
  C <- encode_clinical_train_test(dat$meta[train_idx, , drop = FALSE],
                                  dat$meta[test_idx, , drop = FALSE], vars)
  fold <- inner_foldid(ytr, dat$id[train_idx], seed_for(split_key, "inner"))
  p <- matrix(NA_real_, length(test_idx), nrow(specs), dimnames = list(NULL, specs$Model))
  for (i in seq_len(nrow(specs))) {
    m <- specs[i, ]
    x <- switch(m$Stem,
      Clinical = C,
      Microbiome = list(train = Mtr, test = Mte),
      Combined = list(train = cbind(C$train, Mtr), test = cbind(C$test, Mte)))
    tag <- if (m$Stem == "Clinical") 0L else n_features
    seed <- seed_for(split_key, m$Model, tag)
    p[, i] <- fit_predict_enet(x$train, ytr, wtr, x$test, fold, seed)$p
  }
  list(p = p)
}
run_validation <- function(dat, specs, n_features = N_FEATURES, validation = "internal") {
  splits <- make_outer_splits(dat, validation)
  n <- length(dat$y); nr <- if (validation == "internal") N_REPEATS else 1L
  mats <- setNames(lapply(specs$Model, function(m) matrix(NA_real_, n, nr)), specs$Model)
  folds_out <- list()
  for (ii in seq_along(splits)) {
    sp <- splits[[ii]]; te <- sp$test; tr <- setdiff(seq_len(n), te)
    message(dat$endpoint, " | p=", n_features, " | ", validation,
            " | split ", ii, "/", length(splits))
    if (validation == "LOSO" && length(intersect(dat$site[tr], dat$site[te])))
      stop("LOSO site overlap.")
    fit <- fit_split(dat, tr, te, specs, n_features, sp$key, validation)
    for (m in specs$Model) mats[[m]][te, sp$Repeat] <- fit$p[, m]
    folds_out[[ii]] <- tibble(lane_id = dat$id[te], site = dat$site[te],
                              Repeat = sp$Repeat, Fold = sp$Fold,
                              Held_out_site = sp$Held_out_site)
  }
  if (any(!vapply(mats, function(x) all(is.finite(x)), logical(1))))
    stop("Incomplete OOF prediction matrix.")
  manifest <- bind_rows(folds_out)
  if (anyDuplicated(manifest[c("lane_id", "Repeat")]) || nrow(manifest) != n * nr)
    stop("Each participant must have exactly one held-out prediction per repeat.")
  pred <- tibble(lane_id = dat$id, site = dat$site, y = dat$y, w = dat$w)
  for (m in specs$Model) pred[[m]] <- rowMeans(mats[[m]])

  boot <- bootstrap_auc_matrix(pred, specs$Model, validation, BOOT_R,
                               seed_for(dat$endpoint, validation, n_features, "ci"))
  results <- bind_rows(lapply(seq_len(nrow(specs)), function(i) {
    model <- specs$Model[i]
    ci <- ci_pair(boot[, model])
    bind_cols(specs[i, ], tibble(Endpoint = dat$endpoint, Horizon = dat$horizon,
      Validation = validation, n = nrow(pred), Events = sum(pred$y),
      AUC = weighted_auc(pred$y, pred[[model]], pred$w),
      AUC_LCL = ci[1], AUC_UCL = ci[2]))
  }))
  if (validation == "internal") {
    write_csv(pred, file.path(RESULT_DIR, paste0(dat$endpoint, "_benchmark_internal_predictions.csv")))
  }
  results
}

input_env <- new.env(parent = emptyenv())
load(DATA_PATH, envir = input_env)
if (!exists("samp", input_env, inherits = FALSE) ||
    !exists("otu_clr_0_breadth", input_env, inherits = FALSE))
  stop("RData must contain samp and otu_clr_0_breadth.")
samp <- as.data.frame(get("samp", input_env))
species_df <- as.data.frame(get("otu_clr_0_breadth", input_env))
rm(input_env)

assert_columns(samp, c("lane_id", "age_adm", "muac", "study_time", "dead", "ltfu", "group_adm",
                       "site", "hiv_stat", "hivexposed", "sex", "med_last7days_antibiotic_adm",
                       "kwash_adm", "breast_feeding_adm"), "samp")
assert_columns(species_df, "lane_id", "otu_clr_0_breadth")
if (anyDuplicated(names(samp)) || anyDuplicated(names(species_df))) stop("Duplicated source column names.")
samp$lane_id <- as.character(samp$lane_id); species_df$lane_id <- as.character(species_df$lane_id)
if (anyNA(samp$lane_id) || anyNA(species_df$lane_id) || anyDuplicated(samp$lane_id) ||
    anyDuplicated(species_df$lane_id)) stop("lane_id must be complete and unique; no silent deduplication.")
if (any(!is.na(samp$dead) & !samp$dead %in% 0:1) ||
    any(!is.na(samp$ltfu) & !samp$ltfu %in% 0:1)) stop("dead and ltfu must be coded 0/1/NA.")
if (any(samp$age_adm <= 0, na.rm = TRUE)) stop("age_adm must be >0 before log transformation.")
if (any(samp$study_time < 0, na.rm = TRUE)) stop("Negative follow-up time found.")
metadata_all <- samp |> mutate(
  log_age = log(age_adm),
  dead_30_num = if_else(study_time < 31 & dead == 1, 1L, 0L),
  dead_180_num = if_else(study_time < 181 & dead == 1, 1L, 0L),
  eligible_30 = !(ltfu == 1 & dead != 1 & study_time < 31),
  eligible_180 = !(ltfu == 1 & dead != 1 & study_time < 181),

  weights_180 = stage1(180, group_adm, dead_180_num),
  weights_30 = stage1(30, group_adm, dead_30_num),
  HIV = make_hiv_three_level(hiv_stat, hivexposed),
  site = factor(site), sex_num = if_else(sex == "Male", 1L, 0L),
  abx7d = med_last7days_antibiotic_adm)
metadata_all <- metadata_all[metadata_all$lane_id %in% species_df$lane_id, , drop = FALSE]
species_df <- species_df[match(metadata_all$lane_id, species_df$lane_id), , drop = FALSE]
stopifnot(identical(metadata_all$lane_id, species_df$lane_id))
x_df <- species_df[, setdiff(names(species_df), "lane_id"), drop = FALSE]
if (!all(vapply(x_df, is.numeric, logical(1)))) stop("All microbial CLR columns must be numeric.")
X_micro_all <- as.matrix(x_df)
if (any(!is.finite(X_micro_all))) stop("Non-finite input CLR values. Resolve upstream; no global zero fill.")
feature_dictionary <- tibble(Feature_original = colnames(X_micro_all),
                             Feature_model = make.names(colnames(X_micro_all), unique = TRUE))
colnames(X_micro_all) <- feature_dictionary$Feature_model

stopifnot(nrow(metadata_all) == 1585L, ncol(X_micro_all) >= N_FEATURES)
scores <- list()
for (h in c(30L, 180L)) {
  dat <- get_endpoint_data(h)
  expected <- if (h == 30) c(1565, 164) else c(1546, 264)
  stopifnot(length(dat$y) == expected[1], sum(dat$y) == expected[2])
  for (validation in c("internal", "LOSO")) {
    scores[[paste(h, validation)]] <- run_validation(dat, specs, N_FEATURES, validation)
  }
}
write_csv(bind_rows(scores), file.path(RESULT_DIR, "prediction_metrics.csv"))

# Figure 2C uses held-out risk scores joined to the same saved projection as Figure 1.
FO <- RESULT_DIR
RUN <- RESULT_DIR
tx <- readRDS(file.path(work, "figure_1", "coordinates.rds"))
rk <- read_csv(file.path(RUN, "180d_benchmark_internal_predictions.csv"), show_col_types = FALSE) %>% select(lane_id, dead_180_num = y, risk = Microbiome_ENet)
d <- tx %>% select(lane_id, taxumap1, taxumap2) %>% inner_join(rk, by = "lane_id")
stopifnot(nrow(d) == nrow(tx), !anyNA(d$risk))
thr <- as.numeric(pROC::coords(pROC::roc(d$dead_180_num, d$risk, direction = "<", quiet = TRUE), x = "best", best.method = "youden", transpose = FALSE)[1, "threshold"])
write_tsv(d %>% select(taxumap1, taxumap2, risk), file.path(FO, "risk.tsv"))
writeLines(sprintf("%.10f", thr), file.path(FO, "youden.txt"))
