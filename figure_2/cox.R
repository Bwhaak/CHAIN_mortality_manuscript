# Figure 2D-F. Weighted 180-day Cox models, one per core species.
source("R/paths.R")
source("R/species.R")
out <- output_dir("figure_2")
cox_wrapper2 <- function(data,
                         predictors,
                         covariates = character(0),
                         status,
                         time_to_event,
                         weights = NULL,
                         alpha_level = 0.05,
                         normalize = FALSE,
                         test_ph_assumption = FALSE) {
  require(survival); require(broom); require(dplyr); require(purrr); require(rlang)

  w_vec <- if (!is.null(weights)) dplyr::pull(data, !!rlang::sym(weights)) else NULL

  results <- map_dfr(predictors, function(pred) {
    rhs <- paste(c(pred, covariates), collapse = " + ")
    fml <- as.formula(paste0("Surv(", time_to_event, ", ", status, ") ~ ", rhs))

    fit <- try(
      coxph(
        fml,
        data    = data,
        ties    = "efron",
        weights = w_vec,
        robust  = !is.null(w_vec) # Sandwich standard errors
      ),
      silent = TRUE
    )
    if (inherits(fit, "try-error")) stop("Cox fit failed for ",pred,": ",as.character(fit))

    tidy_fit <- broom::tidy(fit, exponentiate = FALSE)
    # fit$var is the sandwich covariance when robust=TRUE; use it for both
    # CIs and Wald tests. broom may expose model-based std.error separately.
    use_se <- sqrt(diag(fit$var)); names(use_se) <- names(coef(fit))
    tidy_fit$std.error <- unname(use_se[tidy_fit$term])
    tidy_fit$statistic <- tidy_fit$estimate / tidy_fit$std.error
    tidy_fit$p.value <- 2*pnorm(abs(tidy_fit$statistic),lower.tail=FALSE)
    row_pred <- tidy_fit %>% filter(.data$term == pred)
    if (nrow(row_pred) == 0) return(NULL)

    out <- row_pred %>%
      transmute(
        predictor = pred,
        estimate  = estimate,
        std.error = std.error,
        z         = if ("statistic" %in% names(row_pred)) statistic else estimate / std.error,
        p.value   = p.value,
        HR        = exp(estimate),
        lower95   = exp(estimate - 1.96 * std.error),
        upper95   = exp(estimate + 1.96 * std.error),
        n = fit$n, events = fit$nevent
      )

    if (test_ph_assumption) {
      ph <- try(cox.zph(fit), silent = TRUE)
      if (!inherits(ph, "try-error")) {
        rn <- rownames(ph$table)
        idx <- which(rn == pred)
        ph_p <- if (length(idx) == 1) as.numeric(ph$table[idx, "p"]) else as.numeric(ph$table["GLOBAL", "p"])
        out <- mutate(out, ph_pvalue = ph_p)
      }
    }
    out
  })

  if (!is.null(results) && nrow(results) > 0) {
    results <- results %>% mutate(P_adjusted = p.adjust(p.value, method = "BH"))
  } else {
    results <- tibble()
  }

  list(results = results)
}

sets <- list(uncorrected = character(), minimal = cov_minimal, extended = cov_extended)
for (key in names(sets)) {
  res <- cox_wrapper2(df.core, taxa_cols, covariates = sets[[key]], status = "status_180",
                      time_to_event = "time_180", weights = "weights_180")$results
  stopifnot(nrow(res) == 105L, all(res$n == 1573), all(res$events == 262))
  write.csv(res, file.path(out, paste0("cox_", key, "_180d.csv")), row.names = FALSE)
  message(key, " adjusted q < 0.05 count: ", sum(res$P_adjusted < 0.05))
}
