# Figure 5A-B. Two response states and six prespecified plotted species.
source("R/paths.R")
source("R/paired.R")
OUT <- output_dir("figure_5")
idx <- match(record, df.core$record_id)
for (v in setdiff(cov_extended, cov_minimal)) cv[[v]] <- df.core[[v]][idx]
ADJ <- c(baseline = BASE,
         extended = paste(BASE, "+ circulat + malaria + impaired_consciousness + dehydration_adm"))
scores <- group_scores(prep$Y)
composite <- function(j) rowMeans(sapply(scores[j], function(x) as.numeric(scale(x))))
high <- "High-risk host response"
low <- "Protective host response"
adverse <- composite(1:3)
protective <- composite(4:6)
states <- setNames(list(adverse > median(adverse), protective < median(protective)), c(high, low))

SP <- c("L. salivarius" = "Ligilactobacillus salivarius",
        "L. fermentum" = "Limosilactobacillus fermentum",
        "C. jejuni" = "Campylobacter_D jejuni",
        "K. pneumoniae" = "Klebsiella pneumoniae",
        "P. copri" = "Prevotella copri",
        "F. longum" = "Faecalibacterium longum")
GRP <- c(rep("mortality-associated", 3), "Enterobacteriaceae", rep("survival-associated", 2))
rel <- t(prep$otu_rel)
keys <- paste0("s__", SP)
stopifnot(identical(rownames(rel), record), all(keys %in% colnames(rel)))
carriers <- rel[, keys, drop = FALSE] >= .001
stopifnot(!anyNA(carriers), all(colSums(carriers) == c(116,160,106,471,204,347)))

# Fit the comparison within each state directly, using horizon-specific weights.
estimate <- function(data, h, adj) {
  f <- as.formula(sprintf("Surv(time_%d, event_%d) ~ carried + %s", h, h, adj))
  data$.w <- data[[paste0("w2_", h)]]
  co <- coxph(f, data = data, weights = .w, ties = "efron", robust = TRUE, na.action = na.fail)
  b <- unname(coef(co)["carried"])
  se <- sqrt(co$var[1, 1])
  c(exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), 2 * pnorm(-abs(b / se)))
}
results <- curves <- risk <- list()
for (i in seq_along(SP)) {
  dd <- cv
  dd$carried <- as.integer(carriers[, i])
  sp <- names(SP)[i]
  for (h in c(30, 180)) {
    for (adj in names(ADJ)) {
      if (h == 30 && adj != "baseline") next
      marginal <- estimate(dd, h, ADJ[[adj]])
      for (pn in names(states)) {
        if (h == 30 && pn != high) next
        in_state <- states[[pn]]
        within_state <- estimate(dd[in_state, ], h, ADJ[[adj]])
        both <- in_state & dd$carried == 1
        results[[length(results) + 1L]] <- data.frame(
          weighting = "twostage", adjustment = adj, threshold = .001, programme = pn,
          horizon = h, species = sp, group = GRP[i], n_carrier = sum(dd$carried),
          n_both = sum(both), ev_both = sum(dd[[paste0("event_", h)]][both]),
          HR_marginal = marginal[1], mlo = marginal[2], mhi = marginal[3], p_marginal = marginal[4],
          HR_within = within_state[1], wlo = within_state[2], whi = within_state[3], p_within = within_state[4])
      }
    }
  }

  # Panel B is descriptive. Keep event-time outputs private.
  labels <- c("neither","carriage only","host state only","both")
  dd$state <- factor(labels[1 + dd$carried + 2 * states[[high]]], levels = labels)
  sf <- survfit(Surv(time_180, event_180) ~ state, data = dd)
  km <- summary(sf)
  curves[[i]] <- data.frame(programme = high, horizon = 180, species = sp,
      state = sub("^state=", "", as.character(km$strata)), time = km$time, surv = km$surv)
  rt <- summary(sf, times = seq(0, 180, by = 30), extend = TRUE)
  risk[[i]] <- data.frame(programme = high, horizon = 180, species = sp,
      state = sub("^state=", "", as.character(rt$strata)), time = rt$time, n_risk = rt$n.risk,
      cum_events = ave(rt$n.event, as.character(rt$strata), FUN = cumsum), surv = rt$surv)
}
save_tsv <- function(x, name) write.table(do.call(rbind, x), file.path(OUT, name),
                                         sep = "\t", quote = FALSE, row.names = FALSE)
save_tsv(results, "species_panel.tsv")
save_tsv(curves, "km_curves.tsv")
save_tsv(risk, "km_numbers_at_risk.tsv")
