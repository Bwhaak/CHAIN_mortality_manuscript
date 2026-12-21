# Figure 3A-G. Unweighted Kaplan-Meier analysis at the 0.1% carriage threshold.
source("R/paths.R")
suppressPackageStartupMessages({library(dplyr); library(tibble); library(readr); library(survival)})
OUT <- output_dir("figure_3")
study <- new.env()
load(study_file, envir = study)
r <- study$reads_b20
s <- study$samp
stopifnot(nrow(r) == 1585L, nrow(s) == nrow(r),
          !anyDuplicated(rownames(r)), !anyDuplicated(s$lane_id),
          setequal(rownames(r), s$lane_id))
s <- s[match(rownames(r), s$lane_id), ]
stopifnot(all(rownames(r) == s$lane_id))
species <- c("Ligilactobacillus salivarius", "Limosilactobacillus fermentum",
             "Ligilactobacillus ruminis", "Campylobacter jejuni",
             "Klebsiella pneumoniae", "Faecalibacterium longum", "Prevotella copri")
keys <- paste0("s__", sub("Campylobacter ", "Campylobacter_D ", species))
stopifnot(all(keys %in% names(r)), !anyDuplicated(names(r)))
tot <- rowSums(r)
valid <- tot > 0
stopifnot(all(complete.cases(s[c("study_time", "dead", "ltfu")])),
          all(s$study_time == floor(s$study_time)), all(s$dead %in% 0:1),
          all(s$ltfu %in% 0:1), !anyNA(valid))
stopifnot(sum(valid) == 1573L)
d <- s[valid, ]
data <- data.frame(time = as.numeric(d$study_time),
                   status_30 = as.integer(d$dead == 1 & d$study_time <= 30),
                   status_180 = as.integer(d$dead == 1 & d$study_time <= 180))
bug <- setNames(paste0("taxon_", seq_along(species)), species)
data[unname(bug)] <- as.data.frame(as.matrix(r[valid, keys]) / tot[valid])
km <- list(); rk <- list(); pv <- list()
for (s in names(bug)) {
  d2 <- data %>% mutate(group = if_else(.data[[bug[[s]]]] >= 0.001, "carrier", "non-carrier"))
  fit <- survfit(Surv(time, status_180) ~ group, data = d2)
  km[[s]] <- broom::tidy(fit) %>% transmute(species = s, group = sub("group=", "", strata), time, surv = estimate, n_risk = n.risk, n_event = n.event)
  sm <- summary(fit, times = seq(0, 180, 30), extend = TRUE)
  rk[[s]] <- tibble(species = s, group = sub("group=", "", sm$strata), time = sm$time, n_risk = sm$n.risk, surv = sm$surv)
  p30  <- with(survdiff(Surv(pmin(time, 30),  if_else(time <= 30,  status_30,  0L)) ~ group, data = d2), pchisq(chisq, 1, lower.tail = FALSE))
  p180 <- with(survdiff(Surv(pmin(time, 180), if_else(time <= 180, status_180, 0L)) ~ group, data = d2), pchisq(chisq, 1, lower.tail = FALSE))
  pv[[s]] <- tibble(species = s, n_carrier = sum(d2$group == "carrier"), n_noncarrier = sum(d2$group == "non-carrier"), p_logrank_30 = p30, p_logrank_180 = p180)
}
write_tsv(bind_rows(km), file.path(OUT, "fig3_km_curves.tsv")); write_tsv(bind_rows(rk), file.path(OUT, "fig3_numbers_at_risk.tsv")); write_tsv(bind_rows(pv), file.path(OUT, "fig3_logrank.tsv"))
