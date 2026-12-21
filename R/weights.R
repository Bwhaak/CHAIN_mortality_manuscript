# Inclusion weights from the final 3,101-child frame. The second-stage
# fraction uses the 1,573 valid species profiles in the cohort.
weight_table <- read.csv("source_data/weights.csv")
stage1 <- function(h, group, event) {
  a <- weight_table[weight_table$horizon == h, ]
  idx <- match(paste(group, event), paste(a$group_adm, a$event))
  stopifnot(nrow(a) == 6L, !anyNA(idx))
  a$weight_stage1[idx]
}

paired_weights <- function(cohort, cv, h) {
  event <- cohort[[paste0("status_", h)]]
  included <- cohort$record_id %in% cv$record_id
  stratum <- interaction(event, cohort$group_adm, drop = TRUE)
  p2 <- ave(as.numeric(included), stratum, FUN = mean)
  w <- stage1(h, cohort$group_adm, event)
  idx <- match(cv$record_id, cohort$record_id)
  stopifnot(!anyNA(idx), !anyDuplicated(idx), sum(included) == nrow(cv),
            all(p2 > 0), all(event[idx] == cv[[paste0("event_", h)]]))
  final <- w[idx] / p2[idx]
  ref <- weight_table[weight_table$horizon == h, ]
  j <- match(paste(cohort$group_adm[idx], event[idx]), paste(ref$group_adm, ref$event))
  stopifnot(all(tabulate(j, 6L) == ref$n_paired),
            max(abs(final - ref$weight_two_stage[j])) < 1e-6)
  final
}
