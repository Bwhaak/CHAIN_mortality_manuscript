# Frozen paired matrices for Figures 4 and 5. No participant records are distributed.
source("R/species.R")
prep <- readRDS(file.path(input, "prepared.rds"))
cv <- as.data.frame(prep$cov)
record <- as.character(cv$record_id)
stopifnot(length(record) == 949L, !anyNA(record), !anyDuplicated(record),
          sum(cv$event_30) == 149, sum(cv$event_180) == 239,
          identical(rownames(prep$Y), record), identical(rownames(prep$Xb), record),
          ncol(prep$Xb) == 105L, ncol(prep$Y) == 6595L,
          !anyDuplicated(colnames(prep$Xb)), !anyDuplicated(colnames(prep$Y)))
cv$w2_30 <- paired_weights(df.core, cv, 30)
cv$w2_180 <- paired_weights(df.core, cv, 180)
BASE <- "muac + kwash + log_age + sex + site + breastfeeding + HIV + abx7d"

# Table S7D specifies the representative analyte used for each protein.
members <- read.csv("source_data/4C_members.csv", stringsAsFactors = FALSE)
groups <- read.csv("source_data/4C_groups.csv", stringsAsFactors = FALSE)
ids <- lapply(setNames(groups$group, groups$group), function(g) members$seq_id[members$group == g])
stopifnot(all(lengths(ids) == groups$n), all(members$seq_id %in% colnames(prep$Y)),
          !anyDuplicated(members$seq_id), sum(lengths(ids)[1:6]) == 50)
group_scores <- function(x) {
  lapply(ids, function(id) rowMeans(scale(x[, id, drop = FALSE])))
}
