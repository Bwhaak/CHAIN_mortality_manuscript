# Optional audit against the full enrolment frame.
source("R/paths.R")
source("R/weights.R")
suppressPackageStartupMessages(library(data.table))
x <- fread(file.path(input,"chain_data.csv"), showProgress = FALSE, colClasses = "character")
h <- x[adm_parttype == "1"]; h[, dadm := as.Date(date_adm)]; h <- h[dadm <= as.Date("2019-01-31")]; h <- h[as.numeric(age_adm) >= 2]
h[, t := as.numeric(as.Date(sc_lastvitalstat_date) - dadm)]; h[, died := as.integer(died)]
e <- new.env(); suppressWarnings(load(study_file, envir = e)); s <- as.data.table(e$samp)
s[, record_id := as.character(record_id)]
m <- merge(s[, .(record_id, group_adm)], h[, .(record_id, categ_enrol)], by = "record_id")
cat("categ_enrol x group_adm (study children):\n"); print(table(m$categ_enrol, m$group_adm))
map <- m[, .N, by = .(categ_enrol, group_adm)][order(-N)][!duplicated(categ_enrol)]
h <- merge(h, map[, .(categ_enrol, g = group_adm)], by = "categ_enrol", all.x = TRUE)
cat(sprintf("frame: %d children, %d deaths (any), %d by 180 d, %d by 30 d; group missing %d; death date missing among deaths %d\n", nrow(h), sum(h$died),
    sum(h$died == 1 & h$t <= 180, na.rm = TRUE), sum(h$died == 1 & h$t <= 30, na.rm = TRUE), sum(is.na(h$g)), sum(h$died == 1 & is.na(h$t))))
h[, meta := record_id %in% s$record_id]
GW <- c(`3` = 1.00, `2` = 0.40, `1` = 0.39)
tab <- rbindlist(lapply(c(30, 180), function(H) {
  h[, st := as.integer(died == 1 & !is.na(t) & t <= H)]
  h[!is.na(g), .(N_frame = .N, n_meta = sum(meta)), by = .(group_adm = g, status = st)][, horizon := H]
}))
tab[, fraction := n_meta / N_frame][, w_alt := GW[as.character(group_adm)] / fraction]

stopifnot(nrow(h) == 3101L, nrow(s) == 1585L, nrow(tab) == 12L)
for (horizon_day in c(30, 180)) {
  cell <- tab[horizon == horizon_day]
  stopifnot(sum(cell$N_frame) == 3101, sum(cell$n_meta) == 1585,
    all(round(cell$w_alt, 4) == stage1(horizon_day, cell$group_adm, cell$status)))
}
fwrite(tab, file.path(work, "sampling_fractions.csv"))
