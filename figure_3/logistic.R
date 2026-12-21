# Figure 3H. Final unweighted logistic models, one per species.
source("R/paths.R")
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
event <- with(s, dead == 1 & study_time <= 180)
# Same endpoint rule as for the CHAIN day-180 prediction models.
unknown <- with(s, ltfu == 1 & dead != 1 & study_time < 181)
outcome <- as.integer(event)
outcome[unknown] <- NA_integer_
known <- !is.na(outcome)   # classifiable under the existing follow-up code
stopifnot(sum(valid) == 1573, sum(event) == 264, sum(s$dead) == 266,
          sum(valid & event) == 262, sum(unknown) == 39, sum(unknown & valid) == 39,
          sum(valid & known) == 1534, sum(valid & known & !event) == 1272,
          all(outcome[s$dead == 1 & s$study_time > 180] == 0))
# Relative abundance uses all 2,202 species after the breadth filter.
a <- as.matrix(r[valid, keys]) / tot[valid]
stopifnot(all(colSums(a >= 0.001) == c(174,240,322,160,758,600,349)))
stopifnot(all(s$hiv_stat %in% c("pos", "neg")), !anyNA(s$hivexposed))
hiv3 <- ifelse(s$hiv_stat == "pos", "infected",
               ifelse(s$hivexposed, "exposed_uninfected", "unexposed"))
z <- data.frame(outcome = outcome,
                age = s$age_adm, sex = factor(s$sex), site = factor(s$site),
                hiv = factor(hiv3, levels = c("unexposed","exposed_uninfected","infected")),
                breastfeeding = s$breast_feeding_adm,
                muac = s$muac, kwash = s$kwash_adm, antibiotics = s$med_last7days_antibiotic_adm)
z <- z[valid, ]
stopifnot(all(complete.cases(z[,setdiff(names(z),"outcome")])),
          all(as.vector(table(z$hiv)) == c(1349,122,102)), all(z$age > 0))
take <- !is.na(z$outcome)
lg <- log10(a + 1e-6)
grid <- seq(min(lg[take, ]), max(lg[take, ]), length.out = 501)
most_frequent <- function(x) unique(x)[which.max(tabulate(match(x, unique(x))))]

revised <- outcome ~ abundance + log(age) + sex + site + hiv +
           breastfeeding + muac + kwash + antibiotics
rows <- list()
curves <- data.frame(log10_abundance = grid)
for (i in seq_along(species)) {
  z$abundance <- lg[,i]

  use <- take
  dat <- z[use,]
  m <- glm(revised, data = dat, family = binomial(link = "logit"),
           na.action = na.fail, control = glm.control(epsilon = 1e-12))
  stopifnot(m$converged, nobs(m) == sum(use), m$rank == length(coef(m)),
            sum(m$y) == 262)
  est <- coef(summary(m))["abundance",]
  # Reference profile for curves. For categorical variables, use the most
  # frequent observed category in the analysis set. Use medians for age and MUAC.
  ref <- dat[1, , drop = FALSE]
  for (nm in c("sex","site","hiv","breastfeeding","kwash","antibiotics"))
    ref[[nm]] <- most_frequent(dat[[nm]])
  ref$age <- median(dat$age)
  ref$muac <- median(dat$muac)
  nd <- ref[rep(1,length(grid)), , drop = FALSE]
  nd$abundance <- grid
  risk <- as.numeric(predict(m, newdata = nd, type = "response"))
  curves[[species[i]]] <- risk
  rows[[length(rows)+1L]] <- data.frame(
    species = species[i], analysis = "v19", n = nobs(m), deaths = sum(m$y),
    beta = unname(est[1]), se = unname(est[2]), p = unname(est[4]),
    OR_per_log10 = unname(exp(est[1])), lower_95 = unname(exp(est[1]-qnorm(.975)*est[2])),
    upper_95 = unname(exp(est[1]+qnorm(.975)*est[2])),
    risk_at_min = risk[1], risk_at_max = tail(risk, 1))
}
models <- do.call(rbind, rows)
stopifnot(nrow(models) == 7, nrow(curves) == 501)
write.csv(models, file.path(OUT, "3H_models.csv"), row.names = FALSE)
write.csv(curves, file.path(OUT, "3H_curves.csv"), row.names = FALSE)
