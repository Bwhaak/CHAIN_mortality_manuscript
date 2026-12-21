# Figures 4A-D. Joint structure is estimated separately from the mortality models.
source("R/paths.R")
source("R/paired.R")
suppressPackageStartupMessages({ library(mixOmics); library(parallel) })
OUT <- output_dir("figure_4")
NCORE <- as.integer(Sys.getenv("NCORE", "1"))
stopifnot(NCORE >= 1L)
d <- prep

# fit949.R. Residualise the paired blocks once, then evaluate the fixed sPLS
# components by projection of held-out folds. Mortality is not a response in sPLS.
COV_DEPTH <- c("site", "PlateId", "log_age", "sex", "log_depth")
residualise <- function(M, covs) {
  df <- cv[, covs, drop = FALSE]
  for (v in names(df)) if (is.character(df[[v]])) df[[v]] <- factor(df[[v]])
  mm <- model.matrix(~ ., droplevels(df))
  r  <- resid(lm.fit(mm, M)) + matrix(colMeans(M), nrow(M), ncol(M), byrow = TRUE)
  dimnames(r) <- dimnames(M); r }
make_folds <- function(k = 5, seed = 1) {
  set.seed(seed)
  s <- interaction(cv$event_30, cv$site, cv$lacto_comp, drop = TRUE)
  f <- integer(nrow(cv))
  for (lv in levels(s)) { i <- which(s == lv); f[i] <- sample(rep_len(seq_len(k), length(i))) }
  f }
project <- function(m, Xte, Yte) {
  K  <- m$ncomp
  Xs <- scale(m$X, FALSE, FALSE); Ys <- scale(m$Y, FALSE, FALSE)
  Xt <- scale(Xte, attr(m$X, "scaled:center"), attr(m$X, "scaled:scale"))
  Yt <- scale(Yte, attr(m$Y, "scaled:center"), attr(m$Y, "scaled:scale"))
  Xd <- Xs; Yd <- Ys; XdT <- Xt; YdT <- Yt
  T <- U <- matrix(NA_real_, nrow(Xte), K)
  for (k in seq_len(K)) {
    a <- m$loadings$X[, k]; b <- m$loadings$Y[, k]
    ttr <- drop(Xd %*% a); tte <- drop(XdT %*% a); ute <- drop(YdT %*% b)
    T[, k] <- tte; U[, k] <- ute
    cc <- drop(crossprod(Xd, ttr) / sum(ttr^2)); dd <- drop(crossprod(Yd, ttr) / sum(ttr^2))
    Xd <- Xd - tcrossprod(ttr, cc); Yd <- Yd - tcrossprod(ttr, dd)
    XdT <- XdT - tcrossprod(tte, cc); YdT <- YdT - tcrossprod(tte, dd) }
  list(T = T, U = U) }
kvec <- function(k, n) if (length(k) >= n) k[seq_len(n)] else c(k, rep(k[length(k)], n - length(k)))
cv_xblock <- function(X, Y, kx, ky, folds, ncomp = 1) {
  r <- sapply(seq_len(max(folds)), function(f) {
    tr <- folds != f
    m <- tryCatch(spls(X[tr, ], Y[tr, ], ncomp = ncomp, keepX = kvec(kx, ncomp), keepY = kvec(ky, ncomp),
                       mode = "regression"), error = function(e) NULL)
    if (is.null(m)) return(rep(NA_real_, ncomp))
    pr <- project(m, X[!tr, , drop = FALSE], Y[!tr, , drop = FALSE])
    suppressWarnings(sapply(seq_len(ncomp), function(k) cor(pr$T[, k], pr$U[, k]))) })
  if (ncomp == 1) mean(unlist(r), na.rm = TRUE) else rowMeans(matrix(r, ncomp), na.rm = TRUE) }

X <- residualise(d$Xb, COV_DEPTH); Y <- residualise(d$Y, COV_DEPTH); KX <- 50; KY <- 100
set.seed(20261020)
m <- spls(X, Y, ncomp = 5, keepX = kvec(KX, 5), keepY = kvec(KY, 5), mode = "regression")
ho <- simplify2array(mclapply(seq_len(20), function(r) cv_xblock(X, Y, KX, KY, make_folds(5, 7000 + r), ncomp = 5),
                              mc.cores = NCORE, mc.set.seed = TRUE))
fit <- list(fit = m, heldout = rowMeans(ho, na.rm = TRUE), heldout_sd = apply(ho, 1, sd, na.rm = TRUE),
            keepX = KX, keepY = KY, varX = 100 * as.numeric(m$prop_expl_var$X), varY = 100 * as.numeric(m$prop_expl_var$Y))

stopifnot(all(is.finite(ho)), length(fit$heldout) == 5L)
save_csv <- function(x, name) write.csv(x, file.path(OUT, name), row.names = FALSE)
save_csv(data.frame(component = seq_len(5), mean_r = fit$heldout, sd_r = fit$heldout_sd),
         "heldout.csv")
k <- which.max(fit$heldout)
if (k != 2L) stop("Selected component differs from Figure 4. Check the inputs and mixOmics version.")
# A simultaneous sign flip leaves the cross-block fit unchanged.
sgn <- sign(cor(m$variates$Y[, k], cv$event_30))
stopifnot(abs(sgn) == 1, identical(rownames(m$X), record), identical(rownames(m$Y), record))
mic <- sgn * m$variates$X[, k]
prot <- sgn * m$variates$Y[, k]
pearson_p <- function(r) 2 * pt(-abs(r) * sqrt((nrow(cv) - 2) / (1 - r^2)), nrow(cv) - 2)

# Taxon models use unscaled CLR and the same covariates as Figure 2E.
# Protein and group models use one SD of the original log2 data or group score.
fit_one <- function(v, dd, formula, w, expected_events) {
  dd$.v <- as.numeric(v)
  dd$.w <- w
  fit <- survival::coxph(formula, data = dd, weights = .w, robust = TRUE, ties = "efron")
  stopifnot(fit$n == 949L, fit$nevent == expected_events)
  b <- unname(coef(fit)[".v"])
  se <- sqrt(fit$var[1, 1])
  c(hr = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
    z = b / se, p = 2 * pnorm(-abs(b / se)))
}
screen <- function(features, r, dd, formula, standardise, horizon = 180) {
  res <- t(vapply(seq_len(ncol(features)), function(j) {
    v <- features[, j]
    if (standardise) v <- scale(v)
    fit_one(v, dd, formula, cv[[paste0("w2_", horizon)]], if (horizon == 180) 239L else 149L)
  }, numeric(5)))
  colnames(res) <- c("hr", "lo", "hi", "z", "p")
  p_r <- pearson_p(r)
  stopifnot(all(is.finite(res)), all(is.finite(p_r)))
  data.frame(r = r, p_r = p_r, q_r = p.adjust(p_r, "BH"), res, q = p.adjust(res[, "p"], "BH"))
}
taxa <- sub("^s__", "", colnames(m$X))
cols <- gsub("[ #-]", "_", paste0("s__", taxa))
stopifnot(setequal(cols, taxa_cols))
di <- df.core[match(record, df.core$record_id), ]
tax_f <- as.formula(paste("Surv(time_180, status_180) ~ .v +", paste(cov_minimal, collapse = " + ")))
protein_f <- as.formula(paste("Surv(time_180, event_180) ~ .v +", BASE))
a <- screen(as.matrix(di[,cols]), as.numeric(cor(m$X, prot)), di[,c("time_180", "status_180", cov_minimal)], tax_f, FALSE)
# The rings in 4A also require the 30-day mortality screen.
tax_30 <- as.formula(paste("Surv(time_30, status_30) ~ .v +", paste(cov_minimal, collapse = " + ")))
a30 <- screen(as.matrix(di[,cols]), a$r, di[,c("time_30", "status_30", cov_minimal)],
              tax_30, FALSE, horizon = 30)
save_csv(data.frame(taxon = taxa, a, q_mortality_30 = a30$q), "4A_species.csv")
stopifnot(identical(colnames(m$Y), colnames(prep$Y)))
b <- screen(prep$Y, as.numeric(cor(m$Y, mic)), cv, protein_f, TRUE)
save_csv(data.frame(seq_id = colnames(m$Y), b), "4B_analytes.csv")
raw <- do.call(cbind, group_scores(prep$Y))
adjusted <- do.call(cbind, group_scores(m$Y))
g <- screen(raw, as.numeric(cor(adjusted, mic)), cv, protein_f, TRUE)
save_csv(data.frame(group = groups$group, n = groups$n, g), "4C_groups.csv")

# Adjust over the entire matrix before selecting the displayed subset.
r <- cor(m$X, m$Y)
rownames(r) <- taxa
q <- matrix(p.adjust(as.vector(pearson_p(r)), "BH"), nrow(r), dimnames = dimnames(r))
shown <- unique(read.csv("source_data/4D_correlations.csv", stringsAsFactors = FALSE)$taxon)
stopifnot(all(shown %in% taxa))
partners <- lapply(shown[1:3], function(s) {
  eligible <- which(q[s, ] < 0.05 & r[s, ] > 0)
  stopifnot(length(eligible) >= 10)
  colnames(r)[head(eligible[order(r[s, eligible], decreasing = TRUE)], 10)]
})
pids <- unique(unlist(partners, use.names = FALSE))
grid <- expand.grid(taxon = shown, seq_id = pids, stringsAsFactors = FALSE)
idx <- cbind(match(grid$taxon, taxa), match(grid$seq_id, colnames(r)))
save_csv(data.frame(grid, r = r[idx], q = q[idx]), "4D_correlations.csv")
message("Joint species: ", paste(taxa[a$q < .05 & a$q_r < .05], collapse = ", "),
        " | joint analytes: ", sum(b$q < .05 & b$q_r < .05), " | panel D analytes: ", length(pids))
