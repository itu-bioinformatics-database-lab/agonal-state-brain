#!/usr/bin/env Rscript
# 13_S1_sensitivity.R - is S1 robust to outlying samples and outlying metabolite values? (freeze run)
#
# S1 (one ridge model per metabolite, nested CV, all genes, no covariates) is recomputed under four variants and every
# metabolite's held-out R2 is compared with the primary analysis:
#   primary            as in 10_S1_prediction.R
#   TMM central 95%    samples with a TMM normalization factor outside its 2.5th-97.5th percentiles removed
#   TMM 0.5-2          samples with a TMM factor below 0.5 or above 2 removed
#   rank-inverse-normal  each metabolite replaced by its rank-based inverse normal transform (Blom)
#   winsorized 4 SD    each standardized metabolite clipped at +-4 SD
# The same fold split is used in every variant that keeps all samples. Reported: individuals, median R2, metabolites with
# R2 > 0.1 and > 0.25, and the Spearman correlation of per-metabolite R2 with the primary analysis.
# Run from ~/pmbrain:  Rscript code/13_S1_sensitivity.R
source("code/lib_r1.R")
RNGkind("L'Ecuyer-CMRG")
OUT <- "results/run1/S1_sensitivity"; say <- reporter(OUT)
KOUT <- 5; KIN <- 5; LAM <- 10^seq(-3, 3, length.out = 13)
ridge_path <- function(Xtr, Ytr, Xte, lam_rel) {
  mu <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
  Xtr <- sweep(sweep(Xtr, 2, mu), 2, sdv, "/"); Xte <- sweep(sweep(Xte, 2, mu), 2, sdv, "/")
  ym <- colMeans(Ytr); Yc <- sweep(Ytr, 2, ym)
  sv <- svd(Xtr); d2 <- sv$d^2; lam <- mean(d2) * lam_rel
  UtY <- crossprod(sv$u, Yc); XV <- Xte %*% sv$v
  lapply(lam, function(l) sweep(XV %*% (UtY * (sv$d / (d2 + l))), 2, ym, "+"))
}
folds <- function(n, k) sample(rep_len(seq_len(k), n))
choose_lambda <- function(X, Y) {
  f <- folds(nrow(X), KIN); mse <- matrix(0, length(LAM), ncol(Y))
  for (i in seq_len(KIN)) { P <- ridge_path(X[f != i, , drop = FALSE], Y[f != i, , drop = FALSE], X[f == i, , drop = FALSE], LAM)
    for (l in seq_along(LAM)) mse[l, ] <- mse[l, ] + colSums((Y[f == i, , drop = FALSE] - P[[l]])^2) }
  apply(mse, 2, which.min)
}
nested_r2 <- function(X, Y) {
  f <- folds(nrow(X), KOUT); sse <- sst <- numeric(ncol(Y))
  for (k in seq_len(KOUT)) {
    tr <- f != k; li <- choose_lambda(X[tr, , drop = FALSE], Y[tr, , drop = FALSE])
    P <- ridge_path(X[tr, , drop = FALSE], Y[tr, , drop = FALSE], X[!tr, , drop = FALSE], LAM)
    pred <- sapply(seq_len(ncol(Y)), function(j) P[[li[j]]][, j])
    sse <- sse + colSums((Y[!tr, , drop = FALSE] - pred)^2)
    sst <- sst + colSums(sweep(Y[!tr, , drop = FALSE], 2, colMeans(Y[tr, , drop = FALSE]))^2)
  }
  1 - sse / sst
}
rin <- function(y) qnorm((rank(y, ties.method = "average") - 3 / 8) / (length(y) + 1 / 4))
wins <- function(y) { z <- (y - mean(y)) / sd(y); pmin(pmax(z, -4), 4) }
COHORTS <- c(ROSMAP = "ROSMAP__DLPFC", Mayo = "Mayo__TCX")
R <- list(); S <- list()
for (co in names(COHORTS)) {
  p <- paired(co, COHORTS[[co]], with_comp = FALSE); X <- p$G[, apply(p$G, 2, var) > 0]; Y <- p$M
  nf <- p$s$norm.factors; if (is.null(nf)) stop("norm.factors not found in the sample table of ", COHORTS[[co]])
  q <- quantile(nf, c(.025, .975))
  variants <- list(
    primary = list(keep = rep(TRUE, nrow(X)), Y = Y),
    `TMM central 95%` = list(keep = nf >= q[1] & nf <= q[2], Y = Y),
    `TMM 0.5-2` = list(keep = nf >= .5 & nf <= 2, Y = Y),
    `rank-inverse-normal` = list(keep = rep(TRUE, nrow(X)), Y = apply(Y, 2, rin)),
    `winsorized 4 SD` = list(keep = rep(TRUE, nrow(X)), Y = apply(Y, 2, wins)))
  say("[%s] %d individuals; TMM factor range %.3f-%.3f (2.5th-97.5th pct %.3f-%.3f); outside 0.5-2: %d; metabolite values beyond 4 SD: %d of %d",
      co, nrow(X), min(nf), max(nf), q[1], q[2], sum(nf < .5 | nf > 2), sum(abs(scale(Y)) > 4), length(Y))
  r2 <- mclapply(names(variants), function(v) { set.seed(20261105); k <- variants[[v]]$keep
    nested_r2(X[k, , drop = FALSE], variants[[v]]$Y[k, , drop = FALSE]) }, mc.cores = min(NCORES, length(variants)))
  names(r2) <- names(variants)
  for (v in names(variants)) {
    R[[length(R) + 1]] <- data.table(cohort = co, variant = v, individuals = sum(variants[[v]]$keep), median_R2 = median(r2[[v]]),
                                     R2_above_0.1 = sum(r2[[v]] > .1), R2_above_0.25 = sum(r2[[v]] > .25),
                                     rho_with_primary = cor(r2[[v]], r2$primary, method = "spearman"),
                                     rho_with_primary_predicted = { k <- r2$primary > .05; if (sum(k) >= 10) cor(r2[[v]][k], r2$primary[k], method = "spearman") else NA_real_ },
                                     median_abs_change = median(abs(r2[[v]] - r2$primary)))
    S[[length(S) + 1]] <- data.table(cohort = co, variant = v, metabolite = colnames(Y), r2 = r2[[v]])
  }
}
R <- rbindlist(R); fwrite(R, file.path(OUT, "S1_sensitivity_summary.tsv"), sep = "\t"); fwrite(rbindlist(S), file.path(OUT, "S1_sensitivity_per_metabolite.tsv"), sep = "\t")
say("S1 SENSITIVITY (held-out R2 per metabolite under each variant, compared with the primary analysis):")
for (i in seq_len(nrow(R))) say("   %-6s %-20s n=%4d | median R2 %.3f | R2>0.1: %3d | R2>0.25: %3d | Spearman with primary: all %.3f, predicted (primary R2>0.05) %.3f | median |change| %.4f",
  R$cohort[i], R$variant[i], R$individuals[i], R$median_R2[i], R$R2_above_0.1[i], R$R2_above_0.25[i], R$rho_with_primary[i], R$rho_with_primary_predicted[i], R$median_abs_change[i])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
