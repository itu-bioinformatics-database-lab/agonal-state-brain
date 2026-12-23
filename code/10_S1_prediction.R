#!/usr/bin/env Rscript
# 10_S1_prediction.R - S1: how much of the brain metabolome can gene expression predict?
#
# ONE model per metabolite and cohort: ridge regression of the metabolite (log2, processed) on all expressed genes
# (log2 CPM, TMM). Nested cross-validation: 5 outer folds; the penalty is chosen per metabolite by 5-fold inner CV from
# 13 values spanning six orders of magnitude. Accuracy: held-out R2 against the training-fold mean.
# Significance: whole-procedure permutation (rows of the metabolome permuted jointly, full nested CV repeated), null
# values pooled across metabolites; P = (1 + #null >= observed)/(1 + #null); Benjamini-Hochberg.
# Transfer: model trained on all individuals of one cohort (genes shared by both cohorts, standardized within cohort),
# applied unchanged to the other cohort for metabolites mapped between cohorts (05); Spearman, one-sided Fisher test, BH.
# No covariates: S1 measures the coupling itself; what carries it is asked in S2.
# Run from ~/pmbrain:  Rscript code/10_S1_prediction.R [n_permutations]   (default 25)
source("code/lib_r1.R")
args <- commandArgs(trailingOnly = TRUE); NPERM <- if (length(args)) as.integer(args[1]) else 25L
RNGkind("L'Ecuyer-CMRG"); set.seed(20261017)
OUT <- "results/run1/S1_prediction"; say <- reporter(OUT)
COHORTS <- list(ROSMAP = "ROSMAP__DLPFC", Mayo = "Mayo__TCX")
KOUT <- 5; KIN <- 5

ridge_path <- function(Xtr, Ytr, Xte, lam_rel) {
  mu <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
  Xtr <- sweep(sweep(Xtr, 2, mu), 2, sdv, "/"); Xte <- sweep(sweep(Xte, 2, mu), 2, sdv, "/")
  ym <- colMeans(Ytr); Yc <- sweep(Ytr, 2, ym)
  sv <- svd(Xtr); d2 <- sv$d^2; lam <- mean(d2) * lam_rel
  UtY <- crossprod(sv$u, Yc); XV <- Xte %*% sv$v
  lapply(lam, function(l) sweep(XV %*% (UtY * (sv$d / (d2 + l))), 2, ym, "+"))   # list over lambda: test x metabolites
}
LAM <- 10^seq(-3, 3, length.out = 13)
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

res <- list(); dat <- list(); arch <- list()
for (co in names(COHORTS)) {
  p <- paired(co, COHORTS[[co]], with_comp = FALSE)
  X <- p$G; Y <- p$M
  ann <- fread(sprintf("data/metab/%s_annotation.tsv", co))
  say("[%s] individuals with RNA-seq and metabolome: %d | genes: %d | metabolites: %d | models: %d (one per metabolite)", co, nrow(X), ncol(X), ncol(Y), ncol(Y))
  t0 <- Sys.time()
  r2 <- nested_r2(X, Y)
  NULLM <- do.call(rbind, mclapply(seq_len(NPERM), function(b) { set.seed(7000 + b); nested_r2(X, Y[sample(nrow(Y)), , drop = FALSE]) }, mc.cores = min(NCORES, NPERM)))
  null <- as.vector(NULLM)                                                   # permutations x metabolites
  p_pooled <- (1 + sapply(r2, function(x) sum(null >= x))) / (1 + length(null))
  p_own <- (1 + colSums(sweep(NULLM, 2, r2, ">="))) / (1 + NPERM)           # each metabolite against its own null
  pv <- if (NPERM >= 200) p_own else p_pooled; q <- p.adjust(pv, "BH")
  say("[%s] P values: %s (%d permutations of the whole nested cross-validation); agreement of own-null and pooled-null P: Spearman %.3f",
      co, if (NPERM >= 200) "each metabolite against its own permutation null" else "pooled permutation null", NPERM, cor(p_own, p_pooled, method = "spearman"))
  tab <- data.table(metabolite = colnames(Y), r2 = r2, p = pv, q = q, p_own_null = p_own, p_pooled_null = p_pooled)
  tab <- merge(tab, ann[, .(metabolite, name, super_pathway, sub_pathway)], by = "metabolite", sort = FALSE)
  fwrite(tab[order(-r2)], file.path(OUT, sprintf("S1_%s_per_metabolite.tsv", co)), sep = "\t")
  say("[%s] predictable at FDR<5%%: %d of %d (%.1f%%); held-out R2 median %.3f (IQR %.3f-%.3f); R2>0.1: %d; R2>0.25: %d; null pool %d values, null 99th pct %.3f; %.1f min",
      co, sum(q < .05), length(q), 100 * mean(q < .05), median(r2), quantile(r2, .25), quantile(r2, .75), sum(r2 > .1), sum(r2 > .25),
      length(null), quantile(null, .99), as.numeric(difftime(Sys.time(), t0, units = "mins")))
  sp <- tab[, .(n = .N, predictable = sum(q < .05), median_r2 = median(r2)), by = super_pathway][order(-predictable)]
  fwrite(sp, file.path(OUT, sprintf("S1_%s_by_super_pathway.tsv", co)), sep = "\t")
  res[[co]] <- tab; dat[[co]] <- list(X = X, Y = Y)
  arch[[co]] <- data.table(cohort = co, individuals = nrow(X), genes_as_features = ncol(X), metabolites = ncol(Y), models = ncol(Y),
                           outer_folds = KOUT, inner_folds = KIN, penalties = length(LAM), permutations = NPERM)
}
fwrite(rbindlist(arch), file.path(OUT, "S1_model_architecture.tsv"), sep = "\t")

# ---------------------------------------------------------------- transfer between cohorts
mp <- fread("data/metab/cross_cohort_map.tsv")
genes <- intersect(colnames(dat$ROSMAP$X), colnames(dat$Mayo$X))
transfer <- function(a, b, ma, mb) {
  Xa <- zcols(dat[[a]]$X[, genes]); Xb <- zcols(dat[[b]]$X[, genes])
  Ya <- dat[[a]]$Y[, ma, drop = FALSE]; Yb <- dat[[b]]$Y[, mb, drop = FALSE]
  li <- choose_lambda(Xa, Ya); P <- ridge_path(Xa, Ya, Xb, LAM)
  pred <- sapply(seq_along(ma), function(j) P[[li[j]]][, j])
  rho <- sapply(seq_along(ma), function(j) cor(pred[, j], Yb[, j], method = "spearman"))
  n <- nrow(Xb); pz <- pnorm(atanh(rho) * sqrt(n - 3), lower.tail = FALSE)
  # exact one-sided permutation P: measured values in the test cohort shuffled 10,000 times (prediction fixed)
  srp <- scale(apply(pred, 2, rank)); sry <- scale(apply(Yb, 2, rank))   # scaling is unchanged by shuffling rows
  NP <- 10000; ge <- numeric(length(ma)); set.seed(4242)
  for (b in seq_len(NP)) { o <- sample(n); ge <- ge + (colSums(srp * sry[o, , drop = FALSE]) / (n - 1) >= rho - 1e-12) }
  pperm <- (1 + ge) / (1 + NP)
  data.table(train = a, test = b, metabolite_train = ma, metabolite_test = mb, rho = rho, p = pz, q = p.adjust(pz, "BH"), p_perm = pperm, q_perm = p.adjust(pperm, "BH"))
}
mp <- mp[rosmap %in% colnames(dat$ROSMAP$Y) & mayo %in% colnames(dat$Mayo$Y)]
tr <- rbind(transfer("ROSMAP", "Mayo", mp$rosmap, mp$mayo), transfer("Mayo", "ROSMAP", mp$mayo, mp$rosmap))
tr[, predictable_in_training := fifelse(train == "ROSMAP", metabolite_train %in% res$ROSMAP[q < .05, metabolite], metabolite_train %in% res$Mayo[q < .05, metabolite])]
fwrite(tr, file.path(OUT, "S1_transfer.tsv"), sep = "\t")
for (d in c("ROSMAP", "Mayo")) { x <- tr[train == d & predictable_in_training == TRUE]
  say("TRANSFER %s -> %s (shared genes %d, mapped metabolites %d): of %d metabolites predictable in %s, %d replicate (q<0.05; %.0f%%); median rho %.2f",
      d, setdiff(c("ROSMAP", "Mayo"), d), length(genes), nrow(mp), nrow(x), d, sum(x$q < .05), 100 * mean(x$q < .05), median(x$rho))
  say("   same with the exact permutation P (10,000 shuffles): %d replicate (%.0f%%); agreement of Fisher-z and permutation P: Spearman %.3f",
      sum(x$q_perm < .05), 100 * mean(x$q_perm < .05), cor(tr[train == d]$p, tr[train == d]$p_perm, method = "spearman")) }
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
