#!/usr/bin/env Rscript
# 43_strengthen.R - analyses requested to strengthen the paper (run 5)
#
# A. How much of the transcriptome-metabolome coupling (S1) does the terminal state carry? S1 is re-run (same model, same
#    folds, no permutations) after removing, within each training fold, the RNA-derived terminal-state proxy (GTEx slow-death
#    signature score residualized on technical covariates) from genes and metabolites. Also reported: the held-out R2 of
#    the proxy alone for each metabolite.
# B. Is S1 driven by batch or other technical factors? S1 re-run after removing sequencing batch, RNA integrity, mapping
#    rate, post-mortem interval, age, age censoring and sex within each fold; and after removing those plus the proxy.
# C. A disease-independent measure of the metabolic state for the single-nucleus analysis: the GTEx-anchored metabolic
#    score (weights from the proxy only, never from disease labels), cross-fitted in 5 folds within ROSMAP. Written to
#    results/run5/anchored_state_ROSMAP.tsv; 21_cellular_origin.R then adds it as a third exposure.
# D. Sensitivity to composition adjustment: the GTEx slow-death signature re-learned WITHOUT composition covariates, then
#    (i) agreement with the primary signature, (ii) agreement with the S2A C1 gene weights, (iii) metabolite classes in the
#    AMP-AD metabolomes. The primary signature is re-derived in the same code as a check.
# PRE-SPECIFIED READING (written before running):
#   A: a clear but partial drop in R2 after removing the proxy -> the terminal state is one important carrier of the
#      coupling, not the only one; the size of the drop (overall and by class, especially acylcarnitines) is reported as such
#   B: R2 essentially unchanged after technical covariates -> S1 is not a batch artefact
#   C: positive within-cell associations with the anchored score -> the within-cell response does not depend on the
#      disease component of the S2A axis
#   D: acylcarnitines remain top classes and gene-level agreement holds without composition covariates -> the convergence
#      does not depend on how cell composition is handled
# Run from ~/pmbrain:  Rscript code/43_strengthen.R
source("code/lib_r1.R")
RNGkind("L'Ecuyer-CMRG")
OUT <- "results/run5/strengthen"; dir.create("results/run5", showWarnings = FALSE); say <- reporter(OUT)
de <- fread("results/run1/S2B_gtex/S2B_signature_full_DE.tsv"); tsig <- setNames(de$t, de$ensembl)
std <- function(x) as.vector(scale(x))
sig_score <- function(Z, tv) { g <- intersect(colnames(Z), names(tv)); as.vector(Z[, g] %*% tv[g]) / sum(abs(tv[g])) }
KOUT <- 5; KIN <- 5; LAM <- 10^seq(-3, 3, length.out = 13)
ridge_path <- function(Xtr, Ytr, Xte, lam_rel) {
  mu <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
  Xtr <- sweep(sweep(Xtr, 2, mu), 2, sdv, "/"); Xte <- sweep(sweep(Xte, 2, mu), 2, sdv, "/")
  ym <- colMeans(Ytr); Yc <- sweep(Ytr, 2, ym); sv <- svd(Xtr); d2 <- sv$d^2; lam <- mean(d2) * lam_rel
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
resid_fold <- function(M, Z, tr) { if (is.null(Z)) return(M)                  # covariate effects fitted on training rows only
  B <- qr.coef(qr(Z[tr, , drop = FALSE]), M[tr, , drop = FALSE]); B[is.na(B)] <- 0; M - Z %*% B }
nested_r2_cov <- function(X, Y, Z = NULL, seed = 20261106) {
  set.seed(seed); f <- folds(nrow(X), KOUT); sse <- sst <- numeric(ncol(Y))
  for (k in seq_len(KOUT)) {
    tr <- f != k; Xr <- resid_fold(X, Z, tr); Yr <- resid_fold(Y, Z, tr)
    li <- choose_lambda(Xr[tr, , drop = FALSE], Yr[tr, , drop = FALSE])
    P <- ridge_path(Xr[tr, , drop = FALSE], Yr[tr, , drop = FALSE], Xr[!tr, , drop = FALSE], LAM)
    pred <- sapply(seq_len(ncol(Y)), function(j) P[[li[j]]][, j])
    sse <- sse + colSums((Yr[!tr, , drop = FALSE] - pred)^2); sst <- sst + colSums(sweep(Yr[!tr, , drop = FALSE], 2, colMeans(Yr[tr, , drop = FALSE]))^2)
  }
  1 - sse / sst
}
proxy_r2 <- function(p, Y, seed = 20261106) {                                  # held-out R2 of the proxy alone (OLS)
  set.seed(seed); f <- folds(length(p), KOUT); sse <- sst <- numeric(ncol(Y))
  for (k in seq_len(KOUT)) { tr <- f != k; Z <- cbind(1, p)
    B <- qr.coef(qr(Z[tr, ]), Y[tr, , drop = FALSE]); pred <- Z[!tr, ] %*% B
    sse <- sse + colSums((Y[!tr, , drop = FALSE] - pred)^2); sst <- sst + colSums(sweep(Y[!tr, , drop = FALSE], 2, colMeans(Y[tr, , drop = FALSE]))^2) }
  1 - sse / sst
}
disease_label <- function(s, co) {
  if (co == "ROSMAP") return(add_dx(copy(s), "ROSMAP")$dx)
  d <- tolower(as.character(s$diagnosis)); fcase(grepl("^ad$|alzheimer", d), "AD", grepl("control|^ct$|^ctrl$", d), "CT", default = "other")
}
COH <- c(ROSMAP = "ROSMAP__DLPFC", Mayo = "Mayo__TCX"); DAT <- list()
for (co in names(COH)) {
  p <- paired(co, COH[[co]], TRUE); s <- copy(p$s); s[, dis := disease_label(s, co)]
  tech <- intersect(c("RIN", "batch", "uniq_frac"), names(s))
  B <- load_bulk(COH[[co]]); Zb <- zcols(B$L[s$sample, ])
  s[, proxy := std(lm.fit(design_of(s, tech), sig_score(Zb, tsig))$residuals)]
  DAT[[co]] <- list(p = p, s = s, tech = tech)
}

# ================================================================ A + B. S1 with the terminal state and technical factors removed
RES <- list()
for (co in names(DAT)) {
  x <- DAT[[co]]; X <- x$p$G[, apply(x$p$G, 2, var) > 0]; Y <- x$p$M; s <- x$s
  base <- intersect(c("age", "age_censored", "sex", "pmi"), names(s))
  Ztech <- design_of(s, c(x$tech, base)); Zprox <- cbind(1, s$proxy); Zboth <- cbind(Ztech, proxy = s$proxy)
  variants <- list(primary = NULL, `terminal state removed` = Zprox, `technical removed` = Ztech, `technical and terminal state removed` = Zboth)
  r2 <- mclapply(variants, function(Z) nested_r2_cov(X, Y, Z), mc.cores = min(NCORES, 4)); names(r2) <- names(variants)
  am <- fread(sprintf("data/metab/%s_annotation.tsv", co))
  RES[[co]] <- data.table(cohort = co, metabolite = colnames(Y), super_pathway = am$super_pathway[match(colnames(Y), am$metabolite)],
                          sub_pathway = am$sub_pathway[match(colnames(Y), am$metabolite)], r2_primary = r2$primary,
                          r2_state_removed = r2$`terminal state removed`, r2_technical_removed = r2$`technical removed`,
                          r2_both_removed = r2$`technical and terminal state removed`, r2_state_alone = proxy_r2(s$proxy, Y))
}
R <- rbindlist(RES); fwrite(R, file.path(OUT, "A_S1_with_state_and_technical_removed.tsv"), sep = "\t")
say("A/B. S1 RE-RUN WITH COVARIATES REMOVED WITHIN FOLDS (metabolites with primary R2 > 0.05 = 'predicted'):")
for (co in unique(R$cohort)) { x <- R[cohort == co]; k <- x$r2_primary > .05
  share <- function(v) median(pmax(v[k], 0) / x$r2_primary[k])
  say("   %s: %d predicted | median R2 primary %.3f; terminal state removed %.3f; technical removed %.3f; both %.3f | R2 retained (median share): state removed %.0f%%, technical %.0f%%, both %.0f%% | Spearman with primary: state removed %.3f, technical %.3f",
      co, sum(k), median(x$r2_primary[k]), median(x$r2_state_removed[k]), median(x$r2_technical_removed[k]), median(x$r2_both_removed[k]),
      100 * share(x$r2_state_removed), 100 * share(x$r2_technical_removed), 100 * share(x$r2_both_removed),
      cor(x$r2_primary, x$r2_state_removed, method = "spearman"), cor(x$r2_primary, x$r2_technical_removed, method = "spearman"))
  say("      terminal state alone: median held-out R2 %.3f; R2 > 0.05 for %d metabolites; total predictable variance carried by the state (sum of R2 lost / sum of primary R2, predicted metabolites): %.0f%%",
      median(x$r2_state_alone), sum(x$r2_state_alone > .05), 100 * sum(pmax(x$r2_primary[k] - pmax(x$r2_state_removed[k], 0), 0)) / sum(x$r2_primary[k]))
  cl <- x[k, .(n = .N, primary = median(r2_primary), state_removed = median(r2_state_removed), retained = median(pmax(r2_state_removed, 0) / r2_primary), state_alone = median(r2_state_alone)), by = sub_pathway][n >= 5][order(retained)]
  say("      classes losing most when the terminal state is removed: %s", paste(head(cl[, sprintf("%s (n=%d) %.0f%% retained, state alone %.2f", sub_pathway, n, 100 * retained, state_alone)], 6), collapse = "; "))
  say("      classes losing least: %s", paste(head(cl[order(-retained)][, sprintf("%s (n=%d) %.0f%% retained", sub_pathway, n, 100 * retained)], 4), collapse = "; "))
}

# ================================================================ C. cross-fitted GTEx-anchored metabolic score for ROSMAP
x <- DAT$ROSMAP; s <- x$s; Yz <- zcols(x$p$M); rownames(Yz) <- as.character(s$individualID)
base <- intersect(c("age", "age_censored", "sex", "pmi"), names(s))
anchored_weights <- function(rows) { D <- s[as.character(individualID) %in% rows]; D <- D[complete.cases(D[, c("proxy", base), with = FALSE])]
  eBayes(lmFit(t(Yz[as.character(D$individualID), , drop = FALSE]), design_of(D, c("proxy", base, "dis"))))$t[, "proxy"] }
set.seed(20261107); ids <- rownames(Yz); f <- sample(rep_len(1:5, length(ids))); sc <- setNames(numeric(length(ids)), ids)
for (k in 1:5) { w <- anchored_weights(ids[f != k]); sc[ids[f == k]] <- as.vector(Yz[ids[f == k], names(w)] %*% w) }
fwrite(data.table(individual = ids, score = std(sc)), "results/run5/anchored_state_ROSMAP.tsv", sep = "\t")
say("C. cross-fitted anchored metabolic score written for %d ROSMAP individuals; Spearman with the RNA proxy %.2f (21_cellular_origin.R adds it as the exposure 'anchored')",
    length(sc), cor(sc, s$proxy[match(ids, s$individualID)], method = "spearman"))

# ================================================================ D. GTEx signature without composition covariates
CORTEX <- c(BA9 = "GTEx__Brain_Frontal_Cortex_BA9", Cortex = "GTEx__Brain_Cortex", BA24 = "GTEx__Brain_Anterior_cingulate_cortex_BA24")
Lg <- lapply(CORTEX, load_bulk); genes <- Reduce(intersect, lapply(Lg, function(z) colnames(z$L)))
counts <- do.call(cbind, lapply(Lg, function(z) z$counts[genes, ])); lib <- unlist(lapply(Lg, function(z) z$lib)); names(lib) <- colnames(counts)
S <- rbindlist(lapply(names(Lg), function(r) Lg[[r]]$s[, region := r]), fill = TRUE); S[, donor := as.character(individualID)]
basev <- c("region", "age_group", "sex", "RIN", "ischaemic_time", "extraction", "uniq_frac", "centre")
A2 <- S[hardy %in% c(2, 4)]; A2 <- A2[complete.cases(A2[, c(basev, intersect(COMP, names(A2))), with = FALSE])]; A2[, hardy4 := as.integer(hardy == 4)]
fit_sig <- function(terms) { X <- design_of(A2, c(terms, "hardy4"))
  v0 <- voom(counts[, A2$sample], X, lib.size = lib[A2$sample]); rho <- duplicateCorrelation(v0, X, block = A2$donor)$consensus.correlation
  v <- voom(counts[, A2$sample], X, lib.size = lib[A2$sample], block = A2$donor, correlation = rho)
  eBayes(lmFit(v, X, block = A2$donor, correlation = rho))$t[, "hardy4"] }
t_comp <- fit_sig(c(basev, vif_prune(A2, basev)$keep)); t_nocomp <- fit_sig(basev)
g <- Reduce(intersect, list(names(t_comp), names(t_nocomp), names(tsig)))
say("D. GTEx signature re-derived: r with the frozen primary signature %.3f (check); r between the signatures with and without composition covariates %.2f",
    cor(t_comp[g], tsig[g]), cor(t_comp[g], t_nocomp[g]))
DR <- list()
for (co in names(DAT)) {
  gw <- fread(sprintf("results/run1/S2A_shared_axis/S2A_%s_C1_gene_weights.tsv", co)); w <- setNames(gw$weight, gw$ensembl); gg <- intersect(names(w), g)
  x <- DAT[[co]]; s <- x$s; B <- load_bulk(COH[[co]]); Zb <- zcols(B$L[s$sample, ])
  Ym <- t(zcols(x$p$M)); am <- fread(sprintf("data/metab/%s_annotation.tsv", co))
  idx <- split(seq_len(nrow(Ym)), am$sub_pathway[match(rownames(Ym), am$metabolite)]); idx <- idx[lengths(idx) >= 5]
  for (nm in c("with composition (primary)", "without composition")) {
    tv <- if (nm == "without composition") t_nocomp else tsig
    sc <- std(lm.fit(design_of(s, x$tech), sig_score(Zb, tv))$residuals); D <- copy(s)[, score := sc]
    ok <- complete.cases(D[, c("score", base), with = FALSE]); D <- D[ok]
    fit <- eBayes(lmFit(Ym[, ok], design_of(D, c("score", base, "dis"))))
    cm <- cameraPR(fit$t[, "score"], idx); cm <- cm[order(cm$PValue), ]
    acyl_rank <- which(grepl("Acyl Carnitine", rownames(cm)) & cm$Direction == "Up")
    DR[[length(DR) + 1]] <- data.table(cohort = co, signature = nm, r_gene_weights_C1 = abs(cor(w[gg], tv[gg])), metabolites_FDR05 = sum(p.adjust(fit$p.value[, "score"], "BH") < .05),
                                       classes = nrow(cm), acylcarnitine_ranks = paste(head(acyl_rank, 3), collapse = ", "), top3 = paste(head(rownames(cm), 3), collapse = "; "))
  }
}
DR <- rbindlist(DR); fwrite(DR, file.path(OUT, "D_composition_free_signature.tsv"), sep = "\t")
for (i in seq_len(nrow(DR))) say("   %-6s %-26s | |r| with C1 gene weights %.2f | metabolites FDR<0.05 %d | acylcarnitine classes rank %s of %d | top: %s",
  DR$cohort[i], DR$signature[i], DR$r_gene_weights_C1[i], DR$metabolites_FDR05[i], DR$acylcarnitine_ranks[i], DR$classes[i], DR$top3[i])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
