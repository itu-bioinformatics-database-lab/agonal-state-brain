#!/usr/bin/env Rscript
# 11_S2A_shared_axis.R - S2 route A: the main axis of shared variation between transcriptome and metabolome.
#
# Both layers are residualized on covariates (age, censoring, sex, PMI, RIN, batch, mapping rate, diagnosis group and
# VIF-pruned composition scores), so the axis can capture neither disease nor cell composition. Columns standardized.
# Axis: PLS-SVD, i.e. the leading singular vectors of the gene x metabolite cross-covariance (u = gene weights,
# v = metabolite weights); scores X u and Y v. Components 1-5 are examined.
# Overfitting control: 10 x 5-fold CV; covariate residualization, standardization and PLS weights are fitted on training
# individuals only and applied to test individuals; whole-procedure permutation null (metabolome rows permuted together
# with their covariates, CV repeated). Replication: ROSMAP weights applied
# unchanged to Mayo (mapped metabolites, shared genes). Interpretation: metabolite sub-pathways ranked by v (cameraPR),
# gene sets ranked by u (cameraPR). Sensitivity: without composition covariates.
# Run from ~/pmbrain:  Rscript code/11_S2A_shared_axis.R [n_permutations]   (default 200)
source("code/lib_r1.R")
args <- commandArgs(trailingOnly = TRUE); NPERM <- if (length(args)) as.integer(args[1]) else 200L
RNGkind("L'Ecuyer-CMRG"); set.seed(20261018)
OUT <- "results/run1/S2A_shared_axis"; say <- reporter(OUT)
K <- 5; REPEATS <- 10; KF <- 5
ann_g <- fread("data/genes/gene_annotation.tsv", na.strings = "")
SETS <- list(glucocorticoid = c("FKBP5", "TSC22D3", "ZBTB16", "PER1", "KLF9", "DDIT4", "SGK1", "KLF15", "ERRFI1", "DUSP1", "CDKN1C", "MT2A"),
             fasting_FAO = c("PDK4", "ANGPTL4", "PLIN2", "CPT1A", "HMGCS2", "CPT2", "ACADVL", "ACADM", "HADHA", "ACOX1", "SLC25A20", "ACSL1", "ETFDH", "LPL"),
             hypoxia = c("VEGFA", "ADM", "BNIP3", "SLC2A1", "PGK1", "LDHA", "CA9", "ANKRD37", "EGLN3", "P4HA1", "NDRG1", "PFKFB3", "BHLHE40", "ERO1A"),
             AMS7_draft = c("PDK4", "ANGPTL4", "PLIN2", "CPT1A", "TXNIP", "KLF15", "HMGCS2"))

# PLS-SVD via the n x n kernel: the top singular vectors of X'Y are obtained from the eigen-decomposition of Y'(XX')Y
# (metabolites x metabolites), identical to the full SVD of the genes x metabolites matrix but far cheaper.
pls_fit <- function(X, Y, k = K) {
  A <- crossprod(Y, tcrossprod(X) %*% Y); e <- eigen(A, symmetric = TRUE)
  v <- e$vectors[, seq_len(k), drop = FALSE]; d <- sqrt(pmax(e$values[seq_len(k)], 0))
  list(u = sweep(crossprod(X, Y %*% v), 2, d, "/"), v = v, d = d)
}
align <- function(f, ref) { for (j in seq_len(ncol(f$u))) if (sum(f$v[, j] * ref$v[, j]) < 0) { f$u[, j] <- -f$u[, j]; f$v[, j] <- -f$v[, j] }; f }
infold <- function(Atr, Ate, Xtr, Xte) {          # residualize on covariates and standardize, fitted on training rows only
  B <- qr.coef(qr(Xtr), Atr); B[is.na(B)] <- 0
  Rtr <- Atr - Xtr %*% B; Rte <- Ate - Xte %*% B
  mu <- colMeans(Rtr); sdv <- apply(Rtr, 2, sd); sdv[!is.finite(sdv) | sdv == 0] <- 1
  list(tr = sweep(sweep(Rtr, 2, mu), 2, sdv, "/"), te = sweep(sweep(Rte, 2, mu), 2, sdv, "/"))
}
cv_cor <- function(G, M, XG, XM, seed) {
  set.seed(seed); f <- sample(rep_len(seq_len(KF), nrow(G))); sx <- sy <- matrix(NA, nrow(G), K)
  for (i in seq_len(KF)) {
    tr <- f != i; stopifnot(!any(rownames(G)[tr] %in% rownames(G)[!tr]))          # no individual in both sets
    g <- infold(G[tr, ], G[!tr, ], XG[tr, ], XG[!tr, ]); m <- infold(M[tr, ], M[!tr, ], XM[tr, ], XM[!tr, ])
    fit <- pls_fit(g$tr, m$tr); sx[!tr, ] <- g$te %*% fit$u; sy[!tr, ] <- m$te %*% fit$v
  }
  sapply(seq_len(K), function(j) cor(sx[, j], sy[, j]))
}
prep_axis <- function(co, set, with_comp) {
  p <- paired(co, set, with_comp)
  keep <- apply(p$G, 2, var) > 0; G <- p$G[, keep]
  X <- zcols(residualize(G, p$X)); Y <- zcols(residualize(p$M, p$X))     # full-data versions: interpretation only
  list(X = X, Y = Y, G = G, M = p$M, XC = p$X, p = p)
}
run_cohort <- function(co, set, with_comp, tag) {
  d <- prep_axis(co, set, with_comp); X <- d$X; Y <- d$Y
  m <- pls_fit(X, Y); insample <- sapply(seq_len(K), function(j) cor(X %*% m$u[, j], Y %*% m$v[, j]))
  cvr <- rowMeans(sapply(seq_len(REPEATS), function(r) cv_cor(d$G, d$M, d$XC, d$XC, 100 + r)))
  null <- do.call(rbind, mclapply(seq_len(NPERM), function(b) { set.seed(9000 + b); o <- sample(nrow(d$M))
    Mp <- d$M[o, ]; rownames(Mp) <- rownames(d$M); cv_cor(d$G, Mp, d$XC, d$XC[o, , drop = FALSE], 101) }, mc.cores = NCORES))
  pv <- sapply(seq_len(K), function(j) (1 + sum(null[, j] >= cvr[j])) / (1 + nrow(null)))
  nb <- attr(d$p$G, "n_before")
  say("[%s%s] individuals: RNA-seq %d, metabolome %d, both %d, complete covariates %d (analysed) | genes %d, metabolites %d | composition kept: %s",
      co, tag, nb[1], nb[2], nb[3], nb[4], ncol(X), ncol(Y), paste(d$p$comp$keep, collapse = ","))
  say("   component | in-sample r | cross-validated r | permutation null 95th | P: %s",
      paste(sprintf("C%d %.2f/%.2f/%.2f/P=%.3g", 1:K, insample, cvr, apply(null, 2, quantile, .95), pv), collapse = "  "))
  list(X = X, Y = Y, m = m, cvr = cvr, pv = pv, p = d$p)
}

R <- run_cohort("ROSMAP", "ROSMAP__DLPFC", TRUE, "")
Mo <- run_cohort("Mayo", "Mayo__TCX", TRUE, "")
fwrite(data.table(cohort = rep(c("ROSMAP", "Mayo"), each = K), component = rep(1:K, 2), cv_r = c(R$cvr, Mo$cvr), perm_p = c(R$pv, Mo$pv)),
       file.path(OUT, "S2A_components.tsv"), sep = "\t")

# ---------------------------------------------------------------- interpretation of component 1 (ROSMAP; Mayo for comparison)
interp <- function(res, co) {
  ann <- fread(sprintf("data/metab/%s_annotation.tsv", co))
  v <- setNames(res$m$v[, 1], colnames(res$Y)); u <- setNames(res$m$u[, 1], colnames(res$X))
  if (cor(res$Y %*% res$m$v[, 1], rowMeans(res$Y[, colnames(res$Y) %in% ann[grepl("Carnitine|Ketone", sub_pathway), metabolite], drop = FALSE])) < 0) { v <- -v; u <- -u }
  sub <- ann$sub_pathway[match(names(v), ann$metabolite)]
  idx <- split(seq_along(v), sub); idx <- idx[lengths(idx) >= 5]
  cm <- cameraPR(v, idx); cm$sub_pathway <- rownames(cm)
  fwrite(as.data.table(cm)[order(PValue)], file.path(OUT, sprintf("S2A_%s_C1_metabolite_classes.tsv", co)), sep = "\t")
  fwrite(data.table(metabolite = names(v), weight = v, name = ann$name[match(names(v), ann$metabolite)], sub_pathway = sub)[order(-abs(weight))],
         file.path(OUT, sprintf("S2A_%s_C1_metabolite_weights.tsv", co)), sep = "\t")
  sym <- ann_g$symbol[match(names(u), ann_g$ensembl)]
  gi <- lapply(SETS, function(s) which(sym %in% s)); cg <- cameraPR(u, gi)
  fwrite(data.table(ensembl = names(u), symbol = sym, weight = u)[order(-abs(weight))], file.path(OUT, sprintf("S2A_%s_C1_gene_weights.tsv", co)), sep = "\t")
  top <- as.data.table(cm)[order(PValue)][1:min(6, nrow(cm))]
  say("[%s] C1 metabolite classes (cameraPR on weights; top): %s", co, paste(sprintf("%s %s FDR=%.2g", top$sub_pathway, top$Direction, top$FDR), collapse = " | "))
  say("[%s] C1 gene sets (cameraPR on gene weights): %s", co, paste(sprintf("%s %s P=%.2g", rownames(cg), cg$Direction, cg$PValue), collapse = " | "))
  say("[%s] C1 top genes: %s", co, paste(head(sym[order(-u)], 15), collapse = ", "))
  list(u = u, v = v)
}
iR <- interp(R, "ROSMAP"); iM <- interp(Mo, "Mayo")

# ---------------------------------------------------------------- cross-cohort replication
mp <- fread("data/metab/cross_cohort_map.tsv")[rosmap %in% names(iR$v) & mayo %in% names(iM$v)]
g <- intersect(names(iR$u), names(iM$u))
sx <- Mo$X[, g] %*% iR$u[g]; sy <- Mo$Y[, mp$mayo] %*% iR$v[mp$rosmap]
rep_r <- cor(sx, sy)
say("REPLICATION: ROSMAP C1 weights applied unchanged to Mayo: correlation of gene score and metabolite score r = %.2f (n=%d; %d genes, %d mapped metabolites)",
    rep_r, nrow(Mo$X), length(g), nrow(mp))
say("REPLICATION: agreement of C1 weights between cohorts: metabolites r = %.2f, genes r = %.2f", cor(iR$v[mp$rosmap], iM$v[mp$mayo]), cor(iR$u[g], iM$u[g]))
fwrite(data.table(rep_score_r = rep_r, metabolite_weight_r = cor(iR$v[mp$rosmap], iM$v[mp$mayo]), gene_weight_r = cor(iR$u[g], iM$u[g])), file.path(OUT, "S2A_replication.tsv"), sep = "\t")

# ---------------------------------------------------------------- link to the draft's metabolic anchor, and sensitivity
for (co in c("ROSMAP", "Mayo")) {
  res <- if (co == "ROSMAP") R else Mo; ii <- if (co == "ROSMAP") iR else iM
  ann <- fread(sprintf("data/metab/%s_annotation.tsv", co)); anc <- ann[grepl("Carnitine|Ketone", sub_pathway, ignore.case = TRUE), metabolite]
  anc <- intersect(anc, colnames(res$Y))
  if (length(anc)) say("[%s] C1 metabolite score vs draft anchor (mean of carnitine/acylcarnitine/ketone classes, %d metabolites): r = %.2f", co, length(anc),
                       cor(res$Y %*% ii$v, rowMeans(res$Y[, anc, drop = FALSE])))
}
Rs <- run_cohort("ROSMAP", "ROSMAP__DLPFC", FALSE, " (sensitivity: no composition)")
saveRDS(list(ROSMAP = iR, Mayo = iM), file.path(OUT, "S2A_C1_weights.rds"))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
