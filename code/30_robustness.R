#!/usr/bin/env Rscript
# 30_robustness.R - is the terminal-state programme robust, systemic and agonal rather than post-mortem? (run 2b-1)
#
# 1. Dose-response (GTEx cortex, Hardy 0-4): donor scores from the slow-death signature. Hardy 2 and 4 donors are scored
#    out-of-fold (5-fold, signature never trained on them); Hardy 0, 1 and 3 donors were never used for training and are
#    scored with the full signature. Standardization and covariate residualization are fitted on training donors only.
# 2. Agonal or post-mortem? Association of the programme with the post-mortem interval (PMI; AMP-AD) and ischaemic time
#    (GTEx), for the gene-based score (all AMP-AD sets) and for the measured metabolic state (ROSMAP, Mayo).
# 3. Within-person consistency (ROSMAP DLPFC, ACC, PCC): correlation across regions of the residualized signature score in
#    the same individual, compared with 1,000 random signatures (signature weights permuted across genes).
# 4. Further shared axes (S2A components 1-4; 1 for reference): metabolite classes, gene sets, cross-cohort replication, and
#    association with PMI, age, diagnosis and RIN. Weights come from covariate-residualized data; the scores tested against
#    PMI, age, RIN and diagnosis are computed from non-residualized metabolites (otherwise the association is zero by design).
# Run from ~/pmbrain:  Rscript code/30_robustness.R
source("code/lib_r1.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(20261101)
OUT <- "results/run2b/robustness"; say <- reporter(OUT)
CORTEX <- c(BA9 = "GTEx__Brain_Frontal_Cortex_BA9", Cortex = "GTEx__Brain_Cortex", BA24 = "GTEx__Brain_Anterior_cingulate_cortex_BA24")
de <- fread("results/run1/S2B_gtex/S2B_signature_full_DE.tsv"); tsig <- setNames(de$t, de$ensembl)
ann_g <- fread("data/genes/gene_annotation.tsv", na.strings = "")
SETS <- list(glucocorticoid = c("FKBP5", "TSC22D3", "ZBTB16", "PER1", "KLF9", "DDIT4", "SGK1", "KLF15", "ERRFI1", "DUSP1", "CDKN1C", "MT2A"),
             fasting_FAO = c("PDK4", "ANGPTL4", "PLIN2", "CPT1A", "HMGCS2", "CPT2", "ACADVL", "ACADM", "HADHA", "ACOX1", "SLC25A20", "ACSL1", "ETFDH", "LPL"),
             hypoxia = c("VEGFA", "ADM", "BNIP3", "SLC2A1", "PGK1", "LDHA", "CA9", "ANKRD37", "EGLN3", "P4HA1", "NDRG1", "PFKFB3", "BHLHE40", "ERO1A"))
sig_score <- function(Z, tv) { g <- intersect(colnames(Z), names(tv)); as.vector(Z[, g] %*% tv[g]) / sum(abs(tv[g])) }

# ================================================================ 1. dose-response in GTEx
L <- lapply(CORTEX, load_bulk)
genes <- Reduce(intersect, lapply(L, function(x) colnames(x$L)))
counts <- do.call(cbind, lapply(L, function(x) x$counts[genes, ])); lib <- unlist(lapply(L, function(x) x$lib)); names(lib) <- colnames(counts)
S <- rbindlist(lapply(names(L), function(r) L[[r]]$s[, region := r]), fill = TRUE); S[, donor := as.character(individualID)]
base <- c("region", "age_group", "sex", "RIN", "ischaemic_time", "extraction", "uniq_frac", "centre")
A <- S[hardy %in% 0:4]; A <- A[complete.cases(A[, c(base, intersect(COMP, names(A))), with = FALSE])]
vp <- vif_prune(A[hardy %in% c(2, 4)], base); X0 <- design_of(A, c(base, vp$keep))
E <- log2(t(t(counts[, A$sample] + 0.5) / (lib[A$sample] + 1) * 1e6))          # voom's log2 CPM (per-sample transform)
score_from <- function(tv, tr, te) {                                          # z and residualization fitted on training samples
  g <- intersect(rownames(E), names(tv)); out <- numeric(length(te)); str <- numeric(length(tr))
  for (r in unique(A$region)) { rr <- tr[A$region[tr] == r]; mu <- rowMeans(E[g, rr]); sdv <- apply(E[g, rr], 1, sd); sdv[!is.finite(sdv) | sdv == 0] <- 1
    jt <- which(A$region[te] == r); out[jt] <- colSums((E[g, te[jt], drop = FALSE] - mu) / sdv * tv[g]) / sum(abs(tv[g]))
    jr <- which(A$region[tr] == r); str[jr] <- colSums((E[g, tr[jr], drop = FALSE] - mu) / sdv * tv[g]) / sum(abs(tv[g])) }
  cf <- qr.coef(qr(X0[tr, , drop = FALSE]), str); cf[is.na(cf)] <- 0
  out - X0[te, , drop = FALSE] %*% cf
}
tr24 <- which(A$hardy %in% c(2, 4)); d24 <- unique(A$donor[tr24])
fo <- setNames(sample(rep_len(1:5, length(d24))), d24)
rho <- duplicateCorrelation(voom(counts[, A$sample[tr24]], X0[tr24, ], lib.size = lib[A$sample[tr24]]), X0[tr24, ], block = A$donor[tr24])$consensus.correlation
samp_score <- rep(NA_real_, nrow(A))
for (k in 1:5) {
  trn <- tr24[!(A$donor[tr24] %in% names(fo)[fo == k])]; tst <- tr24[A$donor[tr24] %in% names(fo)[fo == k]]
  X <- cbind(X0[trn, ], hardy4 = as.integer(A$hardy[trn] == 4)); X <- X[, apply(X, 2, var) > 0 | colnames(X) == "(Intercept)"]
  v <- voom(counts[, A$sample[trn]], X, lib.size = lib[A$sample[trn]], block = A$donor[trn], correlation = rho)
  tv <- eBayes(lmFit(v, X, block = A$donor[trn], correlation = rho))$t[, "hardy4"]
  samp_score[tst] <- score_from(tv, trn, tst)
}
indep <- which(A$hardy %in% c(0, 1, 3)); samp_score[indep] <- score_from(tsig, tr24, indep)
dose <- A[, .(donor, hardy, score = samp_score)][, .(score = mean(score), hardy = hardy[1]), by = donor]
dose[, z := (score - mean(score[hardy == 2])) / sd(score[hardy == 2])]
fwrite(dose, file.path(OUT, "1_dose_response_donor_scores.tsv"), sep = "\t")
lab <- c(`0` = "ventilator", `1` = "violent fast", `2` = "natural fast", `3` = "intermediate", `4` = "slow")
sm <- dose[, .(n = .N, mean_z = mean(z), se = sd(z) / sqrt(.N)), by = hardy][order(hardy)]
tr_fit <- lm(z ~ hardy, dose[hardy %in% 1:4]); jt <- summary(tr_fit)$coefficients["hardy", ]
say("1. DOSE-RESPONSE (donor score in SD units of the natural-fast group; Hardy 2 and 4 out-of-fold, 0/1/3 independent): %s",
    paste(sprintf("%d %s %+.2f (SE %.2f, n=%d)", sm$hardy, lab[as.character(sm$hardy)], sm$mean_z, sm$se, sm$n), collapse = " | "))
say("   linear trend across Hardy 1-4: %+.2f SD per step, P = %.2g; independent groups vs natural fast: ventilator P=%.2g, violent P=%.2g, intermediate P=%.2g",
    jt[1], jt[4], t.test(dose[hardy == 0, z], dose[hardy == 2, z])$p.value, t.test(dose[hardy == 1, z], dose[hardy == 2, z])$p.value,
    t.test(dose[hardy == 3, z], dose[hardy == 2, z])$p.value)

# ================================================================ 2. agonal or post-mortem?
D <- A[, .(donor, hardy, isch = ischaemic_time, score = samp_score)]
pm <- rbindlist(lapply(c(2, 4), function(h) { x <- D[hardy == h]; ct <- cor.test(x$score, x$isch, method = "spearman", exact = FALSE)
  data.table(set = sprintf("GTEx cortex, Hardy %d", h), measure = "gene score", n = nrow(x), rho_with_time = ct$estimate, P = ct$p.value) }))
# AMP-AD sets are discovered from data/ (folder names come from the metadata tissue labels); MSBB prefrontal is excluded
sets_of <- function(prefix) { d <- basename(list.dirs("data", recursive = FALSE)); sort(d[startsWith(d, prefix) & file.exists(file.path("data", d, "dge.rds"))]) }
amp <- list(ROSMAP = sets_of("ROSMAP__"), Mayo = intersect(sets_of("Mayo__"), "Mayo__TCX"),
            MSBB = grep("prefrontal", sets_of("MSBB__"), invert = TRUE, value = TRUE, ignore.case = TRUE))
say("AMP-AD sets used: %s", paste(sprintf("%s: %s", names(amp), sapply(amp, function(x) if (length(x)) paste(x, collapse = ", ") else "none")), collapse = " | "))
if (!"ROSMAP__DLPFC" %in% amp$ROSMAP || !length(amp$Mayo)) stop("ROSMAP__DLPFC or Mayo__TCX not found in data/")
region_scores <- list(); region_inputs <- list()
for (co in names(amp)) for (set in amp[[co]]) {
  B <- load_bulk(set); s <- B$s; s[, pmi_h := as.numeric(pmi)]
  tech <- intersect(c("RIN", "uniq_frac", "batch"), names(s))                  # technical covariates
  comp <- intersect(COMP, names(s))
  s <- s[complete.cases(s[, c(tech, comp, "pmi_h", "age", "sex"), with = FALSE])]
  tech <- c(tech, vif_prune(s, tech, comp)$keep)                                # plus VIF-pruned composition scores
  Z <- zcols(B$L[s$sample, ]); sc <- sig_score(Z, tsig); Xt <- design_of(s, tech); r <- as.vector(lm.fit(Xt, sc)$residuals)
  region_scores[[set]] <- data.table(individual = as.character(s$individualID), score = r)
  if (co == "ROSMAP") region_inputs[[set]] <- list(Z = Z, X = Xt, id = as.character(s$individualID))   # reused for the random-signature null
  f <- lm(scale(r) ~ scale(pmi_h) + age + sex, s)
  pm <- rbind(pm, data.table(set = set, measure = "gene score", n = nrow(s), rho_with_time = coef(f)[2], P = summary(f)$coefficients[2, 4]))
}
for (co in c("ROSMAP", "Mayo")) {
  p <- paired(co, if (co == "ROSMAP") "ROSMAP__DLPFC" else "Mayo__TCX", TRUE)
  Xc <- design_of(p$s, setdiff(c(p$base, p$comp$keep), "pmi")); Y <- zcols(residualize(p$M, Xc))
  w <- readRDS("results/run1/S2A_shared_axis/S2A_C1_weights.rds")[[co]]$v; ax <- as.vector(Y[, names(w)] %*% w)
  am <- fread(sprintf("data/metab/%s_annotation.tsv", co)); acyl <- rowMeans(Y[, intersect(am[grepl("Acyl Carnitine", sub_pathway), metabolite], colnames(Y)), drop = FALSE])
  for (m in list(list("metabolic axis (S2A C1)", ax), list("acylcarnitine mean", acyl))) {
    ct <- cor.test(m[[2]], as.numeric(p$s$pmi), method = "spearman", exact = FALSE)
    pm <- rbind(pm, data.table(set = paste(co, "metabolome"), measure = m[[1]], n = length(ax), rho_with_time = ct$estimate, P = ct$p.value)) }
}
fwrite(pm, file.path(OUT, "2_postmortem_interval.tsv"), sep = "\t")
say("2. POST-MORTEM TIME (ischaemic time in GTEx, PMI in AMP-AD; Spearman rho or standardized beta adjusted for age and sex):")
for (i in seq_len(nrow(pm))) say("   %-48s %-26s n=%4d  %+.2f  P=%.2g", pm$set[i], pm$measure[i], pm$n[i], pm$rho_with_time[i], pm$P[i])

# ================================================================ 3. within-person consistency across ROSMAP regions
# observed and random-signature scores are computed identically: same genes, same standardization, same residualization
# (technical covariates + VIF-pruned composition scores) per region
regs <- names(region_inputs)[sapply(region_inputs, function(x) length(x$id)) >= 50]
if (length(regs) < 2) {
  say("3. WITHIN-PERSON CONSISTENCY: skipped, fewer than two ROSMAP regions with >= 50 individuals (%s)", paste(regs, collapse = ", "))
} else {
  pr_idx <- combn(seq_along(regs), 2, simplify = FALSE); lab <- sub("ROSMAP__", "", regs)
  score_set <- function(tv) lapply(region_inputs[regs], function(z) { r <- lm.fit(z$X, sig_score(z$Z, tv))$residuals; setNames(r, z$id)[!duplicated(z$id)] })
  pair_cor <- function(sc) sapply(pr_idx, function(pp) { i <- intersect(names(sc[[pp[1]]]), names(sc[[pp[2]]])); cor(sc[[pp[1]]][i], sc[[pp[2]]][i], method = "spearman") })
  sc_obs <- score_set(tsig); obs <- pair_cor(sc_obs)
  nn <- sapply(pr_idx, function(pp) length(intersect(names(sc_obs[[pp[1]]]), names(sc_obs[[pp[2]]]))))
  rand <- do.call(rbind, mclapply(1:1000, function(b) { set.seed(b); pair_cor(score_set(setNames(sample(tsig), names(tsig)))) }, mc.cores = NCORES))
  rand <- matrix(rand, ncol = length(pr_idx))
  pr <- sapply(seq_along(pr_idx), function(j) (1 + sum(rand[, j] >= obs[j])) / (1 + nrow(rand)))
  pn <- sapply(pr_idx, function(pp) paste(lab[pp], collapse = "-"))
  fwrite(data.table(pair = pn, n = nn, rho = obs, random_median = apply(rand, 2, median), random_95th = apply(rand, 2, quantile, .95), P = pr),
         file.path(OUT, "3_within_person_regions.tsv"), sep = "\t")
  say("3. WITHIN-PERSON CONSISTENCY (ROSMAP, residualized signature score, same individual; null = 1,000 random signatures scored identically): %s",
      paste(sprintf("%s rho %.2f (random median %.2f, 95th %.2f; P=%.3g; n=%d)", pn, obs, apply(rand, 2, median), apply(rand, 2, quantile, .95), pr, nn), collapse = " | "))
}

# ================================================================ 4. further shared axes (S2A components 2-4)
comp_info <- list(); W <- list()
for (co in c("ROSMAP", "Mayo")) {
  p <- paired(co, if (co == "ROSMAP") "ROSMAP__DLPFC" else "Mayo__TCX", TRUE)
  G <- p$G[, apply(p$G, 2, var) > 0]; X <- zcols(residualize(G, p$X)); Y <- zcols(residualize(p$M, p$X))
  e <- eigen(crossprod(Y, tcrossprod(X) %*% Y), symmetric = TRUE); v <- e$vectors[, 1:4]; d <- sqrt(pmax(e$values[1:4], 0))
  u <- sweep(crossprod(X, Y %*% v), 2, d, "/"); rownames(v) <- colnames(Y)
  W[[co]] <- list(u = u, v = v, X = X, Y = Y, s = p$s)
  am <- fread(sprintf("data/metab/%s_annotation.tsv", co)); sub <- am$sub_pathway[match(colnames(Y), am$metabolite)]
  idx <- split(seq_len(ncol(Y)), sub); idx <- idx[lengths(idx) >= 5]
  sym <- ann_g$symbol[match(rownames(u), ann_g$ensembl)]; gi <- lapply(SETS, function(s) which(sym %in% s))
  Yraw <- zcols(p$M[, colnames(Y)])                                    # scores from NON-residualized metabolites, so that
  for (j in 1:4) {                                                     # associations with PMI, age, RIN and diagnosis are testable
    cm <- cameraPR(v[, j], idx); cg <- cameraPR(u[, j], gi); sc <- as.vector(Yraw %*% v[, j])
    a <- sapply(c("pmi", "age", "RIN"), function(z) cor(sc, as.numeric(p$s[[z]]), method = "spearman", use = "complete.obs"))
    dxp <- summary(aov(sc ~ factor(p$s$dx)))[[1]][1, 5]
    gg <- intersect(rownames(u), names(tsig))
    comp_info[[length(comp_info) + 1]] <- data.table(cohort = co, component = j,
      top_classes = paste(head(sprintf("%s %s", rownames(cm)[order(cm$PValue)], cm$Direction[order(cm$PValue)]), 4), collapse = "; "),
      gene_sets = paste(sprintf("%s %s P=%.2g", rownames(cg), cg$Direction, cg$PValue), collapse = "; "),
      rho_pmi = a["pmi"], rho_age = a["age"], rho_RIN = a["RIN"], P_diagnosis = dxp, r_gene_weights_with_GTEx_t = abs(cor(u[gg, j], tsig[gg])))
  }
}
mp <- fread("data/metab/cross_cohort_map.tsv")[rosmap %in% rownames(W$ROSMAP$v) & mayo %in% rownames(W$Mayo$v)]
gg <- intersect(rownames(W$ROSMAP$u), rownames(W$Mayo$u))
rep_r <- sapply(1:4, function(j) abs(cor(W$Mayo$X[, gg] %*% W$ROSMAP$u[gg, j], W$Mayo$Y[, mp$mayo] %*% W$ROSMAP$v[mp$rosmap, j])))
CI <- rbindlist(comp_info); CI[cohort == "ROSMAP", replication_in_Mayo := rep_r[component]]
fwrite(CI, file.path(OUT, "4_further_shared_axes.tsv"), sep = "\t")
say("4. SHARED AXES 1-4 (axis 1 for reference):")
for (i in seq_len(nrow(CI))) say("   %s C%d | classes: %s | genes: %s | rho PMI %+.2f, age %+.2f, RIN %+.2f | diagnosis P=%.2g | |r| with GTEx t %.2f%s",
  CI$cohort[i], CI$component[i], CI$top_classes[i], CI$gene_sets[i], CI$rho_pmi[i], CI$rho_age[i], CI$rho_RIN[i], CI$P_diagnosis[i],
  CI$r_gene_weights_with_GTEx_t[i], if (CI$cohort[i] == "ROSMAP") sprintf(" | replication in Mayo |r| %.2f", CI$replication_in_Mayo[i]) else "")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
