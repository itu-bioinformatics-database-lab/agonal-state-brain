#!/usr/bin/env Rscript
# 40_revision.R - analyses requested in review, and the "unmasking" question.
#
# Run from the repository root:  Rscript code/40_revision.R [n_random]   (default 200)
# Uses only files produced by earlier steps: data/<set>/dge.rds, data/metab/<cohort>_{metabolome,annotation}.tsv,
# data/genes/gene_annotation.tsv, results/run1/S2B_gtex/S2B_signature_full_DE.tsv (and code/lib_r1.R).
#
# A. Blood content (reviewer 3). Haemoglobin score = mean standardized log2 CPM of HBA1, HBA2, HBB. In ROSMAP DLPFC and
#    Mayo TCX: correlation with the acylcarnitine mean and with the slow-death score; acylcarnitine mean ~ slow-death
#    score with and without the haemoglobin score; metabolite-wide limma + cameraPR with and without it. Each model is
#    run with and without composition covariates, which also reconciles the metabolite counts and class ranks reported
#    in different places of the draft. GTEx cortex: haemoglobin score in slow vs sudden natural deaths.
# B. Long-term steroid use (reviewer 3). Needs the controlled-access GTEx subject phenotype file from dbGaP
#    (phs000424.v8 ... GTEx_Subject_Phenotypes...txt.gz). Path from GTEX_PROTECTED_PHENO, else searched under raw/ and
#    data/. If absent, the module writes its status and stops. If present: out-of-fold slow-death scores (5-fold,
#    donor-level, signature re-estimated in training donors as in 12_S2B), AUROC in all donors and in non-users,
#    slow-vs-sudden difference with and without steroid use as covariate, FKBP5 in users vs non-users per Hardy group.
# C. Unmasking in the transcriptome. Six AMP-AD cohort-region sets; AD vs control with limma-voom, base covariates, with
#    and without the slow-death score. Genes gained and lost; their replication in the other sets (sign concordance with
#    the meta-t of the other five sets, against genes matched on |t|); random-signature null (the same score built from
#    permuted signature weights) for the gain in AD genes and in cross-set agreement; Stouffer meta-analysis across the
#    six sets; gene-set tests (Hallmark and GO:BP if a .gmt file or msigdbr is available); Braak stage in ROSMAP.
# D. Unmasking in the metabolome. ROSMAP and Mayo: metabolites ~ AD (and Braak, cognition) with and without the
#    RNA-derived slow-death score; metabolites gained and lost; class-level cameraPR; cross-cohort replication by name.
# Output: results/run_revision/ (aggregate tables only, no individual-level data) and report.txt.
source("code/lib_r1.R")
args <- commandArgs(trailingOnly = TRUE); NRAND <- if (length(args)) as.integer(args[1]) else 200L
RNGkind("L'Ecuyer-CMRG"); set.seed(20261221)
OUT <- "results/run_revision"; say <- reporter(OUT)
WORKERS <- max(1L, min(NCORES, 24L))
safe <- function(name, expr) tryCatch({ expr; invisible(TRUE) }, error = function(e) { say("[%s] FAILED: %s", name, conditionMessage(e)); invisible(FALSE) })
wt <- function(x, f) fwrite(x, file.path(OUT, f), sep = "\t")
sig_score <- function(Z, tv) { g <- intersect(colnames(Z), names(tv)); as.vector(Z[, g] %*% tv[g]) / sum(abs(tv[g])) }
de <- fread("results/run1/S2B_gtex/S2B_signature_full_DE.tsv"); tsig <- setNames(de$t, de$ensembl)
ann_g <- fread("data/genes/gene_annotation.tsv", na.strings = "")
sym <- function(e) ann_g$symbol[match(e, ann_g$ensembl)]
ens <- function(s) ann_g$ensembl[match(s, ann_g$symbol)]
HB <- c("HBA1", "HBA2", "HBB")
CORTEX <- c(BA9 = "GTEx__Brain_Frontal_Cortex_BA9", Cortex = "GTEx__Brain_Cortex", BA24 = "GTEx__Brain_Anterior_cingulate_cortex_BA24")
GBASE <- c("region", "age_group", "sex", "RIN", "ischaemic_time", "extraction", "uniq_frac", "centre")
PAIR_SET <- c(ROSMAP = "ROSMAP__DLPFC", Mayo = "Mayo__TCX")
AD_SETS <- c("ROSMAP__DLPFC", "Mayo__TCX", "MSBB__frontal_pole", "MSBB__inferior_frontal_gyrus",
             "MSBB__superior_temporal_gyrus", "MSBB__parahippocampal_gyrus")
say("40_revision.R | %s | workers %d | random signatures %d", format(Sys.time()), WORKERS, NRAND)
say("Slow-death signature: %d genes", length(tsig))

acyl_of <- function(ann) ann[grepl("Acyl Carnitine", sub_pathway), metabolite]
class_index <- function(ann, mets) { sub <- ann$sub_pathway[match(mets, ann$metabolite)]; idx <- split(seq_along(mets), sub); idx[lengths(idx) >= 5] }
acyl_ranks <- function(cm) { o <- rownames(cm)[order(cm$PValue)]; r <- which(grepl("Acyl Carnitine", o)); paste(r, collapse = ",") }
first_col <- function(D, pattern) { x <- grep(pattern, names(D), ignore.case = TRUE, value = TRUE); if (length(x)) x[1] else NA_character_ }
lm_coef <- function(y, X, term) { cf <- summary(lm(y ~ 0 + X))$coefficients; r <- paste0("X", term); c(beta = cf[r, 1], se = cf[r, 2], P = cf[r, 4]) }

# ===================================================================================================== A. blood
safe("A", {
  A1 <- list(); A2 <- list()
  for (co in names(PAIR_SET)) for (wc in c(TRUE, FALSE)) {
    p <- paired(co, PAIR_SET[[co]], wc); ann <- fread(sprintf("data/metab/%s_annotation.tsv", co))
    hbg <- intersect(ens(HB), colnames(p$G)); if (length(hbg) < 2) stop(sprintf("%s: haemoglobin genes not in the expression matrix", co))
    hb <- as.vector(scale(rowMeans(zcols(p$G[, hbg, drop = FALSE]))))
    sds <- as.vector(scale(sig_score(zcols(p$G), tsig)))
    am <- intersect(acyl_of(ann), colnames(p$M)); acyl <- as.vector(scale(rowMeans(zcols(p$M[, am, drop = FALSE]))))
    X <- p$X; mod <- if (wc) "with composition" else "without composition"
    b0 <- lm_coef(acyl, cbind(X, sds = sds), "sds"); b1 <- lm_coef(acyl, cbind(X, sds = sds, hb = hb), "sds")
    bh <- lm_coef(acyl, cbind(X, sds = sds, hb = hb), "hb")
    r1 <- cor.test(hb, acyl, method = "spearman", exact = FALSE); r2 <- cor.test(hb, sds, method = "spearman", exact = FALSE)
    for (with_hb in c(FALSE, TRUE)) {
      D <- if (with_hb) cbind(X, sds = sds, hb = hb) else cbind(X, sds = sds)
      f <- eBayes(lmFit(t(p$M), D)); tm <- f$t[, "sds"]; q <- p.adjust(f$p.value[, "sds"], "BH")
      cm <- cameraPR(tm, class_index(ann, colnames(p$M)))
      A2[[length(A2) + 1]] <- data.table(cohort = co, model = mod, haemoglobin_covariate = with_hb, n = nrow(p$M), metabolites = ncol(p$M),
                                         associated_FDR05 = sum(q < 0.05), acylcarnitine_class_ranks = acyl_ranks(cm), classes = nrow(cm),
                                         top3_classes = paste(head(rownames(cm)[order(cm$PValue)], 3), collapse = " | "))
    }
    A1[[length(A1) + 1]] <- data.table(cohort = co, model = mod, n = nrow(p$M), hb_genes = length(hbg), acyl_metabolites = length(am),
      rho_hb_acyl = r1$estimate, P_hb_acyl = r1$p.value, rho_hb_sds = r2$estimate, P_hb_sds = r2$p.value,
      beta_acyl_on_sds = b0["beta"], P_acyl_on_sds = b0["P"], beta_acyl_on_sds_plus_hb = b1["beta"], P_acyl_on_sds_plus_hb = b1["P"],
      beta_acyl_on_hb = bh["beta"], P_acyl_on_hb = bh["P"])
  }
  A1 <- rbindlist(A1); A2 <- rbindlist(A2); wt(A1, "A1_blood_acylcarnitine.tsv"); wt(A2, "A2_metabolite_wide_models.tsv")
  for (i in seq_len(nrow(A1))) with(A1[i], say("A1 %s (%s, n=%d): rho(Hb, acyl mean)=%+.2f P=%.2g; rho(Hb, slow-death)=%+.2f P=%.2g; acyl~slow-death beta %+.3f (P=%.2g) -> +Hb %+.3f (P=%.2g); acyl~Hb beta %+.3f (P=%.2g)",
    cohort, model, n, rho_hb_acyl, P_hb_acyl, rho_hb_sds, P_hb_sds, beta_acyl_on_sds, P_acyl_on_sds, beta_acyl_on_sds_plus_hb, P_acyl_on_sds_plus_hb, beta_acyl_on_hb, P_acyl_on_hb))
  for (i in seq_len(nrow(A2))) with(A2[i], say("A2 %s %s, Hb covariate %s: %d of %d metabolites at FDR<0.05; acylcarnitine class ranks %s of %d; top: %s",
    cohort, model, haemoglobin_covariate, associated_FDR05, metabolites, acylcarnitine_class_ranks, classes, top3_classes))
  # GTEx cortex: blood content by mode of death
  L <- lapply(CORTEX, load_bulk)
  S <- rbindlist(lapply(names(L), function(r) { s <- copy(L[[r]]$s); s[, region := r]
    g <- intersect(ens(HB), colnames(L[[r]]$L)); s[, hb := rowMeans(zcols(L[[r]]$L[s$sample, g, drop = FALSE]))]; s }), fill = TRUE)
  S[, donor := as.character(individualID)]
  P <- S[hardy %in% c(2, 4)]; P <- P[complete.cases(P[, c(GBASE, intersect(COMP, names(P)), "hb"), with = FALSE])]
  vp <- vif_prune(P, GBASE); X0 <- design_of(P, c(GBASE, vp$keep))
  P[, hb_res := lm.fit(X0, hb)$residuals]; Dn <- P[, .(hb = mean(hb_res), slow = hardy[1] == 4), by = donor]
  Dn[, hb := as.vector(scale(hb))]; f <- summary(lm(hb ~ slow, Dn))$coefficients
  A3 <- data.table(donors = nrow(Dn), slow = sum(Dn$slow), sudden = sum(!Dn$slow), diff_SD = f["slowTRUE", 1], P = f["slowTRUE", 4],
                   AUROC = auroc(Dn$hb, as.integer(Dn$slow)))
  wt(A3, "A3_gtex_haemoglobin_by_hardy.tsv")
  say("A3 GTEx cortex haemoglobin score, slow vs sudden natural death (donor level, covariate-residualized): %+.2f SD, P=%.2g, AUROC %.2f (%d slow, %d sudden)",
      A3$diff_SD, A3$P, A3$AUROC, A3$slow, A3$sudden)
})

# ===================================================================================================== B. steroid use
safe("B", {
  cand <- c(Sys.getenv("GTEX_PROTECTED_PHENO"),
            list.files(c("raw", "data"), pattern = "Subject_Phenotypes.*\\.txt(\\.gz)?$", recursive = TRUE, full.names = TRUE))
  cand <- cand[nzchar(cand) & file.exists(cand)]
  if (!length(cand)) {
    wt(data.table(status = "not_available", note = "controlled-access GTEx subject phenotype file (dbGaP phs000424) not found"), "B_steroid_status.tsv")
    say("B. Controlled-access GTEx subject phenotypes not found (set GTEX_PROTECTED_PHENO or place the dbGaP file under raw/). Steroid analysis skipped.")
  } else {
    con <- if (grepl("\\.gz$", cand[1])) gzfile(cand[1]) else file(cand[1]); ln <- readLines(con); close(con)
    ph <- fread(text = ln[!grepl("^#", ln) & nzchar(ln)], na.strings = c("", "NA"))
    col <- if ("MHSTRDLT" %in% names(ph)) "MHSTRDLT" else grep("STRD|STEROID", names(ph), ignore.case = TRUE, value = TRUE)[1]
    idc <- intersect(c("SUBJID", "subject_id", "SUBJECT_ID"), names(ph))[1]
    if (is.na(col) || is.na(idc)) stop("steroid or subject column not found in ", basename(cand[1]))
    st <- setNames(suppressWarnings(as.numeric(ph[[col]])), as.character(ph[[idc]])); st[!st %in% c(0, 1)] <- NA
    say("B. Using %s, column %s: yes %d, no %d, unknown/missing %d", basename(cand[1]), col, sum(st == 1, na.rm = TRUE), sum(st == 0, na.rm = TRUE), sum(is.na(st)))
    L <- lapply(CORTEX, load_bulk)
    genes <- Reduce(intersect, lapply(L, function(x) colnames(x$L)))
    counts <- do.call(cbind, lapply(L, function(x) x$counts[genes, ])); lib <- unlist(lapply(L, function(x) x$lib)); names(lib) <- colnames(counts)
    S <- rbindlist(lapply(names(L), function(r) { s <- copy(L[[r]]$s); s[, region := r]; s }), fill = TRUE); S[, donor := as.character(individualID)]
    P <- S[hardy %in% c(2, 4)]; P <- P[complete.cases(P[, c(GBASE, intersect(COMP, names(P))), with = FALSE])]; P[, y := as.integer(hardy == 4)]
    vp <- vif_prune(P, GBASE); X0 <- design_of(P, c(GBASE, vp$keep))
    v <- voom(counts[, P$sample], X0, lib.size = lib[P$sample]); rho <- duplicateCorrelation(v, X0, block = P$donor)$consensus.correlation
    v <- voom(counts[, P$sample], X0, lib.size = lib[P$sample], block = P$donor, correlation = rho)
    rho <- duplicateCorrelation(v, X0, block = P$donor)$consensus.correlation; E <- v$E; W <- v$weights
    Z <- E; for (r in unique(P$region)) { j <- which(P$region == r); Z[, j] <- t(scale(t(E[, j]))) }; Z[!is.finite(Z)] <- 0
    fit_t <- function(idx) { X <- cbind(X0[idx, , drop = FALSE], hardy4 = P$y[idx]); X <- X[, apply(X, 2, var) > 0 | colnames(X) == "(Intercept)", drop = FALSE]
      eBayes(lmFit(E[, idx], X, weights = W[, idx], block = P$donor[idx], correlation = rho))$t[, "hardy4"] }
    donor_score <- function(tv) { s <- colSums(Z * tv) / sum(abs(tv)); tapply(lm.fit(X0, s)$residuals, P$donor, mean) }
    donors <- unique(P$donor); set.seed(20261222); fold <- setNames(sample(rep_len(1:5, length(donors))), donors)
    oof <- setNames(rep(NA_real_, length(donors)), donors)
    for (k in 1:5) { tr <- which(fold[P$donor] != k); sc <- donor_score(fit_t(tr)); te <- names(fold)[fold == k]; oof[te] <- sc[te] }
    D <- data.table(donor = donors, score = oof[donors], slow = P$y[match(donors, P$donor)], steroid = st[donors])
    D[, score := (score - mean(score[slow == 0])) / sd(score[slow == 0])]
    Dk <- D[!is.na(steroid)]
    boot_auc <- function(x, y) { a <- auroc(x, y); b <- replicate(2000, { i <- sample(length(y), replace = TRUE); if (length(unique(y[i])) < 2) NA else auroc(x[i], y[i]) })
      c(a, quantile(b, c(.025, .975), na.rm = TRUE)) }
    a_all <- boot_auc(D$score, D$slow); a_non <- with(Dk[steroid == 0], boot_auc(score, slow))
    e0 <- summary(lm(score ~ slow, Dk))$coefficients["slow", ]; e1 <- summary(lm(score ~ slow + steroid, Dk))$coefficients["slow", ]
    fk <- intersect(ens("FKBP5"), rownames(Z)); fz <- tapply(lm.fit(X0, Z[fk, ])$residuals, P$donor, mean)
    Dk[, fkbp5 := as.vector(scale(fz[donor]))]
    fk_by <- rbindlist(lapply(c(0, 1), function(h) { x <- Dk[slow == h]; if (length(unique(x$steroid)) < 2) return(NULL)
      cf <- summary(lm(fkbp5 ~ steroid, x))$coefficients["steroid", ]; data.table(hardy = if (h) 4 else 2, users = sum(x$steroid == 1), non_users = sum(x$steroid == 0), diff_SD = cf[1], P = cf[4]) }))
    B1 <- data.table(quantity = c("steroid use, slow (Hardy 4)", "steroid use, sudden natural (Hardy 2)", "AUROC all donors (95% CI)",
                                  "AUROC non-users (95% CI)", "slow - sudden, SD (P)", "slow - sudden adjusted for steroid use, SD (P)"),
                     value = c(sprintf("%d/%d", sum(Dk[slow == 1]$steroid), nrow(Dk[slow == 1])), sprintf("%d/%d", sum(Dk[slow == 0]$steroid), nrow(Dk[slow == 0])),
                               sprintf("%.2f (%.2f-%.2f)", a_all[1], a_all[2], a_all[3]), sprintf("%.2f (%.2f-%.2f)", a_non[1], a_non[2], a_non[3]),
                               sprintf("%+.2f (%.2g)", e0[1], e0[4]), sprintf("%+.2f (%.2g)", e1[1], e1[4])))
    wt(B1, "B1_steroid_summary.tsv"); wt(fk_by, "B2_FKBP5_by_steroid.tsv")
    for (i in seq_len(nrow(B1))) say("B1 %-50s %s", B1$quantity[i], B1$value[i])
    for (i in seq_len(nrow(fk_by))) with(fk_by[i], say("B2 FKBP5, users vs non-users within Hardy %d (%d vs %d): %+.2f SD, P=%.2g", hardy, users, non_users, diff_SD, P))
  }
})

# ===================================================================================================== C. unmasking, RNA
ad_label <- function(s, set) {
  co <- sub("__.*", "", set)
  if (co == "ROSMAP") { d <- add_dx(copy(s), "ROSMAP")$dx; return(fcase(d == "AD", 1L, d == "CT", 0L, default = NA_integer_)) }
  if (co == "Mayo") { d <- tolower(trimws(as.character(s$diagnosis))); return(fifelse(d %in% c("ad", "alzheimer disease", "alzheimer's disease"), 1L, fifelse(grepl("control", d), 0L, NA_integer_))) }
  cc <- first_col(s, "cerad"); if (is.na(cc)) stop(set, ": no CERAD column")
  x <- suppressWarnings(as.numeric(s[[cc]])); fcase(x %in% c(2, 3), 1L, x == 1, 0L, default = NA_integer_)   # MSBB coding: 1 normal, 2-3 AD
}
prep_set <- function(set) {
  B <- load_bulk(set); s <- copy(B$s); s[, ad := ad_label(s, set)]
  base <- intersect(c("age", "age_censored", "sex", "pmi", "RIN", "batch", "uniq_frac"), names(s))
  base <- base[sapply(base, function(b) length(unique(na.omit(s[[b]]))) > 1)]
  tech <- intersect(c("RIN", "uniq_frac", "batch"), base)
  s <- s[!is.na(ad) & complete.cases(s[, base, with = FALSE])]
  Z <- zcols(B$L[s$sample, ]); Xt <- design_of(s, tech)
  s[, sds := as.vector(scale(lm.fit(Xt, sig_score(Z, tsig))$residuals))]
  list(set = set, B = B, s = s, base = base, tech = tech, Z = Z, Xt = Xt)
}
ad_t <- function(d, extra = NULL, coef = "AD", outcome = d$s$ad) {
  X <- design_of(d$s, d$base); if (!is.null(extra)) X <- cbind(X, extra = extra); X <- cbind(X, AD = outcome)
  v <- voom(d$B$counts[, d$s$sample], X, lib.size = d$B$lib[d$s$sample]); f <- eBayes(lmFit(v, X))
  data.table(ensembl = rownames(f), t = f$t[, coef], logFC = f$coefficients[, coef], P = f$p.value[, coef])[, FDR := p.adjust(P, "BH")]
}
pairs15 <- function(TT) { cmb <- combn(names(TT), 2); sapply(seq_len(ncol(cmb)), function(j) { a <- TT[[cmb[1, j]]]; b <- TT[[cmb[2, j]]]
  g <- intersect(names(a), names(b)); cor(a[g], b[g], method = "spearman") }) }

RES <- list(); DS <- list()
safe("C", {
  for (set in AD_SETS) {
    if (!file.exists(file.path("data", set, "dge.rds"))) { say("C. %s: no data, skipped", set); next }
    ok <- safe(paste("C", set), {
      d <- prep_set(set); DS[[set]] <- d
      a0 <- ad_t(d); a1 <- ad_t(d, d$s$sds)
      ad_diff <- summary(lm(sds ~ ad, d$s))$coefficients["ad", ]
      RES[[set]] <- list(base = a0, adj = a1)
      say("C0 %s: AD %d, control %d; slow-death score AD - control %+.2f SD (P=%.2g); AD genes FDR<0.05: base %d -> adjusted %d (gained %d, lost %d)",
          set, sum(d$s$ad == 1), sum(d$s$ad == 0), ad_diff[1], ad_diff[4], sum(a0$FDR < .05), sum(a1$FDR < .05),
          sum(a1$FDR < .05 & a0$FDR >= .05), sum(a0$FDR < .05 & a1$FDR >= .05))
    })
  }
  if (length(RES) < 2) stop("fewer than two AD sets available")
  sets <- names(RES)
  C0 <- rbindlist(lapply(sets, function(s) { a0 <- RES[[s]]$base; a1 <- RES[[s]]$adj; d <- DS[[s]]
    data.table(set = s, AD = sum(d$s$ad == 1), control = sum(d$s$ad == 0), genes = nrow(a0), AD_genes_base = sum(a0$FDR < .05), AD_genes_adjusted = sum(a1$FDR < .05),
               gained = sum(a1$FDR < .05 & a0$FDR >= .05), lost = sum(a0$FDR < .05 & a1$FDR >= .05),
               r_AD_t_with_slow_death_t_base = cor(a0$t, tsig[a0$ensembl], use = "complete.obs"), r_AD_t_with_slow_death_t_adjusted = cor(a1$t, tsig[a1$ensembl], use = "complete.obs"),
               r_shift_with_slow_death_t = cor(a1$t - a0$t, tsig[a0$ensembl], use = "complete.obs")) }))
  wt(C0, "C0_AD_genes_by_set.tsv")

  # --- C1. random-signature null: is the gain larger than that of any covariate built the same way?
  T0 <- lapply(RES, function(x) setNames(x$base$t, x$base$ensembl)); T1 <- lapply(RES, function(x) setNames(x$adj$t, x$adj$ensembl))
  agr0 <- median(pairs15(T0)); agr1 <- median(pairs15(T1))
  perms <- lapply(seq_len(NRAND), function(b) { set.seed(10000 + b); setNames(sample(tsig), names(tsig)) })
  rnd <- mclapply(seq_len(NRAND), function(b) {
    TT <- list(); ng <- integer(0)
    for (s in sets) { d <- DS[[s]]; sc <- as.vector(scale(lm.fit(d$Xt, sig_score(d$Z, perms[[b]]))$residuals))
      a <- ad_t(d, sc); TT[[s]] <- setNames(a$t, a$ensembl); ng[s] <- sum(a$FDR < .05) }
    list(n = ng, agr = median(pairs15(TT))) }, mc.cores = WORKERS, mc.set.seed = TRUE)
  rnd <- rnd[!sapply(rnd, inherits, "try-error")]
  rn <- do.call(rbind, lapply(rnd, `[[`, "n")); ra <- sapply(rnd, `[[`, "agr")
  obs_gain <- C0$AD_genes_adjusted - C0$AD_genes_base; rnd_gain <- sweep(rn[, sets, drop = FALSE], 2, C0$AD_genes_base)
  C1 <- data.table(set = sets, observed_gain = obs_gain, random_median_gain = apply(rnd_gain, 2, median), random_95th = apply(rnd_gain, 2, quantile, .95),
                   P = sapply(seq_along(sets), function(i) (1 + sum(rnd_gain[, i] >= obs_gain[i])) / (1 + nrow(rnd_gain))))
  C1 <- rbind(C1, data.table(set = "cross-set agreement (median Spearman of AD t, all pairs)", observed_gain = agr1 - agr0, random_median_gain = median(ra - agr0),
                             random_95th = quantile(ra - agr0, .95), P = (1 + sum(ra - agr0 >= agr1 - agr0)) / (1 + length(ra))))
  wt(C1, "C1_gain_vs_random_signatures.tsv")
  say("C1 cross-set agreement of AD signatures: base %.3f -> adjusted %.3f (gain %+.3f); random signatures gain median %+.3f, 95th %+.3f, P=%.3g (%d random)",
      agr0, agr1, agr1 - agr0, C1[.N]$random_median_gain, C1[.N]$random_95th, C1[.N]$P, length(ra))
  for (i in seq_len(nrow(C1) - 1)) with(C1[i], say("C1 %s: AD genes gained %+d; random-signature median %+.0f (95th %+.0f), P=%.3g", set, observed_gain, random_median_gain, random_95th, P))

  # --- C2. do the unmasked genes replicate in the other sets?
  common <- Reduce(intersect, lapply(T1, names))
  meta_other <- function(TT, s) { o <- setdiff(names(TT), s); rowSums(sapply(o, function(x) TT[[x]][common])) / sqrt(length(o)) }
  C2 <- rbindlist(lapply(sets, function(s) {
    a0 <- RES[[s]]$base[ensembl %in% common]; a1 <- RES[[s]]$adj[match(a0$ensembl, ensembl)]
    mo <- setNames(meta_other(T1, s), common)[a0$ensembl]
    res <- list()
    for (kind in c("unmasked", "masked")) {
      sel <- if (kind == "unmasked") a1$FDR < .05 & a0$FDR >= .05 else a0$FDR < .05 & a1$FDR >= .05
      tt <- if (kind == "unmasked") a1$t else a0$t
      if (sum(sel) < 5) { res[[kind]] <- data.table(set = s, genes = kind, n = sum(sel), concordance = NA_real_, matched_null = NA_real_, P = NA_real_); next }
      conc <- mean(sign(tt[sel]) == sign(mo[sel]))
      pool <- which(!sel & a0$FDR >= .05 & a1$FDR >= .05); dec <- cut(abs(tt), quantile(abs(tt), 0:10 / 10), include.lowest = TRUE)
      need <- table(dec[sel]); nul <- replicate(1000, { i <- unlist(lapply(names(need)[need > 0], function(k) { cand <- pool[dec[pool] == k]
        if (!length(cand)) integer(0) else cand[sample.int(length(cand), need[[k]], replace = length(cand) < need[[k]])] }))
        mean(sign(tt[i]) == sign(mo[i])) })
      res[[kind]] <- data.table(set = s, genes = kind, n = sum(sel), concordance = conc, matched_null = mean(nul), P = (1 + sum(nul >= conc)) / 1001)
    }
    rbindlist(res) }))
  wt(C2, "C2_replication_of_unmasked_and_masked_genes.tsv")
  for (i in seq_len(nrow(C2))) with(C2[i], say("C2 %s %s genes: n=%d; sign concordance with the other sets %.2f (|t|-matched genes %.2f), P=%.3g", set, genes, n, concordance, matched_null, P))

  # --- C3. meta-analysis across sets (Stouffer on t)
  M0 <- rowSums(sapply(T0, function(x) x[common])) / sqrt(length(T0)); M1 <- rowSums(sapply(T1, function(x) x[common])) / sqrt(length(T1))
  q0 <- p.adjust(2 * pnorm(-abs(M0)), "BH"); q1 <- p.adjust(2 * pnorm(-abs(M1)), "BH")
  nsets_conc <- rowSums(sapply(T1, function(x) sign(x[common]) == sign(M1)))
  MT <- data.table(ensembl = common, symbol = sym(common), z_base = M0, FDR_base = q0, z_adjusted = M1, FDR_adjusted = q1,
                   sets_sign_concordant = nsets_conc, slow_death_t = tsig[common])
  MT[, status := fcase(FDR_adjusted < .05 & FDR_base >= .05, "unmasked", FDR_base < .05 & FDR_adjusted >= .05, "masked",
                       FDR_base < .05 & FDR_adjusted < .05, "both", default = "neither")]
  wt(MT[status != "neither"][order(status, -abs(z_adjusted))], "C3_meta_AD_genes_changed.tsv")
  say("C3 meta-analysis of %d sets (%d common genes): AD genes FDR<0.05 base %d -> adjusted %d; unmasked %d (median %d of %d sets sign-concordant), masked %d",
      length(T1), length(common), sum(q0 < .05), sum(q1 < .05), sum(MT$status == "unmasked"), as.integer(median(MT[status == "unmasked"]$sets_sign_concordant)), length(T1), sum(MT$status == "masked"))
  say("C3 top unmasked genes: %s", paste(head(MT[status == "unmasked"][order(-abs(z_adjusted)), sprintf("%s(%+.1f)", symbol, z_adjusted)], 30), collapse = ", "))
  say("C3 top masked genes: %s", paste(head(MT[status == "masked"][order(-abs(z_base)), sprintf("%s(%+.1f)", symbol, z_base)], 30), collapse = ", "))
  say("C3 slow-death t of masked vs unmasked genes (median |t|): masked %.2f, unmasked %.2f, all %.2f",
      median(abs(MT[status == "masked"]$slow_death_t), na.rm = TRUE), median(abs(MT[status == "unmasked"]$slow_death_t), na.rm = TRUE), median(abs(tsig[common]), na.rm = TRUE))

  # --- C4. gene sets
  safe("C4", {
    gdirs <- c("data", "raw", "resources", strsplit(Sys.getenv("GMT_DIRS"), ":")[[1]]); gdirs <- gdirs[nzchar(gdirs) & dir.exists(gdirs)]
    gmts <- list.files(gdirs, pattern = "\\.gmt$", recursive = TRUE, full.names = TRUE)
    GS <- list()
    for (g in gmts) for (l in strsplit(readLines(g), "\t")) if (length(l) > 3) GS[[l[1]]] <- unique(c(GS[[l[1]]], l[-(1:2)]))
    if (!length(GS) && requireNamespace("msigdbr", quietly = TRUE)) {
      get <- function(...) tryCatch(msigdbr::msigdbr(species = "Homo sapiens", ...), error = function(e) NULL)
      h <- get(collection = "H"); if (is.null(h)) h <- get(category = "H")
      b <- get(collection = "C5", subcollection = "GO:BP"); if (is.null(b)) b <- get(category = "C5", subcategory = "GO:BP")
      for (x in list(h, b)) if (!is.null(x)) GS <- c(GS, split(x$gene_symbol, x$gs_name))
    }
    if (!length(GS)) say("C4. No gene-set collection found (.gmt under data/raw/resources, or the msigdbr package); skipped.") else {
    ids <- lapply(GS, function(g) which(MT$symbol %in% g)); ids <- ids[lengths(ids) >= 15 & lengths(ids) <= 500]
    c0 <- cameraPR(setNames(MT$z_base, MT$ensembl), ids); c1 <- cameraPR(setNames(MT$z_adjusted, MT$ensembl), ids)
    G <- data.table(set = rownames(c1), genes = c1$NGenes, dir_adjusted = c1$Direction, FDR_adjusted = c1$FDR,
                    dir_base = c0[rownames(c1), "Direction"], FDR_base = c0[rownames(c1), "FDR"])
    G[, status := fcase(FDR_adjusted < .05 & FDR_base >= .05, "unmasked", FDR_base < .05 & FDR_adjusted >= .05, "masked", FDR_base < .05 & FDR_adjusted < .05, "both", default = "neither")]
    wt(G[status != "neither"][order(status, FDR_adjusted)], "C4_gene_sets_changed.tsv")
    say("C4 gene sets (%d tested): FDR<0.05 base %d -> adjusted %d; unmasked %d: %s", nrow(G), sum(G$FDR_base < .05), sum(G$FDR_adjusted < .05),
        sum(G$status == "unmasked"), paste(head(G[status == "unmasked"][order(FDR_adjusted), sprintf("%s %s", set, dir_adjusted)], 15), collapse = "; "))
    say("C4 masked gene sets: %s", paste(head(G[status == "masked"][order(FDR_base), sprintf("%s %s", set, dir_base)], 15), collapse = "; "))
    }
  })

  # --- C5. Braak stage in ROSMAP DLPFC (all individuals with Braak, not only AD and controls)
  safe("C5", {
    B <- load_bulk("ROSMAP__DLPFC"); s <- copy(B$s); bc <- first_col(s, "braak"); if (is.na(bc)) stop("no Braak column")
    s[, braak := suppressWarnings(as.numeric(get(bc)))]
    base <- intersect(c("age", "age_censored", "sex", "pmi", "RIN", "batch", "uniq_frac"), names(s))
    s <- s[!is.na(braak) & complete.cases(s[, base, with = FALSE])]; s[, ad := 0L]
    Z <- zcols(B$L[s$sample, ]); Xt <- design_of(s, intersect(c("RIN", "uniq_frac", "batch"), base))
    s[, sds := as.vector(scale(lm.fit(Xt, sig_score(Z, tsig))$residuals))]
    d <- list(B = B, s = s, base = base)
    b0 <- ad_t(d, outcome = s$braak); b1 <- ad_t(d, s$sds, outcome = s$braak)
    wt(data.table(n = nrow(s), genes_base = sum(b0$FDR < .05), genes_adjusted = sum(b1$FDR < .05), gained = sum(b1$FDR < .05 & b0$FDR >= .05),
                  lost = sum(b0$FDR < .05 & b1$FDR >= .05)), "C5_braak_ROSMAP.tsv")
    say("C5 ROSMAP DLPFC Braak stage (n=%d): genes FDR<0.05 base %d -> adjusted %d (gained %d, lost %d)", nrow(s), sum(b0$FDR < .05), sum(b1$FDR < .05),
        sum(b1$FDR < .05 & b0$FDR >= .05), sum(b0$FDR < .05 & b1$FDR >= .05))
  })
})

# ===================================================================================================== D. unmasking, metabolome
safe("D", {
  D1 <- list(); DM <- list()
  for (co in names(PAIR_SET)) {
    p <- paired(co, PAIR_SET[[co]], TRUE); s <- copy(p$s); ann <- fread(sprintf("data/metab/%s_annotation.tsv", co))
    s[, ad := ad_label(s, PAIR_SET[[co]])]; s[, sds := as.vector(scale(sig_score(zcols(p$G), tsig)))]
    terms <- c(setdiff(p$base, "dx"), p$comp$keep)
    outs <- list(AD = s$ad)
    bc <- first_col(s, "braak"); if (!is.na(bc)) outs$Braak <- suppressWarnings(as.numeric(s[[bc]]))
    mc <- first_col(s, "mmse"); if (!is.na(mc)) outs$MMSE <- suppressWarnings(as.numeric(s[[mc]]))
    nmc <- intersect(c("chemical_name", "CHEMICAL_NAME", "name", "biochemical", "BIOCHEMICAL"), names(ann))[1]
    for (o in names(outs)) {
      y <- outs[[o]]; keep <- !is.na(y); if (sum(keep) < 30 || length(unique(y[keep])) < 2) next
      X <- design_of(s[keep], terms); M <- p$M[keep, , drop = FALSE]
      f0 <- eBayes(lmFit(t(M), cbind(X, out = y[keep]))); f1 <- eBayes(lmFit(t(M), cbind(X, sds = s$sds[keep], out = y[keep])))
      q0 <- p.adjust(f0$p.value[, "out"], "BH"); q1 <- p.adjust(f1$p.value[, "out"], "BH")
      ci <- class_index(ann, colnames(M)); c0 <- cameraPR(f0$t[, "out"], ci); c1 <- cameraPR(f1$t[, "out"], ci)
      tab <- data.table(cohort = co, outcome = o, metabolite = colnames(M), name = if (!is.na(nmc)) ann[[nmc]][match(colnames(M), ann$metabolite)] else NA_character_,
                        sub_pathway = ann$sub_pathway[match(colnames(M), ann$metabolite)], t_base = f0$t[, "out"], FDR_base = q0, t_adjusted = f1$t[, "out"], FDR_adjusted = q1)
      tab[, status := fcase(FDR_adjusted < .05 & FDR_base >= .05, "unmasked", FDR_base < .05 & FDR_adjusted >= .05, "masked", FDR_base < .05 & FDR_adjusted < .05, "both", default = "neither")]
      DM[[paste(co, o)]] <- tab
      cls <- data.table(class = rownames(c1), FDR_adjusted = c1$FDR, dir = c1$Direction, FDR_base = c0[rownames(c1), "FDR"])
      D1[[length(D1) + 1]] <- data.table(cohort = co, outcome = o, n = sum(keep), metabolites_base = sum(q0 < .05), metabolites_adjusted = sum(q1 < .05),
        unmasked = sum(tab$status == "unmasked"), masked = sum(tab$status == "masked"),
        classes_unmasked = paste(cls[FDR_adjusted < .05 & FDR_base >= .05, sprintf("%s %s", class, dir)], collapse = "; "),
        classes_masked = paste(cls[FDR_base < .05 & FDR_adjusted >= .05, class], collapse = "; "))
      say("D %s %s (n=%d): metabolites FDR<0.05 base %d -> adjusted %d (unmasked %d, masked %d). Unmasked: %s", co, o, sum(keep), sum(q0 < .05), sum(q1 < .05),
          sum(tab$status == "unmasked"), sum(tab$status == "masked"), paste(head(tab[status == "unmasked"][order(-abs(t_adjusted)), sprintf("%s [%s]", fifelse(is.na(name), metabolite, name), sub_pathway)], 12), collapse = "; "))
      say("D %s %s masked: %s", co, o, paste(head(tab[status == "masked"][order(-abs(t_base)), sprintf("%s [%s]", fifelse(is.na(name), metabolite, name), sub_pathway)], 12), collapse = "; "))
    }
  }
  wt(rbindlist(D1), "D1_metabolome_summary.tsv"); wt(rbindlist(DM)[status != "neither"], "D2_metabolites_changed.tsv")
  # cross-cohort replication of metabolites unmasked for AD, matched by name
  r <- DM[["ROSMAP AD"]]; m <- DM[["Mayo AD"]]
  if (!is.null(r) && !is.null(m) && any(!is.na(r$name))) {
    mm <- merge(r[, .(key = tolower(name), status, tR = t_adjusted)], m[, .(key = tolower(name), tM = t_adjusted, status_M = status)], by = "key")
    for (k in c("unmasked", "masked")) { x <- mm[status == k]; if (nrow(x) >= 3) say("D replication of ROSMAP %s AD metabolites in Mayo (by name, n=%d): sign concordance %.2f", k, nrow(x), mean(sign(x$tR) == sign(x$tM))) }
  }
})

writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
say("finished %s", format(Sys.time()))
