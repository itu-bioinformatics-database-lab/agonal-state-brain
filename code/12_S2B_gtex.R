#!/usr/bin/env Rscript
# 12_S2B_gtex.R - S2 route B: the transcriptomic trace of mode of death (GTEx), and its convergence with the metabolome.
#
# Data: GTEx v8, three neocortical regions. Primary contrast: slow natural death (Hardy 4) vs fast natural death (Hardy 2).
# Model: limma-voom, expression ~ Hardy + region + age group + sex + RIN + ischaemic time + RNA extraction + mapping rate
# + collection centre + VIF-pruned composition scores; donor as block (duplicateCorrelation). voom weights and the
# within-donor correlation are estimated once without the Hardy label.
# Signature (threshold-free): score of a sample = sum over genes of t_g * z_g / sum |t_g|, with t from training donors and
# z the within-region standardized expression; residualized on covariates (label-free); averaged per donor.
# Held-out validation: 5 x repeated 5-fold donor-level CV -> out-of-fold AUROC (bootstrap CI); whole-procedure permutation
# null (labels permuted among donors within age groups). voom weights, standardization and score residualization are
# fitted on training samples only; the within-donor correlation is re-estimated in every outer fold of the main CV.
# Convergence (H2): the full-data GTEx signature applied unchanged to AMP-AD paired samples; metabolites ~ signature score
# + covariates (limma); metabolite sub-pathways ranked by the resulting t (cameraPR); correlation with the S2A axis.
# Run from ~/pmbrain:  Rscript code/12_S2B_gtex.R [n_permutations]   (default 200)
source("code/lib_r1.R")
args <- commandArgs(trailingOnly = TRUE); NPERM <- if (length(args)) as.integer(args[1]) else 200L
RNGkind("L'Ecuyer-CMRG"); set.seed(20261019)
OUT <- "results/run1/S2B_gtex"; say <- reporter(OUT)
CORTEX <- c(BA9 = "GTEx__Brain_Frontal_Cortex_BA9", Cortex = "GTEx__Brain_Cortex", BA24 = "GTEx__Brain_Anterior_cingulate_cortex_BA24")
ann_g <- fread("data/genes/gene_annotation.tsv", na.strings = "")
SETS <- list(glucocorticoid = c("FKBP5", "TSC22D3", "ZBTB16", "PER1", "KLF9", "DDIT4", "SGK1", "KLF15", "ERRFI1", "DUSP1", "CDKN1C", "MT2A"),
             fasting_FAO = c("PDK4", "ANGPTL4", "PLIN2", "CPT1A", "HMGCS2", "CPT2", "ACADVL", "ACADM", "HADHA", "ACOX1", "SLC25A20", "ACSL1", "ETFDH", "LPL"),
             hypoxia = c("VEGFA", "ADM", "BNIP3", "SLC2A1", "PGK1", "LDHA", "CA9", "ANKRD37", "EGLN3", "P4HA1", "NDRG1", "PFKFB3", "BHLHE40", "ERO1A"),
             AMS7_draft = c("PDK4", "ANGPTL4", "PLIN2", "CPT1A", "TXNIP", "KLF15", "HMGCS2"))
SEXG <- c("XIST", "RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY", "NLGN4Y", "TXLNGY")

# ---------------------------------------------------------------- data
L <- lapply(CORTEX, load_bulk)
genes <- Reduce(intersect, lapply(L, function(x) colnames(x$L)))
counts <- do.call(cbind, lapply(L, function(x) x$counts[genes, ]))
lib <- unlist(lapply(L, function(x) x$lib)); names(lib) <- colnames(counts)
S <- rbindlist(lapply(names(L), function(r) L[[r]]$s[, region := r]), fill = TRUE)
S[, donor := as.character(individualID)]
base <- c("region", "age_group", "sex", "RIN", "ischaemic_time", "extraction", "uniq_frac", "centre")
P <- S[hardy %in% c(2, 4)]; P <- P[complete.cases(P[, c(base, intersect(COMP, names(P))), with = FALSE])]
P[, y := as.integer(hardy == 4)]
vp <- vif_prune(P, base); TERMS <- c(base, vp$keep)
X0 <- design_of(P, TERMS)
v <- voom(counts[, P$sample], X0, lib.size = lib[P$sample])
rho <- duplicateCorrelation(v, X0, block = P$donor)$consensus.correlation
v <- voom(counts[, P$sample], X0, lib.size = lib[P$sample], block = P$donor, correlation = rho)
rho <- duplicateCorrelation(v, X0, block = P$donor)$consensus.correlation
E <- v$E                                                              # log2 CPM: per-sample transform, no information shared
donors <- unique(P$donor); dlab <- tapply(P$y, P$donor, `[`, 1)[donors]; dage <- tapply(as.character(P$age_group), P$donor, `[`, 1)[donors]
say("GTEx cortex, Hardy 4 vs 2: %d samples, %d donors (slow %d, fast %d); genes %d; composition kept: %s; within-donor correlation (all data, label-free) %.3f",
    nrow(P), length(donors), sum(dlab == 1), sum(dlab == 0), length(genes), paste(vp$keep, collapse = ","), rho)

# In-fold rules: voom weights, within-region standardization and covariate residualization of the score are fitted on
# training samples only and applied to test samples. The within-donor correlation is a label-free nuisance parameter:
# re-estimated inside every outer fold of the main CV, and fixed to the all-data value in permutations (compute limit).
fit_t <- function(idx, yv, r = rho) {
  X <- cbind(X0[idx, , drop = FALSE], hardy4 = yv[idx]); X <- X[, apply(X, 2, var) > 0 | colnames(X) == "(Intercept)", drop = FALSE]
  vt <- voom(counts[, P$sample[idx]], X, lib.size = lib[P$sample[idx]], block = P$donor[idx], correlation = r)
  eBayes(lmFit(vt, X, block = P$donor[idx], correlation = r))$t[, "hardy4"]
}
infold_rho <- function(idx) { X <- X0[idx, , drop = FALSE]; X <- X[, apply(X, 2, var) > 0 | colnames(X) == "(Intercept)", drop = FALSE]
  vt <- voom(counts[, P$sample[idx]], X, lib.size = lib[P$sample[idx]]); duplicateCorrelation(vt, X, block = P$donor[idx])$consensus.correlation }
donor_score <- function(tv, tr, te) {
  zs <- function(j, ref) { out <- E[, j, drop = FALSE]
    for (r in unique(P$region[j])) { jj <- j[P$region[j] == r]; rr <- ref[P$region[ref] == r]
      mu <- rowMeans(E[, rr, drop = FALSE]); sdv <- apply(E[, rr, drop = FALSE], 1, sd); sdv[!is.finite(sdv) | sdv == 0] <- 1
      out[, match(jj, j)] <- (E[, jj, drop = FALSE] - mu) / sdv }
    out[!is.finite(out)] <- 0; out }
  str <- colSums(zs(tr, tr) * tv) / sum(abs(tv)); ste <- colSums(zs(te, tr) * tv) / sum(abs(tv))
  Xtr <- X0[tr, , drop = FALSE]; cf <- qr.coef(qr(Xtr), str); cf[is.na(cf)] <- 0
  tapply(ste - X0[te, , drop = FALSE] %*% cf, P$donor[te], mean)
}
strat <- function(lab, k, seed) { set.seed(seed); f <- setNames(integer(length(lab)), names(lab))
  for (st in unique(paste(lab, dage[names(lab)]))) { m <- which(paste(lab, dage[names(lab)]) == st); f[m] <- sample(rep_len(seq_len(k), length(m))) }; f }
cv_once <- function(lab, seed, rho_infold = FALSE) {
  yv <- lab[P$donor]; fo <- strat(lab, 5, seed); oof <- setNames(rep(NA_real_, length(lab)), names(lab)); rhos <- numeric(5)
  for (k in 1:5) {
    trd <- names(fo)[fo != k]; ted <- names(fo)[fo == k]; stopifnot(!length(intersect(trd, ted)))        # donor-level isolation
    tr <- which(P$donor %in% trd); te <- which(P$donor %in% ted)
    rhos[k] <- if (rho_infold) infold_rho(tr) else rho
    oof[ted] <- donor_score(fit_t(tr, yv, rhos[k]), tr, te)[ted]
  }
  list(oof = oof, auc = auroc(oof, lab), rho = rhos)
}

# ---------------------------------------------------------------- held-out validation and permutation null
NREP <- as.integer(Sys.getenv("S2B_REPEATS", "5"))                        # default 5; smaller only for quick local tests
reps <- mclapply(seq_len(NREP), function(r) cv_once(dlab, 200 + r, rho_infold = TRUE), mc.cores = min(NCORES, NREP))
say("within-donor correlation re-estimated in each outer training fold: %.3f-%.3f (all data %.3f)", min(sapply(reps, `[[`, "rho")), max(sapply(reps, `[[`, "rho")), rho)
oof <- rowMeans(sapply(reps, `[[`, "oof")); auc <- auroc(oof, dlab)
boot <- replicate(as.integer(Sys.getenv("S2B_BOOT", "2000")), { b <- sample(donors, replace = TRUE); auroc(oof[b], dlab[b]) })
perm <- function() { l <- dlab; for (a in unique(dage)) { m <- which(dage == a); l[m] <- sample(l[m]) }; l }
pa <- unlist(mclapply(seq_len(NPERM), function(b) { set.seed(300 + b); cv_once(perm(), 201)$auc }, mc.cores = NCORES))
obs1 <- cv_once(dlab, 201)$auc                                          # same scheme as the permutations (fixed rho, seed 201)
pp <- (1 + sum(pa >= obs1)) / (1 + length(pa))
reg <- sapply(names(CORTEX), function(r) { d <- unique(P[region == r, donor]); auroc(oof[d], dlab[d]) })
say("HELD-OUT AUROC (slow vs fast natural death, donor level): %.3f (95%% CI %.3f-%.3f); permutation P = %.3g (%d permutations; null 95th %.3f); per region: %s",
    auc, quantile(boot, .025), quantile(boot, .975), pp, NPERM, quantile(pa, .95), paste(sprintf("%s %.2f", names(reg), reg), collapse = ", "))
fwrite(data.table(donor = donors, slow_death = dlab, oof_score = oof), file.path(OUT, "S2B_oof_donor_scores.tsv"), sep = "\t")

# ---------------------------------------------------------------- full-data signature, gene sets, negative control, sensitivity
XF <- cbind(X0, hardy4 = P$y); vf <- voom(counts[, P$sample], XF, lib.size = lib[P$sample], block = P$donor, correlation = rho)
ff <- eBayes(lmFit(vf, XF, block = P$donor, correlation = rho))
tt <- topTable(ff, coef = "hardy4", number = Inf, sort.by = "none"); tt$ensembl <- rownames(tt); tt$symbol <- ann_g$symbol[match(tt$ensembl, ann_g$ensembl)]
fwrite(as.data.table(tt)[order(P.Value)], file.path(OUT, "S2B_signature_full_DE.tsv"), sep = "\t")
tsig <- setNames(tt$t, tt$ensembl)
say("FULL-DATA DE (slow vs fast): FDR<0.05 genes %d (up %d, down %d); top up: %s", sum(tt$adj.P.Val < .05), sum(tt$adj.P.Val < .05 & tt$t > 0),
    sum(tt$adj.P.Val < .05 & tt$t < 0), paste(head(tt$symbol[order(-tt$t)], 12), collapse = ", "))
gi <- lapply(SETS, function(s) which(tt$symbol %in% s)); cg <- cameraPR(tsig, gi)
say("GENE SETS (cameraPR): %s", paste(sprintf("%s %s P=%.2g", rownames(cg), cg$Direction, cg$PValue), collapse = " | "))
nc <- tt[tt$symbol %in% SEXG, ]
say("NEGATIVE CONTROL sex-chromosome genes: min P = %.2g over %d genes (expect no association)", min(nc$P.Value), nrow(nc))
sens <- function(terms, D, label) { X <- design_of(D, terms); vv <- voom(counts[, D$sample], X, lib.size = lib[D$sample])
  r2 <- duplicateCorrelation(vv, X, block = D$donor)$consensus.correlation
  f <- eBayes(lmFit(vv, cbind(X, hardy4 = D$y), block = D$donor, correlation = r2)); t2 <- f$t[, "hardy4"]; g <- intersect(names(t2), names(tsig))
  say("  SENSITIVITY %-40s r(t, primary) = %.2f", label, cor(t2[g], tsig[g])) }
sens(setdiff(TERMS, c("RIN", "ischaemic_time")), P, "without RIN and ischaemic time")
sens(setdiff(TERMS, vp$keep), P, "without composition")
others <- setdiff(grep("^GTEx__", basename(list.dirs("data", recursive = FALSE)), value = TRUE), CORTEX)
for (set in others) { B <- load_bulk(set); D <- B$s[hardy %in% c(2, 4)]; D <- D[complete.cases(D[, .(RIN, ischaemic_time, uniq_frac, age_group, sex)])]
  if (nrow(D) < 30) next; D[, y := as.integer(hardy == 4)]
  X <- design_of(D, c("age_group", "sex", "RIN", "ischaemic_time", "uniq_frac")); vv <- voom(B$counts[, D$sample], X, lib.size = B$lib[D$sample])
  t2 <- eBayes(lmFit(vv, cbind(X, hardy4 = D$y)))$t[, "hardy4"]; g <- intersect(names(t2), names(tsig))
  say("  OTHER REGION %-40s n=%d r(t, cortex) = %.2f", sub("GTEx__Brain_", "", set), nrow(D), cor(t2[g], tsig[g])) }

# ---------------------------------------------------------------- convergence: GTEx signature in AMP-AD metabolomes; S2A axis
s2a <- if (file.exists("results/run1/S2A_shared_axis/S2A_C1_weights.rds")) readRDS("results/run1/S2A_shared_axis/S2A_C1_weights.rds") else NULL
for (co in c("ROSMAP", "Mayo")) {
  p <- paired(co, if (co == "ROSMAP") "ROSMAP__DLPFC" else "Mayo__TCX", TRUE)
  g <- intersect(colnames(p$G), names(tsig)); Gz <- zcols(p$G[, g])
  sc <- as.vector(Gz %*% tsig[g] / sum(abs(tsig[g])))
  f <- eBayes(lmFit(t(p$M), cbind(p$X, sig = sc))); tm <- f$t[, "sig"]
  ann <- fread(sprintf("data/metab/%s_annotation.tsv", co)); sub <- ann$sub_pathway[match(names(tm), ann$metabolite)]
  idx <- split(seq_along(tm), sub); idx <- idx[lengths(idx) >= 5]; cm <- cameraPR(tm, idx); cm$sub_pathway <- rownames(cm)
  fwrite(as.data.table(cm)[order(PValue)], file.path(OUT, sprintf("S2B_%s_metabolite_classes_vs_GTEx_signature.tsv", co)), sep = "\t")
  fwrite(data.table(metabolite = names(tm), t = tm, p = f$p.value[, "sig"], q = p.adjust(f$p.value[, "sig"], "BH"), sub_pathway = sub), file.path(OUT, sprintf("S2B_%s_metabolites_vs_GTEx_signature.tsv", co)), sep = "\t")
  top <- as.data.table(cm)[order(PValue)][1:min(6, nrow(cm))]
  fao <- grepl("carnitine|ketone", rownames(cm), ignore.case = TRUE)
  say("H2 [%s] n=%d: metabolites associated with the GTEx signature at FDR<0.05: %d of %d; top classes: %s", co, nrow(p$M), sum(p.adjust(f$p.value[, "sig"], "BH") < .05), length(tm),
      paste(sprintf("%s %s FDR=%.2g", top$sub_pathway, top$Direction, top$FDR), collapse = " | "))
  if (any(fao)) say("H2 [%s] fatty-acid-oxidation classes (acylcarnitines, ketone bodies): %s", co,
                    paste(sprintf("%s %s P=%.2g rank %d/%d", rownames(cm)[fao], cm$Direction[fao], cm$PValue[fao], match(rownames(cm)[fao], rownames(cm)[order(cm$PValue)]), nrow(cm)), collapse = " | "))
  if (!is.null(s2a)) { u <- s2a[[co]]$u; gg <- intersect(names(u), names(tsig))
    say("CONVERGENCE [%s]: correlation of S2A axis gene weights with GTEx slow-death t: r = %.2f (%d genes)", co, cor(u[gg], tsig[gg]), length(gg)) }
}
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
