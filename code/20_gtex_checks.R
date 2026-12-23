#!/usr/bin/env Rscript
# 20_gtex_checks.R - two checks on the GTEx result (run 2a).
#
# D. Composition scores and mode of death: are the seven marker-gene composition scores different between slow and fast
#    natural death? (limma on the scores, donor as block, same covariates as S2B without composition.) If the scores move
#    with mode of death, do the marker genes of each group shift together (as a true change in cell proportion would make
#    them do) or unevenly? Reported: median and IQR of the slow-death t of each group's markers, in the model WITHOUT
#    composition covariates, against the genome-wide median.
# E. Negative control redesigned: Y-linked genes tested in males only, alongside their X-linked homologs; XIST in females only.
# Run from ~/pmbrain:  Rscript code/20_gtex_checks.R
source("code/lib_r1.R")
OUT <- "results/run2a/gtex_checks"; say <- reporter(OUT)
CORTEX <- c(BA9 = "GTEx__Brain_Frontal_Cortex_BA9", Cortex = "GTEx__Brain_Cortex", BA24 = "GTEx__Brain_Anterior_cingulate_cortex_BA24")
ann_g <- fread("data/genes/gene_annotation.tsv", na.strings = "")
L <- lapply(CORTEX, load_bulk)
genes <- Reduce(intersect, lapply(L, function(x) colnames(x$L)))
counts <- do.call(cbind, lapply(L, function(x) x$counts[genes, ]))
lib <- unlist(lapply(L, function(x) x$lib)); names(lib) <- colnames(counts)
S <- rbindlist(lapply(names(L), function(r) L[[r]]$s[, region := r]), fill = TRUE); S[, donor := as.character(individualID)]
base <- c("region", "age_group", "sex", "RIN", "ischaemic_time", "extraction", "uniq_frac", "centre")
P <- S[hardy %in% c(2, 4)]; P <- P[complete.cases(P[, c(base, COMP), with = FALSE])]; P[, y := as.integer(hardy == 4)]
stopifnot(identical(P$sample, P$sample[!duplicated(P$sample)]))
fit_group <- function(D, terms) {
  X <- cbind(design_of(D, terms), hardy4 = D$y)
  v <- voom(counts[, D$sample], X, lib.size = lib[D$sample])
  r <- duplicateCorrelation(v, X, block = D$donor)$consensus.correlation
  v <- voom(counts[, D$sample], X, lib.size = lib[D$sample], block = D$donor, correlation = r)
  list(fit = eBayes(lmFit(v, X, block = D$donor, correlation = r)), rho = r)
}

# ---------------------------------------------------------------- D1: composition scores vs mode of death
X <- cbind(design_of(P, base), hardy4 = P$y)
Sc <- t(as.matrix(P[, COMP, with = FALSE])); colnames(Sc) <- P$sample
Sc <- t(scale(t(Sc)))                                                  # each score in SD units
r <- duplicateCorrelation(Sc, X, block = P$donor)$consensus.correlation
f <- lmFit(Sc, X, block = P$donor, correlation = r)
ct <- coef(f)[, "hardy4"]; se <- f$stdev.unscaled[, "hardy4"] * f$sigma; tv <- ct / se; pv <- 2 * pt(-abs(tv), f$df.residual)
D1 <- data.table(group = COMP, slow_minus_fast_SD = ct, t = tv, P = pv, FDR = p.adjust(pv, "BH"))
fwrite(D1, file.path(OUT, "D1_composition_scores_vs_hardy.tsv"), sep = "\t")
say("D1 composition scores, slow vs fast death (SD units, donor-blocked, covariates without composition): %s",
    paste(sprintf("%s %+.2f (P=%.2g)", D1$group, D1$slow_minus_fast_SD, D1$P), collapse = " | "))

# ---------------------------------------------------------------- D2: do the marker genes of each group shift together?
nc <- fit_group(P, base); tn <- nc$fit$t[, "hardy4"]
mk <- fread("results/03c_mgp/markers_used.tsv")[set %in% CORTEX]
D2 <- rbindlist(lapply(COMP, function(k) { g <- intersect(unique(mk[group == k, gene]), names(tn))
  data.table(group = k, markers = length(g), median_t = median(tn[g]), q25 = quantile(tn[g], .25), q75 = quantile(tn[g], .75),
             share_positive = mean(tn[g] > 0)) }))
fwrite(D2, file.path(OUT, "D2_marker_shifts.tsv"), sep = "\t")
say("D2 slow-death t of marker genes in the model WITHOUT composition (genome-wide median %.2f): %s", median(tn),
    paste(sprintf("%s median %+.2f [IQR %+.2f, %+.2f], %.0f%% positive (n=%d)", D2$group, D2$median_t, D2$q25, D2$q75, 100 * D2$share_positive, D2$markers), collapse = " | "))
say("   reading: a true proportion change shifts a group's markers together (narrow IQR on one side of 0); a state effect on")
say("   some marker genes gives a wide spread around the genome-wide median.")

# ---------------------------------------------------------------- E: negative control, sex-stratified
YX <- data.table(y = c("DDX3Y", "USP9Y", "KDM5D", "EIF1AY", "ZFY", "UTY", "RPS4Y1", "NLGN4Y", "TXLNGY"),
                 x = c("DDX3X", "USP9X", "KDM5C", "EIF1AX", "ZFX", "KDM6A", "RPS4X", "NLGN4X", "TXLNG"))
sym <- ann_g$symbol[match(genes, ann_g$ensembl)]
tsym <- function(fit, s) { i <- match(s, sym); out <- rep(NA_real_, length(s)); ok <- !is.na(i) & genes[i] %in% rownames(fit$t)
  out[ok] <- fit$t[genes[i[ok]], "hardy4"]; out }
pmale <- fit_group(P[sex == "male"], setdiff(c(base, COMP), "sex"))
pfem <- fit_group(P[sex == "female"], setdiff(c(base, COMP), "sex"))
E <- YX[, .(y, t_y_males = tsym(pmale$fit, y), x, t_x_males = tsym(pmale$fit, x), t_x_females = tsym(pfem$fit, x))]
fwrite(E, file.path(OUT, "E_sex_chromosome_control.tsv"), sep = "\t")
xi <- tsym(pfem$fit, "XIST")
say("E males only (n=%d donors): Y genes t: %s", uniqueN(P[sex == "male", donor]), paste(sprintf("%s %+.2f", E$y, E$t_y_males), collapse = ", "))
say("E males only: X homologs t: %s", paste(sprintf("%s %+.2f", E$x, E$t_x_males), collapse = ", "))
say("E females only (n=%d donors): XIST t %+.2f; X homologs t: %s", uniqueN(P[sex == "female", donor]), xi, paste(sprintf("%s %+.2f", E$x, E$t_x_females), collapse = ", "))
say("E reading: if Y genes respond in males like their X homologs, they are ordinary state-responsive genes; if only Y genes")
say("   move in the pooled model and not within males, the pooled signal was a modelling artefact of near-zero female values.")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
