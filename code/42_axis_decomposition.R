#!/usr/bin/env Rscript
# 42_axis_decomposition.R - which parts of the S2A metabolic axis carry the terminal state, which carry disease? (run 4)
#
# Background (run 3): the data-driven S2A axis is associated with AD in both cohorts, whereas the acylcarnitine mean and
# the GTEx-anchored transcriptomic proxy are not; proxy and axis agree only weakly (rho 0.31 / 0.20).
# Terminal-state reference throughout: the transcriptomic proxy = GTEx slow-death signature score in the same brain
# sample, residualized on technical covariates (from RNA, independent of the metabolome).
# A. Block decomposition. The axis score is split into additive blocks by metabolite class (acylcarnitines; branched-chain
#    amino acids; phosphatidylcholines + phosphatidylethanolamines; other lipids; all other metabolites); block score =
#    sum over the block of weight x standardized metabolite, so the blocks add up exactly to the axis. Per block: share of
#    axis variance (covariance with the axis / axis variance), Spearman with the proxy, and disease associations
#    (AD vs control, Braak, MMSE or Thal; adjusted for age, censoring, sex, PMI).
# B. Metabolite level. For every metabolite: partial correlation with the proxy (adjusted for age, censoring, sex, PMI,
#    diagnosis) and its AD t (adjusted for age, censoring, sex, PMI). Agreement of the two rankings across metabolites, and
#    the metabolite classes leading each ranking (cameraPR).
# C. A GTEx-anchored metabolic state score, learned without disease labels and tested out of sample. Metabolite weights =
#    t of metabolite ~ proxy + age + censoring + sex + PMI + diagnosis, learned in one cohort and applied to the other
#    (metabolites mapped between cohorts), and also cross-fitted within each cohort (5 folds). The score is then tested
#    against the proxy (validation) and against AD, Braak, MMSE or Thal.
# PRE-SPECIFIED READING (written before running):
#   proxy-linked blocks (e.g. acylcarnitines) differ from AD-linked blocks, metabolite rankings agree weakly, and the
#       GTEx-anchored score tracks the proxy out of sample but not AD -> the axis mixes a terminal-state component with a
#       separable disease component; the paper defines the terminal metabolic state by the GTEx-anchored score
#   the same blocks carry both, and the anchored score is AD-associated -> terminal state and disease are entangled in
#       these cohorts; the paper reports them as not separable with these data
# Run from ~/pmbrain:  Rscript code/42_axis_decomposition.R
source("code/lib_r1.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(20261104)
OUT <- "results/run4/axis_decomposition"; say <- reporter(OUT)
de <- fread("results/run1/S2B_gtex/S2B_signature_full_DE.tsv"); tsig <- setNames(de$t, de$ensembl)
W <- readRDS("results/run1/S2A_shared_axis/S2A_C1_weights.rds")
sig_score <- function(Z, tv) { g <- intersect(colnames(Z), names(tv)); as.vector(Z[, g] %*% tv[g]) / sum(abs(tv[g])) }
std <- function(x) as.vector(scale(x))
block_of <- function(sub, sup) fcase(grepl("Acyl Carnitine", sub), "acylcarnitines",
                                     grepl("Leucine, Isoleucine and Valine", sub), "branched-chain amino acids",
                                     grepl("Phosphatidylcholine|Phosphatidylethanolamine", sub), "PC and PE",
                                     sup %in% "Lipid", "other lipids", default = "all other")
disease_label <- function(s, co) {
  if (co == "ROSMAP") return(add_dx(copy(s), "ROSMAP")$dx)
  d <- tolower(as.character(s$diagnosis)); fcase(grepl("^ad$|alzheimer", d), "AD", grepl("control|^ct$|^ctrl$", d), "CT", default = "other")
}
dis_tests <- function(y, s, co) {                                    # y: standardized score named by individualID
  base <- intersect(c("age", "age_censored", "sex", "pmi"), names(s)); D <- copy(s); D[, y := y[as.character(individualID)]]
  outs <- if (co == "ROSMAP") c(AD = "AD", Braak = "braaksc", MMSE = "cts_mmse30_lv") else c(AD = "AD", Braak = "Braak", Thal = "Thal")
  rbindlist(lapply(names(outs), function(o) {
    E <- copy(D); if (o == "AD") { E <- E[dis %in% c("AD", "CT")]; E[, v := as.integer(dis == "AD")] } else { if (!outs[[o]] %in% names(E)) return(NULL); E[, v := std(suppressWarnings(as.numeric(get(outs[[o]]))))] }
    E <- E[complete.cases(E[, c("y", "v", base), with = FALSE])]; if (nrow(E) < 30) return(NULL)
    f <- lm(as.formula(paste("y ~ v +", paste(base, collapse = " + "))), E)
    data.table(variable = o, n = nrow(E), beta = coef(f)["v"], P = summary(f)$coefficients["v", 4]) }))
}
DAT <- list()
for (co in c("ROSMAP", "Mayo")) {
  p <- paired(co, if (co == "ROSMAP") "ROSMAP__DLPFC" else "Mayo__TCX", TRUE); s <- copy(p$s); s[, dis := disease_label(s, co)]
  tech <- intersect(c("RIN", "batch", "uniq_frac"), names(s))
  B <- load_bulk(if (co == "ROSMAP") "ROSMAP__DLPFC" else "Mayo__TCX"); Zb <- zcols(B$L[s$sample, ])
  s[, proxy := std(lm.fit(design_of(s, tech), sig_score(Zb, tsig))$residuals)]
  am <- fread(sprintf("data/metab/%s_annotation.tsv", co)); Yz <- zcols(p$M); rownames(Yz) <- as.character(s$individualID)
  DAT[[co]] <- list(s = s, Yz = Yz, am = am)
}

# ================================================================ A. block decomposition of the axis
TA <- list()
for (co in names(DAT)) {
  x <- DAT[[co]]; w <- W[[co]]$v; w <- w[names(w) %in% colnames(x$Yz)]
  blk <- block_of(x$am$sub_pathway[match(names(w), x$am$metabolite)], x$am$super_pathway[match(names(w), x$am$metabolite)])
  acyl <- rowMeans(x$Yz[, intersect(x$am[grepl("Acyl Carnitine", sub_pathway), metabolite], colnames(x$Yz)), drop = FALSE])
  axis <- as.vector(x$Yz[, names(w)] %*% w); sgn <- sign(cor(axis, acyl)); axis <- sgn * axis
  prox <- setNames(x$s$proxy, x$s$individualID)
  for (b in c("full axis", sort(unique(blk)))) {
    sc <- if (b == "full axis") axis else sgn * as.vector(x$Yz[, names(w)[blk == b], drop = FALSE] %*% w[blk == b])
    names(sc) <- rownames(x$Yz)
    if (sd(sc) < 1e-12) { say("   %s block '%s': all axis weights are zero, skipped", co, b); next }
    share <- if (b == "full axis") 1 else cov(sc, axis) / var(axis)
    dt <- dis_tests(setNames(std(sc), names(sc)), x$s, co)
    TA[[length(TA) + 1]] <- data.table(cohort = co, block = b, n_metabolites = if (b == "full axis") length(w) else sum(blk == b), share_of_axis_variance = share,
                                       rho_proxy = cor(sc, prox[names(sc)], method = "spearman"), P_proxy = cor.test(sc, prox[names(sc)], method = "spearman", exact = FALSE)$p.value,
                                       if (nrow(dt)) dcast(dt, . ~ variable, value.var = c("beta", "P"))[, -1] else NULL)
  }
}
TA <- rbindlist(TA, fill = TRUE); fwrite(TA, file.path(OUT, "A_axis_blocks.tsv"), sep = "\t")
say("A. AXIS BLOCKS (share of axis variance; Spearman with the GTEx-anchored proxy; disease betas in SD, adjusted for age, censoring, sex, PMI):")
for (i in seq_len(nrow(TA))) { r <- TA[i]; dv <- intersect(c("AD", "Braak", "MMSE", "Thal"), sub("^beta_", "", grep("^beta_", names(r), value = TRUE)))
  dv <- dv[!is.na(unlist(r[, paste0("beta_", dv), with = FALSE]))]
  say("   %-6s %-28s %3d metab. | share %+.2f | proxy rho %+.2f (P=%.2g) | %s", r$cohort, r$block, r$n_metabolites, r$share_of_axis_variance, r$rho_proxy, r$P_proxy,
      paste(sprintf("%s %+.2f (P=%.2g)", dv, unlist(r[, paste0("beta_", dv), with = FALSE]), unlist(r[, paste0("P_", dv), with = FALSE])), collapse = ", ")) }

# ================================================================ B. metabolite level: terminal-state ranking vs AD ranking
TB <- list(); MB <- list()
for (co in names(DAT)) {
  x <- DAT[[co]]; s <- x$s; base <- intersect(c("age", "age_censored", "sex", "pmi"), names(s))
  D <- s[complete.cases(s[, c("proxy", base), with = FALSE])]
  Xp <- design_of(D, c("proxy", base, "dis")); fp <- eBayes(lmFit(t(x$Yz[as.character(D$individualID), ]), Xp))
  Da <- D[dis %in% c("AD", "CT")]; Da[, ad := as.integer(dis == "AD")]
  Xa <- design_of(Da, c("ad", base)); fa <- eBayes(lmFit(t(x$Yz[as.character(Da$individualID), ]), Xa))
  m <- data.table(cohort = co, metabolite = colnames(x$Yz), t_proxy = fp$t[, "proxy"], q_proxy = p.adjust(fp$p.value[, "proxy"], "BH"),
                  t_AD = fa$t[, "ad"], q_AD = p.adjust(fa$p.value[, "ad"], "BH"))
  m[, `:=`(sub_pathway = x$am$sub_pathway[match(metabolite, x$am$metabolite)], super_pathway = x$am$super_pathway[match(metabolite, x$am$metabolite)])]
  idx <- split(seq_len(nrow(m)), m$sub_pathway); idx <- idx[lengths(idx) >= 5]
  cp <- cameraPR(setNames(m$t_proxy, m$metabolite), idx); ca <- cameraPR(setNames(m$t_AD, m$metabolite), idx)
  top <- function(cm) paste(head(sprintf("%s %s (FDR %.1e)", rownames(cm), cm$Direction, cm$FDR)[cm$FDR < .05], 5), collapse = "; ")
  both <- sum(m$q_proxy < .05 & m$q_AD < .05)
  TB[[co]] <- data.table(cohort = co, metabolites = nrow(m), proxy_FDR05 = sum(m$q_proxy < .05), AD_FDR05 = sum(m$q_AD < .05), both_FDR05 = both,
                         both_expected = sum(m$q_proxy < .05) * sum(m$q_AD < .05) / nrow(m), rho_t_proxy_t_AD = cor(m$t_proxy, m$t_AD, method = "spearman"),
                         top_classes_proxy = top(cp), top_classes_AD = top(ca))
  MB[[co]] <- m
}
TB <- rbindlist(TB); fwrite(TB, file.path(OUT, "B_metabolite_level.tsv"), sep = "\t"); fwrite(rbindlist(MB), file.path(OUT, "B_metabolite_level_per_metabolite.tsv"), sep = "\t")
say("B. METABOLITE LEVEL (terminal-state association: metabolite ~ proxy + covariates incl. diagnosis; AD association: AD vs control):")
for (i in seq_len(nrow(TB))) { r <- TB[i]
  say("   %s: %d metabolites | proxy-associated (FDR<0.05) %d | AD-associated %d | both %d (%.1f expected if independent) | rank agreement of the two t profiles: Spearman %+.2f",
      r$cohort, r$metabolites, r$proxy_FDR05, r$AD_FDR05, r$both_FDR05, r$both_expected, r$rho_t_proxy_t_AD)
  say("      classes led by the terminal state: %s", if (nzchar(r$top_classes_proxy)) r$top_classes_proxy else "none at FDR < 0.05")
  say("      classes led by AD:                %s", if (nzchar(r$top_classes_AD)) r$top_classes_AD else "none at FDR < 0.05") }

# ================================================================ C. GTEx-anchored metabolic state score, out of sample
mp <- fread("data/metab/cross_cohort_map.tsv")
anchored_weights <- function(Yz, s) { base <- intersect(c("age", "age_censored", "sex", "pmi"), names(s))
  D <- s[complete.cases(s[, c("proxy", base), with = FALSE])]
  eBayes(lmFit(t(Yz[as.character(D$individualID), , drop = FALSE]), design_of(D, c("proxy", base, "dis"))))$t[, "proxy"] }
TC <- list()
for (dir in list(c("ROSMAP", "Mayo"), c("Mayo", "ROSMAP"))) {                 # learn in one cohort, test in the other
  a <- DAT[[dir[1]]]; b <- DAT[[dir[2]]]
  key_a <- if (dir[1] == "ROSMAP") "rosmap" else "mayo"; key_b <- if (dir[2] == "ROSMAP") "rosmap" else "mayo"
  m <- mp[get(key_a) %in% colnames(a$Yz) & get(key_b) %in% colnames(b$Yz)]
  wa <- anchored_weights(a$Yz[, m[[key_a]]], a$s); names(wa) <- m[[key_b]]
  sc <- setNames(std(as.vector(b$Yz[, names(wa)] %*% wa)), rownames(b$Yz))
  pv <- setNames(b$s$proxy, b$s$individualID)
  dt <- dis_tests(sc, b$s, dir[2])
  TC[[length(TC) + 1]] <- data.table(score = sprintf("learned in %s, tested in %s", dir[1], dir[2]), n_metabolites = length(wa),
                                     rho_proxy = cor(sc, pv[names(sc)], method = "spearman"), P_proxy = cor.test(sc, pv[names(sc)], method = "spearman", exact = FALSE)$p.value, dt)
}
for (co in names(DAT)) {                                                        # cross-fitted within cohort
  x <- DAT[[co]]; ids <- rownames(x$Yz); f <- sample(rep_len(1:5, length(ids))); sc <- setNames(numeric(length(ids)), ids)
  for (k in 1:5) { tr <- ids[f != k]; te <- ids[f == k]
    w <- anchored_weights(x$Yz[tr, , drop = FALSE], x$s[as.character(individualID) %in% tr])
    sc[te] <- as.vector(x$Yz[te, names(w)] %*% w) }
  sc <- setNames(std(sc), ids); pv <- setNames(x$s$proxy, x$s$individualID); dt <- dis_tests(sc, x$s, co)
  TC[[length(TC) + 1]] <- data.table(score = sprintf("cross-fitted within %s", co), n_metabolites = ncol(x$Yz),
                                     rho_proxy = cor(sc, pv[names(sc)], method = "spearman"), P_proxy = cor.test(sc, pv[names(sc)], method = "spearman", exact = FALSE)$p.value, dt)
}
TC <- rbindlist(TC); fwrite(TC, file.path(OUT, "C_anchored_state_score.tsv"), sep = "\t")
say("C. GTEx-ANCHORED METABOLIC STATE SCORE (weights from the RNA proxy only, never from disease labels; applied out of sample):")
for (sc in unique(TC$score)) { r <- TC[score == sc]
  say("   %-38s %3d metab. | with proxy rho %+.2f (P=%.2g) | %s", sc, r$n_metabolites[1], r$rho_proxy[1], r$P_proxy[1],
      paste(sprintf("%s %+.2f (P=%.2g, n=%d)", r$variable, r$beta, r$P, r$n), collapse = ", ")) }
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
