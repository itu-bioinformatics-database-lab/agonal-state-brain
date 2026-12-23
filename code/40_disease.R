#!/usr/bin/env Rscript
# 40_disease.R - what does the terminal metabolic state mean for Alzheimer's disease studies? (run 3)
#
# 1. Measured state vs disease (ROSMAP n~471, Mayo n~160): metabolic state = S2A C1 metabolite score (run-1 weights,
#    applied to standardized, non-residualized metabolites; oriented so that it rises with the acylcarnitine mean), and the
#    acylcarnitine mean. state ~ disease variable + age + age censoring + sex + PMI. ROSMAP: AD and MCI vs controls (cogdx),
#    Braak (braaksc), CERAD (ceradsc; ROSMAP coding 1 = definite AD ... 4 = no AD), last MMSE (cts_mmse30_lv).
#    Mayo: AD and PSP vs controls, Braak, Thal.
# 2. Transcriptomic proxy vs disease in all AMP-AD bulk sets: proxy = GTEx slow-death signature score, residualized on
#    technical covariates only (composition-free, following run 2: the programme is a within-cell response).
#    proxy ~ AD vs control + age + age censoring + sex + PMI. Agreement of proxy and measured state where both exist.
#    MSBB has no diagnosis column: control = CERAD 1, AD = CERAD 2 or 3 (MSBB coding; counts printed for checking).
# 3. AD differential expression under four models in each set (limma-voom, one sample per individual):
#    M0 base (age, censoring, sex, PMI, RIN, batch, mapping), M1 + composition (VIF-pruned MGP scores), M2 + proxy,
#    M3 + composition + proxy; in ROSMAP individuals with metabolome also M4 = base + measured metabolic state.
#    Reported: genes at FDR < 0.05; glucocorticoid / FAO / hypoxia sets (cameraPR on AD t); similarity of the AD signature
#    to the GTEx slow-death signature; cross-cohort agreement of AD signatures (Spearman of AD t between sets).
# 4. AD metabolome (ROSMAP, Mayo): metabolite ~ AD vs control + age + censoring + sex + PMI, without and with the
#    transcriptomic proxy (from RNA, so not circular). Metabolites at FDR < 0.05; acylcarnitine classes (cameraPR).
# Run from ~/pmbrain:  Rscript code/40_disease.R
source("code/lib_r1.R")
OUT <- "results/run3/disease"; say <- reporter(OUT)
de <- fread("results/run1/S2B_gtex/S2B_signature_full_DE.tsv"); tsig <- setNames(de$t, de$ensembl)
ann_g <- fread("data/genes/gene_annotation.tsv", na.strings = "")
SETS <- list(glucocorticoid = c("FKBP5", "TSC22D3", "ZBTB16", "PER1", "KLF9", "DDIT4", "SGK1", "KLF15", "ERRFI1", "DUSP1", "CDKN1C", "MT2A"),
             fasting_FAO = c("PDK4", "ANGPTL4", "PLIN2", "CPT1A", "HMGCS2", "CPT2", "ACADVL", "ACADM", "HADHA", "ACOX1", "SLC25A20", "ACSL1", "ETFDH", "LPL"),
             hypoxia = c("VEGFA", "ADM", "BNIP3", "SLC2A1", "PGK1", "LDHA", "CA9", "ANKRD37", "EGLN3", "P4HA1", "NDRG1", "PFKFB3", "BHLHE40", "ERO1A"))
W <- readRDS("results/run1/S2A_shared_axis/S2A_C1_weights.rds")
sig_score <- function(Z, tv) { g <- intersect(colnames(Z), names(tv)); as.vector(Z[, g] %*% tv[g]) / sum(abs(tv[g])) }
std <- function(x) as.vector(scale(x))
disease_label <- function(s, cohort) {
  if (cohort == "ROSMAP") return(add_dx(copy(s), "ROSMAP")$dx)
  if (cohort == "Mayo") { d <- tolower(as.character(s$diagnosis))
    return(fcase(grepl("^ad$|alzheimer", d), "AD", grepl("control|^ct$|^ctrl$", d), "CT", grepl("psp|supranuclear", d), "PSP",
                 grepl("path", d), "PA", default = "other")) }
  cer <- suppressWarnings(as.integer(s$CERAD)); fcase(cer == 1, "CT", cer %in% 2:3, "AD", default = "other")
}
sets_of <- function(prefix) { d <- basename(list.dirs("data", recursive = FALSE)); sort(d[startsWith(d, prefix) & file.exists(file.path("data", d, "dge.rds"))]) }
AMP <- c("ROSMAP__DLPFC", "Mayo__TCX", grep("prefrontal", sets_of("MSBB__"), invert = TRUE, value = TRUE, ignore.case = TRUE))
AMP <- AMP[file.exists(file.path("data", AMP, "dge.rds"))]
cohort_of <- function(set) sub("__.*", "", set)
say("sets: %s", paste(AMP, collapse = ", "))

# ================================================================ 1. measured state vs disease
state_of <- function(co) {
  p <- paired(co, if (co == "ROSMAP") "ROSMAP__DLPFC" else "Mayo__TCX", TRUE)
  Yz <- zcols(p$M); w <- W[[co]]$v; st <- as.vector(Yz[, names(w)] %*% w)
  am <- fread(sprintf("data/metab/%s_annotation.tsv", co)); acyl <- rowMeans(Yz[, intersect(am[grepl("Acyl Carnitine", sub_pathway), metabolite], colnames(Yz)), drop = FALSE])
  if (cor(st, acyl) < 0) st <- -st                                     # orientation: higher = more acylcarnitine
  list(p = p, state = setNames(st, rownames(Yz)), acyl = setNames(acyl, rownames(Yz)), am = am)
}
ST <- list(ROSMAP = state_of("ROSMAP"), Mayo = state_of("Mayo"))
T1 <- list()
for (co in names(ST)) {
  x <- ST[[co]]; s <- copy(x$p$s); s[, dis := disease_label(s, co)]
  base <- intersect(c("age", "age_censored", "sex", "pmi"), names(s))
  outs <- if (co == "ROSMAP") list(AD = "AD", MCI = "MCI", Braak = "braaksc", CERAD = "ceradsc", MMSE = "cts_mmse30_lv") else list(AD = "AD", PSP = "PSP", Braak = "Braak", Thal = "Thal")
  for (expo in c("state", "acyl")) for (o in names(outs)) {
    D <- copy(s); D[, y := std(x[[expo]][individualID])]
    if (o %in% c("AD", "MCI", "PSP")) { D <- D[dis %in% c("CT", outs[[o]])]; D[, v := as.integer(dis == outs[[o]])] }
    else { if (!outs[[o]] %in% names(D)) next; D[, v := std(suppressWarnings(as.numeric(get(outs[[o]]))))] }
    D <- D[complete.cases(D[, c("y", "v", base), with = FALSE])]; if (nrow(D) < 30 || length(unique(D$v)) < 2) next
    f <- lm(as.formula(paste("y ~ v +", paste(base, collapse = " + "))), D)
    T1[[length(T1) + 1]] <- data.table(cohort = co, exposure = expo, variable = o, n = nrow(D), n_case = if (o %in% c("AD", "MCI", "PSP")) sum(D$v) else NA_integer_,
                                       beta = coef(f)["v"], P = summary(f)$coefficients["v", 4])
  }
}
T1 <- rbindlist(T1); fwrite(T1, file.path(OUT, "1_measured_state_vs_disease.tsv"), sep = "\t")
say("1. MEASURED METABOLIC STATE vs DISEASE (state in SD; binary: difference case - control; continuous: SD per SD; adjusted for age, censoring, sex, PMI):")
for (i in seq_len(nrow(T1))) say("   %-6s %-5s %-6s n=%4d%s  beta %+.2f  P=%.2g", T1$cohort[i], T1$exposure[i], T1$variable[i], T1$n[i],
                                 if (is.na(T1$n_case[i])) "         " else sprintf(" (%3d cases)", T1$n_case[i]), T1$beta[i], T1$P[i])
say("   note: ROSMAP ceradsc is coded 1 = definite AD ... 4 = no AD, so a positive association with AD pathology appears as a negative beta")

# ================================================================ 2 + 3. proxy and AD differential expression in every set
AD_T <- list(); T2 <- list(); T3 <- list(); PROXY <- list()
gsym <- ann_g$symbol
for (set in AMP) {
  co <- cohort_of(set); B <- load_bulk(set); s <- copy(B$s); s[, dis := disease_label(s, co)]
  if (co == "MSBB") say("   %s CERAD codes: %s", set, paste(sprintf("%s=%d", names(table(s$CERAD, useNA = "ifany")), table(s$CERAD, useNA = "ifany")), collapse = " "))
  tech <- intersect(c("RIN", "batch", "uniq_frac"), names(s)); base <- intersect(c("age", "age_censored", "sex", "pmi"), names(s))
  comp <- intersect(COMP, names(s))
  s <- s[!duplicated(individualID)][complete.cases(s[!duplicated(individualID), c(tech, base, comp), with = FALSE])]
  Z <- zcols(B$L[s$sample, ]); px <- lm.fit(design_of(s, tech), sig_score(Z, tsig))$residuals
  s[, proxy := std(px)]; PROXY[[set]] <- setNames(s$proxy, as.character(s$individualID))
  D <- s[dis %in% c("CT", "AD")]; D[, ad := as.integer(dis == "AD")]
  f <- lm(as.formula(paste("proxy ~ ad +", paste(base, collapse = " + "))), D)
  T2[[set]] <- data.table(set = set, n_AD = sum(D$ad), n_CT = sum(1 - D$ad), beta_AD = coef(f)["ad"], P = summary(f)$coefficients["ad", 4])
  vp <- vif_prune(D, c(tech, base), comp)$keep
  models <- list(M0_base = c(tech, base), M1_composition = c(tech, base, vp), M2_proxy = c(tech, base, "proxy"), M3_comp_proxy = c(tech, base, vp, "proxy"))
  if (set == "ROSMAP__DLPFC") { ms <- ST$ROSMAP$state; D[, mstate := std(ms[as.character(individualID)])]
    Dm <- D[!is.na(mstate)]; models_m <- list(M0_base_metabsubset = c(tech, base), M2_proxy_metabsubset = c(tech, base, "proxy"), M4_measured_state = c(tech, base, "mstate")) }
  run_model <- function(DD, terms, lab) {
    X <- design_of(DD, c("ad", terms)); v <- voom(B$counts[, DD$sample], X, lib.size = B$lib[DD$sample])
    fit <- eBayes(lmFit(v, X)); tt <- fit$t[, "ad"]; q <- p.adjust(fit$p.value[, "ad"], "BH")
    sym <- gsym[match(names(tt), ann_g$ensembl)]; cm <- cameraPR(tt, lapply(SETS, function(x) which(sym %in% x)))
    g <- intersect(names(tt), names(tsig))
    AD_T[[paste(set, lab, sep = "|")]] <<- tt
    data.table(set = set, model = lab, n = nrow(DD), genes_FDR05 = sum(q < .05), r_AD_t_with_slow_death_t = cor(tt[g], tsig[g]),
               GC_dir = cm["glucocorticoid", "Direction"], GC_P = cm["glucocorticoid", "PValue"], FAO_dir = cm["fasting_FAO", "Direction"],
               FAO_P = cm["fasting_FAO", "PValue"], hypoxia_dir = cm["hypoxia", "Direction"], hypoxia_P = cm["hypoxia", "PValue"])
  }
  for (m in names(models)) T3[[length(T3) + 1]] <- run_model(D, models[[m]], m)
  if (set == "ROSMAP__DLPFC") for (m in names(models_m)) T3[[length(T3) + 1]] <- run_model(Dm, models_m[[m]], m)
}
T2 <- rbindlist(T2); fwrite(T2, file.path(OUT, "2_proxy_vs_AD.tsv"), sep = "\t")
say("2. TRANSCRIPTOMIC PROXY vs AD (proxy in SD; AD - control, adjusted for age, censoring, sex, PMI):")
for (i in seq_len(nrow(T2))) say("   %-32s AD %3d CT %3d  beta %+.2f  P=%.2g", T2$set[i], T2$n_AD[i], T2$n_CT[i], T2$beta_AD[i], T2$P[i])
for (co in names(ST)) { set <- if (co == "ROSMAP") "ROSMAP__DLPFC" else "Mayo__TCX"; i <- intersect(names(PROXY[[set]]), names(ST[[co]]$state))
  say("   agreement of proxy and measured metabolic state, %s: Spearman %.2f (n=%d)", co, cor(PROXY[[set]][i], ST[[co]]$state[i], method = "spearman"), length(i)) }
T3 <- rbindlist(T3); fwrite(T3, file.path(OUT, "3_AD_differential_expression_by_model.tsv"), sep = "\t")
say("3. AD DIFFERENTIAL EXPRESSION BY MODEL (genes at FDR < 0.05; r of AD t with the GTEx slow-death t; GC / FAO / hypoxia sets in the AD signature):")
for (i in seq_len(nrow(T3))) say("   %-32s %-22s n=%4d  DE %5d  r(slow death) %+.2f  GC %s P=%.2g  FAO %s P=%.2g  hypoxia %s P=%.2g",
  T3$set[i], T3$model[i], T3$n[i], T3$genes_FDR05[i], T3$r_AD_t_with_slow_death_t[i], T3$GC_dir[i], T3$GC_P[i], T3$FAO_dir[i], T3$FAO_P[i], T3$hypoxia_dir[i], T3$hypoxia_P[i])
rep_tab <- rbindlist(lapply(c("M0_base", "M1_composition", "M2_proxy", "M3_comp_proxy"), function(m) {
  k <- grep(paste0("\\|", m, "$"), names(AD_T), value = TRUE); if (length(k) < 2) return(NULL)
  pr <- combn(k, 2, simplify = FALSE)
  data.table(model = m, pair = sapply(pr, function(p) paste(sub("\\|.*", "", p), collapse = " vs ")),
             rho = sapply(pr, function(p) { g <- intersect(names(AD_T[[p[1]]]), names(AD_T[[p[2]]])); cor(AD_T[[p[1]]][g], AD_T[[p[2]]][g], method = "spearman") }))
}))
fwrite(rep_tab, file.path(OUT, "3_AD_signature_cross_cohort_agreement.tsv"), sep = "\t")
say("   cross-cohort agreement of AD signatures (median Spearman of AD t over %d set pairs): %s", length(unique(rep_tab$pair)),
    paste(rep_tab[, .(m = median(rho)), by = model][, sprintf("%s %.3f", model, m)], collapse = " | "))
fwrite(rbindlist(lapply(names(AD_T), function(k) data.table(set_model = k, ensembl = names(AD_T[[k]]), t = AD_T[[k]]))), file.path(OUT, "3_AD_t_statistics.tsv.gz"), sep = "\t")

# ================================================================ 4. AD metabolome without and with the transcriptomic proxy
T4 <- list(); T4c <- list()
for (co in names(ST)) {
  x <- ST[[co]]; s <- copy(x$p$s); s[, dis := disease_label(s, co)]; set <- if (co == "ROSMAP") "ROSMAP__DLPFC" else "Mayo__TCX"
  s[, proxy := PROXY[[set]][as.character(individualID)]]
  base <- intersect(c("age", "age_censored", "sex", "pmi"), names(s))
  D <- s[dis %in% c("CT", "AD") & !is.na(proxy)]; D[, ad := as.integer(dis == "AD")]
  Ym <- t(x$p$M[as.character(D$individualID), , drop = FALSE])
  idx <- split(seq_len(nrow(Ym)), x$am$sub_pathway[match(rownames(Ym), x$am$metabolite)]); idx <- idx[lengths(idx) >= 5]
  for (m in c("without_proxy", "with_proxy")) {
    X <- design_of(D, c("ad", base, if (m == "with_proxy") "proxy")); fit <- eBayes(lmFit(Ym, X))
    tt <- fit$t[, "ad"]; q <- p.adjust(fit$p.value[, "ad"], "BH"); cm <- cameraPR(tt, idx)
    acyl <- grepl("Acyl Carnitine", rownames(cm))
    T4[[length(T4) + 1]] <- data.table(cohort = co, model = m, n_AD = sum(D$ad), n_CT = sum(1 - D$ad), metabolites_FDR05 = sum(q < .05),
                                       acylcarnitine_classes = sum(acyl), acyl_classes_FDR05 = sum(cm$FDR[acyl] < .05),
                                       acyl_classes_detail = paste(sprintf("%s %s P=%.2g", sub("Fatty Acid Metabolism ", "", rownames(cm)[acyl]), cm$Direction[acyl], cm$PValue[acyl]), collapse = "; "))
    T4c[[length(T4c) + 1]] <- data.table(cohort = co, model = m, metabolite = names(tt), t = tt, q = q)
  }
}
T4 <- rbindlist(T4); fwrite(T4, file.path(OUT, "4_AD_metabolome.tsv"), sep = "\t"); fwrite(rbindlist(T4c), file.path(OUT, "4_AD_metabolome_per_metabolite.tsv"), sep = "\t")
say("4. AD vs CONTROL METABOLOME without and with the transcriptomic proxy (from RNA, not from the metabolome):")
for (i in seq_len(nrow(T4))) say("   %-6s %-14s AD %3d CT %3d | metabolites FDR<0.05: %4d | acylcarnitine classes FDR<0.05: %d of %d | %s",
  T4$cohort[i], T4$model[i], T4$n_AD[i], T4$n_CT[i], T4$metabolites_FDR05[i], T4$acyl_classes_FDR05[i], T4$acylcarnitine_classes[i], T4$acyl_classes_detail[i])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
