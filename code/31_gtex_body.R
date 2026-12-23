#!/usr/bin/env Rscript
# 31_gtex_body.R - does the terminal-state programme extend beyond the brain? (run 2b-1)
#
# For every GTEx v8 tissue outside the brain (cultured cells excluded) with >= 20 slow (Hardy 4) and >= 20 fast natural
# (Hardy 2) deaths: ONE limma-voom model per tissue, expression ~ Hardy 4 vs 2 + age group + sex + RIN + ischaemic time +
# mapping rate (one sample per donor; filterByExpr without groups; TMM).
# Reported per tissue: number of genes at FDR < 0.05; correlation of the tissue t-statistics with the brain-cortex t;
# glucocorticoid / fasting-FAO / hypoxia sets (cameraPR); key genes; and the BRAIN-DEFINED signature applied unchanged
# (genes standardized within the tissue, score residualized on the covariates): AUROC slow vs fast, Mann-Whitney P.
# The brain signature never saw these tissues, so the AUROC is not circular.
# Run from ~/pmbrain:  Rscript code/31_gtex_body.R
source("code/lib_r1.R")
OUT <- "results/run2b/gtex_body"; say <- reporter(OUT)
GCT <- "raw/GTEx/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz"
sa <- fread("raw/GTEx/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep = "\t", quote = "")
sp <- fread("raw/GTEx/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep = "\t")
de <- fread("results/run1/S2B_gtex/S2B_signature_full_DE.tsv"); tsig <- setNames(de$t, de$ensembl)
ann_g <- fread("data/genes/gene_annotation.tsv", na.strings = "")
SETS <- list(glucocorticoid = c("FKBP5", "TSC22D3", "ZBTB16", "PER1", "KLF9", "DDIT4", "SGK1", "KLF15", "ERRFI1", "DUSP1", "CDKN1C", "MT2A"),
             fasting_FAO = c("PDK4", "ANGPTL4", "PLIN2", "CPT1A", "HMGCS2", "CPT2", "ACADVL", "ACADM", "HADHA", "ACOX1", "SLC25A20", "ACSL1", "ETFDH", "LPL"),
             hypoxia = c("VEGFA", "ADM", "BNIP3", "SLC2A1", "PGK1", "LDHA", "CA9", "ANKRD37", "EGLN3", "P4HA1", "NDRG1", "PFKFB3", "BHLHE40", "ERO1A"))
KEY <- c("FKBP5", "TSC22D3", "KLF15", "PDK4", "ZBTB16", "PER1", "HSD11B2", "ANGPTL4", "TXNIP")

hdr <- strsplit(readLines(gzcon(file(GCT, "rb")), n = 3)[3], "\t")[[1]]
sa <- sa[SAMPID %in% hdr & SMTS != "Brain" & !grepl("^Cells -", SMTSD)]
sa[, SUBJID := sub("^([^-]+-[^-]+).*", "\\1", SAMPID)]
sa <- merge(sa, sp, by = "SUBJID")[DTHHRDY %in% c(2, 4)]
keep_t <- sa[, .(n2 = uniqueN(SUBJID[DTHHRDY == 2]), n4 = uniqueN(SUBJID[DTHHRDY == 4])), by = SMTSD][n2 >= 20 & n4 >= 20, SMTSD]
sa <- sa[SMTSD %in% keep_t]
say("tissues outside the brain with >= 20 slow and >= 20 fast natural deaths: %d; samples to read: %d", length(keep_t), nrow(sa))
cnt <- fread(cmd = sprintf("zcat %s", GCT), skip = 2, select = c("Name", sa$SAMPID), showProgress = FALSE)
gid <- sub("\\..*$", "", cnt$Name); par <- grepl("_PAR_Y$", cnt$Name)
M <- as.matrix(cnt[, -1]); rownames(M) <- gid; M <- M[!par, ]; rm(cnt); invisible(gc())
if (anyDuplicated(rownames(M))) M <- rowsum(M, rownames(M))
say("count matrix: %d genes x %d samples", nrow(M), ncol(M))

one_tissue <- function(tis) {
  s <- sa[SMTSD == tis][order(-SMRIN)][!duplicated(SUBJID)]
  s <- s[complete.cases(s[, .(SMRIN, SMTSISCH, SMMAPRT, AGE, SEX)])]
  s[, `:=`(y = as.integer(DTHHRDY == 4), age_group = factor(AGE), sex = factor(SEX))]
  if (min(table(s$y)) < 20) return(NULL)
  y <- DGEList(M[, s$SAMPID]); keep <- filterByExpr(y); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  X0 <- model.matrix(~ age_group + sex + SMRIN + SMTSISCH + SMMAPRT, s); X0 <- X0[, apply(X0, 2, var) > 0 | colnames(X0) == "(Intercept)", drop = FALSE]
  X <- cbind(X0, hardy4 = s$y)
  v <- voom(y, X); f <- eBayes(lmFit(v, X)); tt <- f$t[, "hardy4"]; q <- p.adjust(f$p.value[, "hardy4"], "BH")
  dir.create(file.path(OUT, "tissue_t"), showWarnings = FALSE)                  # per-tissue t statistics, used by 44_standard_genesets.R
  fwrite(data.table(ensembl = names(tt), t = tt), file.path(OUT, "tissue_t", paste0(gsub("[^A-Za-z0-9]+", "_", tis), ".tsv.gz")), sep = "\t")
  g <- intersect(names(tt), names(tsig))
  sym <- ann_g$symbol[match(names(tt), ann_g$ensembl)]
  cm <- cameraPR(tt, lapply(SETS, function(x) which(sym %in% x)))
  Z <- t(scale(t(v$E[g, ]))); Z[!is.finite(Z)] <- 0
  sc <- colSums(Z * tsig[g]) / sum(abs(tsig[g])); r <- lm.fit(X0, sc)$residuals
  au <- auroc(r, s$y); pw <- wilcox.test(r[s$y == 1], r[s$y == 0])$p.value
  kt <- sapply(KEY, function(k) { i <- which(sym == k); if (length(i)) tt[i[1]] else NA })
  data.table(tissue = tis, n_fast = sum(s$y == 0), n_slow = sum(s$y == 1), genes = length(tt), fdr05 = sum(q < .05),
             r_t_with_brain = cor(tt[g], tsig[g]), brain_signature_auroc = au, brain_signature_P = pw,
             GC_dir = cm["glucocorticoid", "Direction"], GC_P = cm["glucocorticoid", "PValue"],
             FAO_dir = cm["fasting_FAO", "Direction"], FAO_P = cm["fasting_FAO", "PValue"],
             hypoxia_dir = cm["hypoxia", "Direction"], hypoxia_P = cm["hypoxia", "PValue"], t(round(kt, 2)))
}
out <- mclapply(keep_t, function(t) tryCatch(one_tissue(t), error = function(e) paste("ERROR:", conditionMessage(e))), mc.cores = min(NCORES, length(keep_t)))
failed <- keep_t[sapply(out, function(x) is.character(x) || is.null(x))]
if (length(failed)) say("tissues that failed (not in the results): %s", paste(sprintf("%s [%s]", failed, sapply(out[keep_t %in% failed], function(x) if (is.null(x)) "too few samples after covariate filtering" else x)), collapse = "; "))
res <- rbindlist(out[!sapply(out, function(x) is.character(x) || is.null(x))], fill = TRUE)
res[, `:=`(brain_signature_FDR = p.adjust(brain_signature_P, "BH"), GC_FDR = p.adjust(GC_P, "BH"), FAO_FDR = p.adjust(FAO_P, "BH"), hypoxia_FDR = p.adjust(hypoxia_P, "BH"))]
setorder(res, -brain_signature_auroc)
fwrite(res, file.path(OUT, "body_tissues.tsv"), sep = "\t")
say("BRAIN SIGNATURE IN BODY TISSUES: AUROC > 0.5 in %d of %d tissues; FDR < 0.05 in %d; median AUROC %.2f (range %.2f-%.2f)",
    sum(res$brain_signature_auroc > .5), nrow(res), sum(res$brain_signature_FDR < .05), median(res$brain_signature_auroc), min(res$brain_signature_auroc), max(res$brain_signature_auroc))
say("correlation of tissue t with brain-cortex t: median %.2f (range %.2f-%.2f); positive in %d of %d tissues", median(res$r_t_with_brain),
    min(res$r_t_with_brain), max(res$r_t_with_brain), sum(res$r_t_with_brain > 0), nrow(res))
say("gene sets at FDR < 0.05 and up in slow death: glucocorticoid %d, fasting/FAO %d, hypoxia %d tissues (of %d)",
    sum(res$GC_FDR < .05 & res$GC_dir == "Up"), sum(res$FAO_FDR < .05 & res$FAO_dir == "Up"), sum(res$hypoxia_FDR < .05 & res$hypoxia_dir == "Up"), nrow(res))
for (i in seq_len(nrow(res))) say("  %-42s slow %3d fast %3d | AUROC %.2f (FDR %.2g) | r(t, brain) %+.2f | GC %s P=%.2g | FAO %s P=%.2g | hypoxia %s P=%.2g | FKBP5 t %+.1f",
  res$tissue[i], res$n_slow[i], res$n_fast[i], res$brain_signature_auroc[i], res$brain_signature_FDR[i], res$r_t_with_brain[i],
  res$GC_dir[i], res$GC_P[i], res$FAO_dir[i], res$FAO_P[i], res$hypoxia_dir[i], res$hypoxia_P[i], res$FKBP5[i])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
