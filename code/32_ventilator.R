#!/usr/bin/env Rscript
# 32_ventilator.R - is the programme a response of living brain tissue? (run 3)
#
# Observation from run 2 (step 30): in GTEx cortex, ventilator-case donors (Hardy 0) do not carry the programme (+0.01 SD),
# although many of them had prolonged deaths. Many Hardy 0 donors are brain-dead organ donors: the body is perfused and
# maintained, the brain is not.
# Test: in every GTEx tissue, compare Hardy 0 and Hardy 4 with Hardy 2 (fast natural death) using the brain-defined
# signature, applied unchanged. Per tissue: one sample per donor; filterByExpr; TMM log CPM; genes standardized within the
# tissue; score = sum(z * t) / sum(|t|); score residualized on age group, sex, RIN, ischaemic time and mapping rate (fitted
# on all samples of the tissue, without Hardy); AUROC (Hardy 0 vs 2, Hardy 4 vs 2) and Mann-Whitney P; FKBP5 the same way.
# The three cortex regions trained the signature (Hardy 4 vs 2): they are reported separately and their 4-vs-2 AUROC is
# circular by construction.
# PRE-SPECIFIED READING (written before running):
#   body tissues Hardy 0 > Hardy 2 and brain regions Hardy 0 ~ Hardy 2  -> the programme needs a living (perfused) brain;
#       consistent with brain death in ventilator donors; the brain response is active, not passive decay
#   Hardy 0 ~ Hardy 2 in body and brain  -> ventilator donors lack the state systemically (e.g. short or managed dying)
#   Hardy 0 > Hardy 2 in body and brain  -> no brain-specific absence; the step-30 cortex result needs another explanation
#   Caveat: ventilated donors may receive exogenous corticosteroids, which would raise body glucocorticoid targets; such drugs
#   also reach a perfused brain, so a body-only response still points to a non-perfused brain.
# Run from ~/pmbrain:  Rscript code/32_ventilator.R
source("code/lib_r1.R")
OUT <- "results/run3/ventilator"; say <- reporter(OUT)
GCT <- "raw/GTEx/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz"
sa <- fread("raw/GTEx/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep = "\t", quote = "")
sp <- fread("raw/GTEx/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep = "\t")
de <- fread("results/run1/S2B_gtex/S2B_signature_full_DE.tsv"); tsig <- setNames(de$t, de$ensembl)
ann_g <- fread("data/genes/gene_annotation.tsv", na.strings = "")
fkbp5 <- ann_g$ensembl[which(ann_g$symbol == "FKBP5")][1]           # which(): symbols can be NA
CORTEX <- c("Brain - Frontal Cortex (BA9)", "Brain - Cortex", "Brain - Anterior cingulate cortex (BA24)")
MIN0 <- 15; MIN2 <- 20

hdr <- strsplit(readLines(gzcon(file(GCT, "rb")), n = 3)[3], "\t")[[1]]
sa <- sa[SAMPID %in% hdr & !grepl("^Cells -", SMTSD)]
sa[, SUBJID := sub("^([^-]+-[^-]+).*", "\\1", SAMPID)]
sa <- merge(sa, sp, by = "SUBJID")[DTHHRDY %in% c(0, 2, 4)]
cnt_t <- sa[, .(n0 = uniqueN(SUBJID[DTHHRDY == 0]), n2 = uniqueN(SUBJID[DTHHRDY == 2]), n4 = uniqueN(SUBJID[DTHHRDY == 4])), by = SMTSD]
keep_t <- cnt_t[n0 >= MIN0 & n2 >= MIN2, SMTSD]
sa <- sa[SMTSD %in% keep_t]
say("tissues with >= %d ventilator (Hardy 0) and >= %d fast natural (Hardy 2) donors: %d (%d brain); samples to read: %d",
    MIN0, MIN2, length(keep_t), sum(grepl("^Brain", keep_t)), nrow(sa))
cnt <- fread(cmd = sprintf("zcat %s", GCT), skip = 2, select = c("Name", sa$SAMPID), showProgress = FALSE)
gid <- sub("\\..*$", "", cnt$Name); par <- grepl("_PAR_Y$", cnt$Name)
M <- as.matrix(cnt[, -1]); rownames(M) <- gid; M <- M[!par, ]; rm(cnt); invisible(gc())
if (anyDuplicated(rownames(M))) M <- rowsum(M, rownames(M))

one_tissue <- function(tis) {
  s <- sa[SMTSD == tis][order(-SMRIN)][!duplicated(SUBJID)]
  s <- s[complete.cases(s[, .(SMRIN, SMTSISCH, SMMAPRT, AGE, SEX)])]
  if (sum(s$DTHHRDY == 0) < MIN0 || sum(s$DTHHRDY == 2) < MIN2) return(NULL)
  s[, `:=`(age_group = factor(AGE), sex = factor(SEX))]
  y <- DGEList(M[, s$SAMPID]); keep <- filterByExpr(y); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  lc <- cpm(y, log = TRUE)
  terms <- c(if (nlevels(droplevels(s$age_group)) > 1) "age_group", if (nlevels(droplevels(s$sex)) > 1) "sex", "SMRIN", "SMTSISCH", "SMMAPRT")
  X0 <- model.matrix(as.formula(paste("~", paste(terms, collapse = " + "))), droplevels(s))      # sex-specific tissues: no sex term; X0 <- X0[, apply(X0, 2, var) > 0 | colnames(X0) == "(Intercept)", drop = FALSE]
  g <- intersect(rownames(lc), names(tsig)); Z <- t(scale(t(lc[g, ]))); Z[!is.finite(Z)] <- 0
  sc <- lm.fit(X0, colSums(Z * tsig[g]) / sum(abs(tsig[g])))$residuals
  fk <- if (fkbp5 %in% rownames(lc)) lm.fit(X0, lc[fkbp5, ])$residuals else rep(NA_real_, nrow(s))
  cmp <- function(v, h) { i <- s$DTHHRDY %in% c(h, 2); if (sum(s$DTHHRDY == h) < 10 || all(is.na(v))) return(c(NA, NA))
    c(auroc(v[i], as.integer(s$DTHHRDY[i] == h)), wilcox.test(v[s$DTHHRDY == h], v[s$DTHHRDY == 2])$p.value) }
  a0 <- cmp(sc, 0); a4 <- cmp(sc, 4); f0 <- cmp(fk, 0); f4 <- cmp(fk, 4)
  data.table(tissue = tis, compartment = if (tis %in% CORTEX) "brain cortex (training regions)" else if (grepl("^Brain", tis)) "brain (other regions)" else "body",
             n0 = sum(s$DTHHRDY == 0), n2 = sum(s$DTHHRDY == 2), n4 = sum(s$DTHHRDY == 4),
             auroc_0v2 = a0[1], P_0v2 = a0[2], auroc_4v2 = a4[1], P_4v2 = a4[2], fkbp5_auroc_0v2 = f0[1], fkbp5_P_0v2 = f0[2], fkbp5_auroc_4v2 = f4[1])
}
out <- mclapply(keep_t, function(t) tryCatch(one_tissue(t), error = function(e) paste("ERROR:", conditionMessage(e))), mc.cores = min(NCORES, length(keep_t)))
bad <- sapply(out, function(x) is.character(x))
if (any(bad)) say("tissues that failed: %s", paste(sprintf("%s [%s]", keep_t[bad], unlist(out[bad])), collapse = "; "))
R <- rbindlist(out[!bad & !sapply(out, is.null)])
R[, `:=`(FDR_0v2 = p.adjust(P_0v2, "BH"), FDR_4v2 = p.adjust(P_4v2, "BH"))]
setorder(R, compartment, -auroc_0v2)
fwrite(R, file.path(OUT, "ventilator_by_tissue.tsv"), sep = "\t")
for (cp in c("body", "brain (other regions)", "brain cortex (training regions)")) { x <- R[compartment == cp]; if (!nrow(x)) next
  say("%s (%d tissues): Hardy 0 vs 2 median AUROC %.2f (range %.2f-%.2f; > 0.5 in %d, FDR < 0.05 and > 0.5 in %d) | Hardy 4 vs 2 median AUROC %.2f | FKBP5 Hardy 0 vs 2 median AUROC %.2f",
      cp, nrow(x), median(x$auroc_0v2), min(x$auroc_0v2), max(x$auroc_0v2), sum(x$auroc_0v2 > .5), sum(x$FDR_0v2 < .05 & x$auroc_0v2 > .5),
      median(x$auroc_4v2, na.rm = TRUE), median(x$fkbp5_auroc_0v2, na.rm = TRUE)) }
b <- R[compartment == "body", auroc_0v2]; r <- R[compartment != "body", auroc_0v2]
if (length(b) >= 3 && length(r) >= 3) say("body versus brain, Hardy 0 vs 2 AUROC: Mann-Whitney P = %.2g (median %.2f vs %.2f)", wilcox.test(b, r)$p.value, median(b), median(r))
for (i in seq_len(nrow(R))) say("  %-44s %-32s n0 %3d n2 %3d n4 %3d | 0v2 AUROC %.2f (FDR %.2g) | 4v2 AUROC %.2f | FKBP5 0v2 %.2f",
  R$tissue[i], R$compartment[i], R$n0[i], R$n2[i], R$n4[i], R$auroc_0v2[i], R$FDR_0v2[i], R$auroc_4v2[i], R$fkbp5_auroc_0v2[i])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
