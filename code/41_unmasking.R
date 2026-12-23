#!/usr/bin/env Rscript
# 41_unmasking.R - does separating the agonal state from AD reveal genuine AD biology that is otherwise hidden?
#
# Run from the repository root:  Rscript code/41_unmasking.R [n_random]   (default 200)
# All tests and thresholds below were fixed before the run.
#
# U0. AD vs control in six AMP-AD sets (ROSMAP DLPFC, Mayo TCX, MSBB x4), limma-voom, base covariates, with and without
#     the slow-death score (GTEx signature, residualized on technical covariates). Mayo labels read robustly.
# U1. Unmasked genes = FDR < 0.05 only with the slow-death score. Replicated = same sign and |z| > 1.96 in the Stouffer
#     meta-analysis of the OTHER five sets under the BASE model (a replication target that no adjustment touches).
#     Decisive control: 200 random signatures (signature weights permuted across genes, scored and residualized exactly
#     like the slow-death score). P = share of random signatures that unmask at least as many replicated genes (per set
#     and pooled), and at least as high a replication rate.
# U2. Cross-set agreement of AD signatures (median Spearman over all pairs): base vs adjusted, Wilcoxon signed-rank over
#     pairs, and the random-signature null.
# U3. Meta-analysis over all six sets; gene sets (cameraPR on the meta z) with the random-signature null: a gene set is
#     "specifically unmasked" when it is significant only after adjustment and fewer than 5% of random signatures unmask it.
# U4. Mechanism: for unmasked genes, change in AD effect size (|logFC|) and in its standard error after adjustment.
# U5. Cellular location: AD vs control within each of seven cell groups (ROSMAP single-nucleus pseudobulk); sign
#     concordance of within-cell AD effects with the bulk direction of the unmasked genes, against |z|-matched genes.
# U6. Mayo metabolome: metabolites ~ AD with and without the slow-death score (completes D of 40_revision.R).
# Output: results/run_unmasking/ (aggregate tables only) and report.txt.
source("code/lib_r1.R")
args <- commandArgs(trailingOnly = TRUE); NRAND <- if (length(args)) as.integer(args[1]) else 200L
RNGkind("L'Ecuyer-CMRG"); set.seed(20261222)
OUT <- "results/run_unmasking"; say <- reporter(OUT)
WORKERS <- max(1L, min(NCORES, 24L))
safe <- function(name, expr) tryCatch({ expr; invisible(TRUE) }, error = function(e) { say("[%s] FAILED: %s", name, conditionMessage(e)); invisible(FALSE) })
wt <- function(x, f) fwrite(x, file.path(OUT, f), sep = "\t")
sig_score <- function(Z, tv) { g <- intersect(colnames(Z), names(tv)); as.vector(Z[, g] %*% tv[g]) / sum(abs(tv[g])) }
first_col <- function(D, pattern) { x <- grep(pattern, names(D), ignore.case = TRUE, value = TRUE); if (length(x)) x[1] else NA_character_ }
de <- fread("results/run1/S2B_gtex/S2B_signature_full_DE.tsv"); tsig <- setNames(de$t, de$ensembl)
ann_g <- fread("data/genes/gene_annotation.tsv", na.strings = ""); sym <- function(e) ann_g$symbol[match(e, ann_g$ensembl)]
AD_SETS <- c("ROSMAP__DLPFC", "Mayo__TCX", "MSBB__frontal_pole", "MSBB__inferior_frontal_gyrus",
             "MSBB__superior_temporal_gyrus", "MSBB__parahippocampal_gyrus")
say("41_unmasking.R | %s | workers %d | random signatures %d", format(Sys.time()), WORKERS, NRAND)

# ---------------------------------------------------------------- diagnosis labels
mayo_label <- function(s) {
  cand <- grep("diag|dx|neuropath", names(s), ignore.case = TRUE, value = TRUE)
  for (cc in cand) {
    d <- tolower(trimws(as.character(s[[cc]])))
    ad <- grepl("alzheimer", d) | d %in% c("ad", "ad (definite)", "definite ad", "probable ad") | grepl("^ad[^a-z]", d)
    ct <- grepl("control|ctrl|normal|^cn$|^nci$|^ct$|^con$", d)   # Mayo writes controls as "ct"; path_age and psp stay NA
    say("U0 Mayo label column '%s': %s", cc, paste(sprintf("%s=%d", names(table(d, useNA = "ifany")), as.integer(table(d, useNA = "ifany"))), collapse = ", "))
    if (sum(ad) >= 10 && sum(ct) >= 10) return(fifelse(ad, 1L, fifelse(ct, 0L, NA_integer_)))
  }
  stop("no Mayo diagnosis column with >= 10 AD and >= 10 controls")
}
ad_label <- function(s, set) {
  co <- sub("__.*", "", set)
  if (co == "ROSMAP") { d <- add_dx(copy(s), "ROSMAP")$dx; return(fcase(d == "AD", 1L, d == "CT", 0L, default = NA_integer_)) }
  if (co == "Mayo") return(mayo_label(s))
  cc <- first_col(s, "cerad"); if (is.na(cc)) stop(set, ": no CERAD column")
  x <- suppressWarnings(as.numeric(s[[cc]])); fcase(x %in% c(2, 3), 1L, x == 1, 0L, default = NA_integer_)   # MSBB: 1 normal, 2-3 AD
}
prep_set <- function(set) {
  B <- load_bulk(set); s <- copy(B$s); s[, ad := ad_label(s, set)]
  base <- intersect(c("age", "age_censored", "sex", "pmi", "RIN", "batch", "uniq_frac"), names(s))
  base <- base[vapply(base, function(b) length(unique(na.omit(s[[b]]))) > 1, logical(1))]
  if (sum(!is.na(s$ad) & complete.cases(s[, base, with = FALSE])) < 40 && "pmi" %in% base) {   # Mayo: PMI often missing
    say("U0 %s: too few complete cases with PMI; PMI dropped from the base covariates", set); base <- setdiff(base, "pmi") }
  tech <- intersect(c("RIN", "uniq_frac", "batch"), base)
  s <- s[!is.na(ad) & complete.cases(s[, base, with = FALSE])]
  Z <- zcols(B$L[s$sample, , drop = FALSE]); Xt <- design_of(s, tech)
  s[, sds := as.vector(scale(lm.fit(Xt, sig_score(Z, tsig))$residuals))]
  list(set = set, B = B, s = s, base = base, Z = Z, Xt = Xt)
}
ad_fit <- function(d, extra = NULL) {
  X <- design_of(d$s, d$base); if (!is.null(extra)) X <- cbind(X, extra = extra); X <- cbind(X, AD = d$s$ad)
  v <- voom(d$B$counts[, d$s$sample], X, lib.size = d$B$lib[d$s$sample]); f <- eBayes(lmFit(v, X))
  data.table(ensembl = rownames(f), t = f$t[, "AD"], logFC = f$coefficients[, "AD"], se = f$stdev.unscaled[, "AD"] * sqrt(f$s2.post),
             P = f$p.value[, "AD"])[, FDR := p.adjust(P, "BH")]
}
rand_score <- function(d, tv) as.vector(scale(lm.fit(d$Xt, sig_score(d$Z, tv))$residuals))
stouffer <- function(TT, genes) rowSums(sapply(TT, function(x) x[genes])) / sqrt(length(TT))
pair_cors <- function(TT) { cmb <- combn(names(TT), 2); setNames(sapply(seq_len(ncol(cmb)), function(j) { a <- TT[[cmb[1, j]]]; b <- TT[[cmb[2, j]]]
  g <- intersect(names(a), names(b)); cor(a[g], b[g], method = "spearman") }), apply(cmb, 2, paste, collapse = " vs ")) }

# ================================================================ U0. fits
DS <- list(); RES <- list()
for (set in AD_SETS) {
  if (!file.exists(file.path("data", set, "dge.rds"))) { say("U0 %s: no data", set); next }
  safe(paste("U0", set), {
    d <- prep_set(set); a0 <- ad_fit(d); a1 <- ad_fit(d, d$s$sds)
    DS[[set]] <- d; RES[[set]] <- list(base = a0, adj = a1)
    dd <- summary(lm(sds ~ ad, d$s))$coefficients["ad", ]
    say("U0 %s: AD %d, control %d; slow-death score AD-control %+.2f SD (P=%.2g); AD genes base %d -> adjusted %d",
        set, sum(d$s$ad == 1), sum(d$s$ad == 0), dd[1], dd[4], sum(a0$FDR < .05), sum(a1$FDR < .05))
  })
}
sets <- names(RES); if (length(sets) < 3) stop("fewer than three AD sets")
common <- Reduce(intersect, lapply(RES, function(x) x$base$ensembl))
T0 <- lapply(RES, function(x) setNames(x$base$t, x$base$ensembl)); T1 <- lapply(RES, function(x) setNames(x$adj$t, x$adj$ensembl))
Q0 <- lapply(RES, function(x) setNames(x$base$FDR, x$base$ensembl)); Q1 <- lapply(RES, function(x) setNames(x$adj$FDR, x$adj$ensembl))
ZOTHER <- lapply(sets, function(s) stouffer(T0[setdiff(sets, s)], common)); names(ZOTHER) <- sets   # replication targets, base model

# unmasked and replicated genes in one set, given adjusted t and FDR
unmask_stats <- function(s, t_adj, q_adj) {
  g <- common; um <- q_adj[g] < .05 & Q0[[s]][g] >= .05
  rep <- um & sign(t_adj[g]) == sign(ZOTHER[[s]]) & abs(ZOTHER[[s]]) > 1.96
  c(unmasked = sum(um), replicated = sum(rep), rate = if (sum(um)) sum(rep) / sum(um) else NA_real_)
}
OBS <- t(sapply(sets, function(s) unmask_stats(s, T1[[s]], Q1[[s]])))

# ================================================================ random signatures (shared by U1, U2, U3)
GS <- list()
safe("gene sets", {
  gdirs <- c("data", "raw", "resources", strsplit(Sys.getenv("GMT_DIRS"), ":")[[1]]); gdirs <- gdirs[nzchar(gdirs) & dir.exists(gdirs)]
  for (g in list.files(gdirs, pattern = "\\.gmt$", recursive = TRUE, full.names = TRUE))
    for (l in strsplit(readLines(g), "\t")) if (length(l) > 3) GS[[l[1]]] <- unique(c(GS[[l[1]]], l[-(1:2)]))
  if (!length(GS) && requireNamespace("msigdbr", quietly = TRUE)) {
    get <- function(...) tryCatch(msigdbr::msigdbr(species = "Homo sapiens", ...), error = function(e) NULL)
    h <- get(collection = "H"); if (is.null(h)) h <- get(category = "H")
    b <- get(collection = "C5", subcollection = "GO:BP"); if (is.null(b)) b <- get(category = "C5", subcategory = "GO:BP")
    for (x in list(h, b)) if (!is.null(x)) GS <- c(GS, split(x$gene_symbol, x$gs_name))
  }
})
SYM <- sym(common); IDS <- lapply(GS, function(g) which(SYM %in% g)); IDS <- IDS[lengths(IDS) >= 15 & lengths(IDS) <= 500]
say("Gene sets available for U3: %d", length(IDS))
gs_sig <- function(z) { if (!length(IDS)) return(NULL); c <- cameraPR(setNames(z, common), IDS); setNames(c$FDR, rownames(c))[names(IDS)] }

perms <- lapply(seq_len(NRAND), function(b) { set.seed(30000 + b); setNames(sample(tsig), names(tsig)) })
RND <- mclapply(seq_len(NRAND), function(b) {
  TT <- list(); us <- matrix(NA_real_, length(sets), 3, dimnames = list(sets, c("unmasked", "replicated", "rate")))
  for (s in sets) { a <- ad_fit(DS[[s]], rand_score(DS[[s]], perms[[b]])); t <- setNames(a$t, a$ensembl); TT[[s]] <- t
    us[s, ] <- unmask_stats(s, t, setNames(a$FDR, a$ensembl)) }
  z <- stouffer(TT, common)
  list(us = us, agr = median(pair_cors(TT)), meta_sig = sum(p.adjust(2 * pnorm(-abs(z)), "BH") < .05), gs = gs_sig(z)) },
  mc.cores = WORKERS, mc.set.seed = TRUE)
ok <- !vapply(RND, inherits, logical(1), "try-error"); RND <- RND[ok]; NR <- length(RND)
say("Random signatures completed: %d", NR)

# ================================================================ U1. specificity of unmasking + replication
safe("U1", {
  RU <- simplify2array(lapply(RND, `[[`, "us"))                       # sets x 3 x NR
  U1 <- rbindlist(lapply(sets, function(s) data.table(set = s, unmasked = OBS[s, "unmasked"], replicated = OBS[s, "replicated"], replication_rate = OBS[s, "rate"],
    random_median_replicated = median(RU[s, "replicated", ]), random_95th_replicated = quantile(RU[s, "replicated", ], .95),
    P_replicated = (1 + sum(RU[s, "replicated", ] >= OBS[s, "replicated"])) / (1 + NR),
    random_median_rate = median(RU[s, "rate", ], na.rm = TRUE), P_rate = (1 + sum(RU[s, "rate", ] >= OBS[s, "rate"], na.rm = TRUE)) / (1 + NR))))
  pool_obs <- sum(OBS[, "replicated"]); pool_rnd <- colSums(RU[, "replicated", , drop = FALSE][, 1, ])
  pool_rate_obs <- sum(OBS[, "replicated"]) / sum(OBS[, "unmasked"]); pool_rate_rnd <- colSums(RU[, "replicated", , drop = FALSE][, 1, ]) / pmax(1, colSums(RU[, "unmasked", , drop = FALSE][, 1, ]))
  U1 <- rbind(U1, data.table(set = "ALL SETS", unmasked = sum(OBS[, "unmasked"]), replicated = pool_obs, replication_rate = pool_rate_obs,
    random_median_replicated = median(pool_rnd), random_95th_replicated = quantile(pool_rnd, .95), P_replicated = (1 + sum(pool_rnd >= pool_obs)) / (1 + NR),
    random_median_rate = median(pool_rate_rnd), P_rate = (1 + sum(pool_rate_rnd >= pool_rate_obs)) / (1 + NR)))
  wt(U1, "U1_unmasked_replicated_vs_random.tsv")
  for (i in seq_len(nrow(U1))) with(U1[i], say("U1 %-32s unmasked %5d, replicated in independent sets %5d (%.0f%%); random signatures: median %.0f replicated (95th %.0f), P=%.3g; rate median %.0f%%, P=%.3g",
    set, unmasked, replicated, 100 * replication_rate, random_median_replicated, random_95th_replicated, P_replicated, 100 * random_median_rate, P_rate))
})

# ================================================================ U2. cross-set agreement
safe("U2", {
  pc0 <- pair_cors(T0); pc1 <- pair_cors(T1); ra <- vapply(RND, `[[`, numeric(1), "agr")
  w <- wilcox.test(pc1, pc0, paired = TRUE)
  wt(data.table(pair = names(pc0), rho_base = pc0, rho_adjusted = pc1), "U2_pairwise_agreement.tsv")
  wt(data.table(pairs = length(pc0), median_base = median(pc0), median_adjusted = median(pc1), pairs_improved = sum(pc1 > pc0), wilcoxon_P = w$p.value,
                random_median = median(ra), random_95th = quantile(ra, .95), P_random = (1 + sum(ra >= median(pc1))) / (1 + NR)), "U2_agreement_summary.tsv")
  say("U2 AD-signature agreement over %d pairs: median rho %.3f -> %.3f; improved in %d of %d pairs; Wilcoxon signed-rank P=%.3g; random signatures median %.3f (95th %.3f), P=%.3g",
      length(pc0), median(pc0), median(pc1), sum(pc1 > pc0), length(pc0), w$p.value, median(ra), quantile(ra, .95), (1 + sum(ra >= median(pc1))) / (1 + NR))
})

# ================================================================ U3. meta-analysis and gene sets
MT <- NULL
safe("U3", {
  z0 <- stouffer(T0, common); z1 <- stouffer(T1, common); q0 <- p.adjust(2 * pnorm(-abs(z0)), "BH"); q1 <- p.adjust(2 * pnorm(-abs(z1)), "BH")
  conc <- rowSums(sapply(T1, function(x) sign(x[common]) == sign(z1)))
  MT <<- data.table(ensembl = common, symbol = SYM, z_base = z0, FDR_base = q0, z_adjusted = z1, FDR_adjusted = q1, sets_concordant = conc, n_sets = length(sets),
                    slow_death_t = tsig[common])
  MT[, status := fcase(FDR_adjusted < .05 & FDR_base >= .05, "unmasked", FDR_base < .05 & FDR_adjusted >= .05, "masked", FDR_base < .05 & FDR_adjusted < .05, "both", default = "neither")]
  rm_ <- vapply(RND, `[[`, numeric(1), "meta_sig")
  say("U3 meta-analysis (%d sets, %d genes): AD genes base %d -> adjusted %d (unmasked %d, masked %d); random signatures: median %.0f AD genes (95th %.0f), P=%.3g",
      length(sets), length(common), sum(q0 < .05), sum(q1 < .05), sum(MT$status == "unmasked"), sum(MT$status == "masked"), median(rm_), quantile(rm_, .95), (1 + sum(rm_ >= sum(q1 < .05))) / (1 + NR))
  um <- MT[status == "unmasked"]
  say("U3 unmasked genes: %d up, %d down in AD; concordant in all %d sets: %d", sum(um$z_adjusted > 0), sum(um$z_adjusted < 0), length(sets), sum(um$sets_concordant == length(sets)))
  wt(MT[status != "neither"][order(status, -abs(z_adjusted))], "U3_meta_genes_changed.tsv")
  if (length(IDS)) {
    f0 <- gs_sig(z0); f1 <- gs_sig(z1); RG <- sapply(RND, `[[`, "gs"); if (is.list(RG)) RG <- do.call(cbind, RG)
    rnd_unmask <- rowMeans(RG < .05 & f0[rownames(RG)] >= .05, na.rm = TRUE)
    c1 <- cameraPR(setNames(z1, common), IDS)
    G <- data.table(set = names(IDS), genes = lengths(IDS), FDR_base = f0, FDR_adjusted = f1, direction = c1[names(IDS), "Direction"],
                    random_unmasking_frequency = rnd_unmask[names(IDS)])
    G[, status := fcase(FDR_adjusted < .05 & FDR_base >= .05 & random_unmasking_frequency < .05, "specifically unmasked",
                        FDR_adjusted < .05 & FDR_base >= .05, "unmasked (also by random)", FDR_base < .05 & FDR_adjusted >= .05, "masked",
                        FDR_base < .05 & FDR_adjusted < .05, "both", default = "neither")]
    rcount <- colSums(RG < .05 & f0[rownames(RG)] >= .05, na.rm = TRUE)
    wt(G[status != "neither"][order(status, FDR_adjusted)], "U3_gene_sets.tsv")
    say("U3 gene sets (%d): significant base %d -> adjusted %d; unmasked %d (random signatures median %.0f, P=%.3g); specifically unmasked (random frequency < 5%%): %d",
        nrow(G), sum(G$FDR_base < .05), sum(G$FDR_adjusted < .05), sum(grepl("unmasked", G$status)), median(rcount),
        (1 + sum(rcount >= sum(grepl("unmasked", G$status)))) / (1 + length(rcount)), sum(G$status == "specifically unmasked"))
    say("U3 specifically unmasked gene sets: %s", paste(head(G[status == "specifically unmasked"][order(FDR_adjusted), sprintf("%s %s (FDR %.2g; random %.1f%%)", set, direction, FDR_adjusted, 100 * random_unmasking_frequency)], 40), collapse = "; "))
    say("U3 masked gene sets: %s", paste(head(G[status == "masked"][order(FDR_base), set], 20), collapse = "; "))
  }
})

# ================================================================ U4. mechanism
safe("U4", {
  M4 <- rbindlist(lapply(sets, function(s) { a0 <- RES[[s]]$base; a1 <- RES[[s]]$adj[match(a0$ensembl, ensembl)]
    um <- a1$FDR < .05 & a0$FDR >= .05; if (sum(um) < 5) return(NULL)
    data.table(set = s, unmasked = sum(um), median_effect_ratio = median(abs(a1$logFC[um]) / abs(a0$logFC[um])), median_se_ratio = median(a1$se[um] / a0$se[um]),
               share_larger_effect = mean(abs(a1$logFC[um]) > abs(a0$logFC[um])), share_smaller_se = mean(a1$se[um] < a0$se[um]),
               all_genes_median_se_ratio = median(a1$se / a0$se, na.rm = TRUE)) }))
  wt(M4, "U4_mechanism.tsv")
  for (i in seq_len(nrow(M4))) with(M4[i], say("U4 %s: %d unmasked genes; AD effect size x%.2f (larger in %.0f%%), standard error x%.3f (smaller in %.0f%%; all genes x%.3f)",
    set, unmasked, median_effect_ratio, 100 * share_larger_effect, median_se_ratio, 100 * share_smaller_se, all_genes_median_se_ratio))
})

# ================================================================ U5. cellular location (ROSMAP single-nucleus)
safe("U5", {
  if (is.null(MT) || !file.exists("data/genes/symbol_to_ensembl.tsv")) stop("meta table or snRNA gene map missing")
  avail <- sub("^pseudobulk__(.*)\\.tsv\\.gz$", "\\1", list.files("data/snrna", pattern = "^pseudobulk__.*\\.tsv\\.gz$"))
  say("U5 pseudobulk cell types on disk: %s", paste(avail, collapse = ", "))
  RX <- c(Excitatory = "^exc|excit", Inhibitory = "^inh|inhib", Astrocyte = "^ast", Oligodendrocyte = "^oli", OPC = "^opc|precursor",
          Microglia = "micro|macro|mono|immune", Vascular = "endo|peri|fibro|smc|vasc")
  GROUPS <- lapply(RX, function(r) avail[grepl(r, avail, ignore.case = TRUE)])
  for (g in names(GROUPS)) say("U5 group %-15s <- %s", g, if (length(GROUPS[[g]])) paste(GROUPS[[g]], collapse = ", ") else "(no file)")
  map <- fread("data/genes/symbol_to_ensembl.tsv", na.strings = "")[!is.na(ensembl) & in_bulk_counts == TRUE]
  read_pb <- function(ct) { f <- sprintf("data/snrna/pseudobulk__%s.tsv.gz", ct); if (!file.exists(f)) return(NULL); x <- if (requireNamespace("R.utils", quietly = TRUE)) fread(f, na.strings = "") else { con <- gzfile(f); on.exit(close(con)); fread(text = readLines(con), na.strings = "") }; m <- as.matrix(x[, -1]); rownames(m) <- x[[1]]; m }
  cells <- fread("data/snrna/cells_per_group.tsv")[individual != "__unannotated__"]
  B <- load_bulk("ROSMAP__DLPFC"); S <- add_dx(copy(B$s), "ROSMAP"); S[, individualID := as.character(individualID)]; S <- S[!duplicated(individualID)]
  S[, ad := fcase(dx == "AD", 1L, dx == "CT", 0L, default = NA_integer_)]
  um <- MT[status == "unmasked"]; pool <- MT[status == "neither"]
  dec <- function(z) cut(abs(z), quantile(abs(MT$z_adjusted), 0:10 / 10), include.lowest = TRUE)
  out <- list(); genes_out <- list()
  for (g in names(GROUPS)) {
    ms <- Filter(Negate(is.null), lapply(GROUPS[[g]], read_pb)); if (!length(ms)) next
    gg <- Reduce(union, lapply(ms, rownames)); ii <- Reduce(union, lapply(ms, colnames)); M <- matrix(0, length(gg), length(ii), dimnames = list(gg, ii))
    for (m in ms) M[rownames(m), colnames(m)] <- M[rownames(m), colnames(m)] + m
    M <- M[rownames(M) %in% map$symbol, , drop = FALSE]; rownames(M) <- map$ensembl[match(rownames(M), map$symbol)]; M <- M[!duplicated(rownames(M)), , drop = FALSE]
    nc <- cells[cell_type %in% GROUPS[[g]] | gsub("[^a-z]", "", tolower(cell_type)) %in% gsub("[^a-z]", "", tolower(GROUPS[[g]])), .(n = sum(n_cells)), by = individual]
    if (!nrow(nc)) { say("U5 %s: no nucleus counts match %s in cells_per_group.tsv (types there: %s)", g, paste(GROUPS[[g]], collapse = ","), paste(unique(cells$cell_type), collapse = ", ")); next }
    D <- S[individualID %in% colnames(M) & !is.na(ad)]; D[, n := nc$n[match(individualID, nc$individual)]]
    D <- D[!is.na(n) & n >= 5 & complete.cases(D[, .(age, age_censored, sex, pmi)])]
    if (sum(D$ad == 1) < 10 || sum(D$ad == 0) < 10) { say("U5 %s: too few individuals (AD %d, control %d)", g, sum(D$ad == 1), sum(D$ad == 0)); next }
    y <- DGEList(M[, D$individualID]); keep <- filterByExpr(y, group = D$ad); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
    X <- design_of(D, c("age", "age_censored", "sex", "pmi")); X <- cbind(X, lognuc = log(D$n), AD = D$ad)
    f <- eBayes(lmFit(voom(y, X), X)); tc <- f$t[, "AD"]; qc <- p.adjust(f$p.value[, "AD"], "BH")
    u <- um[ensembl %in% names(tc)]; p <- pool[ensembl %in% names(tc)]
    conc <- mean(sign(tc[u$ensembl]) == sign(u$z_adjusted))
    du <- dec(u$z_adjusted); dp <- dec(p$z_adjusted); need <- table(du)
    nul <- replicate(1000, { i <- unlist(lapply(names(need)[need > 0], function(k) { c <- which(dp == k); if (!length(c)) integer(0) else c[sample.int(length(c), need[[k]], replace = length(c) < need[[k]])] }))
      mean(sign(tc[p$ensembl[i]]) == sign(p$z_adjusted[i])) })
    out[[g]] <- data.table(cell_group = g, individuals = nrow(D), AD = sum(D$ad == 1), unmasked_genes_tested = nrow(u), sign_concordance = conc,
                           matched_null = mean(nul), P = (1 + sum(nul >= conc)) / 1001, unmasked_genes_FDR05_in_cell = sum(qc[u$ensembl] < .05 & sign(tc[u$ensembl]) == sign(u$z_adjusted)))
    genes_out[[g]] <- data.table(cell_group = g, ensembl = u$ensembl, symbol = u$symbol, bulk_z = u$z_adjusted, cell_t = tc[u$ensembl], cell_FDR = qc[u$ensembl])
  }
  U5 <- rbindlist(out); wt(U5, "U5_cellular_location.tsv")
  G5 <- rbindlist(genes_out)[cell_FDR < .05 & sign(cell_t) == sign(bulk_z)]; wt(G5[order(cell_group, cell_FDR)], "U5_unmasked_genes_within_cell_types.tsv")
  for (i in seq_len(nrow(U5))) with(U5[i], say("U5 %-15s n=%d (AD %d): %d unmasked genes; same direction as bulk %.0f%% (matched genes %.0f%%), P=%.3g; significant within the cell type %d",
    cell_group, individuals, AD, unmasked_genes_tested, 100 * sign_concordance, 100 * matched_null, P, unmasked_genes_FDR05_in_cell))
  say("U5 unmasked genes significant within cell types (top): %s", paste(head(G5[order(cell_FDR), sprintf("%s:%s", symbol, cell_group)], 40), collapse = ", "))
})

# ================================================================ U6. Mayo metabolome, AD
safe("U6", {
  p <- paired("Mayo", "Mayo__TCX", TRUE); s <- copy(p$s); s[, ad := mayo_label(s)]; s[, sds := as.vector(scale(sig_score(zcols(p$G), tsig)))]
  ann <- fread("data/metab/Mayo_annotation.tsv"); keep <- !is.na(s$ad); terms <- c(setdiff(p$base, "dx"), p$comp$keep)
  X <- design_of(s[keep], terms); M <- p$M[keep, , drop = FALSE]
  f0 <- eBayes(lmFit(t(M), cbind(X, out = s$ad[keep]))); f1 <- eBayes(lmFit(t(M), cbind(X, sds = s$sds[keep], out = s$ad[keep])))
  q0 <- p.adjust(f0$p.value[, "out"], "BH"); q1 <- p.adjust(f1$p.value[, "out"], "BH")
  say("U6 Mayo metabolome AD (n=%d; AD %d, control %d): metabolites FDR<0.05 base %d -> adjusted %d (unmasked %d, masked %d)", sum(keep), sum(s$ad == 1, na.rm = TRUE),
      sum(s$ad == 0, na.rm = TRUE), sum(q0 < .05), sum(q1 < .05), sum(q1 < .05 & q0 >= .05), sum(q0 < .05 & q1 >= .05))
  nm <- intersect(c("chemical_name", "CHEMICAL_NAME", "name"), names(ann))[1]
  wt(data.table(metabolite = colnames(M), name = if (!is.na(nm)) ann[[nm]][match(colnames(M), ann$metabolite)] else NA, sub_pathway = ann$sub_pathway[match(colnames(M), ann$metabolite)],
                t_base = f0$t[, "out"], FDR_base = q0, t_adjusted = f1$t[, "out"], FDR_adjusted = q1)[FDR_base < .05 | FDR_adjusted < .05], "U6_mayo_metabolome_AD.tsv")
})

writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
say("finished %s", format(Sys.time()))
