#!/usr/bin/env Rscript
# 41_enzymes.R - do a metabolite's own enzymes carry the transcriptome-metabolome coupling? (run 3, S1 supplement)
#
# Metabolite -> Human-GEM metabolite by HMDB, then KEGG (41a); enzyme genes = genes of every Human-GEM reaction that
# produces or consumes it, restricted to measured genes. Metabolites with 3-300 measured enzyme genes are tested
# (currency metabolites such as ATP or water, with thousands of reactions, are excluded).
# For each metabolite: ridge model on its enzyme genes versus 100 random gene sets of the same size, each random gene
# drawn from the same mean-expression decile as the enzyme gene it replaces (enzyme genes excluded). Same model, nested
# cross-validation and penalty grid as S1 (no covariates), and the SAME fold split for the enzyme model and its random
# sets, so differences come from the genes alone. Empirical P = (1 + #random R2 >= enzyme R2) / 101.
# PRE-SPECIFIED READING (written before running):
#   enzyme genes ~ matched random genes -> the coupling is not carried by local enzyme expression; together with S2 it is
#       carried by a shared physiological state
#   enzyme genes > matched random genes -> a measurable local enzymatic contribution exists; report its size
# Run from ~/pmbrain:  Rscript code/41_enzymes.R       (requires data/genes/humangem_metabolite_enzymes.tsv from 41a)
source("code/lib_r1.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(20261101)
OUT <- "results/run3/enzymes"; say <- reporter(OUT)
NRAND <- 100; KOUT <- 5; KIN <- 5; LAM <- 10^seq(-3, 3, length.out = 13)
# ---- S1 model, unchanged (10_S1_prediction.R)
ridge_path <- function(Xtr, Ytr, Xte, lam_rel) {
  mu <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
  Xtr <- sweep(sweep(Xtr, 2, mu), 2, sdv, "/"); Xte <- sweep(sweep(Xte, 2, mu), 2, sdv, "/")
  ym <- colMeans(Ytr); Yc <- sweep(Ytr, 2, ym)
  sv <- svd(Xtr); d2 <- sv$d^2; lam <- mean(d2) * lam_rel
  UtY <- crossprod(sv$u, Yc); XV <- Xte %*% sv$v
  lapply(lam, function(l) sweep(XV %*% (UtY * (sv$d / (d2 + l))), 2, ym, "+"))
}
folds <- function(n, k) sample(rep_len(seq_len(k), n))
choose_lambda <- function(X, Y) {
  f <- folds(nrow(X), KIN); mse <- matrix(0, length(LAM), ncol(Y))
  for (i in seq_len(KIN)) { P <- ridge_path(X[f != i, , drop = FALSE], Y[f != i, , drop = FALSE], X[f == i, , drop = FALSE], LAM)
    for (l in seq_along(LAM)) mse[l, ] <- mse[l, ] + colSums((Y[f == i, , drop = FALSE] - P[[l]])^2) }
  apply(mse, 2, which.min)
}
nested_r2 <- function(X, Y) {
  f <- folds(nrow(X), KOUT); sse <- sst <- numeric(ncol(Y))
  for (k in seq_len(KOUT)) {
    tr <- f != k; li <- choose_lambda(X[tr, , drop = FALSE], Y[tr, , drop = FALSE])
    P <- ridge_path(X[tr, , drop = FALSE], Y[tr, , drop = FALSE], X[!tr, , drop = FALSE], LAM)
    pred <- sapply(seq_len(ncol(Y)), function(j) P[[li[j]]][, j])
    sse <- sse + colSums((Y[!tr, , drop = FALSE] - pred)^2)
    sst <- sst + colSums(sweep(Y[!tr, , drop = FALSE], 2, colMeans(Y[tr, , drop = FALSE]))^2)
  }
  1 - sse / sst
}
# ---- Human-GEM links
hg <- fread("data/genes/humangem_metabolite_enzymes.tsv", na.strings = "", colClasses = "character")
norm_hmdb <- function(x) { n <- suppressWarnings(as.integer(sub("^HMDB", "", toupper(x)))); ifelse(is.na(n), NA_character_, sprintf("HMDB%07d", n)) }
split_ids <- function(x) { x <- unlist(strsplit(ifelse(is.na(x), "", x), "[,;| ]+")); x[nzchar(x)] }
gene_by <- list(hmdb = list(), kegg = list())
for (i in seq_len(nrow(hg))) { g <- split_ids(hg$genes[i]); if (!length(g)) next
  for (h in norm_hmdb(split_ids(hg$hmdb[i]))) if (!is.na(h)) gene_by$hmdb[[h]] <- union(gene_by$hmdb[[h]], g)
  for (k in toupper(split_ids(hg$kegg[i]))) gene_by$kegg[[k]] <- union(gene_by$kegg[[k]], g) }
say("Human-GEM: %d metabolites; %d HMDB and %d KEGG identifiers linked to enzyme genes", nrow(hg), length(gene_by$hmdb), length(gene_by$kegg))

MAP <- list(); RES <- list()
for (co in c("ROSMAP", "Mayo")) {
  p <- paired(co, if (co == "ROSMAP") "ROSMAP__DLPFC" else "Mayo__TCX", with_comp = FALSE)
  G <- p$G[, apply(p$G, 2, var) > 0]; M <- p$M
  am <- fread(sprintf("data/metab/%s_annotation.tsv", co), na.strings = "", colClasses = list(character = c("hmdb", "kegg")))
  am <- am[metabolite %in% colnames(M)]
  links <- lapply(seq_len(nrow(am)), function(i) {
    h <- norm_hmdb(split_ids(am$hmdb[i])); h <- h[!is.na(h) & h %in% names(gene_by$hmdb)]
    if (length(h)) return(list(via = "HMDB", genes = unique(unlist(gene_by$hmdb[h]))))
    k <- toupper(split_ids(am$kegg[i])); k <- k[k %in% names(gene_by$kegg)]
    if (length(k)) return(list(via = "KEGG", genes = unique(unlist(gene_by$kegg[k])))); list(via = "none", genes = character(0)) })
  am[, `:=`(via = sapply(links, `[[`, "via"), n_enzymes_gem = lengths(lapply(links, `[[`, "genes")),
            n_enzymes_measured = sapply(links, function(l) sum(l$genes %in% colnames(G))))]
  am[, tested := n_enzymes_measured >= 3 & n_enzymes_measured <= 300]
  MAP[[co]] <- data.table(cohort = co, metabolites = nrow(am), with_HMDB = sum(!is.na(am$hmdb)), with_KEGG = sum(!is.na(am$kegg)),
                          mapped_to_HumanGEM = sum(am$via != "none"), via_HMDB = sum(am$via == "HMDB"), via_KEGG = sum(am$via == "KEGG"),
                          with_measured_enzymes = sum(am$n_enzymes_measured > 0), tested_3_to_300 = sum(am$tested),
                          excluded_over_300 = sum(am$n_enzymes_measured > 300))
  say("%s mapping: %d metabolites | mapped to Human-GEM %d (HMDB %d, KEGG %d) | with measured enzyme genes %d | tested (3-300 enzymes) %d | excluded as currency (> 300) %d",
      co, nrow(am), MAP[[co]]$mapped_to_HumanGEM, MAP[[co]]$via_HMDB, MAP[[co]]$via_KEGG, MAP[[co]]$with_measured_enzymes, MAP[[co]]$tested_3_to_300, MAP[[co]]$excluded_over_300)
  dec <- cut(rank(colMeans(G)), 10, labels = FALSE); names(dec) <- colnames(G)
  tst <- am[tested == TRUE]
  RES[[co]] <- rbindlist(mclapply(seq_len(nrow(tst)), function(j) {
    met <- tst$metabolite[j]; enz <- intersect(links[[match(met, am$metabolite)]]$genes, colnames(G)); y <- M[, met, drop = FALSE]
    seed <- 900000 + j
    set.seed(seed); obs <- nested_r2(G[, enz, drop = FALSE], y)
    pool <- split(setdiff(colnames(G), enz), dec[setdiff(colnames(G), enz)])
    rnd <- sapply(seq_len(NRAND), function(b) { set.seed(seed * 1000 + b)
      gsel <- unlist(lapply(split(enz, dec[enz]), function(e) sample(pool[[as.character(dec[e[1]])]], length(e))))
      set.seed(seed); nested_r2(G[, gsel, drop = FALSE], y) })               # same folds as the enzyme model
    data.table(cohort = co, metabolite = met, name = tst$name[j], super_pathway = tst$super_pathway[j], sub_pathway = tst$sub_pathway[j],
               n_enzymes = length(enz), r2_enzymes = obs, r2_random_median = median(rnd), r2_random_95th = quantile(rnd, .95),
               P_empirical = (1 + sum(rnd >= obs)) / (1 + NRAND))
  }, mc.cores = NCORES))
  s1 <- file.path("results/run1/S1_prediction", sprintf("S1_%s_per_metabolite.tsv", co))
  if (file.exists(s1)) { s1 <- fread(s1); RES[[co]][, r2_all_genes_S1 := s1$r2[match(metabolite, s1$metabolite)]] }
}
MAP <- rbindlist(MAP); fwrite(MAP, file.path(OUT, "mapping_rates.tsv"), sep = "\t")
R <- rbindlist(RES, fill = TRUE); R[, FDR := p.adjust(P_empirical, "BH"), by = cohort]
fwrite(R, file.path(OUT, "enzymes_vs_matched_random.tsv"), sep = "\t")
for (co in unique(R$cohort)) { x <- R[cohort == co]; dlt <- x$r2_enzymes - x$r2_random_median
  say("%s (%d metabolites): enzyme R2 median %.3f vs matched-random median %.3f | enzymes above the random median in %d (%.0f%%) | median difference %+.4f, Wilcoxon signed-rank P = %.2g | empirical P < 0.05 in %d (%.0f%%; 5%% expected by chance), FDR < 0.05 in %d%s",
      co, nrow(x), median(x$r2_enzymes), median(x$r2_random_median), sum(dlt > 0), 100 * mean(dlt > 0), median(dlt), wilcox.test(dlt)$p.value,
      sum(x$P_empirical < .05), 100 * mean(x$P_empirical < .05), sum(x$FDR < .05),
      if ("r2_all_genes_S1" %in% names(x)) sprintf(" | same metabolites with all genes (S1): median R2 %.3f", median(x$r2_all_genes_S1, na.rm = TRUE)) else "") }
by_class <- R[, .(n = .N, above_random = mean(r2_enzymes > r2_random_median), median_diff = median(r2_enzymes - r2_random_median)), by = .(cohort, super_pathway)][order(cohort, -n)]
fwrite(by_class, file.path(OUT, "enzymes_by_super_pathway.tsv"), sep = "\t")
say("by super-pathway (share of metabolites whose enzymes beat the random median): %s",
    paste(by_class[n >= 5, sprintf("%s/%s %d: %.0f%%", cohort, super_pathway, n, 100 * above_random)], collapse = " | "))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
