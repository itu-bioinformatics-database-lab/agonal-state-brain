#!/usr/bin/env Rscript
# 42_benchmark.R - before vs after separating the agonal state from disease: predictive and replication benchmark.
#
# Run from the repository root:  Rscript code/42_benchmark.R [repeats] [folds]   (default 5 x 10)
# Independent of 41_unmasking.R. All settings below were fixed before the run.
#
# Data sets: every AMP-AD set used in the study (ROSMAP DLPFC, ACC, PCC; Mayo TCX; MSBB frontal pole, inferior frontal,
#   superior temporal, parahippocampal), RNA layer; ROSMAP DLPFC and Mayo TCX also metabolome layer (paired individuals).
# Targets (binary, pre-specified cut-offs; a target is used when each class has >= 20 individuals):
#   AD (ROSMAP cogdx 4-5 vs 1; Mayo neuropathological AD vs control; MSBB CERAD 2-3 vs 1), Braak V-VI vs 0-II,
#   ROSMAP: CERAD neuritic plaques (1-2 vs 3-4), MMSE < 24 vs >= 24, cognitive impairment (cogdx 2-5 vs 1);
#   Mayo: Thal phase 3-5 vs 0-1; MSBB: CDR >= 1 vs <= 0.5.
# Representations (all fitted on the training fold only):
#   before = features residualized on technical covariates (RIN, batch, mapping rate, PMI);
#   after  = the same plus the slow-death score (GTEx signature, training-fold standardization and residualization).
# Feature sets, chosen inside each training fold by limma (target + age + sex [+ APOE e4]):
#   before = top K by the model without the slow-death score; after = top K by the model with it;
#   unmasked = significant (FDR < 0.05) only with the slow-death score (up to K; used when >= 10 in the fold);
#   random = random features of the same number, after representation (null);
#   clinical only = age, sex (+ APOE e4 where available).
#   Every feature set is run without and with the clinical variables. K = 100 genes, 50 pathways, 50 metabolites.
# Layers: gene; pathway (mean standardized expression of Hallmark and GO:BP sets, 15-500 genes); metabolite.
# Models: L2 logistic regression (glmnet, inner CV for lambda), random forest (ranger, 500 trees), SVM (radial, e1071),
#   gradient boosting (xgboost, 200 rounds, depth 3, eta 0.05).
# Evaluation: repeated stratified 10-fold CV; AUROC per fold and pooled out-of-fold per repeat.
# Statistics: corrected repeated k-fold t-test (Nadeau & Bengio; Bouckaert & Frank) on fold-level AUROC differences;
#   DeLong test on pooled out-of-fold predictions (first repeat); Benjamini-Hochberg within each comparison family;
#   across all data sets, targets, layers and models: share improved and Wilcoxon signed-rank test.
# Also: (T) cross-cohort transfer for AD (train in one cohort, test unchanged in each other cohort; DeLong);
#       (R) full-data differential expression before/after for genes and pathways in every set, and replication of
#           unmasked genes in the other cohorts (pi1 and sign concordance against |t|-matched genes).
# Output: results/run_benchmark/ (aggregate tables only) and report.txt.
source("code/lib_r1.R")
args <- commandArgs(trailingOnly = TRUE)
NREP <- if (length(args) >= 1) as.integer(args[1]) else 5L; NFOLD <- if (length(args) >= 2) as.integer(args[2]) else 10L
KG <- 100L; KP <- 50L; KM <- 50L; MIN_UNMASK <- 10L; MIN_CLASS <- 20L
RNGkind("L'Ecuyer-CMRG"); set.seed(20261223)
OUT <- "results/run_benchmark"; say <- reporter(OUT)
WORKERS <- max(1L, min(NCORES, as.integer(Sys.getenv("BENCH_WORKERS", "48"))))
safe <- function(name, expr) tryCatch({ expr; invisible(TRUE) }, error = function(e) { say("[%s] FAILED: %s", name, conditionMessage(e)); invisible(FALSE) })
wt <- function(x, f) fwrite(x, file.path(OUT, f), sep = "\t")
first_col <- function(D, pattern) { x <- grep(pattern, names(D), ignore.case = TRUE, value = TRUE); if (length(x)) x[1] else NA_character_ }
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
PKG <- c(LR = "glmnet", RF = "ranger", SVM = "e1071", XGB = "xgboost")
MODELS <- names(PKG)[vapply(PKG, requireNamespace, logical(1), quietly = TRUE)]
say("42_benchmark.R | %s | %d x %d-fold CV | workers %d | models: %s (missing: %s)", format(Sys.time()), NREP, NFOLD, WORKERS,
    paste(MODELS, collapse = ", "), paste(setdiff(names(PKG), MODELS), collapse = ", "))
if (!length(MODELS)) stop("no model package available (glmnet, ranger, e1071, xgboost)")
de <- fread("results/run1/S2B_gtex/S2B_signature_full_DE.tsv"); tsig <- setNames(de$t, de$ensembl)
ann_g <- fread("data/genes/gene_annotation.tsv", na.strings = "")
SETS <- c("ROSMAP__DLPFC", "ROSMAP__ACC", "ROSMAP__PCC", "Mayo__TCX", "MSBB__frontal_pole", "MSBB__inferior_frontal_gyrus",
          "MSBB__superior_temporal_gyrus", "MSBB__parahippocampal_gyrus")
SETS <- SETS[file.exists(file.path("data", SETS, "dge.rds"))]
PAIRED <- c(ROSMAP__DLPFC = "ROSMAP", Mayo__TCX = "Mayo")
cohort_of <- function(set) sub("__.*", "", set)

# ================================================================ labels and targets
mayo_dx <- function(s) {
  for (cc in grep("diag|dx|neuropath", names(s), ignore.case = TRUE, value = TRUE)) {
    d <- tolower(trimws(as.character(s[[cc]])))
    ad <- grepl("alzheimer", d) | d %in% c("ad", "definite ad", "probable ad") | grepl("^ad[^a-z]", d); ct <- grepl("control|ctrl|normal|^cn$|^nci$|^ct$|^con$", d)   # Mayo: "ct"
    if (sum(ad) >= 10 && sum(ct) >= 10) return(fifelse(ad, 1L, fifelse(ct, 0L, NA_integer_)))
  }
  rep(NA_integer_, nrow(s))
}
targets_of <- function(s, set) {
  co <- cohort_of(set); T <- list()
  if (co == "ROSMAP") { cg <- num(s$cogdx); T$AD <- fcase(cg %in% 4:5, 1L, cg == 1, 0L, default = NA_integer_)
    T$Cognitive_impairment <- fcase(cg %in% 2:5, 1L, cg == 1, 0L, default = NA_integer_)
    ce <- first_col(s, "cerad"); if (!is.na(ce)) { x <- num(s[[ce]]); T$CERAD_plaques <- fcase(x %in% 1:2, 1L, x %in% 3:4, 0L, default = NA_integer_) }
    mm <- first_col(s, "mmse"); if (!is.na(mm)) { x <- num(s[[mm]]); T$MMSE_below_24 <- fcase(x < 24, 1L, x >= 24, 0L, default = NA_integer_) } }
  if (co == "Mayo") { T$AD <- mayo_dx(s); th <- first_col(s, "thal"); if (!is.na(th)) { x <- num(s[[th]]); T$Thal_3_5 <- fcase(x >= 3, 1L, x <= 1, 0L, default = NA_integer_) } }
  if (co == "MSBB") { ce <- first_col(s, "cerad"); if (!is.na(ce)) { x <- num(s[[ce]]); T$AD <- fcase(x %in% 2:3, 1L, x == 1, 0L, default = NA_integer_) }
    cd <- first_col(s, "cdr"); if (!is.na(cd)) { x <- num(s[[cd]]); T$CDR_1plus <- fcase(x >= 1, 1L, x <= 0.5, 0L, default = NA_integer_) } }
  br <- first_col(s, "braak"); if (!is.na(br)) { x <- num(s[[br]]); T$Braak_5_6 <- fcase(x >= 5, 1L, x <= 2, 0L, default = NA_integer_) }
  Filter(function(y) sum(y == 1, na.rm = TRUE) >= MIN_CLASS && sum(y == 0, na.rm = TRUE) >= MIN_CLASS, T)
}
clinical_of <- function(s) {
  C <- data.table(age = num(s$age), sex = as.integer(factor(s$sex)) - 1L)
  if ("age_censored" %in% names(s)) C[, age_censored := num(s$age_censored)]
  ap <- first_col(s, "apoe")
  if (!is.na(ap)) { x <- as.character(s[[ap]]); e4 <- ifelse(grepl("^[234]{2}$", x), nchar(gsub("[^4]", "", x)), num(x)); if (mean(!is.na(e4)) > 0.8) C[, apoe4 := e4] }
  as.matrix(C[, lapply(.SD, function(v) { v[!is.finite(v)] <- NA; v })])
}

# ================================================================ gene sets -> pathway incidence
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
say("Gene sets loaded: %d", length(GS))
incidence <- function(genes) {
  if (!length(GS)) return(NULL); sy <- ann_g$symbol[match(genes, ann_g$ensembl)]
  idx <- lapply(GS, function(g) which(sy %in% g)); idx <- idx[lengths(idx) >= 15 & lengths(idx) <= 500]
  if (!length(idx)) return(NULL)
  idx
}
pscore <- function(Z, W) { P <- vapply(W, function(i) rowMeans(Z[, i, drop = FALSE]), numeric(nrow(Z))); if (is.null(dim(P))) P <- matrix(P, nrow = 1); colnames(P) <- names(W); P }

# ================================================================ fold-level helpers (training-fold fitting only)
std_fit <- function(M, tr) { mu <- colMeans(M[tr, , drop = FALSE]); sd <- sqrt(pmax(colMeans(M[tr, , drop = FALSE]^2) - mu^2, 0)); sd[!is.finite(sd) | sd < 1e-8] <- 1
  sweep(sweep(M, 2, mu), 2, sd, "/") }
resid_fit <- function(M, X, tr) { B <- qr.coef(qr(X[tr, , drop = FALSE]), M[tr, , drop = FALSE]); B[is.na(B)] <- 0; M - X %*% B }
sig_fit <- function(L, Xt, tr) { g <- intersect(colnames(L), names(tsig)); Z <- std_fit(L[, g, drop = FALSE], tr)
  raw <- as.vector(Z %*% tsig[g]) / sum(abs(tsig[g])); as.vector(resid_fit(matrix(raw), Xt, tr)) }
clin_fit <- function(C, tr) { for (j in seq_len(ncol(C))) { m <- median(C[tr, j], na.rm = TRUE); C[is.na(C[, j]), j] <- if (is.finite(m)) m else 0 }; std_fit(C, tr) }
de_fit <- function(M, D, tr) { f <- eBayes(lmFit(t(M[tr, , drop = FALSE]), D[tr, , drop = FALSE]), trend = TRUE)
  p <- f$p.value[, "y"]; p[!is.finite(p)] <- 1; list(P = p, FDR = p.adjust(p, "BH"), t = f$t[, "y"]) }
fit_predict <- function(m, Xtr, ytr, Xte) tryCatch(switch(m,
  LR = { f <- glmnet::cv.glmnet(Xtr, ytr, family = "binomial", alpha = 0, nfolds = 5); as.vector(predict(f, Xte, s = "lambda.min", type = "response")) },
  RF = { f <- ranger::ranger(x = Xtr, y = factor(ytr, levels = 0:1), num.trees = 500, probability = TRUE, num.threads = 1, seed = 7); predict(f, Xte)$predictions[, "1"] },
  SVM = { f <- e1071::svm(Xtr, factor(ytr, levels = 0:1), kernel = "radial", probability = TRUE); attr(predict(f, Xte, probability = TRUE), "probabilities")[, "1"] },
  XGB = { f <- xgboost::xgb.train(params = list(objective = "binary:logistic", eta = 0.05, max_depth = 3, subsample = 0.8, colsample_bytree = 0.8, nthread = 1),
            data = xgboost::xgb.DMatrix(Xtr, label = ytr), nrounds = 200, verbose = 0); predict(f, xgboost::xgb.DMatrix(Xte)) }),
  error = function(e) rep(NA_real_, nrow(Xte)))
auc <- function(p, y) if (anyNA(p) || length(unique(y)) < 2) NA_real_ else auroc(p, y)
delong <- function(y, p1, p2) {
  ok <- is.finite(p1) & is.finite(p2); y <- y[ok]; p1 <- p1[ok]; p2 <- p2[ok]; pos <- y == 1; m <- sum(pos); n <- sum(!pos)
  if (m < 2 || n < 2) return(c(diff = NA, P = NA))
  pl <- function(p) { X <- p[pos]; Y <- p[!pos]; ra <- rank(c(X, Y)); list(a = mean((ra[1:m] - rank(X)) / n), v10 = (ra[1:m] - rank(X)) / n, v01 = 1 - (ra[(m + 1):(m + n)] - rank(Y)) / m) }
  a <- pl(p1); b <- pl(p2); S <- cov(cbind(a$v10, b$v10)) / m + cov(cbind(a$v01, b$v01)) / n
  d <- a$a - b$a; se <- sqrt(max(S[1, 1] + S[2, 2] - 2 * S[1, 2], 1e-12)); c(diff = d, P = 2 * pnorm(-abs(d / se)))
}
nb_test <- function(d, ratio) { d <- d[is.finite(d)]; J <- length(d); if (J < 3 || var(d) == 0) return(c(mean = mean(d), P = NA))
  t <- mean(d) / sqrt((1 / J + ratio) * var(d)); c(mean = mean(d), P = 2 * pt(-abs(t), J - 1)) }

# one fold: all layers, feature sets, clinical on/off, models
run_fold <- function(task, tr, te) {
  y <- task$y; C <- clin_fit(task$clin, tr); D <- cbind(Intercept = 1, y = y, C)
  sds <- sig_fit(task$Lsig, task$XtSig, tr)
  Rb <- resid_fit(task$Feat, task$XtFeat, tr); Ra <- resid_fit(task$Feat, cbind(task$XtFeat, sds = sds), tr)
  layers <- list()
  if (task$kind == "RNA") {
    layers$gene <- list(b = Rb, a = Ra, K = KG)
    if (!is.null(task$W)) layers$pathway <- list(b = pscore(std_fit(Rb, tr), task$W), a = pscore(std_fit(Ra, tr), task$W), K = KP)
  } else layers$metabolite <- list(b = Rb, a = Ra, K = KM)
  res <- list(); pred <- list(); info <- list()
  add <- function(layer, cfg, clin, X) for (m in MODELS) {
    Xs <- std_fit(X, tr); if (clin) Xs <- cbind(Xs, C)
    p <- fit_predict(m, Xs[tr, , drop = FALSE], y[tr], Xs[te, , drop = FALSE]); key <- paste(layer, cfg, if (clin) "+clinical" else "alone", m, sep = "|")
    res[[key]] <<- auc(p, y[te]); pred[[key]] <<- p }
  for (m in MODELS) { p <- fit_predict(m, C[tr, , drop = FALSE], y[tr], C[te, , drop = FALSE]); key <- paste("clinical", "clinical only", "alone", m, sep = "|")
    res[[key]] <- auc(p, y[te]); pred[[key]] <- p }
  for (ly in names(layers)) {
    L <- layers[[ly]]; sb <- de_fit(L$b, D, tr); sa <- de_fit(L$a, D, tr); K <- min(L$K, ncol(L$b))
    um <- which(sa$FDR < .05 & sb$FDR >= .05); um <- um[order(sa$P[um])][seq_len(min(length(um), K))]
    sets <- list(before = list(L$b, order(sb$P)[1:K]), after = list(L$a, order(sa$P)[1:K]),
                 random = list(L$a, sample.int(ncol(L$a), if (length(um) >= MIN_UNMASK) length(um) else K)))
    if (length(um) >= MIN_UNMASK) sets$unmasked <- list(L$a, um)
    info[[ly]] <- c(unmasked = length(which(sa$FDR < .05 & sb$FDR >= .05)), sig_before = sum(sb$FDR < .05), sig_after = sum(sa$FDR < .05))
    for (cfg in names(sets)) for (clin in c(FALSE, TRUE)) add(ly, cfg, clin, sets[[cfg]][[1]][, sets[[cfg]][[2]], drop = FALSE])
  }
  list(auc = res, pred = pred, te = te, info = info)
}

# ================================================================ tasks
make_tasks <- function() {
  tasks <- list()
  for (set in SETS) safe(paste("prepare", set), {
    B <- load_bulk(set); s <- copy(B$s)
    tech <- intersect(c("RIN", "uniq_frac", "batch", "pmi"), names(s)); tech <- tech[vapply(tech, function(b) length(unique(na.omit(s[[b]]))) > 1, logical(1))]
    if ("pmi" %in% tech && mean(!is.na(s$pmi)) < 0.8) tech <- setdiff(tech, "pmi")
    s <- s[complete.cases(s[, c(tech, "age", "sex"), with = FALSE])]
    L <- B$L[s$sample, , drop = FALSE]; L <- L[, apply(L, 2, var) > 0, drop = FALSE]
    Xt <- design_of(s, tech); W <- incidence(colnames(L)); Tg <- targets_of(s, set); Cl <- clinical_of(s)
    for (tg in names(Tg)) { k <- which(!is.na(Tg[[tg]]))
      tasks[[paste(set, "RNA", tg, sep = "|")]] <- list(id = paste(set, "RNA", tg, sep = "|"), set = set, layer_group = "RNA", target = tg, kind = "RNA",
        y = Tg[[tg]][k], Feat = L[k, ], Lsig = L[k, ], XtFeat = Xt[k, , drop = FALSE], XtSig = Xt[k, , drop = FALSE], W = W, clin = Cl[k, , drop = FALSE]) }
    say("prepared %s: %d samples, %d genes, %d pathways, technical covariates %s; targets: %s", set, nrow(L), ncol(L), if (is.null(W)) 0L else length(W),
        paste(tech, collapse = ","), paste(sprintf("%s (%d/%d)", names(Tg), sapply(Tg, function(y) sum(y == 1, na.rm = TRUE)), sapply(Tg, function(y) sum(y == 0, na.rm = TRUE))), collapse = ", "))
    if (set %in% names(PAIRED)) {
      p <- paired(PAIRED[[set]], set, FALSE); ps <- copy(p$s)
      ptech <- intersect(c("RIN", "uniq_frac", "batch"), names(ps)); Xp <- design_of(ps, ptech); Tm <- targets_of(ps, set); Cm <- clinical_of(ps)
      M <- p$M[, apply(p$M, 2, var) > 0, drop = FALSE]
      for (tg in names(Tm)) { k <- which(!is.na(Tm[[tg]]))
        tasks[[paste(set, "metabolome", tg, sep = "|")]] <- list(id = paste(set, "metabolome", tg, sep = "|"), set = set, layer_group = "metabolome", target = tg, kind = "metabolome",
          y = Tm[[tg]][k], Feat = M[k, ], Lsig = p$G[k, ], XtFeat = matrix(1, length(k), 1, dimnames = list(NULL, "Intercept")), XtSig = Xp[k, , drop = FALSE], W = NULL, clin = Cm[k, , drop = FALSE]) }
      say("prepared %s metabolome: %d individuals, %d metabolites; targets: %s", set, nrow(M), ncol(M), paste(names(Tm), collapse = ", "))
    }
  })
  tasks
}
TASKS <- make_tasks(); say("Tasks: %d", length(TASKS))

# ================================================================ cross-validation
FOLD_AUC <- list(); POOLED <- list(); CMP <- list(); INFO <- list()
for (tk in TASKS) safe(paste("CV", tk$id), {
  y <- tk$y; n <- length(y); folds <- list()
  for (r in seq_len(NREP)) { set.seed(1000 * r + nchar(tk$id)); f <- integer(n)
    for (cl in 0:1) { i <- which(y == cl); f[i] <- sample(rep_len(seq_len(NFOLD), length(i))) }
    for (k in seq_len(NFOLD)) folds[[length(folds) + 1]] <- list(r = r, k = k, te = which(f == k)) }
  t0 <- Sys.time()
  FR <- mclapply(folds, function(fd) { set.seed(fd$r * 100 + fd$k); run_fold(tk, setdiff(seq_len(n), fd$te), fd$te) }, mc.cores = WORKERS, mc.preschedule = FALSE)
  okf <- !vapply(FR, inherits, logical(1), "try-error"); if (!all(okf)) say("CV %s: %d folds failed: %s", tk$id, sum(!okf), as.character(FR[!okf][[1]]))
  keys <- unique(unlist(lapply(FR[okf], function(x) names(x$auc))))
  FA <- rbindlist(lapply(which(okf), function(i) data.table(cfg = names(FR[[i]]$auc), auc = unlist(FR[[i]]$auc), rep = folds[[i]]$r, fold = folds[[i]]$k)))
  FA[, c("layer", "features", "clinical", "model") := tstrsplit(cfg, "|", fixed = TRUE)]; FA[, task := tk$id]
  OOF <- lapply(keys, function(kk) { M <- matrix(NA_real_, n, NREP); for (i in which(okf)) if (!is.null(FR[[i]]$pred[[kk]])) M[FR[[i]]$te, folds[[i]]$r] <- FR[[i]]$pred[[kk]]; M }); names(OOF) <- keys
  pauc <- function(p) { ok <- is.finite(p); if (sum(ok) < 20 || length(unique(y[ok])) < 2) NA_real_ else auroc(p[ok], y[ok]) }
  PO <- rbindlist(lapply(keys, function(kk) data.table(cfg = kk, pooled_auc = mean(apply(OOF[[kk]], 2, pauc), na.rm = TRUE), coverage = mean(is.finite(OOF[[kk]])))))
  PO[, c("layer", "features", "clinical", "model") := tstrsplit(cfg, "|", fixed = TRUE)]; PO[, `:=`(task = tk$id, n = n, cases = sum(y == 1))]
  INFO[[tk$id]] <- rbindlist(lapply(which(okf), function(i) rbindlist(lapply(names(FR[[i]]$info), function(l) as.data.table(as.list(c(layer = l, FR[[i]]$info[[l]])))))))[, task := tk$id]
  ratio <- 1 / (NFOLD - 1)
  comp <- list(c("after", "before"), c("unmasked", "before"), c("unmasked", "random"), c("after", "random"))
  for (ly in setdiff(unique(FA$layer), "clinical")) for (cl in c("alone", "+clinical")) for (m in MODELS) {
    for (cp in comp) { a <- FA[layer == ly & features == cp[1] & clinical == cl & model == m]; b <- FA[layer == ly & features == cp[2] & clinical == cl & model == m]
      if (!nrow(a) || !nrow(b)) next; mm <- merge(a[, .(rep, fold, A = auc)], b[, .(rep, fold, B = auc)], by = c("rep", "fold"))
      nb <- nb_test(mm$A - mm$B, ratio); k1 <- paste(ly, cp[1], cl, m, sep = "|"); k2 <- paste(ly, cp[2], cl, m, sep = "|")
      dl <- delong(y, OOF[[k1]][, 1], OOF[[k2]][, 1])  # first repeat; rows missing in either are dropped
      CMP[[length(CMP) + 1]] <- data.table(task = tk$id, layer = ly, clinical = cl, model = m, comparison = paste(cp, collapse = " vs "),
        auc_A = PO[cfg == k1]$pooled_auc, auc_B = PO[cfg == k2]$pooled_auc, mean_fold_diff = nb[["mean"]], P_corrected_t = nb[["P"]], delong_diff = dl[["diff"]], P_delong = dl[["P"]]) }
    if (cl == "+clinical") { a <- FA[layer == ly & features == "after" & clinical == cl & model == m]; b <- FA[layer == "clinical" & model == m]
      mm <- merge(a[, .(rep, fold, A = auc)], b[, .(rep, fold, B = auc)], by = c("rep", "fold")); nb <- nb_test(mm$A - mm$B, ratio)
      dl <- delong(y, OOF[[paste(ly, "after", cl, m, sep = "|")]][, 1], OOF[[paste("clinical", "clinical only", "alone", m, sep = "|")]][, 1])
      CMP[[length(CMP) + 1]] <- data.table(task = tk$id, layer = ly, clinical = cl, model = m, comparison = "after+clinical vs clinical only",
        auc_A = PO[cfg == paste(ly, "after", cl, m, sep = "|")]$pooled_auc, auc_B = PO[cfg == paste("clinical", "clinical only", "alone", m, sep = "|")]$pooled_auc,
        mean_fold_diff = nb[["mean"]], P_corrected_t = nb[["P"]], delong_diff = dl[["diff"]], P_delong = dl[["P"]]) }
  }
  FOLD_AUC[[tk$id]] <- FA; POOLED[[tk$id]] <- PO
  best <- PO[layer != "clinical"][order(-pooled_auc)][1]
  say("CV %-52s n=%4d (cases %d) %.1f min | best %s %s %s %s AUROC %.3f | clinical only (best model) %.3f", tk$id, n, sum(y == 1), as.numeric(difftime(Sys.time(), t0, units = "mins")),
      best$layer, best$features, best$clinical, best$model, best$pooled_auc, max(PO[layer == "clinical"]$pooled_auc, na.rm = TRUE))
  for (ly in setdiff(unique(PO$layer), "clinical")) { x <- PO[layer == ly & clinical == "alone"]
    say("   %-10s AUROC (median over models) before %.3f | after %.3f | unmasked %s | random %.3f", ly, median(x[features == "before"]$pooled_auc, na.rm = TRUE),
        median(x[features == "after"]$pooled_auc, na.rm = TRUE), if (any(x$features == "unmasked")) sprintf("%.3f", median(x[features == "unmasked"]$pooled_auc, na.rm = TRUE)) else "n/a",
        median(x[features == "random"]$pooled_auc, na.rm = TRUE)) }
})
FA <- rbindlist(FOLD_AUC, fill = TRUE); PO <- rbindlist(POOLED, fill = TRUE); CM <- rbindlist(CMP, fill = TRUE); IN <- rbindlist(INFO, fill = TRUE)
if (nrow(CM)) { CM[, FDR_corrected_t := p.adjust(P_corrected_t, "BH"), by = comparison]; CM[, FDR_delong := p.adjust(P_delong, "BH"), by = comparison] }
wt(FA, "B1_fold_auroc.tsv"); wt(PO, "B2_pooled_auroc.tsv"); wt(CM, "B3_comparisons.tsv"); wt(IN, "B4_fold_feature_counts.tsv")

safe("summary", {
  S <- CM[, .(tests = .N, A_better = sum(mean_fold_diff > 0, na.rm = TRUE), median_diff = median(mean_fold_diff, na.rm = TRUE),
              significant_A_better = sum(FDR_corrected_t < .05 & mean_fold_diff > 0, na.rm = TRUE), significant_B_better = sum(FDR_corrected_t < .05 & mean_fold_diff < 0, na.rm = TRUE),
              delong_significant_A_better = sum(FDR_delong < .05 & delong_diff > 0, na.rm = TRUE),
              wilcoxon_P = tryCatch(wilcox.test(mean_fold_diff)$p.value, error = function(e) NA_real_)), by = .(comparison, layer)]
  wt(S, "B5_summary_by_comparison.tsv")
  for (i in seq_len(nrow(S))) with(S[i], say("SUMMARY %-32s %-10s: %d tests; A better in %d (median AUROC diff %+.4f, Wilcoxon P=%.2g); significant after FDR: A better %d, B better %d (DeLong A better %d)",
    comparison, layer, tests, A_better, median_diff, wilcoxon_P, significant_A_better, significant_B_better, delong_significant_A_better))
  S2 <- CM[comparison == "after vs before", .(tests = .N, A_better = sum(mean_fold_diff > 0, na.rm = TRUE), median_diff = median(mean_fold_diff, na.rm = TRUE),
          wilcoxon_P = tryCatch(wilcox.test(mean_fold_diff)$p.value, error = function(e) NA_real_)), by = .(target = sub(".*\\|", "", task))]
  wt(S2, "B6_after_vs_before_by_target.tsv")
  for (i in seq_len(nrow(S2))) with(S2[i], say("TARGET %-22s after vs before: %d tests, after better in %d, median diff %+.4f, Wilcoxon P=%.2g", target, tests, A_better, median_diff, wilcoxon_P))
})

# ================================================================ T. cross-cohort transfer (AD)
safe("T", {
  ad <- TASKS[vapply(TASKS, function(t) t$target == "AD" && t$kind == "RNA" && !grepl("ROSMAP__(ACC|PCC)", t$set), logical(1))]
  if (length(ad) < 2) stop("fewer than two AD RNA sets")
  full <- function(t) { all <- seq_along(t$y); sds <- sig_fit(t$Lsig, t$XtSig, all)
    Rb <- resid_fit(t$Feat, t$XtFeat, all); Ra <- resid_fit(t$Feat, cbind(t$XtFeat, sds = sds), all)
    out <- list(gene = list(b = std_fit(Rb, all), a = std_fit(Ra, all)))
    if (!is.null(t$W)) out$pathway <- list(b = std_fit(pscore(out$gene$b, t$W), all), a = std_fit(pscore(out$gene$a, t$W), all))
    out }
  FL <- lapply(ad, full); TR <- list()
  for (i in names(ad)) for (j in names(ad)) { if (cohort_of(ad[[i]]$set) == cohort_of(ad[[j]]$set)) next
    for (ly in intersect(names(FL[[i]]), names(FL[[j]]))) {
      com <- intersect(colnames(FL[[i]][[ly]]$b), colnames(FL[[j]][[ly]]$b)); yi <- ad[[i]]$y; yj <- ad[[j]]$y
      Ci <- clin_fit(ad[[i]]$clin, seq_along(yi)); D <- cbind(Intercept = 1, y = yi, Ci[, intersect(c("age", "sex"), colnames(Ci)), drop = FALSE])
      sb <- de_fit(FL[[i]][[ly]]$b[, com], D, seq_along(yi)); sa <- de_fit(FL[[i]][[ly]]$a[, com], D, seq_along(yi)); K <- min(if (ly == "gene") KG else KP, length(com))
      um <- which(sa$FDR < .05 & sb$FDR >= .05); um <- um[order(sa$P[um])][seq_len(min(length(um), K))]
      fs <- list(before = list("b", order(sb$P)[1:K]), after = list("a", order(sa$P)[1:K])); if (length(um) >= MIN_UNMASK) fs$unmasked <- list("a", um)
      for (m in MODELS) { P <- lapply(fs, function(f) fit_predict(m, FL[[i]][[ly]][[f[[1]]]][, com][, f[[2]], drop = FALSE], yi, FL[[j]][[ly]][[f[[1]]]][, com][, f[[2]], drop = FALSE]))
        d1 <- delong(yj, P$after, P$before); d2 <- if (!is.null(P$unmasked)) delong(yj, P$unmasked, P$before) else c(diff = NA, P = NA)
        TR[[length(TR) + 1]] <- data.table(train = ad[[i]]$set, test = ad[[j]]$set, layer = ly, model = m, auc_before = auc(P$before, yj), auc_after = auc(P$after, yj),
          auc_unmasked = if (!is.null(P$unmasked)) auc(P$unmasked, yj) else NA_real_, n_unmasked = length(um), P_after_vs_before = d1[["P"]], P_unmasked_vs_before = d2[["P"]]) } } }
  TR <- rbindlist(TR); TR[, FDR_after_vs_before := p.adjust(P_after_vs_before, "BH")]; wt(TR, "T1_cross_cohort_transfer.tsv")
  for (ly in unique(TR$layer)) { x <- TR[layer == ly]; d <- x$auc_after - x$auc_before
    say("T %-8s cross-cohort transfer (%d train-test-model combinations): AUROC before %.3f -> after %.3f (median); after better in %d; Wilcoxon P=%.2g; DeLong FDR<0.05 after better %d, before better %d; unmasked-only median AUROC %.3f",
        ly, nrow(x), median(x$auc_before, na.rm = TRUE), median(x$auc_after, na.rm = TRUE), sum(d > 0, na.rm = TRUE), tryCatch(wilcox.test(d)$p.value, error = function(e) NA),
        sum(x$FDR_after_vs_before < .05 & d > 0, na.rm = TRUE), sum(x$FDR_after_vs_before < .05 & d < 0, na.rm = TRUE), median(x$auc_unmasked, na.rm = TRUE)) }
})

# ================================================================ R. full-data before/after and replication of unmasked genes and pathways
safe("R", {
  pi1 <- function(p) { p <- p[is.finite(p)]; if (length(p) < 10) return(NA_real_); max(0, 1 - mean(p > 0.5) / 0.5) }
  FD <- list()
  for (tk in TASKS) { if (tk$kind != "RNA") next; all <- seq_along(tk$y); C <- clin_fit(tk$clin, all); D <- cbind(Intercept = 1, y = tk$y, C)
    sds <- sig_fit(tk$Lsig, tk$XtSig, all); Rb <- resid_fit(tk$Feat, tk$XtFeat, all); Ra <- resid_fit(tk$Feat, cbind(tk$XtFeat, sds = sds), all)
    g0 <- de_fit(Rb, D, all); g1 <- de_fit(Ra, D, all); out <- list(gene = list(b = g0, a = g1, names = colnames(Rb)))
    if (!is.null(tk$W)) { p0 <- de_fit(pscore(std_fit(Rb, all), tk$W), D, all); p1 <- de_fit(pscore(std_fit(Ra, all), tk$W), D, all); out$pathway <- list(b = p0, a = p1, names = names(tk$W)) }
    FD[[tk$id]] <- out }
  R1 <- list(); R2 <- list()
  for (id in names(FD)) for (ly in names(FD[[id]])) { x <- FD[[id]][[ly]]; um <- x$a$FDR < .05 & x$b$FDR >= .05; ms <- x$b$FDR < .05 & x$a$FDR >= .05
    R1[[length(R1) + 1]] <- data.table(task = id, layer = ly, features = length(x$names), significant_before = sum(x$b$FDR < .05), significant_after = sum(x$a$FDR < .05), unmasked = sum(um), masked = sum(ms))
    tg <- sub(".*\\|", "", id); st <- sub("\\|.*", "", id)
    for (id2 in names(FD)) { if (sub(".*\\|", "", id2) != tg || cohort_of(sub("\\|.*", "", id2)) == cohort_of(st) || is.null(FD[[id2]][[ly]])) next
      y2 <- FD[[id2]][[ly]]; com <- intersect(x$names[um], y2$names); if (length(com) < 10) next
      i1 <- match(com, x$names); i2 <- match(com, y2$names)
      pool <- which(x$a$FDR >= .05 & x$b$FDR >= .05 & x$names %in% y2$names); dec <- cut(abs(x$a$t), quantile(abs(x$a$t), 0:10 / 10, na.rm = TRUE), include.lowest = TRUE)
      need <- table(dec[i1]); nul <- replicate(200, { s <- unlist(lapply(names(need)[need > 0], function(k) { c <- pool[dec[pool] == k]; if (!length(c)) integer(0) else c[sample.int(length(c), need[[k]], replace = length(c) < need[[k]])] }))
        j2 <- match(x$names[s], y2$names); c(pi1(y2$b$P[j2]), mean(sign(x$a$t[s]) == sign(y2$b$t[j2]))) })
      R2[[length(R2) + 1]] <- data.table(discovery = id, replication = id2, layer = ly, unmasked = length(com), pi1 = pi1(y2$b$P[i2]), pi1_matched = mean(nul[1, ], na.rm = TRUE),
        P_pi1 = (1 + sum(nul[1, ] >= pi1(y2$b$P[i2]), na.rm = TRUE)) / (1 + ncol(nul)), sign_concordance = mean(sign(x$a$t[i1]) == sign(y2$b$t[i2])),
        concordance_matched = mean(nul[2, ], na.rm = TRUE), P_concordance = (1 + sum(nul[2, ] >= mean(sign(x$a$t[i1]) == sign(y2$b$t[i2])), na.rm = TRUE)) / (1 + ncol(nul))) }
  }
  R1 <- rbindlist(R1); R2 <- rbindlist(R2); wt(R1, "R1_full_data_before_after.tsv"); wt(R2, "R2_replication_of_unmasked.tsv")
  for (i in seq_len(nrow(R1))) with(R1[i], say("R1 %-52s %-8s significant before %5d -> after %5d (unmasked %d, masked %d)", task, layer, significant_before, significant_after, unmasked, masked))
  if (nrow(R2)) for (ly in unique(R2$layer)) for (tg in unique(sub(".*\\|", "", R2$discovery))) { x <- R2[layer == ly & sub(".*\\|", "", discovery) == tg]; if (!nrow(x)) next
    say("R2 %-8s %-22s %d discovery-replication pairs: pi1 median %.2f vs matched %.2f (pairs with P<0.05: %d); sign concordance median %.2f vs matched %.2f (pairs with P<0.05: %d)",
        ly, tg, nrow(x), median(x$pi1, na.rm = TRUE), median(x$pi1_matched, na.rm = TRUE), sum(x$P_pi1 < .05, na.rm = TRUE), median(x$sign_concordance), median(x$concordance_matched), sum(x$P_concordance < .05, na.rm = TRUE)) }
})

writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
say("finished %s", format(Sys.time()))
