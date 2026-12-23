# lib_r1.R - shared helpers for run 1 (S1, S2A, S2B). Sourced by the analysis scripts.
suppressPackageStartupMessages({ library(limma); library(edgeR); library(data.table); library(parallel) })

COMP <- c("Excitatory", "Inhibitory", "Astrocyte", "Oligodendrocyte", "OPC", "Microglia", "Vascular")
NCORES <- as.integer(Sys.getenv("SLURM_CPUS_ON_NODE", "4"))
reporter <- function(dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  rep <- file.path(dir, "report.txt"); if (file.exists(rep)) invisible(file.remove(rep))
  function(...) { m <- sprintf(...); cat(m, "\n"); cat(m, "\n", file = rep, append = TRUE) }
}

# bulk RNA-seq: log2 CPM (TMM), samples x genes, with sample table and composition scores
load_bulk <- function(set) {
  y <- readRDS(file.path("data", set, "dge.rds"))
  lib <- y$samples$lib.size * y$samples$norm.factors
  L <- t(log2(t(t(y$counts) / lib * 1e6) + 1))
  s <- as.data.table(y$samples)
  s[, sample := rownames(y$samples)]                                   # dge samples may already hold a 'sample' column
  stopifnot(identical(s$sample, colnames(y$counts)), !anyDuplicated(s$sample))
  f <- file.path("data", set, "cell_scores.tsv")
  if (file.exists(f)) { sc <- fread(f); s <- merge(s, sc, by = "sample", all.x = TRUE, sort = FALSE) }
  s <- s[match(rownames(L), s$sample)]
  list(L = L, s = s, counts = y$counts, lib = setNames(lib, colnames(y$counts)))
}

# diagnosis groups used as covariate (not as an outcome) in AMP-AD cohorts
add_dx <- function(s, cohort) {
  if (cohort == "ROSMAP") s[, dx := fcase(cogdx %in% 1, "CT", cogdx %in% 2:3, "MCI", cogdx %in% 4:5, "AD", default = "other")]
  else s[, dx := as.character(diagnosis)]
  s
}
amp_covariates <- c("age", "age_censored", "sex", "pmi", "RIN", "batch", "uniq_frac", "dx")

# conventional VIF threshold 10: drop the most collinear composition score until all VIF <= 10
vif_prune <- function(D, base, comp = COMP, thr = 10) {
  keep <- intersect(comp, names(D))
  repeat {
    X <- model.matrix(as.formula(paste("~", paste(c(base, keep), collapse = "+"))), D)[, -1, drop = FALSE]
    X <- X[, apply(X, 2, var) > 0, drop = FALSE]
    v <- sapply(keep, function(k) { r2 <- summary(lm(X[, k] ~ X[, colnames(X) != k]))$r.squared; 1 / max(1 - r2, 1e-8) })
    if (max(v) <= thr || length(keep) <= 1) return(list(keep = keep, vif = v))
    keep <- setdiff(keep, names(which.max(v)))
  }
}
design_of <- function(D, terms) {
  for (t in terms) if (is.character(D[[t]]) || is.logical(D[[t]])) D[[t]] <- factor(D[[t]])
  X <- model.matrix(as.formula(paste("~", paste(terms, collapse = "+"))), D)
  X <- X[, apply(X, 2, function(x) var(x) > 0) | colnames(X) == "(Intercept)", drop = FALSE]
  ne <- nonEstimable(X); if (!is.null(ne)) X <- X[, !colnames(X) %in% ne, drop = FALSE]
  X
}
residualize <- function(M, X) M - X %*% qr.coef(qr(X), M)              # rows = individuals
zcols <- function(M) { M <- scale(M); M[!is.finite(M)] <- 0; M }

# paired bulk + metabolome for one AMP-AD cohort; complete covariates; one row per individual
paired <- function(cohort, set, with_comp = TRUE) {
  B <- load_bulk(set); s <- add_dx(B$s, cohort)
  Mt <- fread(sprintf("data/metab/%s_metabolome.tsv", cohort)); setnames(Mt, 1, "individualID")
  Mt[, individualID := as.character(individualID)]; s[, individualID := as.character(individualID)]
  ids <- intersect(s$individualID, Mt$individualID)
  s <- s[individualID %in% ids][!duplicated(individualID)]
  base <- intersect(amp_covariates, names(s))
  need <- c(base, if (with_comp) intersect(COMP, names(s)))
  s <- s[complete.cases(s[, need, with = FALSE])]
  vp <- if (with_comp) vif_prune(s, base) else list(keep = character(0), vif = numeric(0))
  X <- design_of(s, c(base, vp$keep))
  M <- as.matrix(Mt[match(s$individualID, individualID), -1]); rownames(M) <- s$individualID
  G <- B$L[s$sample, , drop = FALSE]; rownames(G) <- s$individualID
  # hard checks: one row per individual, RNA-seq and metabolome rows aligned, design aligned
  stopifnot(!anyDuplicated(rownames(G)), identical(rownames(G), rownames(M)), nrow(X) == nrow(G), !anyNA(M))
  attr(G, "n_before") <- c(rnaseq_individuals = uniqueN(B$s$individualID), metabolome_individuals = nrow(Mt), overlap = length(ids), complete_covariates = nrow(s))
  list(G = G, M = M, s = s, X = X, comp = vp, base = base)
}
auroc <- function(score, lab) { r <- rank(score); n1 <- sum(lab == 1); n0 <- sum(lab == 0); (sum(r[lab == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
archive_dir <- function(dir) { owd <- setwd(dirname(dir)); on.exit(setwd(owd)); tar(paste0(basename(dir), ".tar.gz"), files = basename(dir), compression = "gzip", tar = "internal") }
