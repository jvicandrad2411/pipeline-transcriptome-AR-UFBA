## 06_external_validation.R: external validation

source("R/00_setup.R")
suppressPackageStartupMessages({
  library(sva); library(caret); library(pROC); library(parallel); library(kernelshap)
  library(ranger); library(xgboost); library(ada); library(klaR); library(rpart)
})
D <- readRDS(proc("discovery.rds")); P <- readRDS(proc("panels.rds")); EXT <- readRDS(proc("external.rds"))
tr <- D$train; colnames(tr) <- make.names(colnames(tr)); genes_tr <- setdiff(colnames(tr), c("Status", "Dataset"))
genes <- P$panels[[P$signature]]; MOD <- P$models[paste(P$signature, P$selected)]; names(MOD) <- P$selected
NMOD <- length(MOD)
msg("signature %s | panel: %s | models: %s", P$signature, paste(genes, collapse = ", "), paste(names(MOD), collapse = ", "))

harmonise <- function(M, platform) {
  gc <- intersect(genes_tr, rownames(M))
  Etr <- t(as.matrix(tr[, gc, drop = FALSE])); Eex <- M[gc, , drop = FALSE]
  if (platform == "RNA-seq") {
    out <- Eex; ne <- ncol(Eex)
    for (i in seq_along(gc)) { ref <- sort(Etr[i, ]); rk <- rank(Eex[i, ], ties.method = "average")
      out[i, ] <- approx(seq_along(ref), ref, xout = 1 + (rk - 1) * (length(ref) - 1) / max(1, ne - 1), rule = 2)$y }
    return(out)
  }
  b <- factor(c(rep("train", ncol(Etr)), rep("ext", ncol(Eex))), levels = c("train", "ext"))
  cb <- ComBat(dat = cbind(Etr, Eex), batch = b, mod = NULL, ref.batch = "train", par.prior = TRUE, prior.plots = FALSE)
  cb[, b == "ext", drop = FALSE]
}

## ------------------------------------------------------------------ predictions and metrics
RES <- NULL; XEXT <- NULL
for (c in EXTERNAL) {
  e <- EXT[[c]]; M <- e$M; rownames(M) <- make.names(rownames(M))
  stopifnot(all(genes %in% rownames(M)))
  platform <- if (c %in% EXTERNAL_ARRAY) "Microarray" else "RNA-seq"
  Z <- matrix(NA_real_, ncol(M), length(genes), dimnames = list(colnames(M), genes))
  for (b in unique(e$batch)) { k <- which(e$batch == b)
    Z[k, ] <- t(suppressMessages(harmonise(M[, k, drop = FALSE], platform))[genes, , drop = FALSE]) }
  XEXT <- rbind(XEXT, data.frame(cohort = c, id = colnames(M), y = as.character(e$y), Z, check.names = FALSE))
  for (mo in names(MOD)) {
    p <- predict(MOD[[mo]], newdata = as.data.frame(Z), type = "prob")[, POS]
    ro <- roc_fixed(e$y, p); ci <- as.numeric(ci.auc(ro, method = "delong"))
    pval <- pnorm((ci[2] - 0.5) / sqrt(var(ro)), lower.tail = FALSE)
    th <- youden_threshold(MOD[[mo]]); mm <- metrics_at(e$y, p, th)
    RES <- rbind(RES, data.frame(cohort = c, platform = platform, tissue = TISSUE[[c]], n_R = sum(e$y == POS), n_NR = sum(e$y == NEG),
                                 model = mo, cv_auc = cv_auc(MOD[[mo]]), auc = ci[2], ci_low = ci[1], ci_high = ci[3],
                                 p = pval, p_bonferroni = min(1, NMOD * pval), threshold = th, t(mm)))
  }
}
write.csv(RES, res("06_external_validation_all_models.csv"), row.names = FALSE)

BEST <- do.call(rbind, lapply(split(RES, RES$cohort), function(z) z[order(-round(z$auc, 4), -z$cv_auc), ][1, ]))
BEST <- BEST[match(EXTERNAL, BEST$cohort), ]
write.csv(BEST, res("06_external_validation_best_per_cohort.csv"), row.names = FALSE)
print(transform(BEST[, c("cohort", "tissue", "platform", "model", "auc", "ci_low", "ci_high", "p_bonferroni", "BalancedAccuracy", "MCC")],
                auc = round(auc, 3), ci_low = round(ci_low, 2), ci_high = round(ci_high, 2), p_bonferroni = signif(p_bonferroni, 2),
                BalancedAccuracy = round(BalancedAccuracy, 2), MCC = round(MCC, 2)), row.names = FALSE)

## ------------------------------------------------------------------ Kernel SHAP
set.seed(SEED)
ibg <- unlist(lapply(split(seq_len(nrow(tr)), as.character(tr$Status)), function(ix) sample(ix, round(80 * length(ix) / nrow(tr)))))
BG <- tr[ibg, genes]
chunks <- split(seq_len(nrow(XEXT)), cut(seq_len(nrow(XEXT)), N_CORES, labels = FALSE))
jobs <- expand.grid(chunk = seq_along(chunks), model = names(MOD), stringsAsFactors = FALSE)
cl <- makeCluster(N_CORES)
if (nzchar(Sys.getenv("XGB_LIB"))) clusterCall(cl, function(p) .libPaths(c(p, .libPaths())), Sys.getenv("XGB_LIB"))
invisible(clusterEvalQ(cl, suppressPackageStartupMessages({ library(caret); library(kernelshap); library(ranger); library(xgboost)
  library(ada); library(klaR); library(rpart) })))
clusterExport(cl, c("MOD", "XEXT", "BG", "genes", "POS", "chunks", "jobs", "SEED"))
out <- parLapplyLB(cl, seq_len(nrow(jobs)), function(j) { mo <- jobs$model[j]; ix <- chunks[[jobs$chunk[j]]]; set.seed(SEED + j)
  pf <- function(object, newdata) predict(object, newdata = as.data.frame(newdata), type = "prob")[, POS]
  ks <- kernelshap(MOD[[mo]], X = XEXT[ix, genes], bg_X = BG, pred_fun = pf, verbose = FALSE)
  list(model = mo, ix = ix, S = ks$S) })
stopCluster(cl)
SHAP <- do.call(rbind, lapply(out, function(o) do.call(rbind, lapply(genes, function(g)
  data.frame(model = o$model, cohort = XEXT$cohort[o$ix], id = XEXT$id[o$ix], gene = g, shap = o$S[, g], expression = XEXT[o$ix, g])))))
write.csv(SHAP, res("06_shap_external.csv"), row.names = FALSE)
SUM <- do.call(rbind, lapply(split(SHAP, list(SHAP$model, SHAP$gene)), function(d)
  data.frame(model = d$model[1], gene = d$gene[1], mean_abs_shap = mean(abs(d$shap)),
             direction = suppressWarnings(cor(d$expression, d$shap, method = "spearman")))))
write.csv(SUM[order(SUM$model, -SUM$mean_abs_shap), ], res("06_shap_summary.csv"), row.names = FALSE)
msg("[done] external validation and SHAP in %s", DIR_RES)
