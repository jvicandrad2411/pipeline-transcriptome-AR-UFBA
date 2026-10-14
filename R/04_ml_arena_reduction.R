## 04_ml_arena_reduction.R: machine-learning models and panel reduction

source("R/00_setup.R")
suppressPackageStartupMessages({
  library(caret); library(pROC); library(doParallel)
  library(ranger); library(xgboost); library(ada); library(glmnet); library(pls)
  library(klaR); library(kernlab); library(nnet); library(rpart)
})
D <- readRDS(proc("discovery.rds")); S <- readRDS(proc("signatures.rds"))
tr <- D$train; ts <- D$test
colnames(tr) <- make.names(colnames(tr)); colnames(ts) <- make.names(colnames(ts))
SIG <- lapply(S$signatures, intersect, colnames(tr))

test_auc <- function(m, genes) {
  ro <- roc_fixed(ts$Status, predict(m, newdata = ts[, genes, drop = FALSE], type = "prob")[, POS])
  as.numeric(ci.auc(ro, method = "delong"))
}

cl <- start_cluster(); t0 <- Sys.time()

## ------------------------------------------------------------------ 1. arena
ARENA <- NULL
for (s in names(SIG)) for (mo in MODELS) {
  g <- SIG[[s]]
  if (mo == "Elastic Net") {
    cand <- list(fit_model(tr, g, mo), fit_model(tr, g, mo, list(preProcess = c("center", "scale"))))
    m <- cand[[which.max(sapply(cand, cv_auc))]]
  } else m <- fit_model(tr, g, mo)
  a <- test_auc(m, g)
  ARENA <- rbind(ARENA, data.frame(signature = s, n_genes = length(g), model = mo, cv_auc = cv_auc(m),
                                   test_auc = a[2], test_ci_low = a[1], test_ci_high = a[3]))
  msg("arena %-6s %-14s CV %.3f | test %.3f  [%.0f min]", s, mo, cv_auc(m), a[2], difftime(Sys.time(), t0, units = "mins"))
}
write.csv(ARENA, res("04_arena.csv"), row.names = FALSE)

## ------------------------------------------------------------------ 2. panel reduction
det <- D$detectability; det$gene <- make.names(det$gene)
detectable <- function(g) { d <- det[match(g, det$gene), ]; !is.na(d$det_rnaseq) & !is.na(d$det_hpa) & d$det_rnaseq & d$det_hpa }
ORDER <- lapply(SIG, function(g) g[detectable(g)])
for (s in names(ORDER)) msg("signature %-6s: %d genes, %d detectable", s, length(SIG[[s]]), length(ORDER[[s]]))

CURVES <- NULL; KEEP <- list()
for (s in names(ORDER)) {
  g_all <- ORDER[[s]]; sizes <- sort(unique(c(PANEL_SIZES[PANEL_SIZES < length(g_all)], length(g_all))))
  for (mo in MODELS) {
    for (n in sizes) {
      g <- head(g_all, n); m <- fit_model(tr, g, mo); a <- test_auc(m, g); i <- which.max(m$results$ROC)
      CURVES <- rbind(CURVES, data.frame(signature = s, model = mo, n_genes = n, cv_auc = m$results$ROC[i],
                                         cv_sd = m$results$ROCSD[i], test_auc = a[2]))
      if (n == PANEL_FLOOR) KEEP[[paste(s, mo)]] <- m
    }
    msg("reduction %-6s %-14s %d sizes  [%.0f min]", s, mo, length(sizes), difftime(Sys.time(), t0, units = "mins"))
    write.csv(CURVES, res("04_reduction_curves.csv"), row.names = FALSE)
  }
}
stop_cluster(cl)

RULE <- do.call(rbind, lapply(split(CURVES, list(CURVES$signature, CURVES$model), drop = TRUE), function(z) {
  z <- z[z$n_genes >= PANEL_FLOOR, ]; z <- z[order(z$n_genes), ]
  ref <- max(z$cv_auc); i <- which(z$cv_auc >= PANEL_FRAC * ref)[1]
  data.frame(signature = z$signature[1], model = z$model[1], n_retained = z$n_genes[i],
             cv_auc = z$cv_auc[i], test_auc = z$test_auc[i], max_cv_auc = ref) }))
msg("retained panel sizes: %s", paste(names(table(RULE$n_retained)), table(RULE$n_retained), sep = " genes in ", collapse = "; "))
stopifnot(all(RULE$n_retained == PANEL_FLOOR))
RULE$delta <- RULE$test_auc - RULE$cv_auc
write.csv(RULE, res("04_ten_gene_panels_internal.csv"), row.names = FALSE)
PANELS <- lapply(ORDER, head, PANEL_FLOOR)
write.csv(do.call(rbind, lapply(names(PANELS), function(s) data.frame(signature = s, rank = 1:PANEL_FLOOR, gene = PANELS[[s]]))),
          res("04_ten_gene_panels_genes.csv"), row.names = FALSE)

## ------------------------------------------------------------------ 3. models carried to external validation
by_sig <- do.call(rbind, lapply(split(RULE, RULE$signature), function(z) { z <- z[order(-z$cv_auc), ]
  up <- head(z, length(MODELS) / 2)
  data.frame(signature = z$signature[1], best_cv_auc = max(z$cv_auc), best_test_auc = max(z$test_auc),
             upper_half_cv = mean(up$cv_auc), upper_half_test = mean(up$test_auc), upper_half_delta = mean(up$delta)) }))
print(by_sig, row.names = FALSE, digits = 3)
write.csv(by_sig, res("04_signature_comparison.csv"), row.names = FALSE)
best <- by_sig$signature[which.max(by_sig$best_cv_auc)]
stopifnot(best == by_sig$signature[which.max(by_sig$best_test_auc)], by_sig$upper_half_delta[by_sig$signature == best] >= 0)
z <- RULE[RULE$signature == best, ]; z <- z[order(-z$cv_auc), ]
SELECTED <- head(z$model, length(MODELS) / 2)
msg("signature for external validation: %s | models (upper half by CV AUC): %s", best, paste(SELECTED, collapse = ", "))

saveRDS(list(panels = PANELS, models = KEEP, internal = RULE, signature = best, selected = SELECTED),
        proc("panels.rds"))
msg("[done] %s  [%.0f min]", proc("panels.rds"), difftime(Sys.time(), t0, units = "mins"))
