## 07_spearman_correlation.R: Spearman correlation among the genes of the selected panel and with response
## (descriptive; not used for gene or model selection)

source("R/00_setup.R")
D <- readRDS(proc("discovery.rds")); P <- readRDS(proc("panels.rds")); EXT <- readRDS(proc("external.rds"))
genes <- make.names(P$panels[[P$signature]])
msg("signature %s | panel: %s", P$signature, paste(genes, collapse = ", "))

## expression (samples x panel genes) and binary response (1 = responder) per cohort
disc <- rbind(D$train, D$test); colnames(disc) <- make.names(colnames(disc))
stopifnot(all(genes %in% colnames(disc)))
COH <- list(Discovery = list(X = as.matrix(disc[, genes]), y = as.numeric(disc$Status == POS)))
for (c in EXTERNAL) {
  M <- EXT[[c]]$M; rownames(M) <- make.names(rownames(M))
  stopifnot(all(genes %in% rownames(M)))
  COH[[c]] <- list(X = t(M[genes, , drop = FALSE]), y = as.numeric(EXT[[c]]$y == POS))
}

## ------------------------------------------------------------------ 1. gene-gene correlation
pairs <- t(combn(genes, 2))
sp <- function(a, b) {
  ct <- suppressWarnings(cor.test(a, b, method = "spearman", exact = FALSE))
  c(rho = unname(ct$estimate), p = ct$p.value)
}
PAIR <- do.call(rbind, lapply(names(COH), function(n) { X <- COH[[n]]$X
  z <- t(apply(pairs, 1, function(g) sp(X[, g[1]], X[, g[2]])))
  data.frame(cohort = n, n = nrow(X), gene1 = pairs[, 1], gene2 = pairs[, 2], z, fdr = p.adjust(z[, "p"], "BH")) }))
write.csv(PAIR[order(PAIR$cohort, -abs(PAIR$rho)), ], res("07_spearman_gene_pairs.csv"), row.names = FALSE)

## ------------------------------------------------------------------ 2. gene-response correlation
RESP <- do.call(rbind, lapply(names(COH), function(n) { X <- COH[[n]]$X; y <- COH[[n]]$y
  z <- t(sapply(genes, function(g) sp(X[, g], y)))
  data.frame(cohort = n, n = nrow(X), gene = genes, z, fdr = p.adjust(z[, "p"], "BH")) }))
write.csv(RESP[order(RESP$cohort, RESP$p), ], res("07_spearman_gene_response.csv"), row.names = FALSE)

## ------------------------------------------------------------------ 3. heatmaps (one page per cohort)
pdf(res("07_spearman_heatmaps.pdf"), width = 7, height = 7)
for (n in names(COH)) {
  R <- cor(COH[[n]]$X, method = "spearman")
  heatmap(R, symm = TRUE, zlim = c(-1, 1), col = hcl.colors(100, "Blue-Red 3"), margins = c(8, 8),
          main = sprintf("Spearman rho: %s (n = %d)", n, nrow(COH[[n]]$X)))
}
invisible(dev.off())
msg("[done] Spearman correlation in %s", DIR_RES)
