## 03_feature_selection.R: feature selection

source("R/00_setup.R")
suppressPackageStartupMessages({
  library(ranger); library(glmnet); library(pls); library(doParallel)
  library(clusterProfiler); library(ReactomePA); library(msigdbr); library(org.Hs.eg.db)
})
D <- readRDS(proc("discovery.rds"))
tr <- D$train; genes <- setdiff(colnames(tr), c("Status", "Dataset"))
X <- as.matrix(tr[, genes]); y <- tr$Status; w <- class_weights(y)
msg("training set: %d patients x %d genes", nrow(X), ncol(X))
above_2sd <- function(v) names(sort(v[v > mean(v) + 2 * sd(v)], decreasing = TRUE))

## ------------------------------------------------------------------ Random Forest
f <- table(y)
set.seed(SEED)
rf <- ranger(dependent.variable.name = ".y", data = data.frame(X, .y = y, check.names = FALSE), num.trees = 1000,
             importance = "impurity", class.weights = c(max(f) / f[[1]], max(f) / f[[2]]), num.threads = N_CORES)
imp_rf <- ranger::importance(rf)
sig_rf <- above_2sd(imp_rf)

## ------------------------------------------------------------------ Elastic Net
LAMBDAS <- 10^seq(-4, 0, length.out = 50)
cl <- makeCluster(N_CORES); registerDoParallel(cl)
cvs <- lapply(1:5, function(r) { set.seed(SEED + r)
  cv.glmnet(X, y, family = "binomial", alpha = 0.05, lambda = LAMBDAS, weights = w,
            type.measure = "auc", nfolds = 10, parallel = TRUE) })
stopCluster(cl); registerDoSEQ()
cv_auc_l <- rowMeans(sapply(cvs, function(o) o$cvm[match(LAMBDAS, o$lambda)]), na.rm = TRUE)
lambda_sel <- LAMBDAS[which.max(cv_auc_l)]
en <- glmnet(X, y, family = "binomial", alpha = 0.05, lambda = lambda_sel, weights = w)
coef_en <- setNames(as.numeric(coef(en))[-1], colnames(X))
imp_en <- abs(coef_en) * apply(X, 2, sd)
sig_en <- above_2sd(imp_en)
msg("Elastic Net: lambda %.4g (mean CV AUC %.3f) | %d non-zero coefficients", lambda_sel, max(cv_auc_l), sum(coef_en != 0))

## ------------------------------------------------------------------ PLS-DA
pm <- plsr(as.numeric(y == POS) ~ X, ncomp = 2, scale = TRUE, validation = "none")
b <- c(pm$Yloadings); SS <- b^2 * colSums(pm$scores^2); W <- pm$loading.weights
vip <- sqrt(nrow(W) * apply(sweep(W^2, 2, SS / colSums(W^2), "*"), 1, cumsum) / cumsum(SS))[2, ]
names(vip) <- colnames(X)
sig_pls <- names(sort(vip[vip > 2], decreasing = TRUE))

## ------------------------------------------------------------------ signatures
SIG <- list(RF = make.names(sig_rf), EN = make.names(sig_en), PLSDA = make.names(sig_pls))
IMP <- list(RF = setNames(imp_rf, make.names(names(imp_rf))), EN = setNames(imp_en, make.names(names(imp_en))),
            PLSDA = setNames(vip, make.names(names(vip))))
for (s in names(SIG)) msg("signature %-6s %3d genes", s, length(SIG[[s]]))
core <- Reduce(intersect, SIG)
msg("selected by all three methods: %d (%s) | union: %d", length(core), paste(core, collapse = ", "),
    length(Reduce(union, SIG)))
saveRDS(list(signatures = SIG, importance = IMP, core = core, en_cv = data.frame(lambda = LAMBDAS, auc = cv_auc_l)),
        proc("signatures.rds"))
write.csv(do.call(rbind, lapply(names(SIG), function(s)
  data.frame(signature = s, rank = seq_along(SIG[[s]]), gene = SIG[[s]], importance = IMP[[s]][SIG[[s]]]))),
  res("03_signatures.csv"), row.names = FALSE)

## ------------------------------------------------------------------ ORA of the MAD-filtered genes
to_entrez <- function(s) unique(na.omit(as.character(suppressMessages(
  mapIds(org.Hs.eg.db, keys = unique(s), column = "ENTREZID", keytype = "SYMBOL", multiVals = "first")))))
G <- to_entrez(D$genes_mad); U <- to_entrez(D$universe)
kegg <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY")
kegg <- data.frame(term = kegg$gs_name, gene = as.character(kegg$ncbi_gene))
ORA <- list()
for (ont in c("BP", "MF", "CC"))
  ORA[[paste("GO", ont)]] <- enrichGO(G, OrgDb = org.Hs.eg.db, universe = U, ont = ont, keyType = "ENTREZID",
                                      pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 1, readable = TRUE)
ORA$Reactome <- enrichPathway(G, universe = U, pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 1, readable = TRUE)
ORA$KEGG <- enricher(G, universe = U, TERM2GENE = kegg, pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 1)
ratio <- function(s) sapply(strsplit(s, "/"), function(v) as.numeric(v[1]) / as.numeric(v[2]))
ora <- do.call(rbind, lapply(names(ORA), function(n) { x <- as.data.frame(ORA[[n]]); x <- x[x$p.adjust < 0.05, ]
  if (!nrow(x)) return(NULL)
  data.frame(library = n, id = x$ID, term = x$Description, genes = x$Count, fold_enrichment = ratio(x$GeneRatio) / ratio(x$BgRatio),
             p = x$pvalue, fdr = x$p.adjust, gene_ids = x$geneID) }))
write.csv(ora, res("03_ora_mad_genes.csv"), row.names = FALSE)
msg("ORA: %d terms with FDR < 0.05 (%s)", nrow(ora), paste(names(table(ora$library)), table(ora$library), collapse = ", "))
msg("[done] %s", proc("signatures.rds"))
