## 02_descriptive_analyses.R: descriptive analyses (not used for gene or model selection)

source("R/00_setup.R")
suppressPackageStartupMessages({
  library(Biobase); library(pvca); library(limma); library(clusterProfiler); library(msigdbr)
  library(org.Hs.eg.db); library(WGCNA); library(EPIC); library(MCPcounter)
})
D <- readRDS(proc("discovery.rds")); meta <- D$meta

## ------------------------------------------------------------------ 1. PVCA
pvca_run <- function(M, label) {
  es <- ExpressionSet(assayData = as.matrix(M), phenoData = AnnotatedDataFrame(meta[, c("Dataset", "Status")]))
  r <- pvcaBatchAssess(es, c("Dataset", "Status"), 0.6)
  data.frame(matrix = label, source = as.character(r$label), proportion = as.numeric(r$dat))
}
pv <- rbind(pvca_run(D$uncorrected, "before ComBat"), pvca_run(D$combat, "after ComBat"))
write.csv(pv, res("02_pvca.csv"), row.names = FALSE)

## ------------------------------------------------------------------ 2. limma and GSEA
fit <- eBayes(lmFit(D$combat, model.matrix(~ meta$Status)), trend = TRUE)
tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none"); tt$gene <- rownames(D$combat)
write.csv(tt[order(tt$P.Value), ], res("02_limma_responder_vs_nonresponder.csv"), row.names = FALSE)

sets <- function(collection, sub = NULL) {
  x <- if (is.null(sub)) msigdbr(species = "Homo sapiens", collection = collection)
       else msigdbr(species = "Homo sapiens", collection = collection, subcollection = sub)
  data.frame(term = x$gs_name, gene = as.character(x$ncbi_gene))
}
T2G <- unique(na.omit(rbind(sets("C5", "GO:BP"), sets("C5", "GO:CC"), sets("C5", "GO:MF"),
                            sets("C2", "CP:REACTOME"), sets("C2", "CP:KEGG_LEGACY"), sets("H"))))
ez <- suppressMessages(mapIds(org.Hs.eg.db, keys = tt$gene, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first"))
v <- setNames(tt$t, ez); v <- v[!is.na(names(v))]
v <- v[order(-abs(v))]; v <- v[!duplicated(names(v))]; v <- sort(v, decreasing = TRUE)
set.seed(SEED)
gs <- GSEA(v, TERM2GENE = T2G, minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1, pAdjustMethod = "BH", eps = 0, verbose = FALSE)
gs <- setReadable(gs, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
write.csv(as.data.frame(gs), res("02_gsea.csv"), row.names = FALSE)
msg("GSEA: %d gene sets tested | %d with FDR < 0.05", nrow(as.data.frame(gs)), sum(gs@result$p.adjust < 0.05))

## ------------------------------------------------------------------ 3. WGCNA
X <- rbind(D$train, D$test); is_train <- c(rep(TRUE, nrow(D$train)), rep(FALSE, nrow(D$test)))
status <- X$Status; X <- as.matrix(X[, D$genes_mad]); X <- X[, apply(X, 2, sd) > 0]
sft <- pickSoftThreshold(X, powerVector = 1:20, networkType = "signed", RsquaredCut = 0.80, verbose = 0)
power <- sft$powerEstimate
msg("soft-thresholding power %d (signed R2 %.3f)", power, sft$fitIndices$SFT.R.sq[sft$fitIndices$Power == power])
cor <- WGCNA::cor
net <- blockwiseModules(X, power = power, networkType = "signed", TOMType = "signed", corType = "pearson",
                        minModuleSize = 30, mergeCutHeight = 0.25, numericLabels = FALSE, maxBlockSize = 6000,
                        saveTOMs = FALSE, verbose = 0, randomSeed = SEED)
cor <- stats::cor
colours <- net$colors; ME <- net$MEs; modules <- setdiff(sort(unique(colours)), "grey")
msg("WGCNA: %d modules | %.1f%% of genes unassigned (grey)", length(modules), 100 * mean(colours == "grey"))
write.csv(data.frame(gene = colnames(X), module = colours), res("02_wgcna_modules.csv"), row.names = FALSE)

yb <- as.numeric(status[is_train] == POS)
assoc <- do.call(rbind, lapply(colnames(ME), function(m) { ct <- cor.test(ME[is_train, m], yb)
  data.frame(module = sub("^ME", "", m), r = unname(ct$estimate), p = ct$p.value) }))
assoc$fdr <- p.adjust(assoc$p, "BH")
write.csv(assoc[order(assoc$p), ], res("02_wgcna_module_response.csv"), row.names = FALSE)

to_entrez <- function(s) unique(na.omit(as.character(suppressMessages(
  mapIds(org.Hs.eg.db, keys = s, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first")))))
U <- colnames(X); uni <- to_entrez(U)
go <- do.call(rbind, lapply(modules, function(m) {
  e <- tryCatch(as.data.frame(enrichGO(to_entrez(U[colours == m]), OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                                       universe = uni, pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 1)),
                error = function(z) NULL)
  if (is.null(e) || !nrow(e)) return(NULL)
  data.frame(module = m, term = e$Description, id = e$ID, fdr = e$p.adjust, genes = e$Count) }))
write.csv(go, res("02_wgcna_module_go.csv"), row.names = FALSE)

markers <- function(M) split(rownames(M), colnames(M)[max.col(M)])
SETS <- list()
lm22 <- file.path(DIR_REF, "LM22.txt")
if (file.exists(lm22)) { L <- read.delim(lm22, check.names = FALSE); Lm <- as.matrix(L[, -1]); rownames(Lm) <- L[[1]]
  SETS <- c(SETS, setNames(markers(Lm), paste0("LM22: ", colnames(Lm)))) } else msg("LM22.txt not found: using EPIC BRef markers only")
Rb <- EPIC::BRef$refProfiles[EPIC::BRef$sigGenes, , drop = FALSE]
SETS <- c(SETS, setNames(markers(Rb), paste0("BRef: ", colnames(Rb))))
SETS <- lapply(SETS, intersect, U); SETS <- SETS[sapply(SETS, length) >= 3]
ident <- do.call(rbind, lapply(names(SETS), function(nm) { S <- SETS[[nm]]
  do.call(rbind, lapply(modules, function(m) { g <- U[colours == m]; a <- length(intersect(g, S))
    data.frame(reference = nm, module = m, overlap = a, n_markers = length(S), n_module = length(g),
               fold = (a / length(g)) / (length(S) / length(U)),
               p = phyper(a - 1, length(S), length(U) - length(S), length(g), lower.tail = FALSE)) })) }))
ident$fdr <- p.adjust(ident$p, "BH")
write.csv(ident[order(ident$p), ], res("02_wgcna_module_identity.csv"), row.names = FALSE)

E <- D$combat[, rownames(X)]
DEC <- list(EPIC = t(EPIC::EPIC(bulk = 2^E, reference = "BRef", withOtherCells = FALSE)$cellFractions),
            `MCP-counter` = MCPcounter::MCPcounter.estimate(E, featuresType = "HUGO_symbols"))
TYPES <- do.call(rbind, lapply(names(DEC), function(n) { m <- DEC[[n]]; rownames(m) <- paste0(n, ": ", rownames(m)); m[, rownames(X)] }))
dec <- do.call(rbind, lapply(colnames(ME), function(m) do.call(rbind, lapply(rownames(TYPES), function(ti) {
  ct <- suppressWarnings(cor.test(ME[, m], TYPES[ti, ], method = "spearman", exact = FALSE))
  data.frame(module = sub("^ME", "", m), cell_type = ti, rho = unname(ct$estimate), p = ct$p.value) }))))
dec$fdr <- p.adjust(dec$p, "BH")
write.csv(dec[order(-abs(dec$rho)), ], res("02_wgcna_module_deconvolution.csv"), row.names = FALSE)
msg("[done] descriptive analyses in %s", DIR_RES)
