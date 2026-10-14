## 01_preprocessing.R: discovery cohorts, processing, integration and train/test split

source("R/00_setup.R")
suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma); library(genefilter); library(sva); library(caret)
  library(AnnotationDbi); library(org.Hs.eg.db); library(hgu133plus2.db)
})

## ------------------------------------------------------------------ 1. download and per-cohort processing
get_series <- function(gse) getGEO(gse, GSEMatrix = TRUE, getGPL = TRUE, destdir = DIR_RAW)[[1]]

array_symbols <- function(eset, gse) {
  fd <- fData(eset)
  switch(gse,
    GSE20690 = as.character(fd$GENE_SYMBOL),
    GSE58795 = as.character(fd$GeneSymbol),
    GSE33377 = sapply(strsplit(as.character(fd$gene_assignment), " // "),
                      function(x) if (length(x) >= 2) trimws(x[2]) else NA_character_),
    GSE15258 = as.character(suppressMessages(mapIds(hgu133plus2.db, keys = rownames(eset), column = "SYMBOL",
                                                    keytype = "PROBEID", multiVals = "first"))),
    GSE12051 = as.character(suppressMessages(mapIds(org.Hs.eg.db, keys = gsub("\\..*", "", as.character(fd$GB_ACC)),
                                                    column = "SYMBOL", keytype = "REFSEQ", multiVals = "first"))))
}

labels_GSE20690 <- function(pd) {
  lab <- read.csv(file.path(DIR_LAB, "GSE20690_publication_labels.csv"), na.strings = "NA")
  lab <- lab[order(sub("\\d+$", "", lab$code), as.numeric(sub("^(NI|RI)", "", lab$code))), ]
  code <- sub(".*_(NI|RI)(\\d+)$", "\\1\\2", pd$title)
  i <- match(lab$code, code)
  crp <- as.numeric(pd[["serum crp level at 14 weeks (mg/dl):ch1"]])[i]
  ok <- !is.na(crp) & !is.na(lab$crp_week14_mg_dl)
  stopifnot(!anyNA(i), all(abs(crp[ok] - lab$crp_week14_mg_dl[ok]) < 1e-6))
  v <- ifelse(is.na(lab$eular_crp), NA, lab$eular3_esr)
  setNames(unname(c(G = "good", M = "moderate", N = "none")[v]), as.character(pd$geo_accession)[i])
}
eular_labels <- function(pd, gse) {
  if (gse == "GSE20690") return(labels_GSE20690(pd))
  v <- switch(gse,
    GSE15258 = c(RESPONSE = "good", MEDIUM = "moderate", NORESPONSE = "none")[as.character(pd[["response to anti-tnf therapy:ch1"]])],
    GSE58795 = ifelse(as.character(pd[["treatment:ch1"]]) != "Infliximab", NA,
                      c(responder = "good", moderate = "moderate", nonresponder = "none")[as.character(pd[["eular response:ch1"]])]),
    GSE33377 = c(`anti-TNF responder` = "good", `anti-TNF non-responder` = "none")[as.character(pd[["response:ch1"]])])
  setNames(unname(v), as.character(pd$geo_accession))
}

COH <- list()
for (g in DISCOVERY) {
  es <- get_series(g)
  m  <- process_array(exprs(es), array_symbols(es, g))
  lb <- eular_labels(pData(es), g); lb <- lb[!is.na(lb) & names(lb) %in% colnames(m)]
  COH[[g]] <- list(m = m[, names(lb), drop = FALSE], eular = lb)
  msg("%-9s %5d genes | %3d labelled samples (%s)", g, nrow(m), length(lb),
      paste(names(table(lb)), table(lb), sep = " ", collapse = ", "))
}

## ------------------------------------------------------------------ 2. array-level filter
for (g in DISCOVERY) {
  M <- COH[[g]]$m
  A <- as.numeric(quantile(M, POVERA_Q, na.rm = TRUE))
  keep <- genefilter(M, filterfun(pOverA(p = POVERA_P, A = A)))
  COH[[g]]$m <- M[keep, , drop = FALSE]
  msg("pOverA %-9s threshold %.2f | keeps %d of %d genes", g, A, sum(keep), length(keep))
}
genes_shared <- Reduce(intersect, lapply(COH, function(x) rownames(x$m)))
msg("genes shared by the four filtered datasets: %d", length(genes_shared))

## ------------------------------------------------------------------ 3. detectability filter
f129 <- getGEOSuppFiles("GSE129705", baseDir = DIR_RAW, filter_regex = "processed-data-file")
X <- read.delim(rownames(f129)[1], check.names = FALSE)
Mr <- as.matrix(X[, -(1:6)]); Mr <- Mr[, grepl("-BL$", colnames(Mr)), drop = FALSE]
sy <- update_hgnc(as.character(X$Geneid)); pct <- rowMeans(Mr > 0) * 100
o <- order(sy, -pct); ix <- o[!duplicated(sy[o])]; PCT_RNASEQ <- setNames(pct[ix], sy[ix])
msg("GSE129705 baseline samples used for detectability: %d", ncol(Mr))

hpa_file <- file.path(DIR_RAW, "rna_immune_cell.tsv")
if (!file.exists(hpa_file)) {
  z <- file.path(DIR_RAW, "rna_immune_cell.tsv.zip")
  download.file(Sys.getenv("HPA_URL", "https://v23.proteinatlas.org/download/rna_immune_cell.tsv.zip"), z, mode = "wb")
  unzip(z, exdir = DIR_RAW)
}
hi <- read.delim(hpa_file, check.names = FALSE)
HPA_MAX <- tapply(hi$nTPM, update_hgnc(as.character(hi[["Gene name"]])), max)

gn <- update_hgnc(genes_shared)
pr <- unname(PCT_RNASEQ[gn]); hp <- unname(HPA_MAX[gn])
det_rnaseq <- !is.na(pr) & pr >= DET_RNASEQ
det_hpa    <- !is.na(hp) & hp >= DET_HPA
no_ref     <- is.na(pr) & is.na(hp)
keep <- det_rnaseq | det_hpa | no_ref
detectability <- data.frame(gene = genes_shared, pct_rnaseq = pr, hpa_ntpm = hp,
                            det_rnaseq = det_rnaseq, det_hpa = det_hpa, kept = keep)
universe <- genes_shared[keep]
msg("detectability filter: %d of %d genes kept (%d without any reference)", length(universe), length(keep), sum(no_ref))

## ------------------------------------------------------------------ 4. outlier screening
cand <- NULL
for (g in DISCOVERY) {
  M <- COH[[g]]$m[universe, , drop = FALSE]; M <- M[apply(M, 1, sd) > 0, , drop = FALSE]
  p <- prcomp(t(M), scale. = TRUE); np <- min(5, ncol(p$x)); S <- p$x[, 1:np, drop = FALSE]
  d2 <- mahalanobis(S, colMeans(S), cov(S)); lim <- qchisq(1 - MAHAL_P, df = np); f <- which(d2 > lim)
  if (length(f)) cand <- rbind(cand, data.frame(cohort = g, sample = rownames(S)[f], ratio = d2[f] / lim))
}
outlier <- cand$sample[which.max(cand$ratio)]
msg("samples above the chi-square limit: %d | removed: %s", nrow(cand), outlier)
for (g in DISCOVERY) { k <- colnames(COH[[g]]$m) != outlier
  COH[[g]]$m <- COH[[g]]$m[, k, drop = FALSE]; COH[[g]]$eular <- COH[[g]]$eular[k] }

## ------------------------------------------------------------------ 5. batch correction
mat  <- do.call(cbind, lapply(DISCOVERY, function(g) COH[[g]]$m[universe, , drop = FALSE]))
eul  <- unlist(lapply(DISCOVERY, function(g) COH[[g]]$eular))
meta <- data.frame(Dataset = factor(rep(DISCOVERY, sapply(DISCOVERY, function(g) ncol(COH[[g]]$m))), levels = DISCOVERY),
                   Status = as_outcome(eul == "good"), EULAR = eul, row.names = colnames(mat))
msg("integrated cohort: %d genes x %d patients | %d R / %d NR", nrow(mat), ncol(mat),
    sum(meta$Status == POS), sum(meta$Status == NEG))
combat <- ComBat(dat = mat, batch = meta$Dataset, mod = model.matrix(~ Status, data = meta),
                 par.prior = TRUE, prior.plots = FALSE)

## ------------------------------------------------------------------ 6. stratified 80/20 split
set.seed(SEED)
idx <- createDataPartition(interaction(meta$Dataset, meta$Status, drop = TRUE), p = 0.8, list = FALSE)
train_ids <- colnames(mat)[idx]; test_ids <- setdiff(colnames(mat), train_ids)

## ------------------------------------------------------------------ 7. MAD within cohorts, training set only
Xtr <- t(combat[, train_ids, drop = FALSE]); dtr <- droplevels(meta[train_ids, "Dataset"])
mad_c <- sapply(levels(dtr), function(g) apply(Xtr[dtr == g, , drop = FALSE], 2, mad))
rank_median <- apply(apply(-mad_c, 2, rank), 1, median)
genes_mad <- names(sort(rank_median))[1:N_MAD]

as_df <- function(ids) { z <- as.data.frame(t(combat[genes_mad, ids, drop = FALSE]))
  z$Status <- meta[ids, "Status"]; z$Dataset <- droplevels(meta[ids, "Dataset"]); z }
train <- as_df(train_ids); test <- as_df(test_ids)
msg("training set: %d (%d R / %d NR) | test set: %d (%d R / %d NR) | MAD genes: %d",
    nrow(train), sum(train$Status == POS), sum(train$Status == NEG),
    nrow(test), sum(test$Status == POS), sum(test$Status == NEG), length(genes_mad))

saveRDS(list(train = train, test = test, combat = combat, uncorrected = mat, meta = meta,
             genes_mad = genes_mad, universe = universe, genes_shared = genes_shared,
             detectability = detectability, outlier = outlier), proc("discovery.rds"))
write.csv(detectability, res("01_detectability_filter.csv"), row.names = FALSE)
msg("[done] %s", proc("discovery.rds"))
