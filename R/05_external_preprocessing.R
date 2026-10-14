## 05_external_preprocessing.R: external cohorts, processing

source("R/00_setup.R")
suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma); library(edgeR); library(AnnotationDbi); library(org.Hs.eg.db)
})
pdata <- function(gse) pData(getGEO(gse, GSEMatrix = TRUE, getGPL = FALSE, destdir = DIR_RAW)[[1]])
supp  <- function(gse, pattern) rownames(getGEOSuppFiles(gse, baseDir = DIR_RAW, filter_regex = pattern))[1]
EXT <- list()
add <- function(id, M, responder, batch = rep("all", ncol(M))) {
  y <- as_outcome(responder); names(y) <- colnames(M)
  EXT[[id]] <<- list(M = M, y = y, batch = batch)
  msg("%-9s %5d genes x %3d patients | %d R / %d NR", id, nrow(M), ncol(M), sum(y == POS), sum(y == NEG))
}

## ------------------------------------------------------------------ GSE12051
es <- getGEO("GSE12051", GSEMatrix = TRUE, getGPL = TRUE, destdir = DIR_RAW)[[1]]
sy <- as.character(suppressMessages(mapIds(org.Hs.eg.db, keys = gsub("\\..*", "", as.character(fData(es)$GB_ACC)),
                                           column = "SYMBOL", keytype = "REFSEQ", multiVals = "first")))
M <- process_array(exprs(es), sy)
st <- as.character(pData(es)[["disease state:ch1"]]); print(table(st))
add("GSE12051", M[, colnames(es)], st == "responder")

## ------------------------------------------------------------------ GSE126476
es <- getGEO("GSE126476", GSEMatrix = TRUE, getGPL = TRUE, destdir = DIR_RAW)[[1]]
M <- process_array(exprs(es), sub(" ///.*", "", as.character(fData(es)[["Gene Symbol"]])))
st <- as.character(pData(es)[["clinical response:ch1"]]); stopifnot(all(st %in% c("cR", "cNR")))
add("GSE126476", M[, colnames(es)], st == "cR")

## ------------------------------------------------------------------ GSE47726
es <- getGEO("GSE47726", GSEMatrix = TRUE, getGPL = TRUE, destdir = DIR_RAW)[[1]]
fd <- fData(es); first <- function(x) sub("[ ,/;].*", "", trimws(as.character(x)))
sy <- first(fd$SYMBOL); sy[sy %in% c("", "NA")] <- NA
acc <- sub("\\..*", "", first(fd$GB_ACC))
map_acc <- function(k, type) { u <- unique(k[!is.na(k) & k != ""])
  s <- tryCatch(suppressMessages(mapIds(org.Hs.eg.db, keys = u, column = "SYMBOL", keytype = type, multiVals = "first")),
                error = function(e) setNames(rep(NA_character_, length(u)), u))
  unname(s[k]) }
miss <- is.na(sy) & !is.na(acc) & acc != ""
is_ref <- miss & grepl("^N[MR]_", acc)
s_ref <- rep(NA_character_, length(sy)); if (any(is_ref)) s_ref[is_ref] <- map_acc(acc[is_ref], "REFSEQ")
s_gb <- rep(NA_character_, length(sy)); still <- (miss & !is_ref) | (miss & is.na(s_ref))
if (any(still)) s_gb[still] <- map_acc(acc[still], "ACCNUM")
sy <- ifelse(!is.na(sy), sy, ifelse(!is.na(s_ref), s_ref, s_gb))
M <- process_array(exprs(es), sy[match(rownames(es), fd$ID)])
col <- grep("^anti-tnf response", colnames(pData(es)), value = TRUE)
st <- as.character(pData(es)[[col[length(col)]]])
add("GSE47726", M[, colnames(es)], !grepl("none", st, ignore.case = TRUE))

## ------------------------------------------------------------------ GSE129705
pd <- pdata("GSE129705")
raw <- read.delim(supp("GSE129705", "processed-data-file"), check.names = FALSE)
cnt <- as.matrix(raw[, setdiff(names(raw), c("Geneid", "Chr", "Start", "End", "Strand", "Length"))]); rownames(cnt) <- raw$Geneid
key <- function(x) gsub("[^A-Z0-9]", "", toupper(x))
i <- match(key(colnames(cnt)), key(pd$title))
if (anyNA(i)) i <- match(key(colnames(cnt)), key(paste0(pd[["subject_id:ch1"]], ifelse(pd[["visit_time:ch1"]] == "BASELINE", "BL", "MO3"))))
stopifnot(!anyNA(i)); pd <- pd[i, ]
k <- pd[["visit_time:ch1"]] == "BASELINE" & pd[["eular_response:ch1"]] %in% c("Good", "None")
cnt <- cnt[, k]; pd <- pd[k, ]; colnames(cnt) <- pd$geo_accession
resp <- pd[["eular_response:ch1"]] == "Good"
add("GSE129705", process_counts(cnt, as_outcome(resp)), resp, batch = pd[["cohort:ch1"]])

## ------------------------------------------------------------------ GSE138746
pd <- pdata("GSE138746"); pd <- pd[pd[["cell type:ch1"]] == "PBMC", ]
raw <- read.csv(supp("GSE138746", "Counts_Normalization_PBMC"), row.names = 1, check.names = FALSE)
key <- paste0("PBMC_", substr(pd[["drug:ch1"]], 1, 1), "_", substr(pd[["response:ch1"]], 1, 1), "_", sub(".*_", "", pd$source_name_ch1))
i <- match(colnames(raw), key); stopifnot(!anyNA(i)); pd <- pd[i, ]
resp <- pd[["response:ch1"]]; stopifnot(all(resp %in% c("good", "moderate", "no")))
sy <- suppressMessages(mapIds(org.Hs.eg.db, keys = sub("[.].*", "", rownames(raw)), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
ok <- !is.na(sy) & sy != ""
cnt <- rowsum(as.matrix(raw[ok, ]), group = as.character(sy[ok]))
add("GSE138746", process_counts(cnt, as_outcome(resp == "good")), resp == "good")

## ------------------------------------------------------------------ GSE198520
pd <- pdata("GSE198520")
raw <- read.delim(supp("GSE198520", "Raw_gene_count_matrix"), row.names = 1, check.names = FALSE)
colnames(raw) <- sub("_bx$", "", colnames(raw))
i <- match(colnames(raw), as.character(pd$title)); stopifnot(!anyNA(i)); pd <- pd[i, ]
pre <- pd[["timepoint:ch1"]] == "Pre"; raw <- raw[, pre]; pd <- pd[pre, ]
st <- pd[["status:ch1"]]; stopifnot(all(st %in% c("Responder", "Mod-Responder", "Non-Responder")))
add("GSE198520", process_counts(as.matrix(raw), as_outcome(st == "Responder")), st == "Responder")

saveRDS(EXT, proc("external.rds"))
msg("[done] %s | %d patients", proc("external.rds"), sum(sapply(EXT, function(e) length(e$y))))
