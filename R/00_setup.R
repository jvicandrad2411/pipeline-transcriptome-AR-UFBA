## 00_setup.R: configuration and helper functions (run every script from the repository root)

if (!file.exists("R/00_setup.R")) stop("Run the scripts from the repository root.")

SEED    <- 123
N_CORES <- max(1, parallel::detectCores() - 1)
options(timeout = 3600, stringsAsFactors = FALSE)

## folders
DIR_RAW  <- "data/raw"
DIR_PROC <- "data/processed"
DIR_LAB  <- "data/labels"
DIR_REF  <- "data/reference"
DIR_RES  <- "results"
for (d in c(DIR_RAW, DIR_PROC, DIR_RES)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
proc <- function(f) file.path(DIR_PROC, f)
res  <- function(f) file.path(DIR_RES, f)

## cohorts
DISCOVERY       <- c("GSE20690", "GSE15258", "GSE58795", "GSE33377")
EXTERNAL_ARRAY  <- c("GSE12051", "GSE126476", "GSE47726")
EXTERNAL_RNASEQ <- c("GSE129705", "GSE138746", "GSE198520")
EXTERNAL        <- c(EXTERNAL_ARRAY, EXTERNAL_RNASEQ)
TISSUE <- c(GSE12051 = "Whole blood", GSE126476 = "PBMC", GSE47726 = "Synovium",
            GSE129705 = "Whole blood", GSE138746 = "PBMC", GSE198520 = "Synovium")

LEV <- c("No.responder", "Responder"); NEG <- LEV[1]; POS <- LEV[2]
as_outcome <- function(responder) factor(ifelse(responder, POS, NEG), levels = LEV)

## analysis constants
N_MAD       <- 5000
POVERA_P    <- 0.25; POVERA_Q <- 0.25
MAHAL_P     <- 0.01
DET_RNASEQ  <- 50
DET_HPA     <- 1
PANEL_SIZES <- c(2, 3, 4, 5, 6, 8, 10, 11, 12, 15, 20, 25, 30, 40, 50, 75, 100)
PANEL_FLOOR <- 10; PANEL_FRAC <- 0.80

msg <- function(...) cat(sprintf(...), "\n", sep = "")

## -----------------------------------------------------------------------------
## gene annotation
## -----------------------------------------------------------------------------
update_hgnc <- function(symbols) {
  official <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "SYMBOL")
  need <- !(symbols %in% official)
  aliases <- intersect(unique(symbols[need]), AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "ALIAS"))
  if (!length(aliases)) return(symbols)
  m <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = aliases,
                                              column = "SYMBOL", keytype = "ALIAS", multiVals = "list"))
  one <- vapply(m, function(a) if (length(a) == 1 && !is.na(a)) a else NA_character_, character(1))
  out <- symbols; new <- one[match(symbols[need], names(one))]
  out[need] <- ifelse(is.na(new), symbols[need], new)
  out
}

handle_scale <- function(mat) {
  if (max(mat, na.rm = TRUE) > 50) mat <- log2(mat + 1)
  q <- apply(mat, 2, quantile, probs = seq(0, 1, 0.1), na.rm = TRUE)
  if (max(apply(q, 1, function(x) max(x) - min(x))) >= 0.01)
    mat <- limma::normalizeBetweenArrays(mat, method = "quantile")
  mat
}

collapse_maxmean <- function(mat, symbols) {
  ok <- !is.na(symbols) & !symbols %in% c("", "---", "NA", "NULL")
  mat <- mat[ok, , drop = FALSE]; symbols <- symbols[ok]
  o <- order(symbols, -rowMeans(mat, na.rm = TRUE))
  mat <- mat[o, , drop = FALSE]; symbols <- symbols[o]
  keep <- !duplicated(symbols)
  out <- mat[keep, , drop = FALSE]; rownames(out) <- symbols[keep]
  out[order(rownames(out)), , drop = FALSE]
}

process_array <- function(mat, symbols) {
  mat <- handle_scale(mat)
  mat <- collapse_maxmean(mat, symbols)
  mat <- limma::avereps(mat, ID = update_hgnc(rownames(mat)))
  mat[complete.cases(mat), , drop = FALSE]
}

process_counts <- function(counts, group) {
  y  <- edgeR::DGEList(counts = counts, group = group)
  ke <- edgeR::filterByExpr(y, group = group)
  yf <- edgeR::calcNormFactors(y[ke, , keep.lib.sizes = FALSE], method = "TMM")
  y$samples$norm.factors <- yf$samples$norm.factors
  lg <- edgeR::cpm(y, log = TRUE, prior.count = 1)
  lg <- limma::avereps(lg, ID = update_hgnc(rownames(lg)))
  lg[complete.cases(lg), , drop = FALSE]
}

## -----------------------------------------------------------------------------
## modelling
## -----------------------------------------------------------------------------
class_weights <- function(y) { f <- table(y); as.numeric(ifelse(y == NEG, max(f) / f[[NEG]], max(f) / f[[POS]])) }

cv_control <- function(down = FALSE)
  caret::trainControl(method = "repeatedcv", number = 5, repeats = 5, classProbs = TRUE,
                      summaryFunction = caret::twoClassSummary, savePredictions = "final",
                      allowParallel = TRUE, sampling = if (down) "down" else NULL)

GRID_EN <- expand.grid(alpha = c(0, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 1), lambda = 10^seq(-4, 1, length = 40))

MODEL_SPECS <- list(
  "KNN"           = list(bal = "down",    f = function(ng) list(method = "knn", preProcess = c("center", "scale"),
                                                                tuneGrid = expand.grid(k = seq(3, min(15, max(3, ng)), by = 2)))),
  "Naive Bayes"   = list(bal = "down",    f = function(ng) list(method = "nb", tuneLength = 3)),
  "CART"          = list(bal = "weights", f = function(ng) list(method = "rpart", tuneLength = 10)),
  "PLS-DA"        = list(bal = "down",    f = function(ng) list(method = "pls", tuneGrid = expand.grid(ncomp = 1:min(5, ng)))),
  "SVM Radial"    = list(bal = "down",    f = function(ng) list(method = "svmRadial",
                                                                tuneGrid = expand.grid(sigma = c(0.001, 0.01, 0.1), C = c(0.1, 1, 5)))),
  "ANN"           = list(bal = "weights", f = function(ng) list(method = "nnet", preProcess = c("center", "scale"),
                                                                tuneGrid = expand.grid(size = c(1, 3, 5), decay = c(0.1, 0.5, 1)),
                                                                trace = FALSE, maxit = 500, MaxNWts = 5000)),
  "Elastic Net"   = list(bal = "weights", f = function(ng) list(method = "glmnet", tuneGrid = GRID_EN)),
  "Random Forest" = list(bal = "weights", f = function(ng) list(method = "ranger", num.trees = 500,
                                                                tuneGrid = expand.grid(.mtry = unique(pmax(1, pmin(ng, round(c(0.5, 1, 2, 4) * sqrt(ng))))),
                                                                                       .splitrule = c("gini", "extratrees"), .min.node.size = c(1, 5, 10)))),
  "AdaBoost"      = list(bal = "down",    f = function(ng) list(method = "ada",
                                                                tuneGrid = expand.grid(iter = c(50, 100), maxdepth = c(1, 2, 3), nu = c(0.1, 1)))),
  "XGBoost"       = list(bal = "weights", f = function(ng) list(method = "xgbTree", verbosity = 0, nthread = 1,
                                                                tuneGrid = expand.grid(nrounds = c(100, 250), max_depth = c(1, 2, 3), eta = c(0.01, 0.05),
                                                                                       gamma = c(0, 1), colsample_bytree = c(0.8, 1.0),
                                                                                       min_child_weight = c(1, 3), subsample = 0.8))))
MODELS <- names(MODEL_SPECS)

fit_model <- function(tr, genes, model, extra = list()) {
  e <- MODEL_SPECS[[model]]; y <- tr$Status
  a <- c(list(x = tr[, genes, drop = FALSE], y = y, metric = "ROC"), e$f(length(genes)), extra)
  a$trControl <- cv_control(down = e$bal == "down")
  if (e$bal == "weights") a$weights <- class_weights(y)
  set.seed(SEED); suppressWarnings(do.call(caret::train, a))
}

cv_auc <- function(m) max(m$results$ROC, na.rm = TRUE)
roc_fixed <- function(y, p) pROC::roc(y, p, levels = LEV, direction = "<", quiet = TRUE)

youden_threshold <- function(m) {
  oof <- m$pred
  for (n in names(m$bestTune)) oof <- oof[oof[[n]] == m$bestTune[[n]], ]
  th <- as.numeric(unlist(pROC::coords(roc_fixed(oof$obs, oof[[POS]]), "best", best.method = "youden", ret = "threshold")))
  th[is.finite(th)][1]
}

metrics_at <- function(y, p, th) {
  pr <- p >= th; po <- y == POS
  TP <- sum(pr & po); FN <- sum(!pr & po); TN <- sum(!pr & !po); FP <- sum(pr & !po)
  se <- TP / (TP + FN); sp <- TN / (TN + FP)
  dm <- sqrt(as.numeric(TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  c(Sensitivity = se, Specificity = sp, BalancedAccuracy = (se + sp) / 2,
    MCC = if (dm > 0) (as.numeric(TP) * TN - as.numeric(FP) * FN) / dm else 0)
}

start_cluster <- function(n = N_CORES) {
  doParallel::registerDoParallel(cl <- parallel::makeCluster(n))
  xgb_lib <- Sys.getenv("XGB_LIB")
  if (nzchar(xgb_lib)) parallel::clusterCall(cl, function(p) .libPaths(c(p, .libPaths())), xgb_lib)
  cl
}
stop_cluster <- function(cl) { parallel::stopCluster(cl); foreach::registerDoSEQ() }

if (nzchar(Sys.getenv("XGB_LIB"))) .libPaths(c(Sys.getenv("XGB_LIB"), .libPaths()))
