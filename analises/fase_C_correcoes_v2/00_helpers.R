# ==============================================================================
# RUMBLE -- Fase C (correcoes V2 do orientador): funcoes compartilhadas
# ==============================================================================
# Este arquivo e' carregado por source("00_helpers.R") pelos scripts 01..07.
# NAO rode sozinho.
#
# AVISO HONESTO: estes scripts foram escritos sem acesso a um R (o ambiente em
# que foram redigidos nao tem R). Estao SEM TESTE. Por isso:
#   (1) todo script tem um modo SMOKE (SMOKE <- TRUE) que roda em minutos com
#       grade minima, para pegar erro de sintaxe/nome antes da rodada longa;
#   (2) todo script e' retomavel (marcadores DONE por unidade);
#   (3) erros por unidade sao capturados e gravados em erros_<script>.txt, a
#       rodada continua para a proxima unidade.
# Se um erro aparecer, mande a mensagem do log/erros que eu corrijo.
#
# Pre-requisito: RUMBLE instalado a partir do clone atual
# (branch correcoes-orientador-v2), porque os helpers usam funcoes internas
# (RUMBLE:::.createOuterFolds, .apply_clr, .buildRecipe, .buildWorkflows,
# .tuneModels, .evaluateModels) -- exatamente as mesmas chamadas que o RUMBLE()
# faz por dobra externa, so que SEM a etapa de SHAP (que e' o que consome
# horas) e com o modo de filtro de taxons configuravel.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(RUMBLE)
})

`%||%` <- function(a, b) if (is.null(a)) b else a

.rb <- function(name) getFromNamespace(name, "RUMBLE")   # acesso a internas

## ------------------------------------------------------------------
## Configuracao global (cada script pode sobrescrever ANTES do source)
## ------------------------------------------------------------------
if (!exists("SMOKE"))  SMOKE  <- FALSE
if (!exists("N_CORES")) N_CORES <- as.integer(Sys.getenv("RUMBLE_CORES", "16"))
OFFICIAL_COHORTS <- c(Zeller = "ZellerG_2014", Wirbel = "WirbelJ_2018")

## Parametros do pipeline oficial (iguais aos do script 01)
CFG <- list(
  min_prevalence = 0.10, min_abundance = 1e-4, pseudocount = 1e-6,
  outer_folds = 3L, cv_folds = 5L, grid_size = 30L,
  rf_trees = 500L, xgb_trees = 1000L,
  class_balance_method = "downsample",
  models = c("RF", "XGB", "ENET", "KNN")
)
if (SMOKE) {
  CFG$outer_folds <- 3L; CFG$cv_folds <- 3L; CFG$grid_size <- 3L
  CFG$rf_trees <- 100L; CFG$xgb_trees <- 100L
  CFG$models <- c("RF", "ENET")
}

## ------------------------------------------------------------------
## Log, marcadores, erros
## ------------------------------------------------------------------
init_out <- function(out_dir, script_name) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  assign("OUT_DIR", out_dir, envir = .GlobalEnv)
  assign("SCRIPT_NAME", script_name, envir = .GlobalEnv)
  assign("LOGFILE", file.path(out_dir, paste0("log_", script_name, ".txt")),
         envir = .GlobalEnv)
  writeLines(c(paste("Inicio:", format(Sys.time())),
               capture.output(sessionInfo())),
             file.path(out_dir, paste0("session_info_", script_name, ".txt")))
}
log_msg <- function(...) {
  line <- paste0("[", format(Sys.time()), "] ", paste0(...))
  cat(line, "\n"); cat(line, "\n", file = LOGFILE, append = TRUE)
}
done_path <- function(...) file.path(OUT_DIR, "done", paste0(paste(..., sep = "__"), ".txt"))
is_done   <- function(...) file.exists(done_path(...))
mark_done <- function(...) {
  p <- done_path(...); dir.create(dirname(p), showWarnings = FALSE, recursive = TRUE)
  writeLines(format(Sys.time()), p)
}
log_error <- function(unit, e) {
  msg <- paste0("[", format(Sys.time()), "] ", unit, " -> ", conditionMessage(e))
  log_msg("ERRO em ", unit, ": ", conditionMessage(e))
  cat(msg, "\n", file = file.path(OUT_DIR, paste0("erros_", SCRIPT_NAME, ".txt")), append = TRUE)
}
append_tsv <- function(df, path) {
  if (is.null(df) || nrow(df) == 0) return(invisible())
  readr::write_tsv(df, path, append = file.exists(path))
}

## ------------------------------------------------------------------
## Ingestao de coortes do curatedMetagenomicData (mesma logica do script 01)
## ------------------------------------------------------------------
load_cmd_study <- function(study_name) {
  suppressPackageStartupMessages({
    library(curatedMetagenomicData); library(SummarizedExperiment)
  })
  meta_sel <- sampleMetadata %>% dplyr::filter(study_name == !!study_name)
  tse <- returnSamples(meta_sel, dataType = "relative_abundance", counts = TRUE)
  meta_raw <- as.data.frame(colData(tse))
  meta_df <- meta_raw %>%
    dplyr::filter(study_condition %in% c("CRC", "control")) %>%
    dplyr::mutate(study_condition = as.factor(study_condition))
  otu <- as.data.frame(t(assay(tse)))
  cn <- sub(".*\\|", "", colnames(otu)); cn <- sub("^[a-z]__", "", cn)
  colnames(otu) <- gsub("_", " ", cn)
  otu <- otu[rownames(meta_df), , drop = FALSE]
  stopifnot(all(rownames(otu) == rownames(meta_df)))
  list(otu = otu, meta = meta_df)
}

## ------------------------------------------------------------------
## Preparo identico ao do RUMBLE(): prepareData(min_prevalence = 0), fatores
## na ordem (referencia, classe de interesse). Devolve:
##   rel  = matriz de entrada pre-CLR (= prep$features). Apesar do nome, NAO e'
##          abundancia relativa: prepareData() so' usa proporcoes para decidir
##          a prevalencia e devolve as contagens podadas (prune_taxa sobre o
##          objeto de contagens). E' exatamente o que o RUMBLE() passa ao
##          .apply_clr() (conferido em R/data_prep.R e R/run_analysis.R).
##   y    = fator (nivel 2 = classe de interesse)
## ------------------------------------------------------------------
prep_like_rumble <- function(otu, meta, outcome_var = "study_condition",
                             class_of_interest = "CRC",
                             min_abundance = CFG$min_abundance) {
  prep <- prepareData(input = otu, metadata = meta, tax_level = NULL,
                      min_prevalence = 0, min_abundance = min_abundance,
                      verbose = FALSE)
  y <- as.factor(prep$metadata[[outcome_var]])
  neg <- setdiff(levels(y), class_of_interest)
  y <- factor(y, levels = c(neg, class_of_interest))
  ok <- !is.na(y)
  list(rel = as.data.frame(prep$features)[ok, , drop = FALSE],
       counts = as.data.frame(prep$filtered_counts)[ok, , drop = FALSE],
       y = droplevels(y[ok]), meta = prep$metadata[ok, , drop = FALSE])
}

## ------------------------------------------------------------------
## Selecao de taxons. mode:
##   "within"            = prevalencia calculada SO no treino (= RUMBLE atual)
##   "global"            = prevalencia calculada em TODAS as amostras
##                         (vazamento do filtro de prevalencia)
##   "global_supervised" = top-k taxons por Wilcoxon calculado em TODAS as
##                         amostras, usando o rotulo (vazamento supervisionado,
##                         controle positivo de vazamento)
## O CLR e' por amostra; o unico canal de vazamento no pre-processamento
## e' o conjunto de taxons escolhido.
## ------------------------------------------------------------------
select_taxa <- function(counts, y, train_idx, mode = c("within", "global", "global_supervised"),
                        min_prevalence = CFG$min_prevalence,
                        min_abundance = CFG$min_abundance, k_supervised = 50L) {
  mode <- match.arg(mode)
  rel <- as.matrix(counts); d <- rowSums(rel); d[d == 0] <- 1
  rel <- sweep(rel, 1, d, "/")
  idx <- if (mode == "within") train_idx else seq_len(nrow(rel))
  prev <- colMeans(rel[idx, , drop = FALSE] > min_abundance)
  keep <- names(prev)[prev >= min_prevalence]
  if (mode == "global_supervised") {
    p <- vapply(keep, function(tx) {
      x <- rel[, tx]
      tryCatch(suppressWarnings(stats::wilcox.test(x ~ y)$p.value), error = function(e) 1)
    }, numeric(1))
    p[is.na(p)] <- 1
    keep <- names(sort(p))[seq_len(min(k_supervised, length(p)))]
  }
  keep
}

## ------------------------------------------------------------------
## Metricas simples (AUC por postos; MCC e acuracia balanceada em 0.5)
## ------------------------------------------------------------------
auc_rank <- function(score, y_pos) {
  n1 <- sum(y_pos); n0 <- sum(!y_pos)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(score)
  (sum(r[y_pos]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
mcc_bal <- function(prob_pos, y_pos, thr = 0.5) {
  pred <- prob_pos >= thr
  tp <- sum(pred & y_pos); tn <- sum(!pred & !y_pos)
  fp <- sum(pred & !y_pos); fn <- sum(!pred & y_pos)
  den <- sqrt(as.numeric(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  mcc <- if (den == 0) 0 else (tp * tn - fp * fn) / den
  bal <- mean(c(tp / max(tp + fn, 1), tn / max(tn + fp, 1)))
  c(mcc = mcc, bal_accuracy = bal)
}

## ------------------------------------------------------------------
## Nucleo: treina em train_idx (com selecao de taxons conforme `mode`),
## testa em test_idx. Replica as chamadas do RUMBLE() por dobra externa.
## Devolve list(metrics = data.frame por modelo, preds = data.frame).
## ------------------------------------------------------------------
fit_eval_split <- function(rel, counts, y, train_idx, test_idx, mode = "within",
                           models = CFG$models, seed = 42L, fold_id = 1L,
                           cfg = CFG, n_cores = N_CORES, y_train_override = NULL,
                           keep_taxa = NULL) {
  outcome_var <- "study_condition"
  pos <- levels(y)[2]
  y_use <- y
  taxa <- keep_taxa %||% select_taxa(counts, y, train_idx, mode = mode,
                                     min_prevalence = cfg$min_prevalence,
                                     min_abundance = cfg$min_abundance)
  if (length(taxa) < 2) stop("menos de 2 taxons apos o filtro (", mode, ")")

  df <- as.data.frame(rel[, taxa, drop = FALSE])
  df[[outcome_var]] <- y_use
  train_df <- df[train_idx, , drop = FALSE]
  test_df  <- df[test_idx,  , drop = FALSE]

  clr <- .rb(".apply_clr")
  train_df <- clr(train_df, outcome_var, pseudocount = cfg$pseudocount)
  test_df  <- clr(test_df,  outcome_var, pseudocount = cfg$pseudocount)

  set.seed(seed)
  recipe <- .rb(".buildRecipe")(train_df, outcome_var,
                                class_balance_method = cfg$class_balance_method,
                                seed = seed, correlation_threshold = NULL)
  wfs <- .rb(".buildWorkflows")(recipe, xgb_trees = cfg$xgb_trees,
                                rf_trees = cfg$rf_trees, seed = seed)
  wfs <- wfs[names(wfs) %in% models]
  tuned <- .rb(".tuneModels")(wfs, train_df, outcome_var, grid_size = cfg$grid_size,
                              cv_folds = cfg$cv_folds, n_cores = n_cores,
                              seed = seed, fold_id = fold_id)
  fin <- .rb(".evaluateModels")(tuned, train_df, test_df, outcome_var)
  if (length(fin) == 0) stop("nenhum modelo treinou (", mode, ")")

  mets <- dplyr::bind_rows(lapply(names(fin), function(m) {
    mm <- as.data.frame(fin[[m]]$metrics)
    data.frame(model = m, metric = mm$.metric, estimate = mm$.estimate,
               stringsAsFactors = FALSE)
  }))
  preds <- dplyr::bind_rows(lapply(names(fin), function(m) {
    p <- fin[[m]]$predictions
    data.frame(model = m, sample_id = p$sample_id,
               prob_pos = p[[paste0(".pred_", pos)]],
               truth_pos = (p[[outcome_var]] == pos), stringsAsFactors = FALSE)
  }))
  list(metrics = mets, preds = preds, n_taxa = length(taxa))
}

## ------------------------------------------------------------------
## CV externa repetida: para cada repeticao r, dobras estratificadas
## geradas por RUMBLE:::.createOuterFolds(seed = base_seed + r).
## Devolve data.frame de metricas por (repeat, fold, model, metric) e as
## predicoes OOF.
## ------------------------------------------------------------------
nested_cv_once <- function(rel, counts, y, repeat_id, mode = "within",
                           models = CFG$models, cfg = CFG, base_seed = 100L,
                           y_for_folds = y) {
  seed_r <- base_seed + repeat_id
  df_f <- data.frame(study_condition = y_for_folds, row.names = rownames(rel))
  folds <- .rb(".createOuterFolds")(df_f, "study_condition", folds = cfg$outer_folds, seed = seed_r)
  all_m <- list(); all_p <- list(); ntax <- c()
  for (k in seq_along(folds$splits)) {
    sp <- folds$splits[[k]]
    tr <- as.integer(sp$in_id)
    te <- setdiff(seq_len(nrow(rel)), tr)
    res <- fit_eval_split(rel, counts, y_for_folds, tr, te, mode = mode,
                          models = models, seed = seed_r, fold_id = k, cfg = cfg)
    res$metrics$repeat_id <- repeat_id; res$metrics$fold <- k
    res$preds$repeat_id <- repeat_id; res$preds$fold <- k
    all_m[[k]] <- res$metrics; all_p[[k]] <- res$preds; ntax[k] <- res$n_taxa
  }
  list(metrics = dplyr::bind_rows(all_m), preds = dplyr::bind_rows(all_p),
       n_taxa_mean = mean(ntax))
}

## Resumo por modelo: media das dobras dentro da repeticao; depois
## media, DP e IC percentil 95% entre repeticoes.
summarise_repeats <- function(metrics_df, group_cols = c("model", "metric")) {
  per_rep <- metrics_df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(c(group_cols, "repeat_id")))) %>%
    dplyr::summarise(est = mean(estimate, na.rm = TRUE), .groups = "drop")
  per_rep %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) %>%
    dplyr::summarise(n_repeats = dplyr::n(), mean = mean(est), sd = stats::sd(est),
                     ci_lo = stats::quantile(est, 0.025), ci_hi = stats::quantile(est, 0.975),
                     .groups = "drop")
}

## IC bootstrap (por amostra) da AUC OOF, usando a probabilidade media entre
## repeticoes de cada amostra.
bootstrap_auc_ci <- function(preds_df, B = 2000L, seed = 1L) {
  set.seed(seed)
  out <- list()
  for (m in unique(preds_df$model)) {
    p <- preds_df[preds_df$model == m, ]
    agg <- p %>% dplyr::group_by(sample_id) %>%
      dplyr::summarise(prob = mean(prob_pos), truth = dplyr::first(truth_pos), .groups = "drop")
    n <- nrow(agg)
    est <- auc_rank(agg$prob, agg$truth)
    bs <- replicate(B, { i <- sample.int(n, n, replace = TRUE); auc_rank(agg$prob[i], agg$truth[i]) })
    out[[m]] <- data.frame(model = m, auc_oof_mean_prob = est,
                           ci_lo = unname(stats::quantile(bs, 0.025, na.rm = TRUE)),
                           ci_hi = unname(stats::quantile(bs, 0.975, na.rm = TRUE)),
                           n = n, row.names = NULL)
  }
  dplyr::bind_rows(out)
}

## Projecao de tempo apos a 1a unidade
project_time <- function(t_first, n_total, label = "") {
  secs <- as.numeric(t_first, units = "secs")
  log_msg("Tempo da 1a unidade ", label, ": ", round(secs / 60, 1), " min. ",
          "Projecao para ", n_total, " unidades: ~", round(secs * n_total / 3600, 1), " h.")
}
