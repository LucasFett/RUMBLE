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

## Um nucleo por processo. O OpenMP (XGBoost) le esse limite quando o R abre: defini-lo
## dentro de um processo ja' aberto nao tem efeito, e cada um dos 32 processos
## abria dezenas de linhas de execucao (carga 392 em 64 nucleos, 25/12). Definido
## aqui, na sessao principal, ele e' herdado pelos processos que ela abre depois.
LIMITE_NUCLEOS <- c(OMP_NUM_THREADS = "1", OMP_THREAD_LIMIT = "1", OPENBLAS_NUM_THREADS = "1",
                    MKL_NUM_THREADS = "1", R_RANGER_NUM_THREADS = "1")
do.call(Sys.setenv, as.list(LIMITE_NUCLEOS))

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
  # O RUMBLE() troca o gerador; os sorteios dos scripts usam sempre o padrao do R
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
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
##   "within_supervised" = top-k taxons por Wilcoxon SO no treino (uso correto
##                         do rotulo; referencia para medir a inflacao)
##   "global_supervised" = top-k taxons por Wilcoxon calculado em TODAS as
##                         amostras, usando o rotulo (vazamento supervisionado,
##                         controle positivo de vazamento)
## O CLR e' por amostra; o unico canal de vazamento no pre-processamento
## e' o conjunto de taxons escolhido.
## ------------------------------------------------------------------
select_taxa <- function(counts, y, train_idx, mode = c("within", "global", "within_supervised", "global_supervised"),
                        min_prevalence = CFG$min_prevalence,
                        min_abundance = CFG$min_abundance, k_supervised = 50L) {
  mode <- match.arg(mode)
  rel <- as.matrix(counts); d <- rowSums(rel); d[d == 0] <- 1
  rel <- sweep(rel, 1, d, "/")
  idx <- if (startsWith(mode, "within")) train_idx else seq_len(nrow(rel))
  prev <- colMeans(rel[idx, , drop = FALSE] > min_abundance)
  keep <- names(prev)[prev >= min_prevalence]
  if (endsWith(mode, "supervised")) {   # Wilcoxon nas mesmas amostras do filtro
    p <- vapply(keep, function(tx) {
      x <- rel[idx, tx]; g <- y[idx]
      tryCatch(suppressWarnings(stats::wilcox.test(x ~ g)$p.value), error = function(e) 1)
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

## ------------------------------------------------------------------
## SIAMCAT em uma dobra externa (scripts 03 e 07). Requer library(SIAMCAT).
## ------------------------------------------------------------------
siamcat_fold <- function(rel, y, taxa, tr, te, method, seed, n_inner = 5L,
                         norm = c("log.std", "log.clr"), norm_global = FALSE) {
  norm <- match.arg(norm)
  # Segue a vinheta oficial "SIAMCAT holdout" (bioconductor.org). Correcoes da
  # primeira versao deste arquivo, que falhou no SMOKE de 29/11:
  #   - o construtor e' siamcat(), nao create.siamcat();
  #   - make.predictions() devolve o objeto do HOLDOUT, nao o de treino;
  #   - normalizacao congelada: o holdout e' normalizado com norm_params() do
  #     treino e feature.type = "original", e make.predictions() recebe
  #     normalize.holdout = FALSE.
  pos <- levels(y)[2]
  mk <- function(idx) {
    # 'rel' sao contagens (= prep$features). O SIAMCAT espera abundancia
    # relativa: proporcoes sobre TODOS os taxons da amostra, depois o recorte
    # para os taxons retidos na dobra.
    m <- as.matrix(rel[idx, , drop = FALSE])
    m <- m / pmax(rowSums(m), 1)
    feat <- t(m[, taxa, drop = FALSE])                           # taxons x amostras
    # Sem meta: o siamcat() retira a coluna de rotulo do meta, e um meta de uma
    # coluna so ficaria com zero colunas ("Sample Data must have non-zero
    # dimensions", erro do phyloseq no SMOKE de 29/11). O rotulo vai pronto.
    lab <- create.label(label = setNames(as.character(y[idx]), rownames(rel)[idx]),
                        case = pos, verbose = 0)
    siamcat(feat = feat, label = lab, verbose = 0)
  }
  sc_tr <- mk(tr)
  sc_te <- mk(te)

  # O SIAMCAT exige filter.features() antes de normalize.features() (erro do
  # 30/11: "Features have not yet been filtered"). A selecao de taxons ja foi
  # feita fora (mesma regra do RUMBLE na dobra), entao o filtro aqui so tira
  # taxons com abundancia zero em todo o treino.
  sc_tr <- filter.features(sc_tr, filter.method = "abundance", cutoff = 0, verbose = 0)
  normalizar <- function(sc) {
    normalize.features(sc, norm.method = norm,
                       norm.param = c(list(log.n0 = 1e-06),
                                      if (norm == "log.std") list(sd.min.q = 0.1)),
                       verbose = 0)
  }
  if (norm_global) {
    # Sem protecao: media e desvio calculados com treino e teste juntos
    sc_all <- filter.features(mk(c(tr, te)), filter.method = "abundance", cutoff = 0, verbose = 0)
    sc_tr <- normalize.features(sc_tr, norm.param = norm_params(normalizar(sc_all)),
                                feature.type = "original", verbose = 0)
  } else {
    sc_tr <- normalizar(sc_tr)
  }
  set.seed(seed)
  sc_tr <- create.data.split(sc_tr, num.folds = n_inner, num.resample = 1, verbose = 0)
  sc_tr <- train.model(sc_tr, method = method, verbose = 0)

  sc_te <- normalize.features(sc_te, norm.param = norm_params(sc_tr),
                              feature.type = "original", verbose = 0)
  sc_te <- make.predictions(siamcat = sc_tr, siamcat.holdout = sc_te,
                            normalize.holdout = FALSE, verbose = 0)

  pm <- as.matrix(pred_matrix(sc_te))
  prob <- rowMeans(pm)                 # media sobre resamples (aqui e' 1 so)
  ids  <- rownames(pm)
  truth <- as.character(y[match(ids, rownames(rel))]) == pos
  list(prob = prob, truth = truth, ids = ids)
}

## ------------------------------------------------------------------
## Execucao em paralelo (scripts 04, 07, 08, 09)
##
## Um unico conjunto de processos fica aberto durante toda a fila, e cada
## tarefa (um ajuste do RUMBLE ou do SIAMCAT) usa um nucleo. Antes, cada ajuste
## abria e fechava N_CORES processos, e isso tomava mais tempo que a conta.
## A semente e' fixada dentro da tarefa: o resultado nao depende do numero de
## nucleos nem da ordem.
## ------------------------------------------------------------------
fechar_cluster <- function() {
  cl <- get0("CLUSTER", envir = .GlobalEnv)
  if (!is.null(cl)) try(parallel::stopCluster(cl), silent = TRUE)
  assign("CLUSTER", NULL, envir = .GlobalEnv)
}
abrir_cluster <- function(siamcat = TRUE) {
  fechar_cluster()
  cl <- parallel::makePSOCKcluster(N_CORES)
  assign("CLUSTER", cl, envir = .GlobalEnv)
  parallel::clusterCall(cl, function(dir, smoke, libs, siamcat) {
    .libPaths(libs); setwd(dir)
    # se o limite nao chegou de fora, este processo sobrecarregaria o servidor
    if (Sys.getenv("OMP_NUM_THREADS") != "1") stop("processo aberto sem o limite de nucleos")
    assign("SMOKE", smoke, envir = .GlobalEnv); assign("N_CORES", 1L, envir = .GlobalEnv)
    sys.source("00_helpers.R", envir = .GlobalEnv)
    if (siamcat) suppressPackageStartupMessages(library(SIAMCAT))
    NULL
  }, getwd(), SMOKE, .libPaths(), siamcat)
  invisible(cl)
}
enviar_dados <- function(pp) {
  # .GlobalEnv de cada processo; evita mandar a tabela junto com cada tarefa
  parallel::clusterCall(get("CLUSTER", envir = .GlobalEnv),
                        function(x) { assign("PP", x, envir = .GlobalEnv); NULL }, pp)
  invisible()
}
em_paralelo <- function(tarefas, f) {
  environment(f) <- .GlobalEnv
  parallel::clusterApplyLB(get("CLUSTER", envir = .GlobalEnv), tarefas, f)
}

## Tarefas. ids: data.frame de uma linha com as colunas que identificam a
## tarefa nas saidas. y: rotulos (reais ou permutados).
variante <- function(config, models, rf_tuning = "wide", trees = CFG$rf_trees,
                     transform = "clr", balance = CFG$class_balance_method,
                     pseudocount = CFG$pseudocount, xgb_tuning = "wide") {
  list(config = config, models = models, rf_tuning = rf_tuning, trees = trees,
       transform = transform, balance = balance, pseudocount = pseudocount,
       xgb_tuning = xgb_tuning)
}
tarefa_rumble <- function(ids, y, tr, te, seed, taxa, run, tipos = c("unico", "ensemble")) {
  list(pacote = "RUMBLE", ids = ids, y = y, tr = tr, te = te, seed = seed, taxa = taxa,
       run = run, tipos = tipos)
}
tarefa_siamcat <- function(ids, y, tr, te, seed, taxa, model, norm, norm_global = FALSE) {
  list(pacote = "SIAMCAT", ids = ids, y = y, tr = tr, te = te, seed = seed, taxa = taxa,
       model = model, norm = norm, norm_global = norm_global)
}

f1_pos <- function(prob, y_pos, thr = 0.5) {
  pred <- prob > thr
  if (sum(y_pos) + sum(pred) == 0) return(NA_real_)
  2 * sum(pred & y_pos) / (sum(y_pos) + sum(pred))
}

executar_tarefa <- function(j) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  rotulo <- paste(c(j$pacote, vapply(j$ids, as.character, "")), collapse = " ")
  tryCatch({
    if (j$pacote == "SIAMCAT") {
      out <- siamcat_fold(PP$rel, j$y, j$taxa, j$tr, j$te,
                          c(RF = "randomForest", ENET = "enet")[[j$model]],
                          seed = j$seed, norm = j$norm, norm_global = j$norm_global)
      mm <- mcc_bal(out$prob, out$truth)
      info <- data.frame(j$ids, transform = j$norm, balance = "none", model = j$model,
                         config = "SIAMCAT", tipo = "SIAMCAT", row.names = NULL)
      return(list(
        metrics = data.frame(info, metric = c("roc_auc", "mcc", "bal_accuracy", "f_meas"),
                             estimate = c(auc_rank(out$prob, out$truth), mm[["mcc"]],
                                          mm[["bal_accuracy"]], f1_pos(out$prob, out$truth))),
        preds = data.frame(info, sample_id = out$ids, y_pos = out$truth, prob = out$prob)))
    }

    Y <- "study_condition"; run <- j$run
    df <- as.data.frame(PP$rel[, j$taxa, drop = FALSE]); df[[Y]] <- j$y
    depths <- rowSums(PP$counts)
    tf <- function(idx) .rb(".transformTaxa")(df[idx, , drop = FALSE], Y, transform = run$transform,
                                              pseudocount = run$pseudocount, depths = depths[idx])
    train_df <- tf(j$tr); test_df <- tf(j$te)
    set.seed(j$seed)
    rec <- .rb(".buildRecipe")(train_df, Y, class_balance_method = run$balance,
                               seed = j$seed, correlation_threshold = NULL)
    wfs <- .rb(".buildWorkflows")(rec, xgb_trees = CFG$xgb_trees, rf_trees = run$trees, seed = j$seed)
    tuned <- .rb(".tuneModels")(wfs[names(wfs) %in% run$models], train_df, Y,
                                grid_size = CFG$grid_size, cv_folds = CFG$cv_folds,
                                n_cores = 1L, seed = j$seed, rf_tuning = run$rf_tuning,
                                xgb_tuning = run$xgb_tuning)
    falhas <- names(tuned)[vapply(tuned, is.null, logical(1))]
    res <- list(erros = if (length(falhas)) paste0(rotulo, " ", run$config, " ", run$transform, " ",
                                                   falhas, ": tuning sem resultado"))
    pos <- levels(j$y)[2]
    for (tipo in j$tipos) {
      fin <- .rb(".evaluateModels")(tuned, train_df, test_df, Y, ensemble_inner = tipo == "ensemble")
      for (m in names(fin)) {
        info <- data.frame(j$ids, transform = run$transform, balance = run$balance, model = m,
                           config = if (m == "RF") run$config else if (m == "XGB" && run$xgb_tuning == "adaptive") "adaptativo" else "atual", tipo = tipo, row.names = NULL)
        mm <- fin[[m]]$metrics
        res$metrics[[length(res$metrics) + 1]] <-
          data.frame(info, metric = mm$.metric, estimate = mm$.estimate)
        res$preds[[length(res$preds) + 1]] <-
          data.frame(info, sample_id = rownames(test_df), y_pos = as.character(test_df[[Y]]) == pos,
                     prob = fin[[m]]$predictions[[paste0(".pred_", pos)]])
      }
    }
    if (!is.null(tuned$RF)) {
      res$hp <- data.frame(j$ids, transform = run$transform, balance = run$balance, config = run$config,
                           n_taxa = length(j$taxa), mtry = tuned$RF$best_params$mtry,
                           min_n = tuned$RF$best_params$min_n, row.names = NULL)
    }
    res$metrics <- dplyr::bind_rows(res$metrics); res$preds <- dplyr::bind_rows(res$preds)
    res
  }, error = function(e) list(erros = paste0(rotulo, " -> ", conditionMessage(e)), falhou = TRUE))
}

## Roda as tarefas de uma unidade e grava. Uma tarefa que falha vai para o
## arquivo de erros e nao derruba as outras; a unidade so' fica como feita se
## alguma tarefa deu certo.
rodar_unidade <- function(unit, tarefas) {
  if (is_done(unit)) return(invisible(FALSE))
  t0 <- Sys.time()
  log_msg(unit, ": iniciando ", length(tarefas), " tarefas em ", N_CORES, " nucleos")
  tryCatch({
    res <- em_paralelo(tarefas, function(j) executar_tarefa(j))
    erros <- unlist(lapply(res, `[[`, "erros"))
    sem_ajuste <- grepl("tuning sem resultado$", erros)
    for (e in erros[!sem_ajuste]) log_error(unit, simpleError(e))
    if (any(sem_ajuste)) {
      # tipico do XGB em amostra minuscula (SMOKE); os detalhes ficam no arquivo
      cat(paste0(unit, " -> ", erros[sem_ajuste]), sep = "\n",
          file = file.path(OUT_DIR, paste0("erros_", SCRIPT_NAME, ".txt")), append = TRUE)
      log_msg(unit, ": ", sum(sem_ajuste), " ajustes sem resultado",
              if (SMOKE) " (esperado no SMOKE)" else " (ver o arquivo de erros)")
    }
    falhas <- sum(vapply(res, function(r) isTRUE(r$falhou), logical(1)))
    if (falhas == length(res)) stop("todas as ", falhas, " tarefas falharam")
    for (nm in c("metrics", "preds", "hp")) {
      append_tsv(dplyr::bind_rows(lapply(res, `[[`, nm)),
                 file.path(OUT_DIR, c(metrics = "metricas.tsv", preds = "predicoes.tsv",
                                      hp = "hiperparametros.tsv")[[nm]]))
    }
    mark_done(unit)
    log_msg(unit, " concluido em ", format(Sys.time() - t0), " (", length(res), " tarefas, ", falhas, " falhas)")
  }, error = function(e) {
    log_error(unit, e)
    # um processo que morre inutiliza o conjunto: abre outro
    vivo <- tryCatch({ parallel::clusterCall(get("CLUSTER", envir = .GlobalEnv), function() 1); TRUE },
                     error = function(e) FALSE)
    if (!vivo) { abrir_cluster(); enviar_dados(get("PP", envir = .GlobalEnv)) }
  })
  invisible(TRUE)
}

## Coorte pronta para os scripts 07 e 09 (guardada tambem na sessao principal)
preparar_coorte <- function(cn) {
  dat <- load_cmd_study(OFFICIAL_COHORTS[[cn]])
  if (SMOKE) {
    set.seed(1); keep <- sort(sample(nrow(dat$otu), min(70, nrow(dat$otu))))
    dat$otu <- dat$otu[keep, , drop = FALSE]; dat$meta <- dat$meta[keep, , drop = FALSE]
  }
  pp <- prep_like_rumble(dat$otu, dat$meta)
  assign("PP", pp, envir = .GlobalEnv); enviar_dados(pp)
  pp
}
dobras_externas <- function(pp, y, r) {
  f <- .rb(".createOuterFolds")(data.frame(study_condition = y, row.names = rownames(pp$rel)),
                                "study_condition", folds = CFG$outer_folds, seed = 100L + r)
  lapply(f$splits, function(s) {
    tr <- as.integer(s$in_id); list(tr = tr, te = setdiff(seq_len(nrow(pp$rel)), tr))
  })
}

## ------------------------------------------------------------------
## Consenso, nas duas formas de escalar o SHAP dentro de cada modelo:
##   "pacote"  : escala cada valor individual (o maximo e' o maior |SHAP| de uma
##               amostra) e depois tira a media. E' o que o RUMBLE() faz hoje.
##   "equacao" : tira a media de |SHAP| por taxon e depois escala entre taxons. E'
##               o que a equacao do artigo descreve.
## sr: shap_raw_test; w: MCC por modelo (com piso 0,01).
## ------------------------------------------------------------------
consenso_shap <- function(sr, w, forma = c("pacote", "equacao")) {
  forma <- match.arg(forma)
  sr <- data.frame(model = sr$model, variable = sr$variable, imp = abs(sr$contribution))
  if (forma == "equacao") {
    sr <- sr %>% dplyr::group_by(model, variable) %>%
      dplyr::summarise(imp = mean(imp, na.rm = TRUE), .groups = "drop")
  }
  sr %>% dplyr::group_by(model) %>%
    dplyr::mutate(imp = (imp - min(imp)) / (max(imp) - min(imp) + 1e-9), peso = w[model]) %>%
    dplyr::group_by(variable) %>%
    dplyr::summarise(imp = if (forma == "pacote") stats::weighted.mean(imp, peso) else sum(imp * peso) / sum(w),
                     .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(imp))
}
pesos_mcc <- function(metrics) {
  m <- metrics[metrics$Metric == "mcc", ]; stats::setNames(pmax(m$Mean, 0.01), m$model)
}

## ------------------------------------------------------------------
## Resumos
## ------------------------------------------------------------------
## MCC e F1 indefinidos (so' uma classe prevista) contam como 0, como no pacote
ler_metricas <- function(path = file.path(OUT_DIR, "metricas.tsv")) {
  readr::read_tsv(path, show_col_types = FALSE) %>%
    dplyr::filter(metric %in% c("roc_auc", "mcc", "bal_accuracy", "f_meas")) %>%
    dplyr::mutate(estimate = ifelse(metric %in% c("mcc", "f_meas") & is.na(estimate), 0, estimate))
}
## So' entram repeticoes com todas as dobras: um modelo que falhou em uma dobra
## nao pode ter a media calculada sobre menos dobras que os outros.
media_por_repeticao <- function(M, cols) {
  M %>% dplyr::group_by(dplyr::across(dplyr::all_of(c(cols, "repeat_id")))) %>%
    dplyr::summarise(n_dobras = sum(!is.na(estimate)), est = mean(estimate), .groups = "drop") %>%
    dplyr::filter(n_dobras == CFG$outer_folds) %>% dplyr::select(-n_dobras)
}
resumir <- function(d, cols) {
  d %>% dplyr::group_by(dplyr::across(dplyr::all_of(cols))) %>%
    dplyr::summarise(n = dplyr::n(), media = mean(est), dp = stats::sd(est),
                     minimo = min(est), maximo = max(est), .groups = "drop")
}
resumir_dif <- function(d, cols) {
  d %>% dplyr::group_by(dplyr::across(dplyr::all_of(cols))) %>%
    dplyr::summarise(n = dplyr::n(), dif_media = mean(dif), dif_mediana = stats::median(dif),
                     dif_min = min(dif), dif_max = max(dif), n_positivas = sum(dif > 0), .groups = "drop")
}
VAR_COLS <- c("prevalencia", "transform", "balance", "model", "config", "tipo", "metric")
eh_atual <- function(d) {
  d$config %in% c("wide500", "atual") & d$tipo == "unico" & d$prevalencia == 0.10 &
    d$transform == "clr" & d$balance == "downsample"
}
checar <- function(pasta, novo, rotulo) {
  ref <- file.path("resultados_fase_C", pasta, "metricas_por_dobra.tsv")
  if (SMOKE || !file.exists(ref)) return(invisible())
  chk <- readr::read_tsv(ref, show_col_types = FALSE) %>%
    dplyr::mutate(model = sub("SIAMCAT_", "", model)) %>%
    dplyr::select(cohort, labels, mode, model, fold, repeat_id, metric, ref = estimate) %>%
    dplyr::filter(metric %in% c("roc_auc", "mcc", "bal_accuracy")) %>%
    dplyr::mutate(ref = ifelse(metric == "mcc" & is.na(ref), 0, ref)) %>%
    dplyr::inner_join(novo, by = c("cohort", "labels", "mode", "model", "fold", "repeat_id", "metric"))
  dif <- abs(chk$ref - chk$estimate)
  log_msg("Checagem contra o script ", rotulo, ": ", nrow(chk), " valores, maior diferenca = ",
          signif(max(dif, na.rm = TRUE), 3), ", media = ", signif(mean(dif, na.rm = TRUE), 3), " (esperado: 0)")
}
mostrar <- function(titulo, d) {
  cat("\n", titulo, "\n", sep = "")
  print(as.data.frame(dplyr::filter(d, metric == "roc_auc")), digits = 3)
}
