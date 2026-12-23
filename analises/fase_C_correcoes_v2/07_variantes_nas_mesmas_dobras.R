# ==============================================================================
# RUMBLE -- Fase C, Script 07: variantes do RUMBLE nas mesmas dobras do SIAMCAT
# ==============================================================================
# Mede o efeito isolado de duas mudancas propostas para o pacote:
#   ensemble_inner : media dos modelos das dobras internas (como o SIAMCAT)
#   rf_tuning      : busca menor de hiperparametros do Random Forest
# Mesmas dobras externas dos scripts 02 e 03 (rotulos reais, modo "within",
# semente 100 + repeticao). As predicoes "unico" e "ensemble" saem do mesmo
# tuning, entao a diferenca entre elas vem so' da media dos modelos.
#
# Variantes:
#   RF             : wide500 (atual), narrow500, fixed500, fixed1000 (arvores)
#   ENET, XGB, KNN : atual
#   cada uma como modelo unico e como ensemble
#
# CUIDADO: sao as duas coortes dos estudos de caso. Este script serve para
# entender de onde vem a diferenca, NAO para escolher o padrao do pacote. A
# decisao de mudar padrao deve ser confirmada no LOCO.
#
# Nao calcula SHAP. Retomavel. Rode SMOKE primeiro.
# Saidas em resultados_fase_C/07_variantes/ (ou 07_variantes_smoke/):
#   metricas_por_dobra.tsv, hiperparametros.tsv, resumo_variantes.tsv,
#   diferenca_pareada.tsv, comparacao_siamcat.tsv
# ==============================================================================
SMOKE   <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
REPEATS <- as.integer(Sys.getenv("RUMBLE_REPEATS", "5"))
COHORTS <- c("Zeller", "Wirbel")

source("00_helpers.R")
if (!"ensemble_inner" %in% names(formals(RUMBLE))) {
  stop("O RUMBLE instalado e' antigo. Instale o clone atual e reinicie o R.")
}
# O SMOKE grava em pasta separada para nao marcar unidades reais como feitas
init_out(file.path("resultados_fase_C", if (SMOKE) "07_variantes_smoke" else "07_variantes"), "07")
if (SMOKE) REPEATS <- 1L
F_MET <- file.path(OUT_DIR, "metricas_por_dobra.tsv")
F_HP  <- file.path(OUT_DIR, "hiperparametros.tsv")
Y <- "study_condition"

# RF e ENET ficam juntos e na mesma ordem do script 02, para que a variante
# atual reproduza exatamente os numeros dele.
RUNS <- list(
  list(config = "wide500",   models = c("RF", "ENET"), rf_tuning = "wide",   trees = CFG$rf_trees),
  list(config = "wide500",   models = c("XGB", "KNN"), rf_tuning = "wide",   trees = CFG$rf_trees),
  list(config = "narrow500", models = "RF",            rf_tuning = "narrow", trees = CFG$rf_trees),
  list(config = "fixed500",  models = "RF",            rf_tuning = "fixed",  trees = CFG$rf_trees),
  list(config = "fixed1000", models = "RF",            rf_tuning = "fixed",  trees = 2L * CFG$rf_trees)
)

run_fold <- function(pp, tr, te, seed, fold_id) {
  taxa <- select_taxa(pp$counts, pp$y, tr, mode = "within")
  df <- as.data.frame(pp$rel[, taxa, drop = FALSE]); df[[Y]] <- pp$y
  clr <- .rb(".apply_clr")
  train_df <- clr(df[tr, , drop = FALSE], Y, pseudocount = CFG$pseudocount)
  test_df  <- clr(df[te, , drop = FALSE], Y, pseudocount = CFG$pseudocount)
  mets <- list(); hps <- list()
  for (run in RUNS) {
    set.seed(seed)
    rec <- .rb(".buildRecipe")(train_df, Y, class_balance_method = CFG$class_balance_method,
                               seed = seed, correlation_threshold = NULL)
    wfs <- .rb(".buildWorkflows")(rec, xgb_trees = CFG$xgb_trees, rf_trees = run$trees, seed = seed)
    tuned <- .rb(".tuneModels")(wfs[names(wfs) %in% run$models], train_df, Y,
                                grid_size = CFG$grid_size, cv_folds = CFG$cv_folds,
                                n_cores = N_CORES, seed = seed, fold_id = fold_id,
                                rf_tuning = run$rf_tuning)
    falhas <- names(tuned)[vapply(tuned, is.null, logical(1))]
    for (m in falhas) {
      log_error(paste0("dobra ", fold_id, ", semente ", seed, ", ", run$config, ", ", m),
                simpleError(attr(tuned, "tuning_failures")[[m]]$error))
    }
    for (tipo in c("unico", "ensemble")) {
      fin <- .rb(".evaluateModels")(tuned, train_df, test_df, Y, ensemble_inner = tipo == "ensemble")
      for (m in names(fin)) {
        mm <- fin[[m]]$metrics
        mets[[length(mets) + 1]] <- data.frame(
          model = m, config = if (m == "RF") run$config else "atual", tipo = tipo,
          fold = fold_id, metric = mm$.metric, estimate = mm$.estimate)
      }
    }
    if (!is.null(tuned$RF)) {
      bp <- tuned$RF$best_params
      hps[[length(hps) + 1]] <- data.frame(config = run$config, fold = fold_id, n_taxa = length(taxa),
                                          mtry = bp$mtry, min_n = bp$min_n)
    }
  }
  list(metrics = dplyr::bind_rows(mets), hp = dplyr::bind_rows(hps))
}

total <- length(COHORTS) * REPEATS; first_timed <- FALSE
for (cn in COHORTS) {
  if (all(vapply(seq_len(REPEATS), function(r) is_done(paste0(cn, "_rep", r)), logical(1)))) next
  dat <- load_cmd_study(OFFICIAL_COHORTS[[cn]])
  if (SMOKE) { set.seed(1); keep <- sort(sample(nrow(dat$otu), min(70, nrow(dat$otu)))); dat$otu <- dat$otu[keep, ]; dat$meta <- dat$meta[keep, ] }
  pp <- prep_like_rumble(dat$otu, dat$meta)
  for (r in seq_len(REPEATS)) {
    unit <- paste0(cn, "_rep", r)
    if (is_done(unit)) next
    t0 <- Sys.time()
    tryCatch({
      folds <- .rb(".createOuterFolds")(data.frame(study_condition = pp$y, row.names = rownames(pp$rel)),
                                        Y, folds = CFG$outer_folds, seed = 100L + r)
      res <- lapply(seq_along(folds$splits), function(k) {
        tr <- as.integer(folds$splits[[k]]$in_id)
        run_fold(pp, tr, setdiff(seq_len(nrow(pp$rel)), tr), seed = 100L + r, fold_id = k)
      })
      add <- function(x) dplyr::mutate(dplyr::bind_rows(x), cohort = cn, repeat_id = r)
      append_tsv(add(lapply(res, `[[`, "metrics")), F_MET)
      append_tsv(add(lapply(res, `[[`, "hp")), F_HP)
      mark_done(unit)
      log_msg(unit, " concluido em ", format(Sys.time() - t0))
      if (!first_timed) { project_time(Sys.time() - t0, total, unit); first_timed <- TRUE }
    }, error = function(e) log_error(unit, e))
  }
}

if (file.exists(F_MET)) {
  # So' entram repeticoes com todas as dobras: um modelo que falhou em uma
  # dobra nao pode ter a media calculada sobre menos dobras que os outros.
  M <- readr::read_tsv(F_MET, show_col_types = FALSE) %>%
    dplyr::filter(metric %in% c("roc_auc", "mcc", "bal_accuracy")) %>%
    dplyr::group_by(cohort, model, config, tipo, metric, repeat_id) %>%
    dplyr::filter(sum(!is.na(estimate)) == CFG$outer_folds) %>%
    dplyr::ungroup()
  S <- summarise_repeats(M, group_cols = c("cohort", "model", "config", "tipo", "metric"))
  readr::write_tsv(S, file.path(OUT_DIR, "resumo_variantes.tsv"))

  per_rep <- M %>% dplyr::group_by(cohort, model, config, tipo, metric, repeat_id) %>%
    dplyr::summarise(est = mean(estimate), .groups = "drop")
  resumo_dif <- function(d) d %>%
    dplyr::summarise(n = dplyr::n(), dif_media = mean(dif), dif_min = min(dif), dif_max = max(dif),
                     n_positivas = sum(dif > 0), .groups = "drop")

  # Diferenca pareada por repeticao contra o RUMBLE atual (mesmas dobras)
  base <- per_rep %>% dplyr::filter(config %in% c("wide500", "atual"), tipo == "unico") %>%
    dplyr::select(cohort, model, metric, repeat_id, base = est)
  D <- per_rep %>% dplyr::inner_join(base, by = c("cohort", "model", "metric", "repeat_id")) %>%
    dplyr::mutate(dif = est - base) %>%
    dplyr::filter(!(config %in% c("wide500", "atual") & tipo == "unico")) %>%
    dplyr::group_by(cohort, model, config, tipo, metric) %>% resumo_dif()
  readr::write_tsv(D, file.path(OUT_DIR, "diferenca_pareada.tsv"))
  print(dplyr::filter(D, metric == "roc_auc"), n = 100)

  # Comparacao com o SIAMCAT (script 03): RUMBLE menos SIAMCAT
  f03 <- file.path("resultados_fase_C", "03_siamcat_mesmas_dobras", "metricas_por_dobra.tsv")
  if (!SMOKE && file.exists(f03)) {
    SC <- readr::read_tsv(f03, show_col_types = FALSE) %>%
      dplyr::filter(labels == "real", mode == "within", model %in% c("SIAMCAT_RF", "SIAMCAT_ENET")) %>%
      dplyr::mutate(model = sub("SIAMCAT_", "", model)) %>%
      dplyr::group_by(cohort, model, metric, repeat_id) %>%
      dplyr::summarise(siamcat = mean(estimate), .groups = "drop")
    C <- per_rep %>% dplyr::inner_join(SC, by = c("cohort", "model", "metric", "repeat_id")) %>%
      dplyr::mutate(dif = est - siamcat) %>%
      dplyr::group_by(cohort, model, config, tipo, metric) %>% resumo_dif()
    readr::write_tsv(C, file.path(OUT_DIR, "comparacao_siamcat.tsv"))
    print(dplyr::filter(C, metric == "roc_auc"), n = 100)
  }

  # Checagem: a variante atual tem que reproduzir o script 02
  f02 <- file.path("resultados_fase_C", "02_ablacao_vazamento", "metricas_por_dobra.tsv")
  if (!SMOKE && file.exists(f02)) {
    chk <- readr::read_tsv(f02, show_col_types = FALSE) %>%
      dplyr::filter(labels == "real", mode == "within") %>%
      dplyr::select(cohort, model, fold, repeat_id, metric, ref = estimate) %>%
      dplyr::inner_join(dplyr::filter(M, config %in% c("wide500", "atual"), tipo == "unico"),
                        by = c("cohort", "model", "fold", "repeat_id", "metric"))
    log_msg("Checagem contra o script 02: ", nrow(chk), " valores, maior diferenca absoluta = ",
            signif(max(abs(chk$ref - chk$estimate)), 3), " (esperado: 0)")
  }
}
log_msg("Script 07 terminado.")
