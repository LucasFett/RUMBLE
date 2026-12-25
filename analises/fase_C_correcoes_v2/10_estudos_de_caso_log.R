# ==============================================================================
# RUMBLE -- Fase C, Script 10: estudos de caso com prevalencia minima de 5%
# ==============================================================================
# ATENCAO ao nome: o arquivo e a pasta de saida terminam em "_log" porque o plano
# era rodar com log_std. O LOCO (script 08, 25/12) decidiu outra coisa pela regra
# fixada antes: sozinho, o log nao passou (RF melhorou em 3 de 8 coortes); a
# prevalencia de 5% passou (6 de 8 em RF e em ENET). O nome foi mantido porque a
# fila ja' estava rodando quando isto mudou.
#
# Repete os dois estudos de caso do artigo com CLR e min_prevalence = 0.05, que ja'
# e' o padrao do pacote. O resto e' igual ao script 01 da fase B.
#
# As duas coortes rodam ao mesmo tempo, com metade dos nucleos cada. O SHAP e' o
# do DALEX, em treino e teste, como no artigo: e' a parte mais longa da fila.
# No fim, aplica os modelos de cada coorte na outra (Tabelas de transferencia).
# Saidas em resultados_fase_C/10_estudos_de_caso_log/<coorte>/ e transferencia_*.tsv
# ==============================================================================
SMOKE <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
source("00_helpers.R")
if (!"transform" %in% names(formals(RUMBLE))) {
  stop("O RUMBLE instalado e' antigo. Instale o clone atual e reinicie o R.")
}
init_out(file.path("resultados_fase_C", paste0("10_estudos_de_caso_log", if (SMOKE) "_smoke")), "10")

um_estudo <- function(t) {
  t0 <- Sys.time()
  tryCatch({
    dat <- load_cmd_study(t$study)
    if (t$smoke) { k <- c(head(which(dat$meta$study_condition == "CRC"), 30), head(which(dat$meta$study_condition == "control"), 30))
      dat$otu <- dat$otu[k, seq_len(min(150, ncol(dat$otu)))]; dat$meta <- dat$meta[k, , drop = FALSE] }
    set.seed(42)
    RUMBLE(
      input = dat$otu, metadata = dat$meta, outcome_var = "study_condition", class_of_interest = "CRC",
      tax_level = NULL, project_name = paste0(t$cohort, "_CRC_PREV05_3Folds_lv5"),
      min_prevalence = 0.05, outer_folds = 3, cv_folds = if (t$smoke) 2 else 5, n_cores = t$n_cores,
      grid_size = if (t$smoke) 3 else 30, shap_method = if (t$smoke) "fast" else "dalex",
      shap_reps = if (t$smoke) 1 else 25, seed = 42L, output_dir = t$out,
      metric_cutoffs = if (t$smoke) NULL else c(roc_auc = 0.75, bal_accuracy = 0.70, mcc = 0.40),
      run_da = TRUE, da_method = "wilcoxon", transform = "clr"
    )
    list(unit = t$cohort, tempo = format(Sys.time() - t0))
  }, error = function(e) list(unit = t$cohort, erro = conditionMessage(e)))
}
tarefas <- lapply(names(OFFICIAL_COHORTS), function(cn) list(
  cohort = cn, study = OFFICIAL_COHORTS[[cn]], smoke = SMOKE, n_cores = max(1L, N_CORES %/% 2L),
  out = file.path(OUT_DIR, cn)))
tarefas <- tarefas[!vapply(tarefas, function(t) is_done(t$cohort), logical(1))]
if (length(tarefas)) {
  log_msg("Iniciando ", length(tarefas), " estudos de caso; o andamento aparece na pasta de cada coorte")
  total <- N_CORES; N_CORES <- length(tarefas); abrir_cluster(siamcat = FALSE); N_CORES <- total
  parallel::clusterExport(CLUSTER, "um_estudo", envir = .GlobalEnv)
  for (r in em_paralelo(tarefas, function(t) um_estudo(t))) {
    if (!is.null(r$erro)) { log_error(r$unit, simpleError(r$erro)); next }
    mark_done(r$unit); log_msg(r$unit, " concluido em ", r$tempo)
  }
  fechar_cluster()
}

## Transferencia entre as coortes, como no artigo: modelos que passaram no filtro
## de qualidade, SHAP "fast" com 25 sorteios
ALVO <- c(Zeller = "Wirbel", Wirbel = "Zeller")
for (origem in names(ALVO)) {
  alvo <- ALVO[[origem]]; unit <- paste0(origem, "_para_", alvo)
  if (is_done(unit) || !is_done(origem)) next
  tryCatch({
    dat <- load_cmd_study(OFFICIAL_COHORTS[[alvo]]); pasta <- file.path(OUT_DIR, origem)
    ler <- function(sufixo) list.files(pasta, sufixo, full.names = TRUE)[1]
    met <- readr::read_tsv(ler("model_metrics\\.tsv$"), show_col_types = FALSE)
    passou <- if (SMOKE) NULL else   # NULL: todos os que foram ajustados
      met$model[met$roc_auc >= 0.75 & met$bal_accuracy >= 0.70 & met$mcc >= 0.40]
    cc <- RUMBLE_crossCohort(
      fold_results = ler("trained_fold_models\\.rds$"), target_input = dat$otu, target_metadata = dat$meta,
      outcome_var = "study_condition", class_of_interest = "CRC", models = passou,
      compute_shap = TRUE, shap_method = "fast", shap_reps = if (SMOKE) 1L else 25L,
      n_cores = N_CORES, verbose = FALSE)
    partes <- c(cc$per_model, list(consenso = cc$overall))
    for (nm in names(partes)) {
      id <- data.frame(origem = origem, alvo = alvo, modelo = nm)
      append_tsv(merge(id, as.data.frame(partes[[nm]]$metrics)), file.path(OUT_DIR, "transferencia_metricas.tsv"))
      append_tsv(merge(id, as.data.frame(partes[[nm]]$predictions)), file.path(OUT_DIR, "transferencia_predicoes.tsv"))
      append_tsv(merge(id, as.data.frame(partes[[nm]]$shap_consensus)), file.path(OUT_DIR, "transferencia_shap.tsv"))
    }
    mark_done(unit); log_msg(unit, " concluido (", paste(passou, collapse = ", "), ")")
  }, error = function(e) log_error(unit, e))
}
log_msg("Script 10 terminado.")
