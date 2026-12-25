# ==============================================================================
# RUMBLE -- Fase C, Script 11: a assinatura se repete com outras sementes?
# ==============================================================================
# O script 01 repetiu so' o desempenho. Este repete a analise inteira, com SHAP e
# consenso, para responder a duas notas do orientador:
#   - intervalos para as FREQUENCIAS DE SELECAO, alem das metricas;
#   - a lista do consenso e' mais estavel entre reamostragens, ou mais parecida
#     entre as coortes, do que a de cada modelo isolado?
# Tambem repete a transferencia entre as coortes, para ver se a assimetria do
# artigo se mantem com outras particoes.
#
# RF, XGB e ENET entram sempre, sem filtro de qualidade: sao os tres admitidos nos
# estudos de caso, e assim a diferenca entre repeticoes nao vem da troca de
# modelos. Prevalencia minima de 5%, como no script 10. SHAP "fast" com 10 sorteios, so' no teste. CLR e log_std nas mesmas dobras.
#
# Saidas em resultados_fase_C/11_consenso_repetido/ (ou _smoke): metricas.tsv,
# importancias.tsv (ranking de cada modelo e do consenso, por repeticao),
# selecao_por_dobra.tsv, transferencia_metricas.tsv, transferencia_predicoes.tsv,
# estabilidade.tsv, frequencia_selecao.tsv, sobreposicao_coortes.tsv
# ==============================================================================
SMOKE   <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
REPEATS <- as.integer(Sys.getenv("RUMBLE_REPEATS", "10"))
source("00_helpers.R")
if (!"transform" %in% names(formals(RUMBLE))) {
  stop("O RUMBLE instalado e' antigo. Instale o clone atual e reinicie o R.")
}
init_out(file.path("resultados_fase_C", paste0("11_consenso_repetido", if (SMOKE) "_smoke")), "11")
if (SMOKE) REPEATS <- 2L
TOP_N <- 20L

uma_repeticao <- function(t) {
  t0 <- Sys.time(); tmp <- tempfile("rumble_"); on.exit(unlink(tmp, recursive = TRUE))
  tryCatch({
    d <- DADOS[[t$cohort]]; alvo <- setdiff(names(DADOS), t$cohort)
    res <- RUMBLE(
      input = d$otu, metadata = d$meta, outcome_var = "study_condition", class_of_interest = "CRC",
      project_name = "REP", min_prevalence = 0.05, outer_folds = 3, cv_folds = if (t$smoke) 3 else 5,
      grid_size = if (t$smoke) 3 else 30, rf_trees = if (t$smoke) 100 else 500,
      xgb_trees = if (t$smoke) 100 else 1000, n_cores = 1L, top_n = TOP_N,
      shap_method = "fast", shap_reps = if (t$smoke) 1 else 10, compute_train_shap = FALSE,
      models = if (t$smoke) c("RF", "ENET") else c("RF", "XGB", "ENET"), metric_cutoffs = NULL,
      seed = 100L + t$rep, run_da = FALSE, transform = t$transform, output_dir = tmp, verbose = FALSE)
    id <- data.frame(cohort = t$cohort, transform = t$transform, repeat_id = t$rep)

    met <- as.data.frame(res$metrics_per_fold)
    met <- data.frame(id, model = met$model, fold = met$fold, metric = met$.metric, estimate = met$.estimate)

    ## Ranking de cada modelo (media de |SHAP|) e do consenso, nas duas formas de
    ## escalar (ver consenso_shap em 00_helpers.R)
    sr <- res$importance$shap_raw_test
    por_dobra <- sr %>% dplyr::group_by(model, fold, variable) %>%
      dplyr::summarise(imp = mean(abs(contribution), na.rm = TRUE), .groups = "drop")
    por_modelo <- sr %>% dplyr::group_by(model, variable) %>%
      dplyr::summarise(imp = mean(abs(contribution), na.rm = TRUE), .groups = "drop")
    w <- pesos_mcc(res$metrics)
    consenso <- dplyr::mutate(consenso_shap(sr, w, "pacote"), model = "Consenso")
    equacao <- dplyr::mutate(consenso_shap(sr, w, "equacao"), model = "Consenso_equacao")
    imp <- dplyr::bind_rows(por_modelo, consenso, equacao) %>% dplyr::group_by(model) %>%
      dplyr::mutate(posicao = rank(-imp, ties.method = "first")) %>% dplyr::ungroup()
    sel <- por_dobra %>% dplyr::group_by(model, fold) %>%
      dplyr::slice_max(imp, n = TOP_N, with_ties = FALSE) %>% dplyr::ungroup()
    pacote <- utils::head(as.character(res$integrated_table$Taxon), 10)
    conf <- mean(make.names(pacote) == make.names(utils::head(consenso$variable, 10)))

    cc <- RUMBLE_crossCohort(
      fold_results = list.files(tmp, "trained_fold_models\\.rds$", full.names = TRUE)[1],
      target_input = DADOS[[alvo]]$otu, target_metadata = DADOS[[alvo]]$meta,
      outcome_var = "study_condition", class_of_interest = "CRC", verbose = FALSE)
    partes <- c(cc$per_model, list(Consenso = cc$overall))
    junta <- function(campo) dplyr::bind_rows(lapply(names(partes), function(nm)
      data.frame(id, alvo = alvo, model = nm, as.data.frame(partes[[nm]][[campo]]), row.names = NULL)))
    list(unit = t$unit, tempo = format(Sys.time() - t0), conf = conf, met = met,
         imp = data.frame(id, imp), sel = data.frame(id, sel),
         tm = junta("metrics"), tp = junta("predictions"))
  }, error = function(e) list(unit = t$unit, erro = conditionMessage(e)))
}

tarefas <- list()
for (r in seq_len(REPEATS)) for (cn in names(OFFICIAL_COHORTS)) for (tf in c("clr", "log_std")) {
  t <- list(cohort = cn, transform = tf, rep = r, smoke = SMOKE, unit = paste(cn, tf, paste0("rep", r), sep = "_"))
  if (!is_done(t$unit)) tarefas[[length(tarefas) + 1]] <- t
}
if (length(tarefas)) {
  DADOS <- lapply(OFFICIAL_COHORTS, load_cmd_study)
  if (SMOKE) {
    comuns <- intersect(colnames(DADOS[[1]]$otu), colnames(DADOS[[2]]$otu))
    DADOS <- lapply(DADOS, function(d) {
      set.seed(1); k <- unlist(lapply(split(seq_len(nrow(d$otu)), d$meta$study_condition), function(i) sample(i, 30)))
      list(otu = d$otu[k, comuns[seq_len(min(150, length(comuns)))]], meta = d$meta[k, , drop = FALSE]) })
  }
  log_msg("Iniciando ", length(tarefas), " analises completas em ", N_CORES, " nucleos")
  abrir_cluster(siamcat = FALSE)
  parallel::clusterExport(CLUSTER, c("DADOS", "TOP_N", "uma_repeticao"), envir = .GlobalEnv)
  for (lote in split(tarefas, ceiling(seq_along(tarefas) / N_CORES))) {
    for (r in em_paralelo(lote, function(t) uma_repeticao(t))) {
      if (!is.null(r$erro)) { log_error(r$unit, simpleError(r$erro)); next }
      append_tsv(r$met, file.path(OUT_DIR, "metricas.tsv"))
      append_tsv(r$imp, file.path(OUT_DIR, "importancias.tsv"))
      append_tsv(r$sel, file.path(OUT_DIR, "selecao_por_dobra.tsv"))
      append_tsv(r$tm, file.path(OUT_DIR, "transferencia_metricas.tsv"))
      append_tsv(r$tp, file.path(OUT_DIR, "transferencia_predicoes.tsv"))
      mark_done(r$unit)
      log_msg(r$unit, " concluido em ", r$tempo, "; 10 primeiros iguais aos da tabela do pacote: ", 100 * r$conf, "%")
    }
  }
  fechar_cluster()
}

if (file.exists(file.path(OUT_DIR, "importancias.tsv"))) {
  I <- readr::read_tsv(file.path(OUT_DIR, "importancias.tsv"), show_col_types = FALSE)
  top <- I[I$posicao <= TOP_N, ]
  jac <- function(a, b) length(intersect(a, b)) / length(union(a, b))

  ## Estabilidade entre repeticoes: top 20 de cada par de sementes
  E <- dplyr::bind_rows(lapply(split(top, paste(top$cohort, top$transform, top$model)), function(d) {
    L <- split(d$variable, d$repeat_id); if (length(L) < 2) return(NULL)
    v <- utils::combn(length(L), 2, function(p) jac(L[[p[1]]], L[[p[2]]]))
    data.frame(d[1, c("cohort", "transform", "model")], n_pares = length(v), jaccard_media = mean(v),
               jaccard_min = min(v), jaccard_max = max(v), n_taxons_no_top20 = length(unique(d$variable)),
               n_em_todas = sum(table(d$variable) == length(L)))
  }))
  readr::write_tsv(E, file.path(OUT_DIR, "estabilidade.tsv")); print(E, digits = 3, row.names = FALSE)

  ## Quantos taxons do top 20 as duas coortes tem em comum, na mesma repeticao
  S <- dplyr::bind_rows(lapply(split(top, paste(top$transform, top$model, top$repeat_id)), function(d) {
    L <- split(d$variable, d$cohort); if (length(L) < 2) return(NULL)
    data.frame(d[1, c("transform", "model", "repeat_id")], n_comuns = length(intersect(L[[1]], L[[2]])))
  }))
  readr::write_tsv(S, file.path(OUT_DIR, "sobreposicao_coortes.tsv"))

  ## Frequencia de selecao (fracao de modelo x dobra no top 20): media e
  ## percentis 2,5 e 97,5 entre repeticoes. Taxon ausente conta como zero.
  F <- readr::read_tsv(file.path(OUT_DIR, "selecao_por_dobra.tsv"), show_col_types = FALSE)
  Q <- F %>% dplyr::group_by(cohort, transform, repeat_id) %>%
    dplyr::mutate(total = dplyr::n_distinct(paste(model, fold))) %>%
    dplyr::group_by(cohort, transform, repeat_id, variable) %>%
    dplyr::summarise(freq = dplyr::n() / total[1], .groups = "drop") %>%
    dplyr::group_by(cohort, transform) %>%
    tidyr::complete(repeat_id, variable, fill = list(freq = 0)) %>%
    dplyr::group_by(cohort, transform, variable) %>%
    dplyr::summarise(freq_media = mean(freq), q025 = stats::quantile(freq, 0.025),
                     q975 = stats::quantile(freq, 0.975), n_repeticoes = sum(freq > 0), .groups = "drop") %>%
    dplyr::arrange(cohort, transform, dplyr::desc(freq_media))
  readr::write_tsv(Q, file.path(OUT_DIR, "frequencia_selecao.tsv"))
}
log_msg("Script 11 terminado.")
