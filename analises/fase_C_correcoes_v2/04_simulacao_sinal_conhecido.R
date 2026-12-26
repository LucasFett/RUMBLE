# ==============================================================================
# RUMBLE -- Fase C, Script 04: simulacao com sinal conhecido
# ==============================================================================
# Gera tabelas de contagem sinteticas (Dirichlet-multinomial/NB-like) com
# NSIG taxons verdadeiramente diferenciais (efeito de dobra FOLD) e roda o
# RUMBLE() COMPLETO (inclui SHAP/DALEX e consenso) para medir:
#   - desempenho (AUC/MCC) com sinal e SEM sinal (controle nulo, FOLD = 1);
#   - recuperacao dos NSIG biomarcadores verdadeiros (metade enriquecida,
#     metade depletada) por quatro tipos de ranking: o consenso ponderado
#     (integrated_table), o ranking SHAP de cada modelo isolado e o teste de
#     Wilcoxon. Metricas: precisao@NSIG e revocacao@TOP_N.
# Cenarios: sinal forte/fraco x n amostras (grid abaixo). Retomavel.
# Cada simulacao e' analisada com CLR e com log_std (mesmos dados).
# Cada RUMBLE() roda inteiro em um nucleo, e varias rodam ao mesmo tempo. O SHAP
# e' calculado so' no teste, que e' o que entra no consenso.
# Saida: resultados_fase_C/04_simulacao/resumo_simulacao.tsv
# ==============================================================================
SMOKE   <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
N_SIM <- 20L                        # replicas por cenario e transformacao
SCENARIOS <- data.frame(
  scenario = c("sinal_forte", "sinal_fraco", "nulo"),
  fold = c(4, 2, 1), stringsAsFactors = FALSE)
N_SAMPLES <- 120L; N_TAXA <- 300L; NSIG <- 10L; TOP_N <- 20L
MODELS_SIM <- c("RF", "XGB", "ENET")   # 3 modelos: o consenso precisa de mais de um
# SHAP "fast" (fastshap): com "dalex" cada RUMBLE() levava ~14 h (SHAP em treino
# e teste), inviavel para 15 rodadas. Nos estudos de caso o ranking do fastshap
# concordou com o do DALEX (Spearman >= 0,99), o que justifica a troca aqui.

source("00_helpers.R")
init_out(file.path("resultados_fase_C", paste0("04_simulacao", if (SMOKE) "_smoke")), "04")
if (SMOKE) { N_SIM <- 1L; N_SAMPLES <- 60L; N_TAXA <- 80L; SCENARIOS <- SCENARIOS[c(1, 3), ] }

simulate_counts <- function(n, p, nsig, fold, seed, depth = 20000L) {
  set.seed(seed)
  base <- sort(rlnorm(p, meanlog = 0, sdlog = 2), decreasing = TRUE)
  base <- base / sum(base)
  y <- factor(rep(c("control", "case"), each = n / 2), levels = c("control", "case"))
  sig <- sample(seq_len(min(p, 100)), nsig)           # sinais entre os 100 mais abundantes
  sig_up <- sig[seq_len(ceiling(nsig / 2))]; sig_dn <- setdiff(sig, sig_up)
  counts <- matrix(0L, n, p, dimnames = list(sprintf("S%03d", seq_len(n)), sprintf("taxon%03d", seq_len(p))))
  for (i in seq_len(n)) {
    pr <- base
    # metade dos sinais enriquecida nos casos, metade depletada
    if (y[i] == "case") { pr[sig_up] <- pr[sig_up] * fold; pr[sig_dn] <- pr[sig_dn] / fold; pr <- pr / sum(pr) }
    # sobredispersao: perturbacao Dirichlet leve via gamma
    g <- rgamma(p, shape = pr * 200 + 1e-3, rate = 1); pr <- g / sum(g)
    counts[i, ] <- rmultinom(1, size = depth, prob = pr)[, 1]
  }
  list(counts = as.data.frame(counts), meta = data.frame(study_condition = y, row.names = rownames(counts)),
       truth = sprintf("taxon%03d", sig))
}

uma_simulacao <- function(t) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  t0 <- Sys.time()
  tryCatch({
    sim <- simulate_counts(N_SAMPLES, N_TAXA, NSIG, t$fold, seed = t$seed)
    res <- RUMBLE(input = sim$counts, metadata = sim$meta, outcome_var = "study_condition",
                  class_of_interest = "case", project_name = "SIM",
                  min_prevalence = 0.10, outer_folds = 3, cv_folds = 5,
                  grid_size = if (SMOKE) 3 else 30, rf_trees = if (SMOKE) 100 else 500,
                  n_cores = 1L, shap_method = "fast", shap_reps = if (SMOKE) 5 else 25,
                  models = MODELS_SIM, seed = 42L, output_dir = NULL,
                  metric_cutoffs = NULL, run_da = TRUE, da_method = "wilcoxon", top_n = TOP_N, verbose = FALSE,
                  transform = t$transform, compute_train_shap = FALSE,
                  xgb_tuning = if (is.null(t$xgb_tuning)) "wide" else t$xgb_tuning)   # script 13
    met <- as.data.frame(res$metrics)
    auc <- met$Mean[met$Metric == "roc_auc"]; mcc <- met$Mean[met$Metric == "mcc"]

    ## Rankings comparados (pedido do orientador): consenso x cada modelo x Wilcoxon.
    ## Metricas: precisao@NSIG (= revocacao@NSIG, ja que a lista tem NSIG itens)
    ## e revocacao@TOP_N.
    rankings <- list()
    it <- res$integrated_table
    rankings$consenso <- if (!is.null(it) && nrow(it) > 0) as.character(it$Taxon) else character()
    sr <- res$importance$shap_raw_test
    if (!is.null(sr) && nrow(sr) > 0) {
      rankings$consenso_equacao <- as.character(consenso_shap(sr, pesos_mcc(as.data.frame(res$metrics)), "equacao")$variable)
      per_model <- sr %>% dplyr::group_by(model, variable) %>%
        dplyr::summarise(imp = mean(abs(contribution), na.rm = TRUE), .groups = "drop") %>%
        dplyr::arrange(model, dplyr::desc(imp))
      for (m in unique(per_model$model))
        rankings[[paste0("modelo_", m)]] <- as.character(per_model$variable[per_model$model == m])
    }
    da <- res$da_results
    if (!is.null(da) && nrow(da) > 0) {
      da <- da[order(da$p_val), ]
      rankings$wilcoxon <- as.character(da$Taxon)
    }
    truth <- make.names(sim$truth)
    out <- dplyr::bind_rows(lapply(names(rankings), function(mt) {
      r <- make.names(rankings[[mt]])
      data.frame(scenario = t$scenario, rep = t$rep, fold = t$fold, transform = t$transform, metodo = mt,
                 auc_mean_models = mean(auc), mcc_mean_models = mean(mcc),
                 n_ranqueados = length(r),
                 precisao_at_nsig = length(intersect(head(r, NSIG), truth)) / NSIG,
                 revocacao_at_topn = length(intersect(head(r, TOP_N), truth)) / NSIG,
                 stringsAsFactors = FALSE)
    }))
    list(unit = t$unit, out = out, tempo = format(Sys.time() - t0))
  }, error = function(e) list(unit = t$unit, erro = conditionMessage(e)))
}

F_RES <- file.path(OUT_DIR, "resumo_simulacao.tsv")
tarefas <- list()
for (rep in seq_len(N_SIM)) for (s in seq_len(nrow(SCENARIOS))) for (tf in c("clr", "log_std")) {
  t <- list(scenario = SCENARIOS$scenario[s], fold = SCENARIOS$fold[s], rep = rep, transform = tf,
            seed = 9000 + rep * 10 + s)
  t$unit <- paste(t$scenario, tf, paste0("rep", rep), sep = "_")
  if (!is_done(t$unit)) tarefas[[length(tarefas) + 1]] <- t
}
if (length(tarefas)) {
  log_msg("Iniciando ", length(tarefas), " simulacoes em ", N_CORES, " nucleos")
  abrir_cluster(siamcat = FALSE)
  parallel::clusterExport(CLUSTER, c("simulate_counts", "uma_simulacao", "N_SAMPLES", "N_TAXA", "NSIG",
                                     "TOP_N", "MODELS_SIM"), envir = .GlobalEnv)
  # em lotes do tamanho do conjunto, para gravar aos poucos e poder retomar
  for (lote in split(tarefas, ceiling(seq_along(tarefas) / N_CORES))) {
    for (r in em_paralelo(lote, function(t) uma_simulacao(t))) {
      if (!is.null(r$erro)) { log_error(r$unit, simpleError(r$erro)); next }
      append_tsv(r$out, F_RES); mark_done(r$unit)
      log_msg(r$unit, " concluido em ", r$tempo)
    }
  }
  fechar_cluster()
}

if (file.exists(F_RES)) {
  R <- readr::read_tsv(F_RES, show_col_types = FALSE)
  S <- R %>% dplyr::group_by(scenario, transform, metodo) %>%
    dplyr::summarise(n = dplyr::n(),
                     dplyr::across(c(auc_mean_models, mcc_mean_models, precisao_at_nsig, revocacao_at_topn),
                                   list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE))),
                     .groups = "drop")
  readr::write_tsv(S, file.path(OUT_DIR, "resumo_simulacao_por_cenario.tsv")); print(S, n = 100)
}
log_msg("Script 04 terminado.")
