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
# Saida: resultados_fase_C/04_simulacao/resumo_simulacao.tsv
# Custo: cada RUMBLE() completo = minutos a horas (SHAP). Por isso o grid
# padrao e' pequeno (N=120, 2 fold-changes, 3 modelos, N_SIM=5 + nulo).
# ==============================================================================
SMOKE   <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
N_SIM <- 5L                         # replicas por cenario
SCENARIOS <- data.frame(
  scenario = c("sinal_forte", "sinal_fraco", "nulo"),
  fold = c(4, 2, 1), stringsAsFactors = FALSE)
N_SAMPLES <- 120L; N_TAXA <- 300L; NSIG <- 10L; TOP_N <- 20L
MODELS_SIM <- c("RF", "XGB", "ENET")   # 3 modelos: o consenso precisa de mais de um
# SHAP "fast" (fastshap): com "dalex" cada RUMBLE() levava ~14 h (SHAP em treino
# e teste), inviavel para 15 rodadas. Nos estudos de caso o ranking do fastshap
# concordou com o do DALEX (Spearman >= 0,99), o que justifica a troca aqui.

source("00_helpers.R")
init_out(file.path("resultados_fase_C", "04_simulacao"), "04")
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

F_RES <- file.path(OUT_DIR, "resumo_simulacao.tsv")
for (s in seq_len(nrow(SCENARIOS))) for (rep in seq_len(N_SIM)) {
  sc <- SCENARIOS$scenario[s]; fo <- SCENARIOS$fold[s]
  unit <- paste(sc, paste0("rep", rep), sep = "_")
  if (is_done(unit)) next
  t0 <- Sys.time()
  tryCatch({
    sim <- simulate_counts(N_SAMPLES, N_TAXA, NSIG, fo, seed = 9000 + rep * 10 + s)
    res <- RUMBLE(input = sim$counts, metadata = sim$meta, outcome_var = "study_condition",
                  class_of_interest = "case", project_name = paste0("SIM_", unit),
                  min_prevalence = 0.10, outer_folds = 3, cv_folds = 5,
                  grid_size = if (SMOKE) 3 else 30, rf_trees = if (SMOKE) 100 else 500,
                  n_cores = N_CORES, shap_method = "fast", shap_reps = if (SMOKE) 5 else 25,
                  models = MODELS_SIM, seed = 42L, output_dir = NULL,
                  metric_cutoffs = NULL, run_da = TRUE, da_method = "wilcoxon", top_n = TOP_N, verbose = FALSE)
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
      data.frame(scenario = sc, rep = rep, fold = fo, metodo = mt,
                 auc_mean_models = mean(auc), mcc_mean_models = mean(mcc),
                 n_ranqueados = length(r),
                 precisao_at_nsig = length(intersect(head(r, NSIG), truth)) / NSIG,
                 revocacao_at_topn = length(intersect(head(r, TOP_N), truth)) / NSIG,
                 stringsAsFactors = FALSE)
    }))
    append_tsv(out, F_RES); mark_done(unit)
    log_msg(unit, " concluido em ", format(Sys.time() - t0))
  }, error = function(e) log_error(unit, e))
}

if (file.exists(F_RES)) {
  R <- readr::read_tsv(F_RES, show_col_types = FALSE)
  S <- R %>% dplyr::group_by(scenario, metodo) %>%
    dplyr::summarise(n = dplyr::n(),
                     dplyr::across(c(auc_mean_models, mcc_mean_models, precisao_at_nsig, revocacao_at_topn),
                                   list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE))),
                     .groups = "drop")
  readr::write_tsv(S, file.path(OUT_DIR, "resumo_simulacao_por_cenario.tsv")); print(S, n = 100)
}
log_msg("Script 04 terminado.")
