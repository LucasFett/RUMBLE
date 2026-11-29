# ==============================================================================
# RUMBLE -- Fase C, Script 04: simulacao com sinal conhecido
# ==============================================================================
# Gera tabelas de contagem sinteticas (Dirichlet-multinomial/NB-like) com
# NSIG taxons verdadeiramente diferenciais (efeito de dobra FOLD) e roda o
# RUMBLE() COMPLETO (inclui SHAP/DALEX e consenso) para medir:
#   - desempenho (AUC/MCC) com sinal e SEM sinal (controle nulo, FOLD = 1);
#   - recuperacao dos biomarcadores verdadeiros: precisao e revocacao dos
#     top-N da tabela integrada (integrated_table) vs. os NSIG verdadeiros.
# Cenarios: sinal forte/fraco x n amostras (grid abaixo). Retomavel.
# Saida: resultados_fase_C/04_simulacao/resumo_simulacao.tsv
# Custo: cada RUMBLE() completo = minutos a horas (SHAP). Por isso o grid
# padrao e' pequeno (N=120, 2 fold-changes, 2 modelos, N_SIM=5 + nulo).
# ==============================================================================
SMOKE   <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
N_SIM <- 5L                         # replicas por cenario
SCENARIOS <- data.frame(
  scenario = c("sinal_forte", "sinal_fraco", "nulo"),
  fold = c(4, 2, 1), stringsAsFactors = FALSE)
N_SAMPLES <- 120L; N_TAXA <- 300L; NSIG <- 10L; TOP_N <- 20L
MODELS_SIM <- c("RF", "ENET")

source("00_helpers.R")
init_out(file.path("resultados_fase_C", "04_simulacao"), "04")
if (SMOKE) { N_SIM <- 1L; N_SAMPLES <- 60L; N_TAXA <- 80L; SCENARIOS <- SCENARIOS[c(1, 3), ] }

simulate_counts <- function(n, p, nsig, fold, seed, depth = 20000L) {
  set.seed(seed)
  base <- sort(rlnorm(p, meanlog = 0, sdlog = 2), decreasing = TRUE)
  base <- base / sum(base)
  y <- factor(rep(c("control", "case"), each = n / 2), levels = c("control", "case"))
  sig <- sample(seq_len(min(p, 100)), nsig)           # sinais entre os 100 mais abundantes
  counts <- matrix(0L, n, p, dimnames = list(sprintf("S%03d", seq_len(n)), sprintf("taxon%03d", seq_len(p))))
  for (i in seq_len(n)) {
    pr <- base
    if (y[i] == "case") { pr[sig] <- pr[sig] * fold; pr <- pr / sum(pr) }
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
                  n_cores = N_CORES, shap_method = "dalex", shap_reps = if (SMOKE) 5 else 25,
                  models = MODELS_SIM, seed = 42L, output_dir = NULL,
                  metric_cutoffs = NULL, run_da = FALSE, top_n = TOP_N, verbose = FALSE)
    met <- as.data.frame(res$metrics)
    auc <- met$Mean[met$Metric == "roc_auc"]; mcc <- met$Mean[met$Metric == "mcc"]
    it <- res$integrated_table
    found <- if (!is.null(it) && nrow(it) > 0) head(as.character(it$Taxon), TOP_N) else character()
    tp <- length(intersect(found, sim$truth))
    out <- data.frame(scenario = sc, rep = rep, fold = fo, auc_mean_models = mean(auc), mcc_mean_models = mean(mcc),
                      n_reportados = length(found), verdadeiros_recuperados = tp,
                      precisao = if (length(found)) tp / length(found) else NA_real_,
                      revocacao = tp / NSIG)
    append_tsv(out, F_RES); mark_done(unit)
    log_msg(unit, " concluido em ", format(Sys.time() - t0))
  }, error = function(e) log_error(unit, e))
}

if (file.exists(F_RES)) {
  R <- readr::read_tsv(F_RES, show_col_types = FALSE)
  S <- R %>% dplyr::group_by(scenario) %>%
    dplyr::summarise(n = dplyr::n(), dplyr::across(c(auc_mean_models, mcc_mean_models, precisao, revocacao),
                     list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE))), .groups = "drop")
  readr::write_tsv(S, file.path(OUT_DIR, "resumo_simulacao_por_cenario.tsv")); print(S)
}
log_msg("Script 04 terminado.")
