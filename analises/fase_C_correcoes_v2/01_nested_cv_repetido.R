# ==============================================================================
# RUMBLE -- Fase C, Script 01: CV aninhada REPETIDA com intervalos de confianca
# ==============================================================================
# Responde ao item do orientador: metricas de desempenho com repeticao da
# validacao cruzada aninhada e IC, em vez de um unico particionamento 3x5.
#
# O que faz (por coorte Zeller, Wirbel; rotulos reais):
#   - REPEATS repeticoes da CV externa 3-fold estratificada (sementes
#     diferentes), com a CV interna 5-fold e a busca de hiperparametros do
#     pipeline oficial (mesmas chamadas internas do RUMBLE(), sem SHAP).
#   - Saidas em resultados_fase_C/01_nested_cv_repetido/:
#       metricas_por_dobra.tsv        (repeticao x dobra x modelo x metrica)
#       resumo_metricas_repeticoes.tsv (media, DP, IC 95% percentil entre repeticoes)
#       auc_oof_bootstrap.tsv          (AUC OOF com IC bootstrap por amostra)
#       oof_predicoes.tsv
#
# COMO RODAR (nesta ordem):
#   1) SMOKE <- TRUE  (minutos)  -> confere se roda sem erro
#   2) SMOKE <- FALSE, REPEATS <- 1  -> mede o tempo (o log projeta o total)
#   3) REPEATS <- 10 (ou o que o tempo permitir; minimo recomendado 5)
# Working directory = pasta fase_C_correcoes_v2/.
# ==============================================================================
SMOKE   <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
REPEATS <- as.integer(Sys.getenv("RUMBLE_REPEATS", "10"))
COHORTS <- c("Zeller", "Wirbel")

source("00_helpers.R")
init_out(file.path("resultados_fase_C", "01_nested_cv_repetido"), "01")
if (SMOKE) REPEATS <- 1L

F_MET <- file.path(OUT_DIR, "metricas_por_dobra.tsv")
F_OOF <- file.path(OUT_DIR, "oof_predicoes.tsv")
total_units <- length(COHORTS) * REPEATS; first_timed <- FALSE

for (cn in COHORTS) {
  dat <- load_cmd_study(OFFICIAL_COHORTS[[cn]])
  if (SMOKE) { set.seed(1); keep <- sort(sample(nrow(dat$otu), min(70, nrow(dat$otu)))); dat$otu <- dat$otu[keep, ]; dat$meta <- dat$meta[keep, ] }
  pp <- prep_like_rumble(dat$otu, dat$meta)
  log_msg(cn, ": ", nrow(pp$rel), " amostras; ", paste(names(table(pp$y)), table(pp$y), collapse = " / "))

  for (r in seq_len(REPEATS)) {
    unit <- paste0(cn, "_rep", r)
    if (is_done(unit)) { log_msg(unit, " ja concluido, pulando."); next }
    t0 <- Sys.time()
    tryCatch({
      res <- nested_cv_once(pp$rel, pp$counts, pp$y, repeat_id = r, mode = "within")
      m <- res$metrics; m$cohort <- cn; append_tsv(m, F_MET)
      p <- res$preds;   p$cohort <- cn; append_tsv(p, F_OOF)
      mark_done(unit)
      log_msg(unit, " concluido em ", format(Sys.time() - t0))
      if (!first_timed) { project_time(Sys.time() - t0, total_units, unit); first_timed <- TRUE }
    }, error = function(e) log_error(unit, e))
  }
}

## ---- Resumos ---------------------------------------------------------------
if (file.exists(F_MET)) {
  M <- readr::read_tsv(F_MET, show_col_types = FALSE)
  S <- dplyr::bind_rows(lapply(split(M, M$cohort), function(d) {
    s <- summarise_repeats(d); s$cohort <- d$cohort[1]; s }))
  readr::write_tsv(S, file.path(OUT_DIR, "resumo_metricas_repeticoes.tsv"))
  print(S %>% dplyr::filter(metric %in% c("roc_auc", "mcc", "bal_accuracy")), n = 100)
}
if (file.exists(F_OOF)) {
  P <- readr::read_tsv(F_OOF, show_col_types = FALSE)
  B <- dplyr::bind_rows(lapply(split(P, P$cohort), function(d) {
    b <- bootstrap_auc_ci(d); b$cohort <- d$cohort[1]; b }))
  readr::write_tsv(B, file.path(OUT_DIR, "auc_oof_bootstrap.tsv"))
  print(B)
}
log_msg("Script 01 terminado.")
