# ==============================================================================
# RUMBLE -- Fase C, Script 07: variantes do RUMBLE nas mesmas dobras do SIAMCAT
# ==============================================================================
# De onde vem a diferenca para o SIAMCAT? Mesmas dobras externas dos scripts 02
# e 03 (rotulos reais, modo "within", semente 100 + repeticao).
#
# Fatores: ensemble interno, busca do RF, transformacao (CLR ou log_std),
# prevalencia minima (10% dos estudos de caso ou 5% padrao do pacote) e
# balanceamento (downsample ou nenhum). O SIAMCAT (RF e ENET) roda com os mesmos
# taxons em cada prevalencia, para a comparacao continuar justa, com a
# normalizacao do script 03 (log.std) e tambem com CLR (log.clr): se a
# transformacao explica a diferenca, o SIAMCAT com CLR deve cair.
#
# CUIDADO: sao as duas coortes dos estudos de caso, e varias variantes sao
# comparadas nelas. Serve para entender a diferenca, NAO para escolher o padrao
# do pacote. A escolha tem que ser confirmada no script 08 (LOCO).
#
# Nao calcula SHAP. Retomavel. Rode SMOKE primeiro.
# Saidas em resultados_fase_C/07_variantes_v2/ (ou _smoke):
#   metricas_por_dobra.tsv, hiperparametros.tsv, resumo_variantes.tsv,
#   diferenca_pareada.tsv, comparacao_siamcat.tsv, siamcat_clr_vs_logstd.tsv
# ==============================================================================
SMOKE   <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
REPEATS <- as.integer(Sys.getenv("RUMBLE_REPEATS", "5"))
COHORTS <- c("Zeller", "Wirbel")
PREVALENCES <- c(0.10, 0.05)

source("00_helpers.R")
if (!"transform" %in% names(formals(RUMBLE))) {
  stop("O RUMBLE instalado e' antigo. Instale o clone atual e reinicie o R.")
}
suppressPackageStartupMessages(library(SIAMCAT))
# O SMOKE grava em pasta separada para nao marcar unidades reais como feitas
init_out(file.path("resultados_fase_C", if (SMOKE) "07_variantes_v2_smoke" else "07_variantes_v2"), "07")
if (SMOKE) REPEATS <- 1L
F_MET <- file.path(OUT_DIR, "metricas_por_dobra.tsv")
F_HP  <- file.path(OUT_DIR, "hiperparametros.tsv")

# RF e ENET ficam juntos e na mesma ordem do script 02, para que a variante
# atual reproduza exatamente os numeros dele.
RUNS <- c(
  list(variante("wide500", c("RF", "ENET")),
       variante("wide500", c("XGB", "KNN")),
       variante("narrow500", "RF", rf_tuning = "narrow"),
       variante("fixed500", "RF", rf_tuning = "fixed"),
       variante("fixed1000", "RF", rf_tuning = "fixed", trees = 2L * CFG$rf_trees)),
  unlist(lapply(c("downsample", "none"), function(b) list(
    variante("wide500", c("RF", "ENET"), transform = "log_std", balance = b),
    variante("wide500", c("XGB", "KNN"), transform = "log_std", balance = b),
    variante("narrow500", "RF", rf_tuning = "narrow", transform = "log_std", balance = b)
  )), recursive = FALSE),
  list(variante("wide500", c("RF", "ENET"), balance = "none"))
)

total <- length(COHORTS) * REPEATS * length(PREVALENCES); first_timed <- FALSE
for (cn in COHORTS) {
  units <- outer(PREVALENCES, seq_len(REPEATS), function(p, r) paste0(cn, "_prev", p, "_rep", r))
  if (all(vapply(units, is_done, logical(1)))) next
  dat <- load_cmd_study(OFFICIAL_COHORTS[[cn]])
  if (SMOKE) { set.seed(1); keep <- sort(sample(nrow(dat$otu), min(70, nrow(dat$otu)))); dat$otu <- dat$otu[keep, ]; dat$meta <- dat$meta[keep, ] }
  pp <- prep_like_rumble(dat$otu, dat$meta)
  for (r in seq_len(REPEATS)) for (prev in PREVALENCES) {
    unit <- paste0(cn, "_prev", prev, "_rep", r)
    if (is_done(unit)) next
    t0 <- Sys.time()
    tryCatch({
      folds <- .rb(".createOuterFolds")(data.frame(study_condition = pp$y, row.names = rownames(pp$rel)),
                                        "study_condition", folds = CFG$outer_folds, seed = 100L + r)
      res <- lapply(seq_along(folds$splits), function(k) {
        tr <- as.integer(folds$splits[[k]]$in_id)
        eval_variantes(pp, tr, setdiff(seq_len(nrow(pp$rel)), tr), seed = 100L + r,
                       fold_id = k, prev = prev, runs = RUNS,
                       siamcat = c("log.std", "log.clr"))
      })
      add <- function(nm) dplyr::mutate(dplyr::bind_rows(lapply(res, `[[`, nm)), cohort = cn, repeat_id = r)
      append_tsv(add("metrics"), F_MET); append_tsv(add("hp"), F_HP); mark_done(unit)
      log_msg(unit, " concluido em ", format(Sys.time() - t0))
      if (!first_timed) { project_time(Sys.time() - t0, total, unit); first_timed <- TRUE }
    }, error = function(e) log_error(unit, e))
  }
}

if (file.exists(F_MET)) {
  # So' entram repeticoes com todas as dobras: um modelo que falhou em uma
  # dobra nao pode ter a media calculada sobre menos dobras que os outros.
  M <- ler_variantes(F_MET) %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(c("cohort", VAR_COLS, "repeat_id")))) %>%
    dplyr::filter(sum(!is.na(estimate)) == CFG$outer_folds) %>% dplyr::ungroup()
  readr::write_tsv(summarise_repeats(M, group_cols = c("cohort", VAR_COLS)),
                   file.path(OUT_DIR, "resumo_variantes.tsv"))
  per_rep <- M %>% dplyr::group_by(dplyr::across(dplyr::all_of(c("cohort", VAR_COLS, "repeat_id")))) %>%
    dplyr::summarise(est = mean(estimate), .groups = "drop")

  # Diferenca pareada por repeticao contra o RUMBLE atual
  # Com que transformacao o SIAMCAT foi melhor?
  S <- per_rep %>% dplyr::filter(tipo == "SIAMCAT") %>%
    tidyr::pivot_wider(names_from = transform, values_from = est)
  if (all(c("log.std", "log.clr") %in% names(S))) {
    S <- S %>% dplyr::mutate(dif = log.clr - log.std) %>%
      dplyr::group_by(cohort, prevalencia, model, metric) %>%
      dplyr::summarise(log.std = mean(log.std), log.clr = mean(log.clr), dif_media = mean(dif),
                       n_positivas = sum(dif > 0), n = dplyr::n(), .groups = "drop")
    readr::write_tsv(S, file.path(OUT_DIR, "siamcat_clr_vs_logstd.tsv"))
    cat("\nSIAMCAT com CLR menos SIAMCAT com log.std (AUC)\n")
    print(as.data.frame(dplyr::filter(S, metric == "roc_auc")), digits = 3)
  }

  base <- per_rep[eh_atual(per_rep), ] %>% dplyr::select(cohort, model, metric, repeat_id, ref = est)
  D <- per_rep[!eh_atual(per_rep) & per_rep$tipo != "SIAMCAT", ] %>%
    dplyr::inner_join(base, by = c("cohort", "model", "metric", "repeat_id")) %>%
    dplyr::mutate(dif = est - ref) %>% resumo_dif("cohort")
  readr::write_tsv(D, file.path(OUT_DIR, "diferenca_pareada.tsv"))
  cat("\nDiferenca contra o RUMBLE atual (AUC)\n")
  print(as.data.frame(dplyr::filter(D, metric == "roc_auc")), digits = 2)

  # RUMBLE menos SIAMCAT, com os mesmos taxons e as mesmas dobras
  sc <- per_rep %>% dplyr::filter(tipo == "SIAMCAT", transform == "log.std") %>%
    dplyr::select(cohort, prevalencia, model, metric, repeat_id, ref = est)
  C <- per_rep %>% dplyr::filter(tipo != "SIAMCAT") %>%
    dplyr::inner_join(sc, by = c("cohort", "prevalencia", "model", "metric", "repeat_id")) %>%
    dplyr::mutate(dif = est - ref) %>% resumo_dif("cohort")
  readr::write_tsv(C, file.path(OUT_DIR, "comparacao_siamcat.tsv"))
  cat("\nRUMBLE menos SIAMCAT (AUC)\n")
  print(as.data.frame(dplyr::filter(C, metric == "roc_auc")), digits = 2)

  # A variante atual tem que reproduzir o script 02, e o SIAMCAT com 10%, o 03
  prep_ref <- function(d) d %>% dplyr::filter(labels == "real", mode == "within") %>%
    dplyr::mutate(model = sub("SIAMCAT_", "", model)) %>%
    dplyr::select(cohort, model, fold, repeat_id, metric, ref = estimate)
  por <- c("cohort", "model", "fold", "repeat_id", "metric")
  checar(file.path("resultados_fase_C", "02_ablacao_vazamento", "metricas_por_dobra.tsv"),
         prep_ref, M[eh_atual(M), ], por, "02")
  checar(file.path("resultados_fase_C", "03_siamcat_mesmas_dobras", "metricas_por_dobra.tsv"),
         prep_ref, M[M$tipo == "SIAMCAT" & M$transform == "log.std" & M$prevalencia == 0.10, ], por, "03")
}
log_msg("Script 07 terminado.")
