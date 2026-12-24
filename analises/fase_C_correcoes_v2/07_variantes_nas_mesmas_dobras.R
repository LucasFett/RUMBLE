# ==============================================================================
# RUMBLE -- Fase C, Script 07: de onde vem a diferenca para o SIAMCAT
# ==============================================================================
# Mesmas dobras externas dos scripts 02 e 03 (rotulos reais, preprocessamento so'
# com o treino, semente 100 + repeticao). Sao 10 repeticoes; as 5 primeiras sao as
# dos scripts 02 e 03.
#
# RUMBLE: transformacao (CLR ou log_std) x balanceamento (downsample ou nenhum)
#   x prevalencia minima (10% dos estudos de caso ou 5% padrao do pacote),
#   em RF, ENET, XGB e KNN, cada um como modelo unico e como ensemble interno;
#   e a busca de hiperparametros do RF (wide, narrow, fixed).
# SIAMCAT: RF e ENET, com log.std (a do script 03) e com CLR (log.clr). Se a
#   transformacao explica a diferenca, o SIAMCAT com CLR deve cair.
#
# CUIDADO: varias variantes sao comparadas nas duas coortes dos estudos de caso.
# Serve para entender a diferenca, NAO para escolher o padrao do pacote; isso e'
# decidido no script 08 (LOCO).
#
# Saidas em resultados_fase_C/07_transformacao/ (ou _smoke): metricas.tsv,
# predicoes.tsv, hiperparametros.tsv, resumo.tsv, dif_rumble_atual.tsv,
# dif_siamcat.tsv, efeito_transformacao.tsv
# ==============================================================================
SMOKE   <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
REPEATS <- as.integer(Sys.getenv("RUMBLE_REPEATS", "10"))
PREVALENCES <- c(0.10, 0.05)
source("00_helpers.R")
if (!"transform" %in% names(formals(RUMBLE))) {
  stop("O RUMBLE instalado e' antigo. Instale o clone atual e reinicie o R.")
}
init_out(file.path("resultados_fase_C", paste0("07_transformacao", if (SMOKE) "_smoke")), "07")
if (SMOKE) REPEATS <- 1L

# RF e ENET ficam juntos e na ordem do script 02: assim a variante atual
# reproduz exatamente os numeros dele.
grade <- expand.grid(transform = c("clr", "log_std"), balance = c("downsample", "none"),
                     stringsAsFactors = FALSE)
RUNS <- unlist(lapply(seq_len(nrow(grade)), function(i) {
  v <- function(...) variante(..., transform = grade$transform[i], balance = grade$balance[i])
  list(v("wide500", c("RF", "ENET")), v("wide500", c("XGB", "KNN")),
       v("narrow500", "RF", rf_tuning = "narrow"))
}), recursive = FALSE)
RUNS <- c(RUNS, list(variante("fixed500", "RF", rf_tuning = "fixed"),
                     variante("fixed1000", "RF", rf_tuning = "fixed", trees = 2L * CFG$rf_trees)))

abrir_cluster()
for (cn in names(OFFICIAL_COHORTS)) {
  units <- paste0(cn, "_rep", seq_len(REPEATS))
  if (all(vapply(units, is_done, logical(1)))) next
  pp <- preparar_coorte(cn)
  for (r in seq_len(REPEATS)) {
    if (is_done(units[r])) next
    folds <- dobras_externas(pp, pp$y, r); tarefas <- list()
    for (k in seq_along(folds)) for (prev in PREVALENCES) {
      f <- folds[[k]]
      taxa <- select_taxa(pp$counts, pp$y, f$tr, mode = "within", min_prevalence = prev)
      ids <- data.frame(cohort = cn, repeat_id = r, fold = k, prevalencia = prev)
      tarefas <- c(tarefas,
        lapply(RUNS, function(run) tarefa_rumble(ids, pp$y, f$tr, f$te, 100L + r, taxa, run)),
        lapply(split(expand.grid(m = c("RF", "ENET"), n = c("log.std", "log.clr"), stringsAsFactors = FALSE), 1:4),
               function(s) tarefa_siamcat(ids, pp$y, f$tr, f$te, 100L + r, taxa, s$m, s$n)))
    }
    rodar_unidade(units[r], tarefas)
  }
}
fechar_cluster()

if (file.exists(file.path(OUT_DIR, "metricas.tsv"))) {
  M <- ler_metricas()
  COLS <- c("cohort", VAR_COLS); P <- media_por_repeticao(M, COLS)
  readr::write_tsv(resumir(P, COLS), file.path(OUT_DIR, "resumo.tsv"))

  base <- P[eh_atual(P), ] %>% dplyr::select(cohort, model, metric, repeat_id, ref = est)
  D <- P[!eh_atual(P) & P$tipo != "SIAMCAT", ] %>%
    dplyr::inner_join(base, by = c("cohort", "model", "metric", "repeat_id")) %>%
    dplyr::mutate(dif = est - ref) %>% resumir_dif(COLS)
  readr::write_tsv(D, file.path(OUT_DIR, "dif_rumble_atual.tsv"))

  # RUMBLE menos SIAMCAT, com a mesma transformacao e com a transformacao cruzada
  sc <- P %>% dplyr::filter(tipo == "SIAMCAT") %>%
    dplyr::select(cohort, prevalencia, model, metric, repeat_id, siamcat = transform, ref = est)
  C <- P %>% dplyr::filter(tipo != "SIAMCAT") %>%
    dplyr::inner_join(sc, by = c("cohort", "prevalencia", "model", "metric", "repeat_id"),
                      relationship = "many-to-many") %>%
    dplyr::mutate(dif = est - ref) %>% resumir_dif(c("siamcat", COLS))
  readr::write_tsv(C, file.path(OUT_DIR, "dif_siamcat.tsv"))

  # Efeito da transformacao dentro de cada pacote (log menos CLR)
  TT <- P %>% dplyr::mutate(transform = c(clr = "clr", log.clr = "clr", log_std = "log", log.std = "log")[transform]) %>%
    tidyr::pivot_wider(names_from = transform, values_from = est) %>%
    dplyr::filter(!is.na(clr), !is.na(log)) %>% dplyr::mutate(dif = log - clr) %>%
    resumir_dif(setdiff(COLS, "transform"))
  readr::write_tsv(TT, file.path(OUT_DIR, "efeito_transformacao.tsv"))
  mostrar("Log menos CLR, dentro de cada pacote (AUC)", TT)

  ref_cols <- function(d) dplyr::mutate(d, labels = "real", mode = "within")
  checar("02_ablacao_vazamento", ref_cols(M[eh_atual(M), ]), "02")
  checar("03_siamcat_mesmas_dobras",
         ref_cols(M[M$tipo == "SIAMCAT" & M$transform == "log.std" & M$prevalencia == 0.10, ]), "03")
}
log_msg("Script 07 terminado.")
