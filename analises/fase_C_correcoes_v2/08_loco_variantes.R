# ==============================================================================
# RUMBLE -- Fase C, Script 08: LOCO com as variantes (confirmacao)
# ==============================================================================
# Mesmo desenho do script 05 (treina em todas as coortes menos uma, testa na que
# ficou de fora), comparando o RUMBLE atual com as mudancas candidatas e com o
# SIAMCAT nos mesmos taxons.
#
# E' aqui que se decide o padrao do pacote, porque as variantes foram
# exploradas nas coortes Zeller e Wirbel. Regra fixada ANTES de rodar:
#   - conta a AUC nas coortes de teste que NAO sao Zeller nem Wirbel;
#   - uma mudanca so' vira padrao se a diferenca mediana contra o RUMBLE atual
#     for positiva e se ela melhorar a maioria dessas coortes, em RF e em ENET.
# Zeller e Wirbel continuam no treino das demais, e o resultado nelas e'
# mostrado a parte.
#
# Nao calcula SHAP. Retomavel. Rode SMOKE primeiro.
# Saidas em resultados_fase_C/08_loco_variantes/ (ou _smoke):
#   metricas.tsv, diferenca_por_coorte.tsv, decisao.tsv, comparacao_siamcat.tsv
# ==============================================================================
SMOKE <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
source("00_helpers.R")
if (!"transform" %in% names(formals(RUMBLE))) {
  stop("O RUMBLE instalado e' antigo. Instale o clone atual e reinicie o R.")
}
suppressPackageStartupMessages(library(SIAMCAT))
init_out(file.path("resultados_fase_C", if (SMOKE) "08_loco_variantes_smoke" else "08_loco_variantes"), "08")
F_MET <- file.path(OUT_DIR, "metricas.tsv")
EXPLORADAS <- unname(OFFICIAL_COHORTS)

# Mesmos estudos do script 05
f_est <- file.path("resultados_fase_C", "05_loco", "estudos_incluidos.tsv")
if (!file.exists(f_est)) stop("Rode o script 05 antes: falta ", f_est)
STUDIES <- readr::read_tsv(f_est, show_col_types = FALSE)$study_name
if (SMOKE) STUDIES <- unique(c(head(setdiff(STUDIES, EXPLORADAS), 2), EXPLORADAS[1]))
log_msg("Estudos: ", paste(STUDIES, collapse = ", "))

## carrega e empilha (uniao de taxons, zero onde ausente)
lst <- lapply(STUDIES, function(s) tryCatch(load_cmd_study(s), error = function(e) { log_error(s, e); NULL }))
names(lst) <- STUDIES; lst <- lst[!vapply(lst, is.null, logical(1))]
taxa_all <- Reduce(union, lapply(lst, function(d) colnames(d$otu)))
otu <- dplyr::bind_rows(lapply(lst, function(d) {
  m <- matrix(0, nrow(d$otu), length(taxa_all), dimnames = list(rownames(d$otu), taxa_all))
  m[, colnames(d$otu)] <- as.matrix(d$otu); as.data.frame(m) }))
meta <- dplyr::bind_rows(lapply(names(lst), function(s) data.frame(study_condition = as.character(lst[[s]]$meta$study_condition),
                                                                   study = s, row.names = rownames(lst[[s]]$meta))))
meta$study_condition <- factor(meta$study_condition)
stopifnot(!anyDuplicated(rownames(otu)))
pp <- prep_like_rumble(otu, meta)
study_vec <- meta[rownames(pp$rel), "study"]


# A primeira variante repete a chamada do script 05 (os quatro modelos juntos),
# para reproduzir exatamente os numeros dele.
TODOS <- CFG$models
RUNS <- list(
  `0.1` = list(variante("wide500", TODOS),
               variante("narrow500", "RF", rf_tuning = "narrow"),
               variante("wide500", TODOS, transform = "log_std"),
               variante("narrow500", "RF", rf_tuning = "narrow", transform = "log_std")),
  `0.05` = list(variante("wide500", TODOS, transform = "log_std"),
                variante("wide500", TODOS, transform = "log_std", balance = "none"))
)

total <- length(unique(study_vec)) * length(RUNS); first_timed <- FALSE
for (s in unique(study_vec)) for (p in names(RUNS)) {
  unit <- paste0("holdout_", s, "_prev", p)
  if (is_done(unit)) next
  t0 <- Sys.time()
  tryCatch({
    res <- eval_variantes(pp, which(study_vec != s), which(study_vec == s), seed = 42L,
                          fold_id = 1L, prev = as.numeric(p), runs = RUNS[[p]])
    append_tsv(dplyr::mutate(res$metrics, holdout = s), F_MET); mark_done(unit)
    log_msg(unit, " concluido em ", format(Sys.time() - t0))
    if (!first_timed) { project_time(Sys.time() - t0, total, unit); first_timed <- TRUE }
  }, error = function(e) log_error(unit, e))
}

if (file.exists(F_MET)) {
  M <- ler_variantes(F_MET) %>%
    dplyr::mutate(grupo = ifelse(holdout %in% EXPLORADAS, "exploradas", "confirmacao"))
  base <- M[eh_atual(M), ] %>% dplyr::select(holdout, model, metric, ref = estimate)
  D <- M[!eh_atual(M) & M$tipo != "SIAMCAT", ] %>% dplyr::inner_join(base, by = c("holdout", "model", "metric")) %>%
    dplyr::mutate(dif = estimate - ref)
  readr::write_tsv(D, file.path(OUT_DIR, "diferenca_por_coorte.tsv"))
  dec <- resumo_dif(D, "grupo") %>% dplyr::mutate(passa = dif_mediana > 0 & n_positivas > n / 2)
  readr::write_tsv(dec, file.path(OUT_DIR, "decisao.tsv"))
  cat("\nDiferenca contra o RUMBLE atual (AUC), coortes de confirmacao\n")
  print(as.data.frame(dplyr::filter(dec, metric == "roc_auc", grupo == "confirmacao")), digits = 2)

  sc <- M %>% dplyr::filter(tipo == "SIAMCAT") %>%
    dplyr::select(holdout, prevalencia, model, metric, ref = estimate)
  C <- M %>% dplyr::filter(tipo != "SIAMCAT") %>%
    dplyr::inner_join(sc, by = c("holdout", "prevalencia", "model", "metric")) %>%
    dplyr::mutate(dif = estimate - ref) %>% resumo_dif("grupo")
  readr::write_tsv(C, file.path(OUT_DIR, "comparacao_siamcat.tsv"))
  cat("\nRUMBLE menos SIAMCAT (AUC), coortes de confirmacao\n")
  print(as.data.frame(dplyr::filter(C, metric == "roc_auc", grupo == "confirmacao")), digits = 2)

  checar(file.path("resultados_fase_C", "05_loco", "loco_metricas.tsv"),
         function(d) d %>% dplyr::filter(model != "media_simples") %>%
           dplyr::transmute(holdout, model, metric = "roc_auc", ref = auc),
         M[eh_atual(M), ], c("holdout", "model", "metric"), "05")
}
log_msg("Script 08 terminado.")
