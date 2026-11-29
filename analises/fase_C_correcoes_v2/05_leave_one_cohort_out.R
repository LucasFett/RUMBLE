# ==============================================================================
# RUMBLE -- Fase C, Script 05: leave-one-cohort-out (LOCO) com varias coortes
# ==============================================================================
# Generaliza o Modulo 6 (transferencia entre duas coortes) para varias coortes
# CRC do curatedMetagenomicData: para cada coorte, treina nas demais
# (agrupadas) e testa na coorte deixada de fora.
# Descoberta automatica: estudos com CRC e control com >= MIN_PER_CLASS por
# classe. O script IMPRIME e salva a lista (estudos_incluidos.tsv) -- confira
# antes de aceitar; ajuste STUDIES manualmente se algo estiver estranho.
# Limitacao a declarar no texto: a CV interna (tuning) nao e' bloqueada por
# estudo; e coortes de estudos diferentes podem compartilhar participantes
# (ex.: ThomasAM_2019_a/b e outros) -- a lista acima permite excluir.
# Saidas: resultados_fase_C/05_loco/{estudos_incluidos,loco_metricas}.tsv
# ==============================================================================
SMOKE   <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
MIN_PER_CLASS <- 20L
STUDIES <- NULL            # ex.: c("ZellerG_2014","WirbelJ_2018", ...) para fixar a lista
MODELS_LOCO <- c("RF", "XGB", "ENET", "KNN")

source("00_helpers.R")
init_out(file.path("resultados_fase_C", "05_loco"), "05")
if (SMOKE) MODELS_LOCO <- c("RF", "ENET")
suppressPackageStartupMessages({ library(curatedMetagenomicData); library(SummarizedExperiment) })

if (is.null(STUDIES)) {
  tab <- sampleMetadata %>% dplyr::filter(study_condition %in% c("CRC", "control")) %>%
    dplyr::count(study_name, study_condition) %>%
    tidyr::pivot_wider(names_from = study_condition, values_from = n, values_fill = 0)
  tab <- tab %>% dplyr::filter(CRC >= MIN_PER_CLASS, control >= MIN_PER_CLASS)
  STUDIES <- tab$study_name
  readr::write_tsv(tab, file.path(OUT_DIR, "estudos_incluidos.tsv"))
  print(tab)
}
if (SMOKE) STUDIES <- head(STUDIES, 3)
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

F_MET <- file.path(OUT_DIR, "loco_metricas.tsv")
for (s in unique(study_vec)) {
  unit <- paste0("holdout_", s)
  if (is_done(unit)) next
  t0 <- Sys.time()
  tryCatch({
    te <- which(study_vec == s); tr <- which(study_vec != s)
    res <- fit_eval_split(pp$rel, pp$counts, pp$y, tr, te, mode = "within",
                          models = MODELS_LOCO, seed = 42L)
    # AUC/MCC/bal_acc na coorte deixada de fora, por modelo + consenso ponderado por MCC de treino nao
    # disponivel aqui (consenso do Modulo 6 fica no script 03 do fase_B); media simples das probabilidades:
    P <- res$preds
    tab <- dplyr::bind_rows(lapply(split(P, P$model), function(d) {
      mm <- mcc_bal(d$prob_pos, d$truth_pos)
      data.frame(model = d$model[1], auc = auc_rank(d$prob_pos, d$truth_pos), mcc = mm[["mcc"]], bal_accuracy = mm[["bal_accuracy"]])
    }))
    avg <- P %>% dplyr::group_by(sample_id) %>% dplyr::summarise(p = mean(prob_pos), t = dplyr::first(truth_pos), .groups = "drop")
    mm <- mcc_bal(avg$p, avg$t)
    tab <- dplyr::bind_rows(tab, data.frame(model = "media_simples", auc = auc_rank(avg$p, avg$t), mcc = mm[["mcc"]], bal_accuracy = mm[["bal_accuracy"]]))
    tab$holdout <- s; tab$n_test <- length(te); tab$n_train <- length(tr)
    tab$prop_case_test <- mean(pp$y[te] == levels(pp$y)[2])
    append_tsv(tab, F_MET); mark_done(unit)
    log_msg(unit, " concluido em ", format(Sys.time() - t0))
  }, error = function(e) log_error(unit, e))
}
if (file.exists(F_MET)) { print(readr::read_tsv(F_MET, show_col_types = FALSE), n = 200) }
log_msg("Script 05 terminado.")
