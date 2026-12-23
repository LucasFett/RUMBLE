# ==============================================================================
# RUMBLE -- Fase C, Script 03: SIAMCAT nas MESMAS dobras externas do RUMBLE
# ==============================================================================
# Compara RUMBLE vs SIAMCAT sob o mesmo particionamento externo e as mesmas
# variantes de selecao de taxons do script 02 (within / global /
# global_supervised), com rotulos reais e permutados. Os resultados RUMBLE
# usados na comparacao sao os do script 02 (mesmas dobras: mesma semente
# base 100 + repeticao, mesmo rotulo permutado seed 5000 + repeticao).
#
# SIAMCAT por dobra: cria o objeto so com o treino (taxons conforme o modo),
# normaliza (log.std), CV interna 5-fold (create.data.split), treina
# (lasso e randomForest) e prediz o holdout com make.predictions(
# siamcat.holdout=...), que normaliza o holdout com os parametros do treino.
#
# ATENCAO: a API do SIAMCAT pode variar entre versoes; este script foi escrito
# pela documentacao (vinheta 'holdout testing') e esta SEM TESTE. Rode o SMOKE.
# ==============================================================================
SMOKE   <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
REPEATS <- as.integer(Sys.getenv("RUMBLE_REPEATS", "5"))
COHORTS <- c("Zeller", "Wirbel")
# ENET e RF sao os que tambem existem no RUMBLE (comparacao justa); lasso fica
# como referencia, ja que e' o metodo padrao das vinhetas do SIAMCAT.
SC_METHODS <- c(ENET = "enet", RF = "randomForest", lasso = "lasso")
MODES   <- c("within", "global", "global_supervised")

source("00_helpers.R")
if (!requireNamespace("SIAMCAT", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("SIAMCAT")
}
suppressPackageStartupMessages(library(SIAMCAT))
init_out(file.path("resultados_fase_C", "03_siamcat_mesmas_dobras"), "03")
if (SMOKE) REPEATS <- 1L
F_MET <- file.path(OUT_DIR, "metricas_por_dobra.tsv")

# siamcat_fold() fica em 00_helpers.R (tambem usada pelo script 07)

units_total <- length(COHORTS) * REPEATS * 2 * length(MODES) * length(SC_METHODS); first_timed <- FALSE
for (cn in COHORTS) {
  dat <- load_cmd_study(OFFICIAL_COHORTS[[cn]])
  if (SMOKE) { set.seed(1); keep <- sort(sample(nrow(dat$otu), min(70, nrow(dat$otu)))); dat$otu <- dat$otu[keep, ]; dat$meta <- dat$meta[keep, ] }
  pp <- prep_like_rumble(dat$otu, dat$meta)
  for (r in seq_len(REPEATS)) {
    set.seed(5000 + r)
    y_perm <- factor(sample(as.character(pp$y)), levels = levels(pp$y))
    for (lab in c("real", "permutado")) {
      y_use <- if (lab == "real") pp$y else y_perm
      folds <- .rb(".createOuterFolds")(data.frame(study_condition = y_use, row.names = rownames(pp$rel)),
                                        "study_condition", folds = CFG$outer_folds, seed = 100L + r)
      for (md in MODES) for (mn in names(SC_METHODS)) {
        unit <- paste(cn, lab, md, mn, paste0("rep", r), sep = "_")
        if (is_done(unit)) next
        t0 <- Sys.time()
        tryCatch({
          rows <- list()
          for (k in seq_along(folds$splits)) {
            tr <- as.integer(folds$splits[[k]]$in_id); te <- setdiff(seq_len(nrow(pp$rel)), tr)
            taxa <- select_taxa(pp$counts, y_use, tr, mode = md)
            out <- siamcat_fold(pp$rel, y_use, taxa, tr, te, SC_METHODS[[mn]], seed = 100L + r)
            mm <- mcc_bal(out$prob, out$truth)
            rows[[k]] <- data.frame(cohort = cn, labels = lab, mode = md, model = paste0("SIAMCAT_", mn),
                                    repeat_id = r, fold = k, metric = c("roc_auc", "mcc", "bal_accuracy"),
                                    estimate = c(auc_rank(out$prob, out$truth), mm[["mcc"]], mm[["bal_accuracy"]]))
          }
          append_tsv(dplyr::bind_rows(rows), F_MET); mark_done(unit)
          log_msg(unit, " concluido em ", format(Sys.time() - t0))
          if (!first_timed) { project_time(Sys.time() - t0, units_total, unit); first_timed <- TRUE }
        }, error = function(e) log_error(unit, e))
      }
    }
  }
}

if (file.exists(F_MET)) {
  M <- readr::read_tsv(F_MET, show_col_types = FALSE)
  S <- summarise_repeats(M, group_cols = c("cohort", "labels", "mode", "model", "metric"))
  readr::write_tsv(S, file.path(OUT_DIR, "resumo_siamcat.tsv"))
  # Tabela lado a lado com o RUMBLE (script 02), se existir
  f02 <- file.path("resultados_fase_C", "02_ablacao_vazamento", "resumo_ablacao.tsv")
  if (file.exists(f02)) {
    R <- readr::read_tsv(f02, show_col_types = FALSE)
    both <- dplyr::bind_rows(dplyr::mutate(R, model = paste0("RUMBLE_", model)), S)
    readr::write_tsv(both, file.path(OUT_DIR, "comparacao_RUMBLE_SIAMCAT.tsv"))
  }
  print(S %>% dplyr::filter(metric == "roc_auc"), n = 200)
}
log_msg("Script 03 terminado.")
