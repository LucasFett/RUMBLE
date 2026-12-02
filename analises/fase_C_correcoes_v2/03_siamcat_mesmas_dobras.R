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

siamcat_fold <- function(rel, y, taxa, tr, te, method, seed, n_inner = 5L) {
  # Segue a vinheta oficial "SIAMCAT holdout" (bioconductor.org). Correcoes da
  # primeira versao deste arquivo, que falhou no SMOKE de 29/11:
  #   - o construtor e' siamcat(), nao create.siamcat();
  #   - make.predictions() devolve o objeto do HOLDOUT, nao o de treino;
  #   - normalizacao congelada: o holdout e' normalizado com norm_params() do
  #     treino e feature.type = "original", e make.predictions() recebe
  #     normalize.holdout = FALSE.
  pos <- levels(y)[2]
  mk <- function(idx) {
    # 'rel' sao contagens (= prep$features). O SIAMCAT espera abundancia
    # relativa: proporcoes sobre TODOS os taxons da amostra, depois o recorte
    # para os taxons retidos na dobra.
    m <- as.matrix(rel[idx, , drop = FALSE])
    m <- m / pmax(rowSums(m), 1)
    feat <- t(m[, taxa, drop = FALSE])                           # taxons x amostras
    # Sem meta: o siamcat() retira a coluna de rotulo do meta, e um meta de uma
    # coluna so ficaria com zero colunas ("Sample Data must have non-zero
    # dimensions", erro do phyloseq no SMOKE de 29/11). O rotulo vai pronto.
    lab <- create.label(label = setNames(as.character(y[idx]), rownames(rel)[idx]),
                        case = pos, verbose = 0)
    siamcat(feat = feat, label = lab, verbose = 0)
  }
  sc_tr <- mk(tr)
  sc_te <- mk(te)

  # O SIAMCAT exige filter.features() antes de normalize.features() (erro do
  # 30/11: "Features have not yet been filtered"). A selecao de taxons ja foi
  # feita fora (mesma regra do RUMBLE na dobra), entao o filtro aqui so tira
  # taxons com abundancia zero em todo o treino.
  sc_tr <- filter.features(sc_tr, filter.method = "abundance", cutoff = 0, verbose = 0)
  sc_tr <- normalize.features(sc_tr, norm.method = "log.std",
                              norm.param = list(log.n0 = 1e-06, sd.min.q = 0.1),
                              verbose = 0)
  set.seed(seed)
  sc_tr <- create.data.split(sc_tr, num.folds = n_inner, num.resample = 1, verbose = 0)
  sc_tr <- train.model(sc_tr, method = method, verbose = 0)

  sc_te <- normalize.features(sc_te, norm.param = norm_params(sc_tr),
                              feature.type = "original", verbose = 0)
  sc_te <- make.predictions(siamcat = sc_tr, siamcat.holdout = sc_te,
                            normalize.holdout = FALSE, verbose = 0)

  pm <- as.matrix(pred_matrix(sc_te))
  prob <- rowMeans(pm)                 # media sobre resamples (aqui e' 1 so)
  ids  <- rownames(pm)
  truth <- as.character(y[match(ids, rownames(rel))]) == pos
  list(prob = prob, truth = truth, ids = ids)
}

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
