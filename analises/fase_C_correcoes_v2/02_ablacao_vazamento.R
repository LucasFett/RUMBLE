# ==============================================================================
# RUMBLE -- Fase C, Script 02: ablacao de vazamento (RUMBLE)
# ==============================================================================
# Responde ao item do orientador: quantificar o efeito do vazamento de dados
# no pre-processamento, nas MESMAS dobras externas, com o mesmo pipeline.
#
# Variantes de selecao de taxons (CLR e' por amostra, entao o canal de
# vazamento no pre-processamento e' o conjunto de taxons):
#   within            = prevalencia so no treino (RUMBLE atual)        [A]
#   global            = prevalencia em todas as amostras               [B]
#   global_supervised = top-50 taxons por Wilcoxon em todas as amostras,
#                       usando o rotulo (vazamento supervisionado; controle
#                       positivo: com rotulos permutados deve inflar a AUC) [C]
# Cada variante e' rodada com rotulos REAIS e com rotulos PERMUTADOS
# (mesma permutacao para as tres variantes, em cada repeticao).
# Modelos: RF e ENET (rapidos; troque MODELS_ABL para incluir XGB/KNN).
#
# Saidas em resultados_fase_C/02_ablacao_vazamento/:
#   metricas_por_dobra.tsv, resumo_ablacao.tsv (media, DP, IC 95% entre repeticoes)
# COMO RODAR: SMOKE -> REPEATS=1 (tempo) -> REPEATS=5 (ou 10).
# ==============================================================================
SMOKE   <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
REPEATS <- as.integer(Sys.getenv("RUMBLE_REPEATS", "5"))
COHORTS <- c("Zeller", "Wirbel")
MODELS_ABL <- c("RF", "ENET")
MODES   <- c("within", "global", "global_supervised")

source("00_helpers.R")
init_out(file.path("resultados_fase_C", "02_ablacao_vazamento"), "02")
if (SMOKE) REPEATS <- 1L
F_MET <- file.path(OUT_DIR, "metricas_por_dobra.tsv")
total_units <- length(COHORTS) * REPEATS * 2 * length(MODES); first_timed <- FALSE

for (cn in COHORTS) {
  dat <- load_cmd_study(OFFICIAL_COHORTS[[cn]])
  if (SMOKE) { set.seed(1); keep <- sort(sample(nrow(dat$otu), min(70, nrow(dat$otu)))); dat$otu <- dat$otu[keep, ]; dat$meta <- dat$meta[keep, ] }
  pp <- prep_like_rumble(dat$otu, dat$meta)

  for (r in seq_len(REPEATS)) {
    set.seed(5000 + r)
    y_perm <- factor(sample(as.character(pp$y)), levels = levels(pp$y))
    for (lab in c("real", "permutado")) {
      y_use <- if (lab == "real") pp$y else y_perm
      for (md in MODES) {
        unit <- paste(cn, lab, md, paste0("rep", r), sep = "_")
        if (is_done(unit)) next
        t0 <- Sys.time()
        tryCatch({
          # dobras determinadas pelo rotulo usado (real ou permutado), identicas entre modos
          res <- nested_cv_once(pp$rel, pp$counts, y_use, repeat_id = r, mode = md,
                                models = MODELS_ABL, y_for_folds = y_use)
          m <- res$metrics
          m$cohort <- cn; m$labels <- lab; m$mode <- md; m$n_taxa_mean <- res$n_taxa_mean
          append_tsv(m, F_MET); mark_done(unit)
          log_msg(unit, " concluido em ", format(Sys.time() - t0))
          if (!first_timed) { project_time(Sys.time() - t0, total_units, unit); first_timed <- TRUE }
        }, error = function(e) log_error(unit, e))
      }
    }
  }
}

if (file.exists(F_MET)) {
  M <- readr::read_tsv(F_MET, show_col_types = FALSE)
  S <- summarise_repeats(M, group_cols = c("cohort", "labels", "mode", "model", "metric")) %>%
    dplyr::filter(metric %in% c("roc_auc", "mcc", "bal_accuracy"))
  readr::write_tsv(S, file.path(OUT_DIR, "resumo_ablacao.tsv"))
  print(S, n = 200)
}
log_msg("Script 02 terminado.")
