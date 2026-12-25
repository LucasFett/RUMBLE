# ==============================================================================
# RUMBLE -- Fase C, Script 12: pseudocontagem e desbalanceamento, com novo treino
# ==============================================================================
# (a) Pseudocontagem. O artigo so' comparou postos, sem treinar de novo, e isso
#     esta' entre as limitacoes. Aqui os quatro modelos sao treinados com CLR e
#     pseudocontagem 1e-9, 1e-6 (padrao), 1e-3 e 0,5, em 5 repeticoes.
# (b) Desbalanceamento. A tabela do artigo vem de UMA subamostra (12 CRC e 48
#     controles da Zeller). Aqui sao 10 subamostras, com as quatro opcoes de
#     balanceamento e as duas transformacoes. A primeira usa o sorteio do artigo
#     (semente 777). MCC e F1 indefinidos contam como 0, como no pacote.
#
# Saidas em resultados_fase_C/12_pseudo_desbalanceamento/ (ou _smoke):
# metricas.tsv, predicoes.tsv, resumo_pseudocontagem.tsv, dif_pseudocontagem.tsv,
# resumo_desbalanceamento.tsv
# ==============================================================================
SMOKE <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
source("00_helpers.R")
if (!"transform" %in% names(formals(RUMBLE))) {
  stop("O RUMBLE instalado e' antigo. Instale o clone atual e reinicie o R.")
}
init_out(file.path("resultados_fase_C", paste0("12_pseudo_desbalanceamento", if (SMOKE) "_smoke")), "12")
CFG$min_prevalence <- 0.05   # a mesma dos scripts 10 e 11 (decidida no LOCO)
PSEUDOS <- c(1e-9, 1e-6, 1e-3, 0.5)
REP_PSEUDO <- if (SMOKE) 1L else 5L
REP_DESB <- if (SMOKE) 1L else 10L
GRUPOS <- if (SMOKE) list(c("RF", "ENET")) else list(c("RF", "ENET"), c("XGB", "KNN"))

abrir_cluster(siamcat = FALSE)
for (cn in names(OFFICIAL_COHORTS)) {
  units <- c(paste0("pseudo_", cn, "_rep", seq_len(REP_PSEUDO)),
             if (cn == "Zeller") paste0("desb_", cn, "_rep", seq_len(REP_DESB)))
  if (all(vapply(units, is_done, logical(1)))) next
  pp <- preparar_coorte(cn)
  for (unit in units) {
    if (is_done(unit)) next
    r <- as.integer(sub(".*_rep", "", unit)); tarefas <- list()
    if (startsWith(unit, "pseudo_")) {
      folds <- dobras_externas(pp, pp$y, r)
      for (k in seq_along(folds)) {
        f <- folds[[k]]; taxa <- select_taxa(pp$counts, pp$y, f$tr)
        for (pc in PSEUDOS) for (g in GRUPOS) tarefas[[length(tarefas) + 1]] <- tarefa_rumble(
          data.frame(parte = "pseudocontagem", cohort = cn, repeat_id = r, fold = k, pseudocontagem = pc),
          pp$y, f$tr, f$te, 100L + r, taxa, variante("wide500", g, pseudocount = pc), tipos = "unico")
      }
    } else {
      set.seed(776 + r)
      i_crc <- sample(which(pp$y == "CRC"), 12)
      i_ctl <- which(pp$y != "CRC"); i_ctl <- sample(i_ctl, min(48, length(i_ctl)))
      ids_sub <- c(i_crc, i_ctl)
      fo <- .rb(".createOuterFolds")(
        data.frame(study_condition = pp$y[ids_sub], row.names = rownames(pp$rel)[ids_sub]),
        "study_condition", folds = CFG$outer_folds, seed = 42L)
      for (k in seq_along(fo$splits)) {
        tr <- ids_sub[as.integer(fo$splits[[k]]$in_id)]; te <- setdiff(ids_sub, tr)
        taxa <- select_taxa(pp$counts, pp$y, tr)
        for (b in c("none", "downsample", "upsample", "smote")) for (tf in c("clr", "log_std"))
          for (g in GRUPOS) tarefas[[length(tarefas) + 1]] <- tarefa_rumble(
            data.frame(parte = "desbalanceamento", cohort = cn, repeat_id = r, fold = k,
                       pseudocontagem = CFG$pseudocount),
            pp$y, tr, te, 42L, taxa, variante("wide500", g, transform = tf, balance = b), tipos = "unico")
      }
    }
    rodar_unidade(unit, tarefas)
  }
}
fechar_cluster()

if (file.exists(file.path(OUT_DIR, "metricas.tsv"))) {
  bruto <- readr::read_tsv(file.path(OUT_DIR, "metricas.tsv"), show_col_types = FALSE)
  M <- ler_metricas()
  cp <- c("cohort", "pseudocontagem", "model", "metric")
  P <- media_por_repeticao(M[M$parte == "pseudocontagem", ], cp)
  readr::write_tsv(resumir(P, cp), file.path(OUT_DIR, "resumo_pseudocontagem.tsv"))
  D <- P[P$pseudocontagem != 1e-6, ] %>%
    dplyr::inner_join(P[P$pseudocontagem == 1e-6, ] %>% dplyr::select(cohort, model, metric, repeat_id, ref = est),
                      by = c("cohort", "model", "metric", "repeat_id")) %>%
    dplyr::mutate(dif = est - ref) %>% resumir_dif(cp)
  readr::write_tsv(D, file.path(OUT_DIR, "dif_pseudocontagem.tsv"))
  mostrar("Pseudocontagem: diferenca contra 1e-6 (AUC)", D)

  ## Uma dobra em que o ajuste falhou nao tem metrica: aparece em dobras_ok
  cd <- c("transform", "balance", "model", "metric")
  B <- M[M$parte == "desbalanceamento", ]
  nd <- bruto[bruto$parte == "desbalanceamento", ] %>% dplyr::group_by(dplyr::across(dplyr::all_of(cd))) %>%
    dplyr::summarise(dobras_ok = dplyr::n(), dobras_indefinidas = sum(is.na(estimate)), .groups = "drop")
  R <- resumir(media_por_repeticao(B, cd), cd) %>% dplyr::right_join(nd, by = cd) %>%
    dplyr::filter(metric %in% c("roc_auc", "bal_accuracy", "mcc", "f_meas"))
  readr::write_tsv(R, file.path(OUT_DIR, "resumo_desbalanceamento.tsv"))
  mostrar("Desbalanceamento, 12 CRC e 48 controles (AUC)", R)
}
log_msg("Script 12 terminado.")
