# ==============================================================================
# RUMBLE -- Fase C, Script 13: a busca do XGBoost em coortes pequenas
# ==============================================================================
# Na busca atual, o min_n do XGBoost vai ate' 40. Para o xgboost ele e' uma soma de
# Hessianas (cerca de 1/4 do numero de amostras do no'), e com 56 a 64 amostras
# todo min_n acima de 7 ou 8 impede a primeira divisao: 24 ou 25 das 30
# configuracoes predizem uma constante. Com xgb_tuning = "adaptive" o limite
# acompanha o tamanho da coorte.
#
# (a) XGB dentro de cada coorte de CRC com ate' 200 amostras, 10 repeticoes, CLR,
#     prevalencia de 5%, busca atual contra adaptativa nas mesmas dobras.
#     Zeller e Wirbel ja' foram exploradas; as outras confirmam. O LOCO nao serve
#     aqui: com mais de 1000 amostras as duas buscas sao praticamente iguais.
# (b) XGB nas 10 subamostras desbalanceadas do script 12.
# (c) Consenso na simulacao do script 04 (CLR, sinal forte e fraco, 20 replicas),
#     com os mesmos dados.
# (d) Sem relacao com o XGB: cenarios A e B do script 09 com prevalencia de 5%,
#     para o SIAMCAT com preprocessamento global na prevalencia do artigo.
#
# REGRA, FIXADA ANTES DE RODAR (26/12): a busca adaptativa so' vira padrao se
#   1. em (a), nas coortes de confirmacao, a diferenca mediana de AUC do XGB for
#      positiva e ele melhorar na maioria delas; e
#   2. em (c), a precisao media do consenso nao cair em nenhum dos dois cenarios.
# Dobra em que o XGB nao conseguiu ajustar conta como AUC 0,5 e MCC 0.
#
# Saidas em resultados_fase_C/13_busca_xgboost/ (ou _smoke): metricas.tsv,
# predicoes.tsv, xgb_por_coorte.tsv, desbalanceamento.tsv, simulacao.tsv,
# simulacao_comparada.tsv, inflacao_5pct.tsv, decisao.txt
# ==============================================================================
SMOKE <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
source("00_helpers.R")
if (!"xgb_tuning" %in% names(formals(RUMBLE))) {
  stop("O RUMBLE instalado e' antigo. Instale o clone atual antes de rodar.")
}
init_out(file.path("resultados_fase_C", paste0("13_busca_xgboost", if (SMOKE) "_smoke")), "13")
CFG$min_prevalence <- 0.05
REPEATS <- if (SMOKE) 1L else 10L
EXPLORADAS <- c("ZellerG_2014", "WirbelJ_2018")
BUSCAS <- c("wide", "adaptive")

ids_ <- function(parte, coorte, r, k, cenario = "A") {
  data.frame(parte = parte, cohort = coorte, repeat_id = r, fold = k, cenario = cenario)
}
xgb_ <- function(ids, y, tr, te, seed, taxa, balance = "downsample") {
  lapply(BUSCAS, function(b) tarefa_rumble(ids, y, tr, te, seed, taxa,
    variante("wide500", "XGB", balance = balance, xgb_tuning = b), tipos = "unico"))
}
carregar <- function(s) {
  OFFICIAL_COHORTS <<- c(OFFICIAL_COHORTS, stats::setNames(s, s))
  preparar_coorte(s)
}

## ---- (a), (b) e (d) ----------------------------------------------------------
if (!exists("listar_estudos")) listar_estudos <- function() {
  suppressPackageStartupMessages(library(curatedMetagenomicData))
  curatedMetagenomicData::sampleMetadata %>%
    dplyr::filter(study_condition %in% c("CRC", "control")) %>%
    dplyr::count(study_name, study_condition) %>%
    tidyr::pivot_wider(names_from = study_condition, values_from = n, values_fill = 0) %>%
    dplyr::filter(CRC >= 25, control >= 25)
}
tab <- listar_estudos()
# ThomasAM_2019_c repete amostras da YachidaS_2019, que tem mais de 200
ESTUDOS <- setdiff(tab$study_name[tab$CRC + tab$control <= 200], "ThomasAM_2019_c")
if (SMOKE) ESTUDOS <- unique(c(utils::head(setdiff(ESTUDOS, EXPLORADAS), 1), "ZellerG_2014"))
log_msg("Coortes: ", paste(ESTUDOS, collapse = ", "))

abrir_cluster()
for (s in ESTUDOS) {
  un <- c(paste0("coorte_", s), if (s %in% EXPLORADAS) paste0("global_", s),
          if (s == "ZellerG_2014") "desbalanceamento")
  if (all(vapply(un, is_done, logical(1)))) next
  pp <- carregar(s)

  tarefas <- list()
  for (r in seq_len(REPEATS)) { folds <- dobras_externas(pp, pp$y, r); for (k in seq_along(folds)) {
    f <- folds[[k]]; taxa <- select_taxa(pp$counts, pp$y, f$tr, min_prevalence = 0.05)
    tarefas <- c(tarefas, xgb_(ids_("coorte", s, r, k), pp$y, f$tr, f$te, 100L + r, taxa)) } }
  rodar_unidade(un[1], tarefas)

  if (s %in% EXPLORADAS) {
    tarefas <- list()
    for (r in seq_len(REPEATS)) { folds <- dobras_externas(pp, pp$y, r); for (k in seq_along(folds)) {
      f <- folds[[k]]
      for (cen in c("A", "B")) {
        taxa <- select_taxa(pp$counts, pp$y, f$tr, mode = c(A = "within", B = "global")[[cen]], min_prevalence = 0.05)
        id <- ids_("global", s, r, k, cen)
        tarefas <- c(tarefas,
          lapply(c("clr", "log_std"), function(tf) tarefa_rumble(id, pp$y, f$tr, f$te, 100L + r, taxa,
            variante("wide500", c("RF", "ENET"), transform = tf), tipos = "unico")),
          lapply(split(expand.grid(m = c("RF", "ENET"), n = c("log.std", "log.clr"), stringsAsFactors = FALSE), 1:4),
                 function(x) tarefa_siamcat(id, pp$y, f$tr, f$te, 100L + r, taxa, x$m, x$n, norm_global = cen == "B")))
      } } }
    if (SMOKE) tarefas <- tarefas[1:12]
    rodar_unidade(paste0("global_", s), tarefas)
  }

  if (s == "ZellerG_2014") {
    tarefas <- list()
    for (r in seq_len(REPEATS)) {
      set.seed(776 + r)                                   # as subamostras do script 12
      i_crc <- sample(which(pp$y == "CRC"), 12)
      i_ctl <- which(pp$y != "CRC"); i_ctl <- sample(i_ctl, min(48, length(i_ctl)))
      sub <- c(i_crc, i_ctl)
      fo <- .rb(".createOuterFolds")(data.frame(study_condition = pp$y[sub], row.names = rownames(pp$rel)[sub]),
                                     "study_condition", folds = CFG$outer_folds, seed = 42L)
      for (k in seq_along(fo$splits)) {
        tr <- sub[as.integer(fo$splits[[k]]$in_id)]; te <- setdiff(sub, tr)
        taxa <- select_taxa(pp$counts, pp$y, tr, min_prevalence = 0.05)
        for (b in c("none", "downsample", "upsample", "smote")) tarefas <- c(tarefas,
          xgb_(ids_("desbalanceamento", s, r, k), pp$y, tr, te, 42L, taxa, balance = b))
      }
    }
    rodar_unidade("desbalanceamento", tarefas)
  }
}

## ---- (c) ---------------------------------------------------------------------
## Mesmas funcoes e sementes do script 04
for (e in parse("04_simulacao_sinal_conhecido.R")) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]])[1] %in% c("SCENARIOS", "N_SAMPLES", "N_TAXA", "NSIG", "TOP_N", "MODELS_SIM",
                                     "simulate_counts", "uma_simulacao")) eval(e, .GlobalEnv)
}
if (SMOKE) { N_SAMPLES <- 60L; N_TAXA <- 80L }
tarefas <- list()
for (r in seq_len(if (SMOKE) 1L else 20L)) for (s in 1:2) {
  t <- list(scenario = SCENARIOS$scenario[s], fold = SCENARIOS$fold[s], rep = r, transform = "clr",
            xgb_tuning = "adaptive", seed = 9000 + r * 10 + s)
  t$unit <- paste("sim", t$scenario, paste0("rep", r), sep = "_")
  if (!is_done(t$unit)) tarefas[[length(tarefas) + 1]] <- t
}
if (length(tarefas)) {
  log_msg("Iniciando ", length(tarefas), " simulacoes em ", N_CORES, " nucleos")
  parallel::clusterExport(CLUSTER, c("simulate_counts", "uma_simulacao", "N_SAMPLES", "N_TAXA", "NSIG",
                                     "TOP_N", "MODELS_SIM"), envir = .GlobalEnv)
  for (lote in split(tarefas, ceiling(seq_along(tarefas) / N_CORES))) {
    for (r in em_paralelo(lote, function(t) uma_simulacao(t))) {
      if (!is.null(r$erro)) { log_error(r$unit, simpleError(r$erro)); next }
      append_tsv(r$out, file.path(OUT_DIR, "simulacao.tsv")); mark_done(r$unit)
      log_msg(r$unit, " concluido em ", r$tempo)
    }
  }
}
fechar_cluster()

## ---- resumos e decisao -------------------------------------------------------
M <- ler_metricas()
# Uma dobra sem ajuste nao aparece em metricas.tsv: entra aqui com 0,5 ou 0
xgb <- M %>% dplyr::filter(model == "XGB", parte != "global", metric %in% c("roc_auc", "mcc")) %>%
  dplyr::mutate(busca = ifelse(config == "adaptativo", "adaptive", "wide")) %>%
  dplyr::select(parte, cohort, balance, repeat_id, fold, metric, busca, estimate)
grade <- dplyr::bind_rows(
  tidyr::expand_grid(parte = "coorte", cohort = ESTUDOS, balance = "downsample", repeat_id = seq_len(REPEATS)),
  tidyr::expand_grid(parte = "desbalanceamento", cohort = "ZellerG_2014",
                     balance = c("none", "downsample", "upsample", "smote"), repeat_id = seq_len(REPEATS))) %>%
  tidyr::expand_grid(fold = seq_len(CFG$outer_folds), metric = c("roc_auc", "mcc"), busca = BUSCAS)
xgb <- dplyr::left_join(grade, xgb, by = names(grade)) %>%
  dplyr::mutate(sem_ajuste = is.na(estimate),
                estimate = dplyr::coalesce(estimate, ifelse(metric == "roc_auc", 0.5, 0)))
R <- xgb %>% dplyr::group_by(parte, cohort, balance, metric, busca) %>%
  dplyr::summarise(media = mean(estimate), dobras_sem_ajuste = sum(sem_ajuste), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = busca, values_from = c(media, dobras_sem_ajuste)) %>%
  dplyr::mutate(dif = media_adaptive - media_wide,
                grupo = ifelse(cohort %in% EXPLORADAS, "explorada", "confirmacao"))
readr::write_tsv(R[R$parte == "coorte", ], file.path(OUT_DIR, "xgb_por_coorte.tsv"))
readr::write_tsv(R[R$parte == "desbalanceamento", ], file.path(OUT_DIR, "desbalanceamento.tsv"))
print(as.data.frame(R[R$metric == "roc_auc", ]), digits = 3)

if (any(M$parte == "global")) {
  G <- M[M$parte == "global", ] %>% dplyr::mutate(pacote = ifelse(tipo == "SIAMCAT", "SIAMCAT", "RUMBLE")) %>%
    media_por_repeticao(c("pacote", "transform", "cohort", "model", "metric", "cenario")) %>%
    tidyr::pivot_wider(names_from = cenario, values_from = est)
  if (all(c("A", "B") %in% names(G))) {
    G <- G %>% dplyr::group_by(pacote, transform, cohort, model, metric) %>%
      dplyr::summarise(na_dobra = mean(A), global = mean(B), dif = mean(B - A), n = dplyr::n(), .groups = "drop")
    readr::write_tsv(G, file.path(OUT_DIR, "inflacao_5pct.tsv"))
  }
}

conf <- R[R$parte == "coorte" & R$metric == "roc_auc" & R$grupo == "confirmacao", ]
regra1 <- stats::median(conf$dif) > 0 && sum(conf$dif > 0) > nrow(conf) / 2
regra2 <- NA
f04 <- "resultados_fase_C/04_simulacao/resumo_simulacao.tsv"
if (!SMOKE && file.exists(f04)) {
  chaves <- c("scenario", "rep", "transform", "metodo")
  S <- dplyr::inner_join(
    readr::read_tsv(file.path(OUT_DIR, "simulacao.tsv"), show_col_types = FALSE),
    readr::read_tsv(f04, show_col_types = FALSE), by = chaves, suffix = c("_adaptive", "_wide")) %>%
    dplyr::group_by(scenario, metodo) %>%
    dplyr::summarise(n = dplyr::n(), wide = mean(precisao_at_nsig_wide), adaptive = mean(precisao_at_nsig_adaptive),
                     dif = adaptive - wide, .groups = "drop")
  readr::write_tsv(S, file.path(OUT_DIR, "simulacao_comparada.tsv")); print(as.data.frame(S), digits = 3)
  # Wilcoxon nao depende do XGB: se mudar, os dados simulados nao sao os mesmos
  if (any(abs(S$dif[S$metodo == "wilcoxon"]) > 1e-12)) log_msg("AVISO: dados simulados diferentes dos do script 04")
  regra2 <- all(S$dif[S$metodo == "consenso"] >= 0)
}
dec <- c(paste0("Confirmacao: ", sum(conf$dif > 0), " de ", nrow(conf), " coortes melhoram; mediana ",
                signif(stats::median(conf$dif), 3)),
         paste0("Regra 1 (AUC do XGB): ", regra1), paste0("Regra 2 (precisao do consenso): ", regra2),
         paste0("Busca adaptativa vira padrao: ", isTRUE(regra1) && isTRUE(regra2)))
writeLines(dec, file.path(OUT_DIR, "decisao.txt")); for (l in dec) log_msg(l)
log_msg("Script 13 terminado.")
