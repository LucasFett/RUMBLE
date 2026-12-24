# ==============================================================================
# RUMBLE -- Fase C, Script 09: quanto o vazamento infla, nos dois pacotes
# ==============================================================================
# Quatro cenarios, em 10 repeticoes (as 5 primeiras usam as dobras dos scripts 02 e 03):
#   A  protegido         : filtro de taxons e normalizacao so' com o treino
#   B  global            : filtro e normalizacao com todas as amostras
#   C  protegido + rotulo: A, mais selecao dos 50 taxons com menor p de Wilcoxon
#                          calculada so' no treino
#   D  global + rotulo   : a mesma selecao, com todas as amostras
# B - A = inflacao do pre-processamento que nao usa o rotulo.
# D - C = inflacao da selecao supervisionada. O C separa o vazamento do ganho
#         legitimo de selecionar taxons, que o script 02 nao separava.
#
# RUMBLE (RF e ENET, configuracao dos estudos de caso) e SIAMCAT (RF e ENET),
# cada um com CLR e com log, rotulos reais e permutados.
#
# O que pode vazar em cada caso: CLR e log sao calculados amostra por amostra e
# nao vazam. No SIAMCAT com log.std, a media e o desvio usados na padronizacao
# vazam em B e D (norm_global). No RUMBLE a padronizacao e' feita pela receita,
# sempre com o treino, e nao ha' opcao de fazer diferente: em B e D so' muda a
# lista de taxons. O script 03 variava apenas a lista de taxons do SIAMCAT.
#
# Saidas em resultados_fase_C/09_vazamento/ (ou _smoke): metricas.tsv,
# predicoes.tsv, resumo.tsv, inflacao.tsv
# ==============================================================================
SMOKE   <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
REPEATS <- as.integer(Sys.getenv("RUMBLE_REPEATS", "10"))
MODES <- c(A = "within", B = "global", C = "within_supervised", D = "global_supervised")
source("00_helpers.R")
if (!"transform" %in% names(formals(RUMBLE))) {
  stop("O RUMBLE instalado e' antigo. Instale o clone atual e reinicie o R.")
}
init_out(file.path("resultados_fase_C", paste0("09_vazamento", if (SMOKE) "_smoke")), "09")
if (SMOKE) REPEATS <- 1L

abrir_cluster()
for (cn in names(OFFICIAL_COHORTS)) {
  units <- paste0(cn, "_rep", seq_len(REPEATS))
  if (all(vapply(units, is_done, logical(1)))) next
  pp <- preparar_coorte(cn)
  for (r in seq_len(REPEATS)) {
    if (is_done(units[r])) next
    set.seed(5000 + r)   # mesma permutacao dos scripts 02 e 03
    y_perm <- factor(sample(as.character(pp$y)), levels = levels(pp$y))
    tarefas <- list()
    for (lab in c("real", "permutado")) {
      y <- if (lab == "real") pp$y else y_perm
      folds <- dobras_externas(pp, y, r)
      for (k in seq_along(folds)) for (cen in names(MODES)) {
        f <- folds[[k]]
        taxa <- select_taxa(pp$counts, y, f$tr, mode = MODES[[cen]])
        ids <- data.frame(cohort = cn, repeat_id = r, fold = k, labels = lab,
                          cenario = cen, mode = MODES[[cen]])
        tarefas <- c(tarefas,
          lapply(c("clr", "log_std"), function(tf)
            tarefa_rumble(ids, y, f$tr, f$te, 100L + r, taxa,
                          variante("wide500", c("RF", "ENET"), transform = tf), tipos = "unico")),
          lapply(split(expand.grid(m = c("RF", "ENET"), n = c("log.std", "log.clr"), stringsAsFactors = FALSE), 1:4),
                 function(s) tarefa_siamcat(ids, y, f$tr, f$te, 100L + r, taxa, s$m, s$n,
                                            norm_global = cen %in% c("B", "D"))))
      }
    }
    rodar_unidade(units[r], tarefas)
  }
}
fechar_cluster()

if (file.exists(file.path(OUT_DIR, "metricas.tsv"))) {
  M <- ler_metricas() %>% dplyr::mutate(pacote = ifelse(tipo == "SIAMCAT", "SIAMCAT", "RUMBLE"))
  G <- c("pacote", "transform", "cohort", "labels", "model", "metric")
  P <- media_por_repeticao(M, c(G, "cenario"))
  readr::write_tsv(resumir(P, c(G, "cenario")), file.path(OUT_DIR, "resumo.tsv"))
  W <- tidyr::pivot_wider(P, names_from = cenario, values_from = est)
  INF <- dplyr::bind_rows(
    W %>% dplyr::mutate(comparacao = "B-A (sem rotulo)", dif = B - A),
    W %>% dplyr::mutate(comparacao = "D-C (com rotulo)", dif = D - C),
    W %>% dplyr::mutate(comparacao = "C-A (selecao correta)", dif = C - A)) %>%
    dplyr::filter(!is.na(dif)) %>% resumir_dif(c("comparacao", G))
  readr::write_tsv(INF, file.path(OUT_DIR, "inflacao.tsv"))
  mostrar("Inflacao da AUC", INF)

  checar("02_ablacao_vazamento", M[M$pacote == "RUMBLE" & M$transform == "clr", ], "02")
  checar("03_siamcat_mesmas_dobras",
         M[M$pacote == "SIAMCAT" & M$transform == "log.std" & M$cenario == "A", ], "03")
}
log_msg("Script 09 terminado.")
