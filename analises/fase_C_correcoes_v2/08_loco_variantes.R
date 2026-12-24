# ==============================================================================
# RUMBLE -- Fase C, Script 08: leave-one-cohort-out (substitui o script 05)
# ==============================================================================
# Treina em todas as coortes de CRC menos uma e testa na que ficou de fora.
#
# CORRECAO: o script 05 incluia a ThomasAM_2019_c, cujas 80 amostras tambem
# estao na YachidaS_2019. Com ela de fora, as copias ficavam no treino (o KNN
# chegou a AUC 1,0). Aqui ela e' excluida, e antes de treinar o script procura
# perfis repetidos entre todas as amostras e salva a lista.
#
# E' aqui que se decide o padrao do pacote, porque as variantes foram exploradas
# nas coortes Zeller e Wirbel. Regra fixada ANTES de rodar:
#   - conta a AUC nas coortes de teste que NAO sao Zeller nem Wirbel;
#   - uma mudanca so' vira padrao se a diferenca mediana contra o RUMBLE atual
#     for positiva e se ela melhorar a maioria dessas coortes, em RF e em ENET.
# Zeller e Wirbel continuam no treino das demais, e o resultado nelas e'
# mostrado a parte.
#
# Limitacao: a validacao interna (ajuste) nao separa as amostras por estudo.
#
# Saidas em resultados_fase_C/08_loco/ (ou _smoke): estudos.tsv,
# amostras_repetidas.tsv, metricas.tsv, predicoes.tsv, hiperparametros.tsv,
# dif_por_coorte.tsv, decisao.tsv, dif_siamcat.tsv
# ==============================================================================
SMOKE <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
MIN_PER_CLASS <- 20L
EXCLUIR <- "ThomasAM_2019_c"
CORR_REPETIDA <- 0.95      # correlacao entre perfis (log) acima da qual e' a mesma amostra
source("00_helpers.R")
if (!"transform" %in% names(formals(RUMBLE))) {
  stop("O RUMBLE instalado e' antigo. Instale o clone atual e reinicie o R.")
}
init_out(file.path("resultados_fase_C", paste0("08_loco", if (SMOKE) "_smoke")), "08")
EXPLORADAS <- unname(OFFICIAL_COHORTS)

listar_estudos <- get0("listar_estudos", ifnotfound = function() {
  suppressPackageStartupMessages(library(curatedMetagenomicData))
  sampleMetadata %>% dplyr::filter(study_condition %in% c("CRC", "control")) %>%
    dplyr::count(study_name, study_condition) %>%
    tidyr::pivot_wider(names_from = study_condition, values_from = n, values_fill = 0) %>%
    dplyr::filter(CRC >= MIN_PER_CLASS, control >= MIN_PER_CLASS)
})
tab <- listar_estudos()
readr::write_tsv(tab, file.path(OUT_DIR, "estudos.tsv"))
STUDIES <- tab$study_name
# No SMOKE ficam as duas coortes com amostras repetidas, para testar a busca
if (SMOKE) STUDIES <- intersect(STUDIES, c("GuptaA_2019", "HanniganGD_2017", "ZellerG_2014", "YachidaS_2019", EXCLUIR))
log_msg("Estudos: ", paste(STUDIES, collapse = ", "))

## carrega e empilha (uniao de taxons, zero onde ausente)
lst <- lapply(stats::setNames(STUDIES, STUDIES), load_cmd_study)
taxa_all <- Reduce(union, lapply(lst, function(d) colnames(d$otu)))
otu <- do.call(rbind, unname(lapply(lst, function(d) {
  m <- matrix(0, nrow(d$otu), length(taxa_all), dimnames = list(rownames(d$otu), taxa_all))
  m[, colnames(d$otu)] <- as.matrix(d$otu); m })))
meta <- do.call(rbind, unname(lapply(names(lst), function(s) data.frame(
  study_condition = as.character(lst[[s]]$meta$study_condition), study = s,
  row.names = rownames(lst[[s]]$meta)))))

## amostras repetidas
prof <- log10(otu / pmax(rowSums(otu), 1) + 1e-6)
cc <- stats::cor(t(prof)); cc[upper.tri(cc, diag = TRUE)] <- NA
ij <- which(cc > CORR_REPETIDA, arr.ind = TRUE)
rep_tab <- data.frame(amostra_1 = rownames(otu)[ij[, 1]], estudo_1 = meta$study[ij[, 1]],
                      amostra_2 = rownames(otu)[ij[, 2]], estudo_2 = meta$study[ij[, 2]],
                      correlacao = cc[ij])
readr::write_tsv(rep_tab, file.path(OUT_DIR, "amostras_repetidas.tsv"))
if (nrow(rep_tab)) {
  n_par <- table(apply(rep_tab[, c("estudo_1", "estudo_2")], 1, function(x) paste(sort(x), collapse = " x ")))
  for (nm in names(n_par)) log_msg("Perfis repetidos, ", nm, ": ", n_par[[nm]])
}
rm(prof, cc)
fora <- meta$study %in% EXCLUIR
# Repeticao entre outras coortes tambem vaza: sai a amostra do estudo menor
resto <- rep_tab[!rep_tab$estudo_1 %in% EXCLUIR & !rep_tab$estudo_2 %in% EXCLUIR &
                   rep_tab$estudo_1 != rep_tab$estudo_2, ]
if (nrow(resto)) {
  tam <- table(meta$study)
  sai <- ifelse(tam[resto$estudo_1] <= tam[resto$estudo_2], resto$amostra_1, resto$amostra_2)
  fora <- fora | rownames(meta) %in% sai
}
log_msg("Amostras excluidas: ", sum(fora), " de ", length(fora))
otu <- as.data.frame(otu[!fora, , drop = FALSE]); meta <- meta[!fora, , drop = FALSE]
if (SMOKE) {
  set.seed(1); keep <- unlist(lapply(split(seq_len(nrow(meta)), paste(meta$study, meta$study_condition)),
                                     function(i) i[seq_len(min(15, length(i)))]))
  otu <- otu[sort(keep), ]; meta <- meta[sort(keep), ]
}
meta$study_condition <- factor(meta$study_condition)
stopifnot(!anyDuplicated(rownames(otu)))
PP <- prep_like_rumble(otu, meta)
study_vec <- meta[rownames(PP$rel), "study"]

## 2 transformacoes x 2 balanceamentos x 2 prevalencias. Um modelo por tarefa,
## para distribuir melhor (o XGB e' muito mais lento que os outros).
RUNS <- unlist(lapply(c("clr", "log_std"), function(tf) unlist(lapply(c("downsample", "none"), function(b)
  c(lapply(CFG$models, function(m) variante("wide500", m, transform = tf, balance = b)),
    list(variante("narrow500", "RF", rf_tuning = "narrow", transform = tf, balance = b)))),
  recursive = FALSE)), recursive = FALSE)
ordem <- order(vapply(RUNS, function(x) match(x$models, c("XGB", "RF", "ENET", "KNN")), 1L))
RUNS <- RUNS[ordem]

abrir_cluster(); enviar_dados(PP)
for (s in unique(study_vec)) {
  unit <- paste0("holdout_", s); if (is_done(unit)) next
  tr <- which(study_vec != s); te <- which(study_vec == s); tarefas <- list()
  for (prev in c(0.10, 0.05)) {
    taxa <- select_taxa(PP$counts, PP$y, tr, mode = "within", min_prevalence = prev)
    ids <- data.frame(holdout = s, n_treino = length(tr), n_teste = length(te), prevalencia = prev)
    tarefas <- c(tarefas,
      lapply(RUNS, function(run) tarefa_rumble(ids, PP$y, tr, te, 42L, taxa, run)),
      lapply(split(expand.grid(m = c("RF", "ENET"), n = c("log.std", "log.clr"), stringsAsFactors = FALSE), 1:4),
             function(x) tarefa_siamcat(ids, PP$y, tr, te, 42L, taxa, x$m, x$n)))
  }
  rodar_unidade(unit, tarefas)
}
fechar_cluster()

if (file.exists(file.path(OUT_DIR, "metricas.tsv"))) {
  M <- ler_metricas() %>%
    dplyr::mutate(grupo = ifelse(holdout %in% EXPLORADAS, "exploradas", "confirmacao"))
  base <- M[eh_atual(M), ] %>% dplyr::select(holdout, model, metric, ref = estimate)
  D <- M[!eh_atual(M) & M$tipo != "SIAMCAT", ] %>%
    dplyr::inner_join(base, by = c("holdout", "model", "metric")) %>% dplyr::mutate(dif = estimate - ref)
  readr::write_tsv(D, file.path(OUT_DIR, "dif_por_coorte.tsv"))
  dec <- resumir_dif(D, c("grupo", VAR_COLS)) %>%
    dplyr::mutate(passa = dif_mediana > 0 & n_positivas > n / 2)
  readr::write_tsv(dec, file.path(OUT_DIR, "decisao.tsv"))
  mostrar("Diferenca contra o RUMBLE atual, coortes de confirmacao (AUC)",
          dplyr::filter(dec, grupo == "confirmacao", model %in% c("RF", "ENET")))

  sc <- M %>% dplyr::filter(tipo == "SIAMCAT") %>%
    dplyr::select(holdout, prevalencia, model, metric, siamcat = transform, ref = estimate)
  C <- M %>% dplyr::filter(tipo != "SIAMCAT") %>%
    dplyr::inner_join(sc, by = c("holdout", "prevalencia", "model", "metric"),
                      relationship = "many-to-many") %>%
    dplyr::mutate(dif = estimate - ref) %>% resumir_dif(c("grupo", "siamcat", VAR_COLS))
  readr::write_tsv(C, file.path(OUT_DIR, "dif_siamcat.tsv"))
}
log_msg("Script 08 terminado.")
