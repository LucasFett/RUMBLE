# ==============================================================================
# RUMBLE -- Fase C, Script 15: frequencia de selecao e Jaccard sem importancia zero
# ==============================================================================
# Quando um modelo usava menos de 20 taxons em um fold, a lista dos 20 primeiros
# era completada com taxons de importancia zero, em ordem alfabetica. Este script
# refaz, a partir do SHAP ja' salvo pelo script 10, as tabelas que dependiam disso.
# Nao roda nenhum modelo, nao precisa do pacote atualizado e nao altera os
# arquivos do script 10. Leva poucos minutos.
#
# Calcula tudo duas vezes: "antigo" (regra anterior, deve reproduzir os arquivos
# do script 10) e "novo" (so' conta importancia maior que zero).
# Saidas em resultados_fase_C/15_frequencia_sem_zeros/
# ==============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(readr)})
# Outros pacotes abertos na sessao (matrixStats, plyr, MASS) tem funcoes com o
# mesmo nome; estas linhas garantem as do tidyverse
for (f in c("across", "arrange", "bind_rows", "count", "desc", "filter", "full_join", "group_by", "mutate",
            "n", "rename_with", "select", "slice_head", "summarise", "ungroup")) assign(f, getExportedValue("dplyr", f))
pivot_wider <- tidyr::pivot_wider; replace_na <- tidyr::replace_na
read_tsv <- readr::read_tsv; write_tsv <- readr::write_tsv
weighted.mean <- stats::weighted.mean; setNames <- stats::setNames; cor <- stats::cor

ENTRADA <- Sys.getenv("RUMBLE_ENTRADA", file.path("resultados_fase_C", "10_estudos_de_caso_log"))
SAIDA <- Sys.getenv("RUMBLE_SAIDA", file.path("resultados_fase_C", "15_frequencia_sem_zeros"))
TOP_N <- as.integer(Sys.getenv("RUMBLE_TOP_N", "20"))
dir.create(SAIDA, recursive = TRUE, showWarnings = FALSE)

jaccard_medio <- function(listas) {
  pares <- combn(length(listas), 2)
  mean(apply(pares, 2, function(p) {
    u <- length(union(listas[[p[1]]], listas[[p[2]]]))
    if (u == 0) NA_real_ else length(intersect(listas[[p[1]]], listas[[p[2]]])) / u
  }), na.rm = TRUE)
}
# imp: model, fold, variable, imp. Empates em ordem alfabetica, como no pacote
listas_top <- function(imp, sem_zeros) {
  imp %>% filter(!sem_zeros | imp > 0) %>% arrange(model, fold, desc(imp), variable) %>%
    group_by(model, fold) %>% slice_head(n = TOP_N) %>% ungroup()
}
spearman_medio <- function(d) {
  m <- d %>% select(fold, variable, imp) %>% pivot_wider(names_from = fold, values_from = imp) %>% select(-variable)
  mean(apply(combn(ncol(m), 2), 2, function(p) {
    ok <- complete.cases(m[, p]); cor(m[[p[1]]][ok], m[[p[2]]][ok], method = "spearman")
  }))
}

um_estudo <- function(pasta) {
  coorte <- basename(pasta)
  ler <- function(sufixo) {
    f <- list.files(pasta, paste0(sufixo, "\\.tsv$"), full.names = TRUE)
    if (length(f) != 1) stop(coorte, ": esperava 1 arquivo *", sufixo, ".tsv, achei ", length(f))
    read_tsv(f, show_col_types = FALSE, progress = FALSE)
  }
  shap <- ler("_shap_raw_TEST")
  metr <- ler("_model_metrics")
  imp <- shap %>% group_by(model, fold, variable) %>%
    summarise(imp = mean(abs(contribution), na.rm = TRUE), .groups = "drop")

  # Consenso dentro de cada fold, como em evaluateConsensusStability()
  media <- shap %>% group_by(model, fold, observation_id, variable) %>%
    summarise(contribution = abs(mean(contribution, na.rm = TRUE)), .groups = "drop")
  peso <- setNames(pmax(metr$mcc, 0.01), metr$model)
  consenso <- media %>% group_by(model, fold) %>%
    mutate(esc = (contribution - min(contribution)) / (max(contribution) - min(contribution) + 1e-9)) %>%
    ungroup() %>% mutate(peso = unname(peso[model])) %>%
    group_by(fold, variable) %>% summarise(imp = weighted.mean(esc, peso), .groups = "drop") %>%
    mutate(model = "Consenso")

  tudo <- bind_rows(imp, consenso)
  jac <- bind_rows(lapply(split(tudo, tudo$model), function(d) {
    f <- function(sz) { l <- listas_top(d, sz); jaccard_medio(lapply(unique(d$fold), function(k) l$variable[l$fold == k])) }
    data.frame(coorte, modelo = d$model[1], spearman = spearman_medio(d),
               jaccard_antigo = f(FALSE), jaccard_novo = f(TRUE),
               taxons_em_uso_por_fold = paste(sapply(unique(d$fold), function(k) sum(d$imp[d$fold == k] > 0)), collapse = ", "))
  }))

  conta <- function(sz, nome) listas_top(imp, sz) %>% count(variable, model) %>%
    pivot_wider(names_from = model, values_from = n, values_fill = 0) %>%
    mutate(total = rowSums(across(-variable))) %>% rename_with(~ paste0(.x, "_", nome), -variable)
  freq <- full_join(conta(FALSE, "antigo"), conta(TRUE, "novo"), by = "variable") %>%
    mutate(across(-variable, ~ replace_na(.x, 0))) %>% arrange(desc(total_novo), variable) %>%
    mutate(coorte = coorte, .before = 1)

  # Conferencia com os arquivos do script 10
  orig <- ler("_feature_selection_frequency")
  m <- full_join(freq[, c("variable", "total_antigo")], orig[, c("variable", "n_folds_present")], by = "variable")
  ok_f <- all(!is.na(m$total_antigo) & !is.na(m$n_folds_present) & m$total_antigo == m$n_folds_present)
  est <- ler("_shap_stability_across_folds")
  j <- jac$jaccard_antigo[match(est$model, jac$modelo)]
  cs <- ler("_consensus_stability")
  jc <- jac$jaccard_antigo[jac$modelo == "Consenso"]
  ok_j <- isTRUE(all.equal(j, est$mean_jaccard_top20, tolerance = 1e-6)) &&
    isTRUE(all.equal(jc, cs$mean_jaccard_top_n[cs$model == "Consensus"], tolerance = 1e-6))
  cat("\n==", coorte, "==\n  regra antiga reproduz o script 10: frequencia", ok_f, "| Jaccard", ok_j, "\n")
  print(as.data.frame(jac), digits = 4)
  cat("  Taxons que mudam na frequencia:\n")
  print(as.data.frame(freq %>% filter(total_antigo != total_novo) %>% select(variable, total_antigo, total_novo)))
  list(jac = jac, freq = freq)
}

# A pasta tem tambem "done", com os marcadores do script 10: so' entram as coortes
pastas <- list.dirs(ENTRADA, recursive = FALSE)
pastas <- pastas[vapply(pastas, function(p) length(list.files(p, "_shap_raw_TEST\\.tsv$")) > 0, logical(1))]
res <- lapply(pastas, um_estudo)
if (!length(res)) stop("Nenhuma coorte encontrada em ", ENTRADA)
write_tsv(bind_rows(lapply(res, `[[`, "jac")), file.path(SAIDA, "jaccard_entre_folds.tsv"))
write_tsv(bind_rows(lapply(res, `[[`, "freq")), file.path(SAIDA, "frequencia_de_selecao.tsv"))
cat("\nScript 15 terminado. Saidas em", normalizePath(SAIDA), "\n")
