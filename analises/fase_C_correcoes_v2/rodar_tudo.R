# ==============================================================================
# RUMBLE -- Fase C: fila completa
# ==============================================================================
# No Terminal (nao no Console, que cai quando o RStudio reinicia):
#   bash rodar.sh        (32 nucleos; para outro numero: bash rodar.sh 24)
#
# 1) SMOKE de todos os scripts. Se algum falhar, para antes da rodada longa.
# 2) Rodada completa: 07 transformacao, 09 vazamento, 08 LOCO, 04 simulacao,
#    12 pseudocontagem e desbalanceamento, 11 consenso repetido e 10 estudos de
#    caso com log_std (o mais longo, por ultimo).
# 3) Junta os resultados em resultados_fase_C/para_claude.tar.gz.
#
# Retomavel: se parar, rode de novo; o que terminou e' pulado.
# ==============================================================================
FILA <- c("07_variantes_nas_mesmas_dobras.R", "09_vazamento.R", "08_loco_variantes.R",
          "04_simulacao_sinal_conhecido.R", "12_pseudocontagem_desbalanceamento.R",
          "11_consenso_repetido.R", "10_estudos_de_caso_log.R", "13_busca_do_xgboost.R")
PASTAS <- c("07_transformacao", "09_vazamento", "08_loco", "04_simulacao",
            "12_pseudo_desbalanceamento", "11_consenso_repetido", "10_estudos_de_caso_log",
            "13_busca_xgboost")

rodar_fila <- function(smoke, quais = seq_along(FILA)) {
  Sys.setenv(RUMBLE_SMOKE = if (smoke) "TRUE" else "FALSE")
  on.exit(Sys.setenv(RUMBLE_SMOKE = "FALSE"))
  vapply(quais, function(i) {
    cat("\n========", if (smoke) "SMOKE" else "COMPLETO", FILA[i], format(Sys.time()), "========\n")
    tryCatch({
      source(FILA[i], local = FALSE)
      pasta <- file.path("resultados_fase_C", paste0(PASTAS[i], if (smoke) "_smoke"))
      feitas <- list.files(file.path(pasta, "done"))
      erros <- list.files(pasta, "^erros_.*txt$", full.names = TRUE)
      # Ajuste do XGB sem resultado e' esperado em amostra minuscula (SMOKE)
      graves <- if (length(erros)) grep("->", readLines(erros), value = TRUE) else character()
      graves <- graves[!grepl("tuning sem resultado", graves)]
      if (length(graves)) { cat("ERROS:\n"); cat(utils::head(graves, 5), sep = "\n") }
      length(feitas) > 0 && (!smoke || length(graves) == 0)
    }, error = function(e) {
      cat("ERRO em", FILA[i], ":", conditionMessage(e), "\n")
      if (exists("fechar_cluster", envir = .GlobalEnv)) get("fechar_cluster", envir = .GlobalEnv)()
      FALSE
    })
  }, logical(1))
}

## SMOKE so' do que ainda nao passou. O smoke_ok.txt da primeira fila tem so' a data
## e vale para os sete primeiros scripts; os seguintes sao anotados pelo nome.
F_OK <- "resultados_fase_C/smoke_ok.txt"
passou <- if (file.exists(F_OK)) c(FILA[1:7], readLines(F_OK)) else character()
faltam <- which(!FILA %in% passou)
if (length(faltam)) {
  unlink(file.path("resultados_fase_C", paste0(PASTAS[faltam], "_smoke")), recursive = TRUE)
  ok <- rodar_fila(smoke = TRUE, faltam)
  if (!all(ok)) stop("SMOKE falhou em: ", paste(FILA[faltam][!ok], collapse = ", "),
                     ". Nada da rodada completa foi iniciado. Mande as mensagens acima.", call. = FALSE)
  cat(format(Sys.time()), FILA[faltam], sep = "\n", file = F_OK, append = TRUE)
}
ok <- rodar_fila(smoke = FALSE)
cat("\n==== FIM", format(Sys.time()), "====\n")
print(stats::setNames(ifelse(ok, "ok", "VER ERROS"), FILA))

# O SHAP bruto do script 10 e' grande demais para enviar; fica no servidor
old <- setwd("resultados_fase_C")
arq <- list.files(PASTAS[dir.exists(PASTAS)], recursive = TRUE, full.names = TRUE)
arq <- arq[!grepl("/done/|shap_raw|\\.rds$", arq)]
utils::tar("para_claude.tar.gz", files = arq, compression = "gzip", tar = "internal")
cat("Baixe e envie: resultados_fase_C/para_claude.tar.gz (", round(file.size("para_claude.tar.gz") / 1e6, 1), "MB )\n")
setwd(old)
