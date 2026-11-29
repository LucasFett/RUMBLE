# ==============================================================================
# RUMBLE -- Fase B, Script 01: Rerun completo Zeller (2014) e Wirbel (2018)
# ==============================================================================
# Adaptado do script de referencia (versao "servidor 8 cores") para rodar na
# maquina local do Lucas. Ver README.md desta pasta para o roteiro completo
# da Fase B e o motivo de cada script existir.
#
# Maquina local de referencia (Windows):
#   Processador : 12th Gen Intel Core i7-12700 (12 nucleos / 20 threads)
#   RAM         : 16 GB
#   GPU         : Intel UHD Graphics 770 (integrada, nao usada pelo RUMBLE)
#
# Mudancas em relacao ao script de referencia que voce mostrou:
#   1. REMOVIDO normalization_method = "clr" -- esse parametro NAO EXISTE em
#      RUMBLE(); o CLR e' sempre aplicado internamente, nao e' configuravel.
#      Deixar essa linha causaria "Error in RUMBLE(...) : unused argument
#      (normalization_method = "clr")" assim que RUMBLE() fosse chamada.
#   2. seed = 42L passado explicitamente para RUMBLE() (antes so' havia
#      set.seed(42) externo) -- redundante com o default da funcao, mas deixa
#      auditavel no proprio script qual seed foi usada nesta rodada oficial.
#   3. Registro de reprodutibilidade (sessionInfo(), info de hardware,
#      horario de inicio/fim e tempo decorrido por coorte) salvo em
#      resultados/session_info_inicio.txt e resultados/session_info_fim.txt
#      -- util para o Material Suplementar do artigo. Deliberadamente NAO
#      usa sink() para nao arriscar interferir na visibilidade do console
#      numa rodada de varias horas -- so' escreve arquivos pontuais no
#      inicio e no fim.
#   4. n_cores agora vem da variavel N_CORES (ambiente RUMBLE_CORES, default 16),
#      definida no topo deste arquivo. Na rodada do servidor do lab (64 nucleos,
#      1 TB de RAM) usamos 16. ATENCAO: o valor altera os fluxos de RNG paralelo,
#      entao rodadas com n_cores diferentes nao sao numericamente comparaveis.
#
# IMPORTANTE antes de rodar:
#   - RUMBLE precisa estar reinstalado com TODAS as correcoes da Fase A
#     (devtools::document() + devtools::install() dentro de
#     RUMBLE_clone_real/, DEPOIS de confirmar "TUDO OK" em
#     teste_completo_commit2.R).
#   - Deixe o notebook na tomada e desative reinicializacao automatica do
#     Windows Update -- a rodada completa (duas coortes, outer_folds = 3,
#     grid_size = 30 default, SHAP "exact") pode levar varias horas.
#   - Rode este script com o working directory apontando para ESTA pasta
#     (fase_B_analises_oficiais/), nao para RUMBLE_clone_real/. No RStudio:
#     Session > Set Working Directory > To Source File Location. O script
#     confere isso sozinho logo abaixo e para com um erro claro se nao
#     estiver certo.
# ==============================================================================

# [servidor] Numero de nucleos usado em TODAS as chamadas deste script.
# Mude em UM lugar so. O valor muda os fluxos de RNG paralelo, entao numeros
# gerados com valores diferentes NAO sao comparaveis entre si: fixe um e use
# o mesmo em todos os scripts da rodada.
N_CORES <- as.integer(Sys.getenv("RUMBLE_CORES", "16"))
message("[servidor] n_cores = ", N_CORES)


if (basename(getwd()) != "fase_B_analises_oficiais") {
  stop(
    "Rode este script com o working directory apontando para a pasta ",
    "'fase_B_analises_oficiais/' (No RStudio: Session > Set Working ",
    "Directory > To Source File Location). Working directory atual: ",
    getwd()
  )
}

if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
if (!require("curatedMetagenomicData", quietly = TRUE)) {
  BiocManager::install("curatedMetagenomicData")
}

library(curatedMetagenomicData)
library(SummarizedExperiment)
library(dplyr)
library(RUMBLE)

dir.create("resultados", showWarnings = FALSE)

# Registro de reprodutibilidade (sessionInfo + hardware + horario de inicio)
# -- ver README.md desta pasta para o porque disso importar para o Material
# Suplementar do artigo.
writeLines(
  c(
    paste("Inicio da rodada:", format(Sys.time())),
    "",
    "--- Sys.info() ---",
    capture.output(print(Sys.info()[c("sysname", "release", "version", "machine", "nodename")])),
    "",
    "--- sessionInfo() ---",
    capture.output(sessionInfo())
  ),
  file.path("resultados", "session_info_inicio.txt")
)

tempos <- list()

# ==============================================================================
# 1. ZELLER ET AL. (2014) - WILCOXON
# ==============================================================================
cat("\n===============================================\n")
cat("INICIANDO PROCESSAMENTO: ZELLER ET AL. (2014)\n")
cat("Inicio:", format(Sys.time()), "\n")
cat("===============================================\n")
t0_zeller <- Sys.time()

# Acesso e filtragem dos metadados
zeller_metadata <- sampleMetadata %>% dplyr::filter(study_name == "ZellerG_2014")

# Download dos dados como contagens (counts = TRUE)
tse_zeller <- returnSamples(zeller_metadata, dataType = "relative_abundance", counts = TRUE)
meta_raw_zeller <- as.data.frame(colData(tse_zeller))

# Preparacao dos metadados (apenas CRC e control)
meta_df_zeller <- meta_raw_zeller %>%
  dplyr::filter(study_condition %in% c("CRC", "control")) %>%
  dplyr::mutate(study_condition = as.factor(study_condition))

# Extracao e transposicao da matriz
otu_mat_counts_zeller <- as.data.frame(t(assay(tse_zeller)))

# LIMPEZA TAXONOMICA DE ALTA QUALIDADE
c_names_zeller <- sub(".*\\|", "", colnames(otu_mat_counts_zeller)) # Isola no terminal
c_names_zeller <- sub("^[a-z]__", "", c_names_zeller)                # Remove prefixo (s__, g__, etc)
colnames(otu_mat_counts_zeller) <- gsub("_", " ", c_names_zeller)    # Troca underscores por espacos

# Sincronizacao e verificacao
otu_mat_counts_zeller <- otu_mat_counts_zeller[rownames(meta_df_zeller), ]
stopifnot(all(rownames(otu_mat_counts_zeller) == rownames(meta_df_zeller)))
cat("Ingestao Zeller:", nrow(otu_mat_counts_zeller), "samples x",
    ncol(otu_mat_counts_zeller), "features.\n\n")

cat("--- Executando Zeller (Nested CV: Outer=3, Inner=5) ---\n")
set.seed(42)
RUMBLE(
  input             = otu_mat_counts_zeller,
  metadata          = meta_df_zeller,
  outcome_var       = "study_condition",
  class_of_interest = "CRC",
  tax_level         = NULL,
  project_name      = "Zeller_CRC_WILCOXON_3Folds_lv5",
  min_prevalence    = 0.10,
  # --- Arquitetura e Performance ---
  outer_folds       = 3,
  cv_folds          = 5,
  n_cores           = N_CORES,
  shap_method       = "exact",
  shap_reps         = 25,
  seed              = 42L,
  # ---------------------------------
  output_dir        = file.path("resultados", "results_zeller_wilcoxon_nested_lv5"),
  metric_cutoffs    = c(roc_auc = 0.75, bal_accuracy = 0.70, mcc = 0.40),
  run_da            = TRUE,
  da_method         = "wilcoxon"
)

# Limpeza de RAM Zeller
rm(otu_mat_counts_zeller, meta_raw_zeller, meta_df_zeller, tse_zeller, c_names_zeller)
gc()

tempos$zeller <- Sys.time() - t0_zeller
cat("\nZeller concluido em:", format(Sys.time()),
    "-- tempo decorrido:", format(tempos$zeller), "\n")

# ==============================================================================
# 2. WIRBEL ET AL. (2018) - WILCOXON
# ==============================================================================
cat("\n===============================================\n")
cat("INICIANDO PROCESSAMENTO: WIRBEL ET AL. (2018)\n")
cat("Inicio:", format(Sys.time()), "\n")
cat("===============================================\n")
t0_wirbel <- Sys.time()

# Acesso e filtragem dos metadados
wirbel_metadata <- sampleMetadata %>% dplyr::filter(study_name == "WirbelJ_2018")

# Download dos dados como contagens (counts = TRUE)
tse_wirbel <- returnSamples(wirbel_metadata, dataType = "relative_abundance", counts = TRUE)
meta_raw_wirbel <- as.data.frame(colData(tse_wirbel))

# Preparacao dos metadados (apenas CRC e control)
meta_df_wirbel <- meta_raw_wirbel %>%
  dplyr::filter(study_condition %in% c("CRC", "control")) %>%
  dplyr::mutate(study_condition = as.factor(study_condition))

# Extracao e transposicao da matriz
otu_mat_counts_wirbel <- as.data.frame(t(assay(tse_wirbel)))

# LIMPEZA TAXONOMICA DE ALTA QUALIDADE
c_names_wirbel <- sub(".*\\|", "", colnames(otu_mat_counts_wirbel)) # Isola no terminal
c_names_wirbel <- sub("^[a-z]__", "", c_names_wirbel)                # Remove prefixo
colnames(otu_mat_counts_wirbel) <- gsub("_", " ", c_names_wirbel)    # Troca underscores por espacos

# Sincronizacao e verificacao
otu_mat_counts_wirbel <- otu_mat_counts_wirbel[rownames(meta_df_wirbel), ]
stopifnot(all(rownames(otu_mat_counts_wirbel) == rownames(meta_df_wirbel)))
cat("Ingestao Wirbel:", nrow(otu_mat_counts_wirbel), "samples x",
    ncol(otu_mat_counts_wirbel), "features.\n\n")

cat("--- Executando Wirbel (Nested CV: Outer=3, Inner=5) ---\n")
set.seed(42)
RUMBLE(
  input             = otu_mat_counts_wirbel,
  metadata          = meta_df_wirbel,
  outcome_var       = "study_condition",
  class_of_interest = "CRC",
  tax_level         = NULL,
  project_name      = "Wirbel_CRC_WILCOXON_3Folds_lv5",
  min_prevalence    = 0.10,
  outer_folds       = 3,
  cv_folds          = 5,
  n_cores           = N_CORES,
  shap_method       = "exact",
  shap_reps         = 25,
  seed              = 42L,
  # ---------------------------------
  output_dir        = file.path("resultados", "results_wirbel_wilcoxon_nested_lv5"),
  metric_cutoffs    = c(roc_auc = 0.75, bal_accuracy = 0.70, mcc = 0.40),
  run_da            = TRUE,
  da_method         = "wilcoxon"
)

# Limpeza de RAM Wirbel
rm(otu_mat_counts_wirbel, meta_raw_wirbel, meta_df_wirbel, tse_wirbel, c_names_wirbel)
gc()

tempos$wirbel <- Sys.time() - t0_wirbel
cat("\nWirbel concluido em:", format(Sys.time()),
    "-- tempo decorrido:", format(tempos$wirbel), "\n")

cat("\n===============================================\n")
cat("AMBAS AS ANALISES CONCLUIDAS COM SUCESSO!\n")
cat("Fim:", format(Sys.time()), "\n")
cat("===============================================\n")

writeLines(
  c(
    paste("Fim da rodada:", format(Sys.time())),
    paste("Tempo decorrido - Zeller:", format(tempos$zeller)),
    paste("Tempo decorrido - Wirbel:", format(tempos$wirbel))
  ),
  file.path("resultados", "session_info_fim.txt")
)
