# ==============================================================================
# RUMBLE -- Fase C: controle negativo completo (10 sementes x 2 coortes)
# Copia do script 02 com so o bloco 3 ligado e PILOT_NEGATIVE_CONTROL = FALSE.
# Retomavel: as unidades Zeller_seed1 e Wirbel_seed1 (ja feitas) sao puladas.
# Roda, em sequencia, as quatro analises complementares que faltam depois do
# rerun oficial (01_rerun_zeller_wirbel.R): cross-cohort, sensibilidade ao
# pseudocount (Fase 1), controle negativo por permutacao de rotulos, e teste
# de desbalanceamento de classes. NAO inclui o benchmark SIAMCAT/TENTACLES
# (item 10 do v14) -- fica para um script separado, porque depende de um
# pacote e de decisoes de desenho que ainda nao fechamos. O diagnostico
# revisado de "explainability overfitting" (cross-cohort com SHAP, split
# fixo 70/30, e a comparacao entre os regimes) esta INTEIRO em
# 03_diagnostico_overfitting_revisado.R -- nao neste script.
#
# Maquina de referencia (a mesma do rerun oficial, Windows, nodename LUCAS):
#   Processador : 12th Gen Intel Core i7-12700 (12 nucleos / 20 threads)
#   RAM         : 16 GB
#   GPU         : Intel UHD Graphics 770 (integrada, nao usada pelo RUMBLE)
#
# ------------------------------------------------------------------------------
# ANTES DE RODAR
# ------------------------------------------------------------------------------
#   - RUMBLE precisa estar instalado a partir do HEAD atual de RUMBLE_clone_real/
#     (commit ee320fa) -- mesma exigencia do script 01.
#   - Rode com o working directory apontando para fase_B_analises_oficiais/
#     (No RStudio: Session > Set Working Directory > To Source File Location).
#     O script confere isso sozinho abaixo.
#   - Os arquivos de resultados/results_wirbel_wilcoxon_nested_lv5/ e
#     results_zeller_wilcoxon_nested_lv5/ do rerun oficial (script 01) tem que
#     existir -- os blocos de cross-cohort e desbalanceamento leem
#     model_metrics.tsv de la, e o cross-cohort le trained_fold_models.rds.
#   - Deixe o computador ligado na tomada, sem suspensao/hibernacao automatica
#     (Configuracoes > Energia > "Nunca" para suspender enquanto conectado), e
#     com o Windows Update sem reinicializacao automatica agendada para os
#     proximos dias. O script todo leva dias, nao horas.
#   - RODE ISTO NUMA SESSAO DE R DEDICADA, separada de qualquer RStudio que
#     voce use para outra coisa. Nao reinicie essa sessao R (nada de
#     "Restart R" / fechar essa janela) ate o script terminar -- isso mata
#     os processos de future::multisession no meio da conta.
#
# ------------------------------------------------------------------------------
# RESUMO OPERACIONAL (impacto de uso do PC durante a rodada) -- ver tambem a
# resposta completa no chat, isto aqui e so um lembrete rapido dentro do script
# ------------------------------------------------------------------------------
#   - n_cores = N_CORES deixa 4 nucleos fisicos (8 threads) livres para o resto do
#     PC. CPU nao deve ser o gargalo para uso leve/moderado em paralelo.
#   - RAM (16 GB) e o fator mais apertado desta maquina -- feche
#     abas/programas que nao vai usar antes de comecar, e acompanhe o
#     Gerenciador de Tarefas de vez em quando. Se ver troca de disco (uso de
#     RAM colado em 100% por muito tempo), feche navegador/Godot/jogos
#     pesados e deixe so o essencial ate a rodada atual daquele bloco
#     terminar.
#   - Evite iniciar QUALQUER OUTRA sessao de R/RStudio enquanto este script
#     roda -- concorreria pelos mesmos nucleos/RAM sem voce perceber.
#
# ------------------------------------------------------------------------------
# BLOCOS (controlados pelas flags logo abaixo, cada um resumivel se
# interrompido -- reexecutar o script pula o que ja tiver marcador de "DONE")
# ------------------------------------------------------------------------------
#   1. Cross-cohort        -- rapido (minutos). So reusa modelos ja treinados.
#   2. Pseudocount Fase 1   -- rapido (minutos). So CLR, sem treinar modelo.
#   3. Controle negativo    -- 10 sementes x 2 coortes, shap_method = "fast"
#                              (Monte Carlo via fastshap, nao o exato usado no
#                              rerun oficial -- ver justificativa no bloco 3).
#                              RODE A PRIMEIRA SEMENTE NAS DUAS COORTES PRIMEIRO
#                              (piloto = 2 unidades, Zeller_seed1 e
#                              Wirbel_seed1 -- ver PILOT_NEGATIVE_CONTROL
#                              abaixo) para calibrar o tempo de cada coorte
#                              antes de soltar as 18 rodadas restantes.
#   4. Desbalanceamento     -- 3 rodadas completas (uma por
#                              class_balance_method) numa unica coorte,
#                              shap_method = "exact" (mesmo rigor do oficial,
#                              sao so 3 rodadas). Mais cara do que parece --
#                              estimativa por rodada e' proxima da do rerun
#                              oficial (bem mais de 12h cada).
# ==============================================================================

# [servidor] Numero de nucleos usado em TODAS as chamadas deste script.
# Mude em UM lugar so. O valor muda os fluxos de RNG paralelo, entao numeros
# gerados com valores diferentes NAO sao comparaveis entre si: fixe um e use
# o mesmo em todos os scripts da rodada.
## --- Adiamento (29/11/2026) -------------------------------------------------
## Este script leva dias e estava na fila ANTES das analises da fase C. Para nao
## travar a fila ja em andamento, ele so' roda se existir o arquivo RODAR_B04
## nesta pasta. Sem o arquivo, para com erro; o laco da fila captura o erro e
## segue para o proximo script. Para rodar depois: file.create("RODAR_B04").
if (!file.exists("RODAR_B04")) stop("B04 adiado: crie o arquivo RODAR_B04 nesta pasta para roda-lo.")
## ----------------------------------------------------------------------------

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

RUN_CROSS_COHORT        <- FALSE
RUN_PSEUDOCOUNT_FASE1   <- FALSE
RUN_NEGATIVE_CONTROL    <- TRUE
RUN_IMBALANCE           <- FALSE

# Rode so a primeira semente do controle negativo primeiro -- isso roda o
# PILOTO nas DUAS coortes (Zeller_seed1 e Wirbel_seed1, 2 unidades, porque o
# loop externo por coorte nao e' controlado por esta flag, so' o de sementes
# dentro dele) para medir o tempo real de cada coorte com shap_method =
# "fast" nesta maquina, antes de deixar as 20 rodadas completas (10 sementes
# x 2 coortes) correndo sem supervisao por dias. Deixe TRUE ate voce ver os
# dois tempos no log e decidir que esta OK; depois troque para FALSE e deixe
# o bloco 3 completar as 18 unidades restantes normalmente (ele pula sozinho
# as 2 unidades que o piloto ja fez, via o mesmo marcador de "DONE").
PILOT_NEGATIVE_CONTROL  <- FALSE

# Coorte usada no teste de desbalanceamento (bloco 4). Mude aqui se preferir
# a outra.
IMBALANCE_COHORT        <- "Zeller"   # "Zeller" ou "Wirbel"

# shap_method do bloco 4. "exact" (default, mesmo rigor do rerun oficial,
# mais caro) ou "fast" (Monte Carlo, mais rapido, mesma logica do bloco 3).
IMBALANCE_SHAP_METHOD   <- "exact"

# ==============================================================================
# Setup
# ==============================================================================

if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!require("curatedMetagenomicData", quietly = TRUE)) BiocManager::install("curatedMetagenomicData")

library(curatedMetagenomicData)
library(SummarizedExperiment)
library(dplyr)
library(readr)
library(RUMBLE)

OUT_ROOT <- "resultados_complementares"
dir.create(OUT_ROOT, showWarnings = FALSE)

LOGFILE <- file.path(OUT_ROOT, "log_complementares.txt")

log_msg <- function(...) {
  line <- paste0("[", format(Sys.time()), "] ", paste0(...))
  cat(line, "\n")
  cat(line, "\n", file = LOGFILE, append = TRUE)
}

marker_path <- function(...) file.path(OUT_ROOT, ..., "DONE.txt")
is_done     <- function(...) file.exists(marker_path(...))
mark_done   <- function(...) {
  p <- marker_path(...)
  dir.create(dirname(p), showWarnings = FALSE, recursive = TRUE)
  writeLines(format(Sys.time()), p)
}

# Registro de reprodutibilidade do bloco todo (mesma logica do script 01)
writeLines(
  c(
    paste("Inicio das analises complementares:", format(Sys.time())),
    "",
    "--- Sys.info() ---",
    capture.output(print(Sys.info()[c("sysname", "release", "version", "machine", "nodename")])),
    "",
    "--- sessionInfo() ---",
    capture.output(sessionInfo())
  ),
  file.path(OUT_ROOT, "session_info_inicio.txt")
)

OFFICIAL_CUTOFFS <- c(roc_auc = 0.75, bal_accuracy = 0.70, mcc = 0.40)

OFFICIAL_RESULTS <- list(
  Zeller = list(
    prefix   = "Zeller_CRC_WILCOXON_3Folds_lv5",
    dir      = file.path("resultados", "results_zeller_wilcoxon_nested_lv5"),
    study    = "ZellerG_2014"
  ),
  Wirbel = list(
    prefix   = "Wirbel_CRC_WILCOXON_3Folds_lv5",
    dir      = file.path("resultados", "results_wirbel_wilcoxon_nested_lv5"),
    study    = "WirbelJ_2018"
  )
)

for (cohort_name in names(OFFICIAL_RESULTS)) {
  cfg <- OFFICIAL_RESULTS[[cohort_name]]
  if (!dir.exists(cfg$dir)) {
    stop(
      "Pasta de resultados oficiais nao encontrada para '", cohort_name, "': ",
      cfg$dir, ". Rode 01_rerun_zeller_wirbel.R primeiro (ou confirme que o ",
      "working directory esta certo)."
    )
  }
}

## ------------------------------------------------------------------
## Ingestao de uma coorte -- identica ao bloco correspondente do script 01,
## fatorada aqui para nao duplicar entre os quatro blocos abaixo.
## ------------------------------------------------------------------
.load_cohort <- function(study_name) {
  meta_raw_sel <- sampleMetadata %>% dplyr::filter(study_name == !!study_name)
  tse <- returnSamples(meta_raw_sel, dataType = "relative_abundance", counts = TRUE)
  meta_raw <- as.data.frame(colData(tse))

  meta_df <- meta_raw %>%
    dplyr::filter(study_condition %in% c("CRC", "control")) %>%
    dplyr::mutate(study_condition = as.factor(study_condition))

  otu_mat <- as.data.frame(t(assay(tse)))

  c_names <- sub(".*\\|", "", colnames(otu_mat))
  c_names <- sub("^[a-z]__", "", c_names)
  colnames(otu_mat) <- gsub("_", " ", c_names)

  otu_mat <- otu_mat[rownames(meta_df), ]
  stopifnot(all(rownames(otu_mat) == rownames(meta_df)))

  list(otu = otu_mat, meta = meta_df)
}

## ------------------------------------------------------------------
## Modelos admitidos pelo metric_cutoffs oficial, lidos direto do
## model_metrics.tsv real da rodada oficial (nao hardcoded) -- se algo
## mudar a montante, este helper recalcula sozinho em vez de ficar
## silenciosamente desatualizado.
## ------------------------------------------------------------------
.getSelectedModels <- function(cohort_name, cutoffs = OFFICIAL_CUTOFFS) {
  cfg <- OFFICIAL_RESULTS[[cohort_name]]
  path <- file.path(cfg$dir, paste0(cfg$prefix, "_model_metrics.tsv"))
  m <- readr::read_tsv(path, show_col_types = FALSE)
  keep <- m$roc_auc >= cutoffs[["roc_auc"]] &
    m$bal_accuracy >= cutoffs[["bal_accuracy"]] &
    m$mcc >= cutoffs[["mcc"]]
  sel <- m$model[keep]
  log_msg("Modelos admitidos em ", cohort_name, " (cutoffs oficiais): ", paste(sel, collapse = ", "))
  sel
}

# ==============================================================================
# BLOCO 1 -- CROSS-COHORT (treina numa coorte, testa na outra)
# ==============================================================================
if (RUN_CROSS_COHORT) {

  log_msg("=== BLOCO 1: CROSS-COHORT -- inicio ===")
  t0_block <- Sys.time()

  directions <- list(
    c(source = "Wirbel", target = "Zeller"),
    c(source = "Zeller", target = "Wirbel")
  )

  for (d in directions) {
    src <- d[["source"]]; tgt <- d[["target"]]
    unit_dir <- file.path(OUT_ROOT, "cross_cohort", paste0(src, "_to_", tgt))

    if (is_done("cross_cohort", paste0(src, "_to_", tgt))) {
      log_msg("Cross-cohort ", src, " -> ", tgt, " ja concluido, pulando.")
      next
    }

    log_msg("Cross-cohort ", src, " -> ", tgt, " -- inicio")
    t0 <- Sys.time()

    src_cfg <- OFFICIAL_RESULTS[[src]]
    fold_models_path <- file.path(src_cfg$dir, paste0(src_cfg$prefix, "_trained_fold_models.rds"))
    if (!file.exists(fold_models_path)) {
      stop("Nao encontrei ", fold_models_path, " -- confirme que o rerun oficial gerou esse arquivo.")
    }

    selected <- .getSelectedModels(src)

    target_data <- .load_cohort(OFFICIAL_RESULTS[[tgt]]$study)

    cc <- RUMBLE_crossCohort(
      fold_results     = fold_models_path,
      target_input     = target_data$otu,
      target_metadata  = target_data$meta,
      outcome_var      = "study_condition",
      class_of_interest = "CRC",
      tax_level        = NULL,
      pseudocount      = 1e-6,
      models           = selected,
      w_min            = 0.01,
      verbose          = TRUE
    )

    dir.create(unit_dir, showWarnings = FALSE, recursive = TRUE)

    readr::write_tsv(cc$overall$metrics, file.path(unit_dir, "overall_metrics.tsv"))
    readr::write_tsv(cc$overall$predictions, file.path(unit_dir, "overall_predictions.tsv"))

    for (mdl in names(cc$per_model)) {
      readr::write_tsv(cc$per_model[[mdl]]$metrics, file.path(unit_dir, paste0("per_model_", mdl, "_metrics.tsv")))
      readr::write_tsv(cc$per_model[[mdl]]$predictions, file.path(unit_dir, paste0("per_model_", mdl, "_predictions.tsv")))
      readr::write_tsv(cc$per_model[[mdl]]$taxa_alignment, file.path(unit_dir, paste0("per_model_", mdl, "_taxa_alignment.tsv")))
    }

    writeLines(
      c(
        paste("source:", src, "-> target:", tgt),
        paste("models_used:", paste(cc$models_used, collapse = ", ")),
        paste("n_folds_total:", cc$n_folds_total),
        paste("n_target_samples:", cc$n_target_samples)
      ),
      file.path(unit_dir, "run_info.txt")
    )

    rm(target_data, cc); gc()

    tempo <- Sys.time() - t0
    log_msg("Cross-cohort ", src, " -> ", tgt, " concluido em ", format(tempo))
    mark_done("cross_cohort", paste0(src, "_to_", tgt))
  }

  log_msg("=== BLOCO 1: CROSS-COHORT -- fim (", format(Sys.time() - t0_block), ") ===")
}

# ==============================================================================
# BLOCO 2 -- SENSIBILIDADE AO PSEUDOCOUNT, FASE 1 (comparacao direta de CLR,
# sem treinar nenhum modelo)
# ==============================================================================
if (RUN_PSEUDOCOUNT_FASE1) {

  log_msg("=== BLOCO 2: PSEUDOCOUNT FASE 1 -- inicio ===")
  t0_block <- Sys.time()

  PSEUDOCOUNTS <- c(1e-3, 1e-6, 1e-9)
  # Rotulos SO' para leitura nas tabelas de saida -- a indexacao real de
  # clr_list abaixo usa posicao numerica (1/2/3), nunca essas strings, para
  # nao depender de como format(..., scientific = TRUE) formata expoentes
  # (isso varia por locale/versao do R e ja causou bug em rascunho anterior
  # deste script).
  PSEUDOCOUNT_LABELS <- c("1e-03", "1e-06", "1e-09")

  # Mesma formula de RUMBLE:::.apply_clr(), reescrita aqui para nao depender
  # de acessar uma funcao interna nao exportada do pacote.
  .clr_matrix <- function(counts, pseudocount) {
    mat <- as.matrix(counts)
    mat[mat == 0] <- pseudocount
    log_mat <- log(mat)
    sweep(log_mat, 1, rowMeans(log_mat), "-")
  }

  for (cohort_name in names(OFFICIAL_RESULTS)) {

    if (is_done("pseudocount_fase1", cohort_name)) {
      log_msg("Pseudocount Fase 1 (", cohort_name, ") ja concluido, pulando.")
      next
    }

    log_msg("Pseudocount Fase 1 (", cohort_name, ") -- inicio")
    t0 <- Sys.time()

    unit_dir <- file.path(OUT_ROOT, "pseudocount_fase1", cohort_name)
    dir.create(unit_dir, showWarnings = FALSE, recursive = TRUE)

    cohort_data <- .load_cohort(OFFICIAL_RESULTS[[cohort_name]]$study)

    prep <- prepareData(
      input               = cohort_data$otu,
      metadata            = cohort_data$meta,
      tax_level           = NULL,
      min_prevalence      = 0.10,
      min_abundance       = 0.0001,
      remove_unclassified = FALSE,
      verbose             = TRUE
    )
    filtered_counts <- prep$filtered_counts

    zero_mask <- as.matrix(filtered_counts) == 0
    zero_fraction <- mean(zero_mask)

    clr_list <- lapply(PSEUDOCOUNTS, function(p) .clr_matrix(filtered_counts, p))
    names(clr_list) <- PSEUDOCOUNT_LABELS

    # Correlacao de Spearman por taxon entre cada par de pseudocounts.
    # Indexacao SEMPRE posicional (1/2/3 em PSEUDOCOUNTS/PSEUDOCOUNT_LABELS/
    # clr_list, que sao construidos juntos e na mesma ordem) -- nunca por
    # nome/string, ver comentario acima de PSEUDOCOUNT_LABELS.
    pairs <- utils::combn(seq_along(PSEUDOCOUNT_LABELS), 2, simplify = FALSE)
    taxa <- colnames(filtered_counts)

    spearman_tbl <- do.call(rbind, lapply(pairs, function(pr) {
      a <- clr_list[[pr[1]]]; b <- clr_list[[pr[2]]]
      rho <- vapply(taxa, function(tx) {
        suppressWarnings(stats::cor(a[, tx], b[, tx], method = "spearman"))
      }, numeric(1))
      data.frame(
        cohort = cohort_name,
        taxon = taxa,
        comparison = paste(PSEUDOCOUNT_LABELS[pr[1]], "vs", PSEUDOCOUNT_LABELS[pr[2]]),
        spearman = rho,
        row.names = NULL
      )
    }))
    readr::write_tsv(spearman_tbl, file.path(unit_dir, "pseudocount_spearman_by_taxon.tsv"))

    # Deslocamento de CLR restrito as celulas originalmente zero, no par mais
    # extremo (1e-3 vs 1e-9, i.e. posicoes 1 e 3 de PSEUDOCOUNTS) -- e' onde
    # o efeito do pseudocount deveria aparecer com mais forca.
    a <- clr_list[[1]]; b <- clr_list[[3]]
    shift_zero_cells <- abs(a - b)[zero_mask]

    overview <- data.frame(
      cohort = cohort_name,
      n_samples = nrow(filtered_counts),
      n_taxa = ncol(filtered_counts),
      fraction_zero_cells = zero_fraction,
      mean_abs_clr_shift_zero_cells_1e3_vs_1e9 = mean(shift_zero_cells),
      median_abs_clr_shift_zero_cells_1e3_vs_1e9 = stats::median(shift_zero_cells),
      max_abs_clr_shift_zero_cells_1e3_vs_1e9 = max(shift_zero_cells)
    )
    readr::write_tsv(overview, file.path(unit_dir, "pseudocount_overview.tsv"))

    rm(cohort_data, prep, filtered_counts, clr_list, spearman_tbl); gc()

    tempo <- Sys.time() - t0
    log_msg("Pseudocount Fase 1 (", cohort_name, ") concluido em ", format(tempo))
    mark_done("pseudocount_fase1", cohort_name)
  }

  log_msg("=== BLOCO 2: PSEUDOCOUNT FASE 1 -- fim (", format(Sys.time() - t0_block), ") ===")
}

# ==============================================================================
# BLOCO 3 -- CONTROLE NEGATIVO (rotulos permutados, n=10 sementes por coorte)
# ==============================================================================
# shap_method = "fast" (Monte Carlo via fastshap) em vez de "exact" (o metodo
# do rerun oficial) -- escolha deliberada, nao um atalho escondido: em modo
# exato, 22h/coorte x 10 sementes x 2 coortes seria inviavel (~440h). Este
# diagnostico so precisa mostrar que a correlacao treino-teste dos rankings
# SHAP colapsa sob rotulo aleatorio -- nao precisa da fidelidade exata de
# Shapley para isso. Documentar essa escolha no Material Suplementar quando
# formos escrever.
# metric_cutoffs = NULL: sob rotulos aleatorios o desempenho deve cair perto
# do acaso, e com o filtro de qualidade ativo o pipeline aborta
# ("All models were filtered out"). NULL garante que todos os 4 modelos
# fiquem disponiveis para o diagnostico de overfitting de explicabilidade,
# que e' o unico numero que nos interessa aqui.
# run_da = FALSE: a analise de abundancia diferencial classica nao depende
# de rotulo permutado nem informa o diagnostico -- pular economiza tempo.
# ==============================================================================
if (RUN_NEGATIVE_CONTROL) {

  log_msg("=== BLOCO 3: CONTROLE NEGATIVO -- inicio ===")
  t0_block <- Sys.time()

  N_SEEDS <- 10
  NEGCTRL_SUMMARY <- file.path(OUT_ROOT, "negative_control", "shap_overfitting_null_distribution.tsv")
  NEGCTRL_METRICS <- file.path(OUT_ROOT, "negative_control", "performance_under_permutation.tsv")
  dir.create(dirname(NEGCTRL_SUMMARY), showWarnings = FALSE, recursive = TRUE)

  seed_sequence <- if (PILOT_NEGATIVE_CONTROL) 1L else seq_len(N_SEEDS)

  for (cohort_name in names(OFFICIAL_RESULTS)) {

    cohort_data <- .load_cohort(OFFICIAL_RESULTS[[cohort_name]]$study)

    for (seed_i in seed_sequence) {

      unit_id <- paste0(cohort_name, "_seed", seed_i)
      if (is_done("negative_control", unit_id)) {
        log_msg("Controle negativo ", unit_id, " ja concluido, pulando.")
        next
      }

      log_msg("Controle negativo ", unit_id, " -- inicio",
              if (PILOT_NEGATIVE_CONTROL) " (PILOTO -- 1a semente desta coorte)" else "")
      t0 <- Sys.time()

      set.seed(1000 + seed_i)
      meta_perm <- cohort_data$meta
      meta_perm$study_condition <- sample(meta_perm$study_condition)

      set.seed(42)
      results <- RUMBLE(
        input             = cohort_data$otu,
        metadata          = meta_perm,
        outcome_var       = "study_condition",
        class_of_interest = "CRC",
        tax_level         = NULL,
        project_name      = paste0(cohort_name, "_NEGCTRL_seed", seed_i),
        min_prevalence    = 0.10,
        outer_folds       = 3,
        cv_folds          = 5,
        n_cores           = N_CORES,
        shap_method       = "fast",
        shap_reps         = 25,
        seed              = 42L,
        output_dir        = NULL,
        metric_cutoffs    = NULL,
        run_da            = FALSE
      )

      so <- results$shap_overfitting
      if (nrow(so) > 0) {
        so$cohort <- cohort_name
        so$seed <- seed_i
        readr::write_tsv(so, NEGCTRL_SUMMARY, append = file.exists(NEGCTRL_SUMMARY))
      }

      met <- results$metrics
      if (!is.null(met) && nrow(met) > 0) {
        met$cohort <- cohort_name
        met$seed <- seed_i
        readr::write_tsv(met, NEGCTRL_METRICS, append = file.exists(NEGCTRL_METRICS))
      }

      rm(results, so, met, meta_perm); gc()

      tempo <- Sys.time() - t0
      log_msg("Controle negativo ", unit_id, " concluido em ", format(tempo))
      mark_done("negative_control", unit_id)

      if (PILOT_NEGATIVE_CONTROL) {
        log_msg(
          "PILOTO concluido para ", unit_id, " em ", format(tempo), ". ",
          "O piloto roda a 1a semente nas DUAS coortes (2 unidades no ",
          "total) -- se esta e' a primeira das duas, o script vai seguir ",
          "para a mesma semente na outra coorte antes de parar. Depois de ",
          "ver os dois tempos, decida se esta OK e troque ",
          "PILOT_NEGATIVE_CONTROL para FALSE no topo do script antes de ",
          "rodar de novo para completar as ", N_SEEDS, " sementes x 2 ",
          "coortes (18 unidades restantes)."
        )
      }
    }

    rm(cohort_data); gc()
  }

  # Resumo (media +/- DP por modelo/coorte) -- so' escreve se ja tiver mais
  # de uma semente por coorte acumulada (nao faz sentido com so' o piloto).
  if (file.exists(NEGCTRL_SUMMARY)) {
    so_all <- readr::read_tsv(NEGCTRL_SUMMARY, show_col_types = FALSE)
    if (nrow(so_all) > 0) {
      resumo <- so_all %>%
        dplyr::group_by(cohort, model) %>%
        dplyr::summarise(
          n_seeds = dplyr::n(),
          mean_spearman = mean(spearman_train_test, na.rm = TRUE),
          sd_spearman = stats::sd(spearman_train_test, na.rm = TRUE),
          mean_kendall = mean(kendall_train_test, na.rm = TRUE),
          sd_kendall = stats::sd(kendall_train_test, na.rm = TRUE),
          .groups = "drop"
        )
      readr::write_tsv(resumo, file.path(OUT_ROOT, "negative_control", "shap_overfitting_null_summary.tsv"))
    }
  }

  log_msg("=== BLOCO 3: CONTROLE NEGATIVO -- fim (", format(Sys.time() - t0_block), ") ===")
}

# ==============================================================================
# BLOCO 4 -- TESTE DE DESBALANCEAMENTO DE CLASSES
# ==============================================================================
# metric_cutoffs = NULL aqui tambem, por um motivo diferente do bloco 3: o
# objetivo e' comparar como os tres modos de class_balance_method se saem
# numa coorte artificialmente desbalanceada, nao reproduzir o portao de
# qualidade da analise principal -- aplicar o cutoff arriscaria abortar
# algum dos tres modos (ex. "none") e perder a comparacao. Todos os 4
# modelos, nos 3 modos, ficam no relatorio final; a comparacao entre modos
# usa os numeros brutos de cada um.
# ==============================================================================
if (RUN_IMBALANCE) {

  log_msg("=== BLOCO 4: DESBALANCEAMENTO -- inicio (coorte: ", IMBALANCE_COHORT, ") ===")
  t0_block <- Sys.time()

  cohort_data <- .load_cohort(OFFICIAL_RESULTS[[IMBALANCE_COHORT]]$study)

  imb_marker <- paste0(IMBALANCE_COHORT, "_subsample_seed777")
  imb_cache_path <- file.path(OUT_ROOT, "imbalance", "subsample_used.rds")

  if (file.exists(imb_cache_path)) {
    log_msg("Subamostra desbalanceada ja existente, reaproveitando (mesmo conjunto para os 3 modos).")
    imb <- readRDS(imb_cache_path)
  } else {
    # Subamostragem 80/20: mantem 100% da classe minoritaria original e
    # reduz a majoritaria ate a proporcao alvo, sem duplicar nenhuma
    # amostra. Semente fixa (777) para que os 3 modos rodem sobre
    # EXATAMENTE o mesmo conjunto artificialmente desbalanceado -- a unica
    # variavel entre as 3 rodadas deste bloco e' class_balance_method.
    set.seed(777)
    target_ratio <- 0.8  # fracao alvo da classe majoritaria
    counts_by_class <- table(cohort_data$meta$study_condition)
    minority_class <- names(counts_by_class)[which.min(counts_by_class)]
    majority_class <- names(counts_by_class)[which.max(counts_by_class)]
    n_minority <- min(counts_by_class)
    n_majority_target <- round(n_minority * target_ratio / (1 - target_ratio))

    ids_minority <- rownames(cohort_data$meta)[cohort_data$meta$study_condition == minority_class]
    ids_majority_all <- rownames(cohort_data$meta)[cohort_data$meta$study_condition == majority_class]
    n_majority_target <- min(n_majority_target, length(ids_majority_all))
    ids_majority_kept <- sample(ids_majority_all, n_majority_target)

    ids_kept <- c(ids_minority, ids_majority_kept)
    imb <- list(
      otu  = cohort_data$otu[ids_kept, , drop = FALSE],
      meta = cohort_data$meta[ids_kept, , drop = FALSE],
      minority_class = minority_class,
      majority_class = majority_class,
      n_minority = n_minority,
      n_majority_target = n_majority_target
    )
    dir.create(dirname(imb_cache_path), showWarnings = FALSE, recursive = TRUE)
    saveRDS(imb, imb_cache_path)
    log_msg(
      "Subamostra criada: ", length(ids_kept), " amostras (",
      minority_class, "=", n_minority, ", ", majority_class, "=", n_majority_target, ")."
    )
  }

  modes <- c("downsample", "class_weights", "none")

  for (mode in modes) {

    if (is_done("imbalance", mode)) {
      log_msg("Desbalanceamento modo '", mode, "' ja concluido, pulando.")
      next
    }

    log_msg("Desbalanceamento modo '", mode, "' -- inicio")
    t0 <- Sys.time()

    unit_out_dir <- file.path(OUT_ROOT, "imbalance", mode)

    set.seed(42)
    RUMBLE(
      input                  = imb$otu,
      metadata               = imb$meta,
      outcome_var            = "study_condition",
      class_of_interest      = "CRC",
      tax_level              = NULL,
      project_name           = paste0(IMBALANCE_COHORT, "_IMBALANCE_", mode),
      min_prevalence         = 0.10,
      outer_folds            = 3,
      cv_folds               = 5,
      n_cores                = N_CORES,
      shap_method            = IMBALANCE_SHAP_METHOD,
      shap_reps              = 25,
      seed                   = 42L,
      class_balance_method   = mode,
      output_dir             = unit_out_dir,
      metric_cutoffs         = NULL,
      run_da                 = TRUE,
      da_method               = "wilcoxon"
    )

    tempo <- Sys.time() - t0
    log_msg("Desbalanceamento modo '", mode, "' concluido em ", format(tempo))
    mark_done("imbalance", mode)
    gc()
  }

  rm(cohort_data); gc()

  log_msg("=== BLOCO 4: DESBALANCEAMENTO -- fim (", format(Sys.time() - t0_block), ") ===")
}

# ==============================================================================
# Fim
# ==============================================================================
writeLines(
  c(
    paste("Fim das analises complementares:", format(Sys.time())),
    paste("Ver", LOGFILE, "para o tempo de cada bloco/unidade.")
  ),
  file.path(OUT_ROOT, "session_info_fim.txt")
)
log_msg("=== TODOS OS BLOCOS HABILITADOS CONCLUIDOS ===")
