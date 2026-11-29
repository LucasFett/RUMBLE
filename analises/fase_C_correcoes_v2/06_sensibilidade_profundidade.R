# ==============================================================================
# RUMBLE -- Fase C, Script 06: sensibilidade a profundidade de sequenciamento
# ==============================================================================
# Pergunta: o desempenho em Wirbel (e Zeller) e' puxado por diferenca de
# profundidade entre casos e controles? Tres checagens:
#   (a) profundidade por classe (number_reads) e AUC de um classificador que
#       usa SO log(number_reads) (se ~0.5, profundidade nao carrega rotulo);
#   (b) CV aninhada do RUMBLE (modo within) apos RAREFACAO das contagens a
#       profundidade comum (percentil DEPTH_Q das profundidades; amostras
#       abaixo sao removidas e contadas);
#   (c) a mesma CV SEM rarefacao nas amostras que sobraram (comparacao justa).
# As "contagens" do cMD (counts = TRUE) sao estimativas de leituras
# (abundancia relativa x number_reads): a rarefacao e' aproximada
# (amostragem multinomial a partir das proporcoes, com semente fixa). Diga
# isso no texto.
# Saidas: resultados_fase_C/06_profundidade/{profundidade_por_classe,
#   auc_so_profundidade, metricas_rarefeito_vs_original}.tsv
# ==============================================================================
SMOKE   <- as.logical(Sys.getenv("RUMBLE_SMOKE", "FALSE"))
REPEATS <- as.integer(Sys.getenv("RUMBLE_REPEATS", "5"))
COHORTS <- c("Wirbel", "Zeller")
DEPTH_Q <- 0.10
MODELS_DEP <- c("RF", "ENET")

source("00_helpers.R")
init_out(file.path("resultados_fase_C", "06_profundidade"), "06")
if (SMOKE) REPEATS <- 1L
suppressPackageStartupMessages({ library(curatedMetagenomicData); library(SummarizedExperiment) })

rarefy_to <- function(counts, depth, seed = 777L) {
  set.seed(seed)
  m <- as.matrix(counts)
  out <- t(vapply(seq_len(nrow(m)), function(i) {
    p <- m[i, ]; if (sum(p) <= 0) return(rep(0, ncol(m)))
    as.numeric(rmultinom(1, size = depth, prob = p / sum(p))[, 1]) }, numeric(ncol(m))))
  dimnames(out) <- dimnames(m); as.data.frame(out)
}

F_MET <- file.path(OUT_DIR, "metricas_rarefeito_vs_original.tsv")
for (cn in COHORTS) {
  s_name <- OFFICIAL_COHORTS[[cn]]
  meta_all <- sampleMetadata %>% dplyr::filter(study_name == s_name, study_condition %in% c("CRC", "control"))
  dat <- load_cmd_study(s_name)
  if (SMOKE) { set.seed(1); keep <- sort(sample(nrow(dat$otu), min(70, nrow(dat$otu)))); dat$otu <- dat$otu[keep, ]; dat$meta <- dat$meta[keep, ] }
  depth <- as.numeric(meta_all$number_reads[match(rownames(dat$otu), meta_all$sample_id)])
  if (all(is.na(depth))) depth <- rowSums(dat$otu)     # plano B: soma das contagens estimadas
  names(depth) <- rownames(dat$otu)
  cls <- dat$meta$study_condition

  ## (a) profundidade por classe e AUC so-profundidade
  dd <- data.frame(cohort = cn, class = levels(cls),
                   n = as.vector(table(cls)),
                   mediana = tapply(depth, cls, median), q25 = tapply(depth, cls, quantile, 0.25),
                   q75 = tapply(depth, cls, quantile, 0.75))
  append_tsv(dd, file.path(OUT_DIR, "profundidade_por_classe.tsv"))
  pos <- cls == "CRC"
  auc_depth <- auc_rank(log(depth + 1), pos)
  wt <- suppressWarnings(stats::wilcox.test(depth ~ cls)$p.value)
  append_tsv(data.frame(cohort = cn, auc_log_profundidade = auc_depth, p_wilcoxon = wt),
             file.path(OUT_DIR, "auc_so_profundidade.tsv"))
  log_msg(cn, ": AUC so-profundidade = ", round(auc_depth, 3), " (Wilcoxon p = ", signif(wt, 3), ")")

  ## (b,c) rarefacao
  target <- as.integer(floor(quantile(depth, DEPTH_Q, na.rm = TRUE)))
  keep <- which(depth >= target)
  log_msg(cn, ": profundidade comum = ", target, "; amostras mantidas ", length(keep), "/", length(depth))
  if (length(unique(cls[keep])) < 2) { log_msg("classe unica apos rarefacao, pulando ", cn); next }
  otu_k <- dat$otu[keep, , drop = FALSE]; meta_k <- dat$meta[keep, , drop = FALSE]
  otu_r <- rarefy_to(otu_k, target)

  for (variant in c("original_subset", "rarefeito")) {
    mat <- if (variant == "rarefeito") otu_r else otu_k
    pp <- prep_like_rumble(mat, meta_k)
    for (r in seq_len(REPEATS)) {
      unit <- paste(cn, variant, paste0("rep", r), sep = "_")
      if (is_done(unit)) next
      t0 <- Sys.time()
      tryCatch({
        res <- nested_cv_once(pp$rel, pp$counts, pp$y, repeat_id = r, mode = "within", models = MODELS_DEP)
        m <- res$metrics; m$cohort <- cn; m$variant <- variant; m$n_amostras <- nrow(pp$rel); m$depth_comum <- target
        append_tsv(m, F_MET); mark_done(unit)
        log_msg(unit, " concluido em ", format(Sys.time() - t0))
      }, error = function(e) log_error(unit, e))
    }
  }
}
if (file.exists(F_MET)) {
  M <- readr::read_tsv(F_MET, show_col_types = FALSE)
  S <- summarise_repeats(M, group_cols = c("cohort", "variant", "model", "metric")) %>%
    dplyr::filter(metric %in% c("roc_auc", "mcc", "bal_accuracy"))
  readr::write_tsv(S, file.path(OUT_DIR, "resumo_rarefeito_vs_original.tsv")); print(S, n = 100)
}
log_msg("Script 06 terminado.")
