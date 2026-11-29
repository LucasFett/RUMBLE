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
#   Alvos de rarefacao: percentil DEPTH_Q E alvos fixos baixos (FIXED_TARGETS).
#   O percentil 10 de coortes com dezenas de milhoes de reads quase nao altera
#   perfis MetaPhlAn; e' nos alvos baixos que a deteccao de taxons raros cai,
#   que e' o canal pelo qual a profundidade poderia carregar o rotulo.
#   (d) correlacao de Spearman entre profundidade e (i) numero de zeros e
#       (ii) log da media geometrica por amostra (nota do orientador sobre o
#       gradiente dentro da ausencia), em todas as amostras e dentro de cada classe.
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
FIXED_TARGETS <- c(t1M = 1e6, t100k = 1e5)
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

  ## (d) profundidade x numero de zeros x media geometrica (taxons com prevalencia >= 10%)
  cm <- as.matrix(dat$otu)
  prev_ok <- colMeans(sweep(cm, 1, pmax(rowSums(cm), 1), "/") > CFG$min_abundance) >= CFG$min_prevalence
  cm <- cm[, prev_ok, drop = FALSE]
  nz <- rowSums(cm == 0)
  lgm <- rowMeans(log(ifelse(cm == 0, CFG$pseudocount, cm)))
  cor_rows <- list(data.frame(cohort = cn, grupo = "todas", n = length(depth),
                              rho_prof_zeros = suppressWarnings(stats::cor(depth, nz, method = "spearman")),
                              rho_prof_logmg = suppressWarnings(stats::cor(depth, lgm, method = "spearman"))))
  for (cl in levels(cls)) {
    ii <- which(cls == cl)
    cor_rows[[cl]] <- data.frame(cohort = cn, grupo = cl, n = length(ii),
                                 rho_prof_zeros = suppressWarnings(stats::cor(depth[ii], nz[ii], method = "spearman")),
                                 rho_prof_logmg = suppressWarnings(stats::cor(depth[ii], lgm[ii], method = "spearman")))
  }
  append_tsv(dplyr::bind_rows(cor_rows), file.path(OUT_DIR, "correlacao_profundidade_zeros_mg.tsv"))

  ## (b,c) rarefacao em varios alvos
  targets <- c(q10 = as.integer(floor(quantile(depth, DEPTH_Q, na.rm = TRUE))), FIXED_TARGETS)
  for (tl in names(targets)) {
    target <- as.integer(targets[[tl]])
    keep <- which(depth >= target)
    log_msg(cn, " [", tl, "]: profundidade comum = ", target, "; amostras mantidas ", length(keep), "/", length(depth))
    if (length(unique(cls[keep])) < 2) { log_msg("classe unica apos rarefacao, pulando ", cn, " ", tl); next }
    otu_k <- dat$otu[keep, , drop = FALSE]; meta_k <- dat$meta[keep, , drop = FALSE]
    otu_r <- rarefy_to(otu_k, target)
    # o "original" so' muda quando muda o conjunto de amostras; rodar uma vez por conjunto
    orig_label <- if (length(keep) == length(depth)) "original_todas" else paste0("original_subset_", tl)
    for (variant in c(orig_label, paste0("rarefeito_", tl))) {
      mat <- if (startsWith(variant, "rarefeito")) otu_r else otu_k
      pp <- prep_like_rumble(mat, meta_k)
      for (r in seq_len(REPEATS)) {
        unit <- paste(cn, variant, paste0("rep", r), sep = "_")
        if (is_done(unit)) next
        t0 <- Sys.time()
        tryCatch({
          res <- nested_cv_once(pp$rel, pp$counts, pp$y, repeat_id = r, mode = "within", models = MODELS_DEP)
          m <- res$metrics; m$cohort <- cn; m$variant <- variant; m$n_amostras <- nrow(pp$rel)
          m$depth_comum <- if (startsWith(variant, "rarefeito")) target else NA_integer_
          m$n_taxa_mean <- res$n_taxa_mean
          append_tsv(m, F_MET); mark_done(unit)
          log_msg(unit, " concluido em ", format(Sys.time() - t0))
        }, error = function(e) log_error(unit, e))
      }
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
