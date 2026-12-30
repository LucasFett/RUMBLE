# ==============================================================================
# RUMBLE -- Fase C, Script 14: SIAMCAT com a configuracao do seu tutorial
# ==============================================================================
# Pergunta: o SIAMCAT "de fabrica" vai melhor que o RUMBLE por filtrar e
# normalizar todas as amostras antes de dividir?
#
# SIAMCAT com filtro de abundancia de 0,001 e log.unit, um modelo por dobra, em:
#   global : filtro e normalizacao com todas as amostras (como no tutorial)
#   treino : aprendidos so' no treino e aplicados ao teste
# As dobras sao as do script 07 (lidas das predicoes salvas), entao a comparacao
# com o RUMBLE e' pareada. Precisa dos resultados dos scripts 07 e 10.
#
# Nao usa o pacote RUMBLE. Rodado com SIAMCAT 2.6.0 (R 4.3.3): 360 modelos,
# cerca de 35 minutos em 2 nucleos.
#
# Uso, nesta pasta: Rscript 14_siamcat_de_fabrica.R
#   RUMBLE_REPEATS (padrao 10) e RUMBLE_CORES (padrao 2) mudam o tamanho da rodada.
# Saidas em resultados_fase_C/14_siamcat_de_fabrica/: predicoes.tsv,
# resumo.tsv, session_info_14.txt
# ==============================================================================
suppressPackageStartupMessages(library(SIAMCAT))
REPEATS <- as.integer(Sys.getenv("RUMBLE_REPEATS", "10"))
CORES   <- as.integer(Sys.getenv("RUMBLE_CORES", "2"))
BASE    <- Sys.getenv("RUMBLE_RESULTADOS", "resultados_fase_C")
OUT     <- file.path(BASE, "14_siamcat_de_fabrica")
METODOS <- c(RF = "randomForest", ENET = "enet", LASSO = "lasso")
NORM    <- list(log.n0 = 1e-06, n.p = 2, norm.margin = 1)
dir.create(file.path(OUT, "partes"), recursive = TRUE, showWarnings = FALSE)

pred07 <- read.delim(file.path(BASE, "07_transformacao", "predicoes.tsv"))
usa <- function(cn, tf, bal, tipo, m) {
  pred07[pred07$cohort == cn & pred07$prevalencia == 0.05 & pred07$transform == tf &
         pred07$balance == bal & pred07$tipo == tipo & pred07$model == m &
         pred07$config %in% c("wide500", "atual"), ]
}

ler_coorte <- function(cn) {
  arq <- list.files(file.path(BASE, "10_estudos_de_caso_log", cn), "filtered_counts.tsv", full.names = TRUE)
  x <- read.delim(arq, check.names = FALSE)
  rownames(x) <- x[[1]]
  x <- as.matrix(x[, -1])
  rel <- t(x / rowSums(x))                       # abundancia relativa, taxons x amostras
  p <- unique(usa(cn, "clr", "downsample", "unico", "RF")[, c("repeat_id", "fold", "sample_id", "y_pos")])
  y <- unique(p[, c("sample_id", "y_pos")])
  y <- setNames(ifelse(y$y_pos, "CRC", "control"), y$sample_id)[colnames(rel)]
  stopifnot(!anyNA(y), all(table(p$repeat_id) == length(y)))
  list(rel = rel, y = y, dobras = p)
}

objeto <- function(d, ids, taxa = rownames(d$rel)) {
  siamcat(feat = d$rel[taxa, ids],
          label = create.label(label = d$y[ids], case = "CRC", verbose = 0), verbose = 0)
}

rodar <- function(cn, modelo, escopo, r, d) {
  parte <- file.path(OUT, "partes", paste0(paste(cn, modelo, escopo, r, sep = "_"), ".tsv"))
  if (file.exists(parte)) return(invisible())
  todas <- colnames(d$rel)
  saida <- lapply(sort(unique(d$dobras$fold)), function(k) {
    te <- d$dobras$sample_id[d$dobras$repeat_id == r & d$dobras$fold == k]
    tr <- setdiff(todas, te)
    # De onde vem a lista de taxons e os parametros da normalizacao
    ref <- filter.features(objeto(d, if (escopo == "global") todas else tr),
                           filter.method = "abundance", cutoff = 0.001, verbose = 0)
    ref <- normalize.features(ref, norm.method = "log.unit", norm.param = NORM, verbose = 0)
    taxa <- rownames(get.filt_feat.matrix(ref))
    normalizar <- function(ids) {
      z <- filter.features(objeto(d, ids, taxa), filter.method = "abundance", cutoff = 0, verbose = 0)
      normalize.features(z, norm.param = norm_params(ref), feature.type = "original", verbose = 0)
    }
    sc <- normalizar(todas)
    data_split(sc) <- list(training.folds = list(list(tr)), test.folds = list(list(te)),
                           num.resample = 1, num.folds = 1)
    set.seed(100L + r)
    sc <- train.model(sc, method = METODOS[[modelo]], verbose = 0)   # treina so' com 'tr'
    te_sc <- make.predictions(siamcat = sc, siamcat.holdout = normalizar(te),
                              normalize.holdout = FALSE, verbose = 0)
    data.frame(cohort = cn, model = modelo, escopo = escopo, repeat_id = r, fold = k,
               n_taxa = length(taxa), sample_id = te, y_pos = d$y[te] == "CRC",
               prob = rowMeans(as.matrix(pred_matrix(te_sc))[te, , drop = FALSE]))
  })
  write.table(do.call(rbind, saida), parte, sep = "\t", quote = FALSE, row.names = FALSE)
}

auc <- function(p, y) { r <- rank(p); (sum(r[y]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(!y)) }
mcc <- function(p, y) {
  h <- p > 0.5
  tp <- sum(h & y); fp <- sum(h & !y); fn <- sum(!h & y); tn <- sum(!h & !y)
  den <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  if (den == 0) 0 else (tp * tn - fp * fn) / den
}
# Media das dobras em cada repeticao e, depois, das repeticoes. As colunas
# *_media10 usam a media das predicoes de cada amostra nas repeticoes, como faz
# o SIAMCAT com reamostragens repetidas.
resumir <- function(x, ferramenta) {
  g <- split(x, list(x$repeat_id, x$fold), drop = TRUE)
  f <- do.call(rbind, lapply(g, function(z) data.frame(r = z$repeat_id[1], auc = auc(z$prob, z$y_pos), mcc = mcc(z$prob, z$y_pos))))
  f <- aggregate(cbind(auc, mcc) ~ r, f, mean)
  p <- tapply(x$prob, x$sample_id, mean); y <- tapply(x$y_pos, x$sample_id, any)
  data.frame(cohort = x$cohort[1], model = x$model[1], ferramenta = ferramenta,
             auc = mean(f$auc), mcc = mean(f$mcc), auc_media10 = auc(p, y), mcc_media10 = mcc(p, y))
}

dados <- sapply(c("Wirbel", "Zeller"), ler_coorte, simplify = FALSE)
grade <- expand.grid(r = seq_len(REPEATS), escopo = c("global", "treino"), modelo = names(METODOS),
                     cn = names(dados), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(grade)), function(i) with(grade[i, ], {
  tryCatch({ rodar(cn, modelo, escopo, r, dados[[cn]]); NULL },
           error = function(e) paste(cn, modelo, escopo, r, conditionMessage(e)))
}), mc.cores = CORES, mc.preschedule = FALSE)
erros <- unlist(res)
if (length(erros)) stop(length(erros), " unidade(s) falharam:\n", paste(erros, collapse = "\n"))

partes <- file.path(OUT, "partes", with(grade, paste0(paste(cn, modelo, escopo, r, sep = "_"), ".tsv")))
P <- do.call(rbind, lapply(partes, read.delim))
write.table(P, file.path(OUT, "predicoes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

R <- do.call(rbind, lapply(split(P, list(P$cohort, P$model, P$escopo), drop = TRUE),
                           function(x) resumir(x, paste("SIAMCAT tutorial,", x$escopo[1]))))
for (cn in names(dados)) for (m in c("RF", "ENET")) {
  so <- function(x) x[x$repeat_id <= REPEATS, ]
  R <- rbind(R, resumir(so(usa(cn, "clr", "downsample", "unico", m)), "RUMBLE padrao, CLR"),
                resumir(so(usa(cn, "log_std", "none", "ensemble", m)), "RUMBLE pareado, log"))
}
R <- R[order(R$cohort, R$model, R$ferramenta), ]
write.table(R, file.path(OUT, "resumo.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "session_info_14.txt"))
print(R, digits = 3, row.names = FALSE)
print(aggregate(cbind(auc, mcc, auc_media10, mcc_media10) ~ ferramenta, R[R$model != "LASSO", ], mean), digits = 3)
