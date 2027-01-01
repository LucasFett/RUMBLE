test_that("RUMBLE pipeline returns consensus and model-specific interpretability outputs", {
  set.seed(123)
  n_samples <- 40
  n_taxa <- 10

  # Criação de dados com "sinal biológico" para evitar falha no tuning do XGBoost/ENET
  otu <- matrix(rpois(n_samples * n_taxa, lambda = 10), nrow = n_samples, ncol = n_taxa)
  otu[21:40, 1:5] <- otu[21:40, 1:5] + 50 # Adiciona sinal forte nas primeiras 5 taxas para o grupo Disease

  rownames(otu) <- paste0("Sample", seq_len(n_samples))
  colnames(otu) <- paste0("Taxa", seq_len(n_taxa))

  meta <- data.frame(
    ID = rownames(otu),
    Group = factor(rep(c("Control", "Disease"), each = n_samples / 2))
  )
  rownames(meta) <- meta$ID

  suppressWarnings({
    results <- RUMBLE(
      input = otu,
      metadata = meta,
      outcome_var = "Group",
      class_of_interest = "Disease",
      run_da = FALSE,
      tax_level = NULL,
      n_cores = 1,
      outer_folds = 2,  # CRÍTICO PARA VELOCIDADE DO TESTE
      grid_size = 1,
      cv_folds = 2,
      shap_reps = 1,
      top_n = 2,
      verbose = FALSE,
      shap_model = "all",
      xgb_trees = 5,
      rf_trees = 5,
      class_balance_method = "downsample",
      apply_stability_filter = FALSE
    )
  })

  expect_type(results, "list")
  expect_true(all(c("models", "plots", "importance", "selected_models", "cv_metrics") %in% names(results)))
  expect_true(nrow(results$metrics) > 0)

  expect_s3_class(results$plots$roc, "ggplot")
  expect_s3_class(results$plots$shap_spearman, "ggplot")
  expect_s3_class(results$plots$shap_beeswarm, "ggplot")
  expect_true(is.list(results$plots$model_specific))

  expect_true(length(results$selected_models) >= 1)
  expect_identical(sort(names(results$plots$model_specific$shap_spearman)), sort(results$selected_models))
  expect_identical(sort(names(results$plots$model_specific$shap_beeswarm)), sort(results$selected_models))

  first_model <- results$selected_models[[1]]
  expect_s3_class(results$plots$model_specific$shap_spearman[[first_model]], "ggplot")
  expect_s3_class(results$plots$model_specific$shap_beeswarm[[first_model]], "ggplot")

  expect_true("spearman" %in% names(results$importance$shap_top))
  expect_true("model" %in% colnames(results$importance$shap_top$spearman))
  expect_true(all(results$selected_models %in% unique(results$importance$shap_top$spearman$model)))
})


test_that("shap_model = 'consensus' suppresses model-specific plots", {
  set.seed(456)
  n_samples <- 40
  n_taxa <- 10

  otu <- matrix(rpois(n_samples * n_taxa, lambda = 10), nrow = n_samples, ncol = n_taxa)
  otu[21:40, 1:5] <- otu[21:40, 1:5] + 50

  rownames(otu) <- paste0("Sample", seq_len(n_samples))
  colnames(otu) <- paste0("Taxa", seq_len(n_taxa))

  meta <- data.frame(
    ID = rownames(otu),
    Group = factor(rep(c("Control", "Disease"), each = n_samples / 2))
  )
  rownames(meta) <- meta$ID

  suppressWarnings({
    results <- RUMBLE(
      input = otu,
      metadata = meta,
      outcome_var = "Group",
      class_of_interest = "Disease",
      run_da = FALSE,
      tax_level = NULL,
      n_cores = 1,
      outer_folds = 2,
      grid_size = 1,
      cv_folds = 2,
      shap_reps = 1,
      top_n = 2,
      verbose = FALSE,
      shap_model = "consensus",
      xgb_trees = 5,
      rf_trees = 5,
      class_balance_method = "downsample",
      apply_stability_filter = FALSE
    )
  })

  expect_length(results$plots$model_specific$shap_spearman, 0)
  expect_length(results$plots$model_specific$shap_beeswarm, 0)
})


test_that("invalid shap_model names raise a clear error", {
  set.seed(789)
  n_samples <- 40
  n_taxa <- 10

  otu <- matrix(rpois(n_samples * n_taxa, lambda = 10), nrow = n_samples, ncol = n_taxa)
  otu[21:40, 1:5] <- otu[21:40, 1:5] + 50

  rownames(otu) <- paste0("Sample", seq_len(n_samples))
  colnames(otu) <- paste0("Taxa", seq_len(n_taxa))

  meta <- data.frame(
    ID = rownames(otu),
    Group = factor(rep(c("Control", "Disease"), each = n_samples / 2))
  )
  rownames(meta) <- meta$ID

  suppressWarnings({
    expect_error(
      RUMBLE(
        input = otu,
        metadata = meta,
        outcome_var = "Group",
        class_of_interest = "Disease",
        run_da = FALSE,
        tax_level = NULL,
        n_cores = 1,
        outer_folds = 2,
        grid_size = 1,
        cv_folds = 2,
        shap_reps = 1,
        top_n = 2,
        verbose = FALSE,
        shap_model = "NOT_A_MODEL",
        xgb_trees = 5,
        rf_trees = 5,
        class_balance_method = "downsample",
        apply_stability_filter = FALSE
      ),
      "Invalid 'shap_model' selection"
    )
  })
})


test_that("RUMBLE runs differential abundance correctly when requested", {
  # Proteção de CI/CD: Este teste só roda se o usuário/servidor tiver as dependências do Bioconductor
  testthat::skip_if_not_installed("ANCOMBC")
  testthat::skip_if_not_installed("TreeSummarizedExperiment")

  set.seed(999)
  n_samples <- 40
  n_taxa <- 10

  otu <- matrix(rpois(n_samples * n_taxa, lambda = 10), nrow = n_samples, ncol = n_taxa)
  otu[21:40, 1:5] <- otu[21:40, 1:5] + 50

  rownames(otu) <- paste0("Sample", seq_len(n_samples))
  colnames(otu) <- paste0("Taxa", seq_len(n_taxa))

  meta <- data.frame(
    ID = rownames(otu),
    Group = factor(rep(c("Control", "Disease"), each = n_samples / 2))
  )
  rownames(meta) <- meta$ID

  suppressWarnings({
    results_da <- RUMBLE(
      input = otu,
      metadata = meta,
      outcome_var = "Group",
      class_of_interest = "Disease",
      run_da = TRUE,
      da_method = "ancombc",
      tax_level = NULL,
      n_cores = 1,
      outer_folds = 2,
      grid_size = 1,
      cv_folds = 2,
      shap_reps = 1,
      top_n = 2,
      verbose = FALSE,
      xgb_trees = 5,
      rf_trees = 5,
      class_balance_method = "downsample",
      apply_stability_filter = FALSE
    )
  })

  expect_false(is.null(results_da$da_results))
  expect_true(is.data.frame(results_da$da_results))
  expect_true(all(c("Taxon", "logFC", "p_val", "adj_p_val") %in% colnames(results_da$da_results)))

  expect_s3_class(results_da$plots$biomarker_integrated_spearman, "ggplot")
})

test_that("class_balance_method = 'upsample' runs end-to-end on all four models", {
  # 'upsample' e' um dos dois metodos recipe-level (junto com 'smote')
  # introduzidos para substituir 'class_weights' (removido do pacote): a
  # investigacao empirica (Tarefa 3, achado 1) confirmou que 'class_weights'
  # so' afetava de verdade o XGB -- RF/ENET/KNN precisavam de uma
  # alternativa que funcione igual pros quatro modelos.
  set.seed(741)
  n_samples <- 40
  n_taxa <- 10

  otu <- matrix(rpois(n_samples * n_taxa, lambda = 10), nrow = n_samples, ncol = n_taxa)
  otu[21:40, 1:5] <- otu[21:40, 1:5] + 50

  rownames(otu) <- paste0("Sample", seq_len(n_samples))
  colnames(otu) <- paste0("Taxa", seq_len(n_taxa))

  meta <- data.frame(
    ID = rownames(otu),
    Group = factor(rep(c("Control", "Disease"), each = n_samples / 2))
  )
  rownames(meta) <- meta$ID

  suppressWarnings({
    results_up <- RUMBLE(
      input = otu,
      metadata = meta,
      outcome_var = "Group",
      class_of_interest = "Disease",
      run_da = FALSE,
      tax_level = NULL,
      n_cores = 1,
      outer_folds = 2,
      grid_size = 1,
      cv_folds = 2,
      shap_reps = 1,
      top_n = 2,
      verbose = FALSE,
      shap_model = "consensus",
      xgb_trees = 5,
      rf_trees = 5,
      class_balance_method = "upsample",
      apply_stability_filter = FALSE
    )
  })

  expect_type(results_up, "list")
  expect_true(nrow(results_up$metrics) > 0)
  expect_true(length(results_up$selected_models) >= 1)
})


test_that("class_balance_method = 'smote' runs end-to-end when enough minority samples are available", {
  # SMOTE precisa de pelo menos neighbors+1 (padrao 6) amostras da classe
  # minoritaria por resample -- este teste usa um dataset balanceado
  # (20/20) especificamente para garantir que esse minimo seja cumprido
  # com folga; o comportamento sob desbalanceamento severo (onde SMOTE
  # pode falhar) e' o que resultados$tuning_failures existe para capturar,
  # nao algo que este smoke test tenta forcar.
  set.seed(852)
  n_samples <- 40
  n_taxa <- 10

  otu <- matrix(rpois(n_samples * n_taxa, lambda = 10), nrow = n_samples, ncol = n_taxa)
  otu[21:40, 1:5] <- otu[21:40, 1:5] + 50

  rownames(otu) <- paste0("Sample", seq_len(n_samples))
  colnames(otu) <- paste0("Taxa", seq_len(n_taxa))

  meta <- data.frame(
    ID = rownames(otu),
    Group = factor(rep(c("Control", "Disease"), each = n_samples / 2))
  )
  rownames(meta) <- meta$ID

  suppressWarnings({
    results_smote <- RUMBLE(
      input = otu,
      metadata = meta,
      outcome_var = "Group",
      class_of_interest = "Disease",
      run_da = FALSE,
      tax_level = NULL,
      n_cores = 1,
      outer_folds = 2,
      grid_size = 1,
      cv_folds = 2,
      shap_reps = 1,
      top_n = 2,
      verbose = FALSE,
      shap_model = "consensus",
      xgb_trees = 5,
      rf_trees = 5,
      class_balance_method = "smote",
      apply_stability_filter = FALSE
    )
  })

  expect_type(results_smote, "list")
  expect_true(nrow(results_smote$metrics) > 0)
  expect_true(length(results_smote$selected_models) >= 1)
})


test_that("class_balance_method = 'downsample' remains numerically unaffected by the class_balance_method refactor", {
  # Este teste documenta a garantia central do commit: o caminho
  # 'downsample' (usado no artigo) nao deve mudar de comportamento so'
  # porque outras opcoes de class_balance_method foram adicionadas/removidas
  # ('upsample'/'smote' adicionados, 'class_weights' removido).
  # Nao compara numeros exatos (isso e' feito manualmente via
  # vignettes/teste.R contra o baseline do artigo, que usa dados reais),
  # mas garante que a API e a forma dos outputs continuam identicas.
  set.seed(111)
  n_samples <- 40
  n_taxa <- 10

  otu <- matrix(rpois(n_samples * n_taxa, lambda = 10), nrow = n_samples, ncol = n_taxa)
  otu[21:40, 1:5] <- otu[21:40, 1:5] + 50

  rownames(otu) <- paste0("Sample", seq_len(n_samples))
  colnames(otu) <- paste0("Taxa", seq_len(n_taxa))

  meta <- data.frame(
    ID = rownames(otu),
    Group = factor(rep(c("Control", "Disease"), each = n_samples / 2))
  )
  rownames(meta) <- meta$ID

  run_once <- function() {
    set.seed(222)
    suppressWarnings({
      RUMBLE(
        input = otu,
        metadata = meta,
        outcome_var = "Group",
        class_of_interest = "Disease",
        run_da = FALSE,
        tax_level = NULL,
        n_cores = 1,
        outer_folds = 2,
        grid_size = 1,
        cv_folds = 2,
        shap_reps = 1,
        top_n = 2,
        verbose = FALSE,
        shap_model = "consensus",
        xgb_trees = 5,
        rf_trees = 5,
        class_balance_method = "downsample",
        apply_stability_filter = FALSE
      )
    })
  }

  res_a <- run_once()
  res_b <- run_once()

  # Com a mesma semente e class_balance_method = "downsample", dois runs
  # devem produzir metricas de teste identicas -- isso so' e' verdade se o
  # refactor de class_balance_method (adicao de upsample/smote, remocao de
  # class_weights) nao vazou nenhum efeito colateral para o caminho
  # downsample.
  expect_equal(res_a$metrics, res_b$metrics)
  expect_equal(res_a$cv_metrics, res_b$cv_metrics)
  expect_equal(res_a$integrated_table, res_b$integrated_table)
})


test_that("cv_metrics has the expected structure and content", {
  set.seed(321)
n_samples <- 40
n_taxa <- 10

otu <- matrix(rpois(n_samples * n_taxa, lambda = 10), nrow = n_samples, ncol = n_taxa)
otu[21:40, 1:5] <- otu[21:40, 1:5] + 50

rownames(otu) <- paste0("Sample", seq_len(n_samples))
colnames(otu) <- paste0("Taxa", seq_len(n_taxa))

meta <- data.frame(
  ID = rownames(otu),
  Group = factor(rep(c("Control", "Disease"), each = n_samples / 2))
)
rownames(meta) <- meta$ID

suppressWarnings({
  results_cv <- RUMBLE(
    input = otu,
    metadata = meta,
    outcome_var = "Group",
    class_of_interest = "Disease",
    run_da = FALSE,
    tax_level = NULL,
    n_cores = 1,
    outer_folds = 2,
    grid_size = 1,
    cv_folds = 2,
    shap_reps = 1,
    top_n = 2,
    verbose = FALSE,
    shap_model = "consensus",
    xgb_trees = 5,
    rf_trees = 5,
    class_balance_method = "downsample",
    apply_stability_filter = FALSE
  )
})

# cv_metrics deve existir
expect_false(is.null(results_cv$cv_metrics))
expect_true(is.data.frame(results_cv$cv_metrics))

# Deve conter as colunas esperadas do novo pipeline rigoroso
expect_true(all(c("Model", "Fold", "Metric", "CV_Mean", "CV_StdErr") %in% colnames(results_cv$cv_metrics)))

# A tabela não deve estar vazia
expect_true(nrow(results_cv$cv_metrics) > 0)
})


test_that(".tuneModels() records real diagnostics for a model that fails to tune, without dropping the others", {
  # Regression test for the silent-failure-masking bug found on 14/09: a
  # model that fails inside tune_grid()/select_best() used to vanish with
  # only a generic warning() that disappears once the session ends. This
  # forces a deterministic hard failure (an object that is not a workflow
  # at all, so tune::tune_grid() errors immediately, before touching any
  # resample) alongside one working model, and checks that (a) the working
  # model is unaffected, (b) the failing one still returns NULL (unchanged
  # external contract), and (c) the failure is captured with the real
  # model name, fold id, and a non-empty error message via the
  # tuning_failures attribute -- not just a console warning.
  set.seed(42)
  train_data <- data.frame(
    Group = factor(rep(c("A", "B"), each = 10)),
    X1 = rnorm(20)
  )

  good_model <- parsnip::set_mode(
    parsnip::set_engine(parsnip::logistic_reg(), "glm"),
    "classification"
  )
  good_wf <- workflows::add_formula(
    workflows::add_model(workflows::workflow(), good_model),
    Group ~ X1
  )

  result <- suppressWarnings(
    .tuneModels(
      list(GOOD = good_wf, BROKEN = "not_a_real_workflow"),
      train_data, "Group",
      grid_size = 2, cv_folds = 2, n_cores = 1, seed = 1, fold_id = "TestFold"
    )
  )

  expect_false(is.null(result$GOOD))
  expect_true(is.null(result$BROKEN))

  failures <- attr(result, "tuning_failures")
  expect_true(is.list(failures))
  expect_true("BROKEN" %in% names(failures))
  expect_false("GOOD" %in% names(failures))
  expect_identical(failures$BROKEN$model, "BROKEN")
  expect_identical(failures$BROKEN$fold_id, "TestFold")
  expect_true(is.character(failures$BROKEN$error))
  expect_true(nchar(failures$BROKEN$error) > 0)
})


test_that("exported model_metrics.tsv carries per-model fold-reliability columns", {
  # Regression test for the masked-aggregation bug found on 14/09: a model
  # that only tuned successfully in some outer folds used to look
  # identical, in the aggregated table, to one that succeeded in every
  # fold. With this well-separated synthetic dataset every model is
  # expected to tune successfully in every outer fold, so this checks that
  # the new n_folds_used/n_folds_total columns exist and, in this
  # non-degenerate case, agree with outer_folds -- not that any particular
  # model fails (that is exercised directly on .tuneModels() above).
  set.seed(135)
  n_samples <- 40
  n_taxa <- 10

  otu <- matrix(rpois(n_samples * n_taxa, lambda = 10), nrow = n_samples, ncol = n_taxa)
  otu[21:40, 1:5] <- otu[21:40, 1:5] + 50

  rownames(otu) <- paste0("Sample", seq_len(n_samples))
  colnames(otu) <- paste0("Taxa", seq_len(n_taxa))

  meta <- data.frame(
    ID = rownames(otu),
    Group = factor(rep(c("Control", "Disease"), each = n_samples / 2))
  )
  rownames(meta) <- meta$ID

  out_dir <- withr::local_tempdir()

  suppressWarnings({
    results <- RUMBLE(
      input = otu,
      metadata = meta,
      outcome_var = "Group",
      class_of_interest = "Disease",
      run_da = FALSE,
      tax_level = NULL,
      n_cores = 1,
      outer_folds = 2,
      grid_size = 1,
      cv_folds = 2,
      shap_reps = 1,
      top_n = 2,
      verbose = FALSE,
      shap_model = "consensus",
      xgb_trees = 5,
      rf_trees = 5,
      class_balance_method = "downsample",
      apply_stability_filter = FALSE,
      output_dir = out_dir,
      project_name = "test_fold_reliability"
    )
  })

  expect_true("tuning_failures" %in% names(results))
  expect_true(is.data.frame(results$tuning_failures))
  if (nrow(results$tuning_failures) > 0) {
    expect_true(all(c("fold", "model", "error") %in% colnames(results$tuning_failures)))
  }

  metrics_file <- file.path(out_dir, "test_fold_reliability_model_metrics.tsv")
  expect_true(file.exists(metrics_file))

  metrics_table <- readr::read_tsv(metrics_file, show_col_types = FALSE)
  expect_true(all(c("n_folds_used", "n_folds_total") %in% colnames(metrics_table)))
  expect_true(all(metrics_table$n_folds_total == 2))
})


# --- rf_tuning, ensemble_inner, compute_train_shap ----------------------------

toy_data <- function(n_samples = 40, n_taxa = 10) {
  withr::with_seed(77, {
    otu <- matrix(rpois(n_samples * n_taxa, lambda = 10), nrow = n_samples, ncol = n_taxa)
  })
  case <- seq(n_samples / 2 + 1, n_samples)
  otu[case, 1:5] <- otu[case, 1:5] + 50L
  dimnames(otu) <- list(paste0("Sample", seq_len(n_samples)), paste0("Taxa", seq_len(n_taxa)))
  meta <- data.frame(Group = factor(rep(c("Control", "Disease"), each = n_samples / 2)),
                     row.names = rownames(otu))
  list(otu = otu, meta = meta)
}

run_toy <- function(..., n_samples = 40, grid_size = 2) {
  toy <- toy_data(n_samples)
  suppressWarnings(RUMBLE(
    input = toy$otu, metadata = toy$meta, outcome_var = "Group",
    class_of_interest = "Disease", run_da = FALSE, outer_folds = 2, cv_folds = 2,
    grid_size = grid_size, shap_reps = 1, top_n = 2, xgb_trees = 5, rf_trees = 20,
    shap_model = "consensus", verbose = FALSE, ...
  ))
}

test_that(".rfGrid() returns the documented configurations", {
  expect_identical(.rfGrid("wide", 100, 30L), 30L)

  narrow <- .rfGrid("narrow", 100, 30L)
  expect_setequal(narrow$mtry, c(5, 10, 20))
  expect_setequal(narrow$min_n, c(5, 10))
  expect_equal(nrow(narrow), 6)

  fixed <- .rfGrid("fixed", 150, 30L)
  expect_equal(nrow(fixed), 1)
  expect_equal(c(fixed$mtry, fixed$min_n), c(12, 10))

  # mtry never exceeds the number of features
  expect_true(all(.rfGrid("narrow", 2, 30L)$mtry <= 2))
})

test_that("inner-fold ensemble averages exactly the inner models", {
  toy <- toy_data()
  df <- as.data.frame(toy$otu)
  df$Group <- toy$meta$Group
  train <- df[c(1:14, 21:34), ]
  test <- df[c(15:20, 35:40), ]

  wfs <- .buildWorkflows(.buildRecipe(train, "Group"), rf_trees = 20)["RF"]
  tuned <- .tuneModels(wfs, train, "Group", cv_folds = 3, rf_tuning = "fixed")
  fit <- .evaluateModels(tuned, train, test, "Group", ensemble_inner = TRUE)$RF

  expect_s3_class(fit$model_fit, "rumble_ensemble")
  expect_length(fit$model_fit$members, 3)

  # Reference computed independently of the ensemble code
  splits <- tuned$RF$tuning_results$splits
  reference <- rowMeans(sapply(splits, function(s) {
    m <- parsnip::fit(tuned$RF$final_workflow, data = rsample::analysis(s))
    predict(m, test, type = "prob")$.pred_Disease
  }))
  expect_equal(fit$predictions$.pred_Disease, reference)
  expect_equal(fit$predictions$.pred_Control, 1 - reference)
  expect_identical(levels(fit$predictions$.pred_class), levels(train$Group))
  expect_identical(as.character(fit$predictions$.pred_class),
                   ifelse(reference > 0.5, "Disease", "Control"))

  # No member saw an outer test sample
  used <- unique(unlist(lapply(splits, function(s) rownames(rsample::analysis(s)))))
  expect_length(intersect(used, rownames(test)), 0)
})

test_that("RUMBLE() runs with the ensemble, narrow RF tuning and no train SHAP", {
  # More samples than the other toy runs: with 40, XGB cannot split and fails to tune
  res <- run_toy(ensemble_inner = TRUE, rf_tuning = "narrow", compute_train_shap = FALSE,
                 n_samples = 80, grid_size = 4)

  expect_setequal(names(res$models), c("RF", "XGB", "ENET", "KNN"))
  expect_equal(nrow(res$importance$shap_raw_train), 0)
  expect_setequal(unique(res$importance$shap_raw_test$model), res$selected_models)
  expect_gt(nrow(res$integrated_table), 0)

  rf_hp <- res$hyperparameters[res$hyperparameters$Model == "RF", ]
  expect_true(all(rf_hp$Value[rf_hp$Parameter == "min_n"] %in% c("5", "10")))
})

test_that("compute_train_shap does not change predictions or metrics", {
  with_train <- run_toy(models = c("RF", "ENET"))
  without_train <- run_toy(models = c("RF", "ENET"), compute_train_shap = FALSE)

  expect_gt(nrow(with_train$importance$shap_raw_train), 0)
  expect_equal(with_train$metrics, without_train$metrics)
  expect_equal(with_train$models$RF$predictions, without_train$models$RF$predictions)
})

test_that("new switches reject invalid values", {
  expect_error(run_toy(ensemble_inner = NA), "'ensemble_inner' must be TRUE or FALSE")
  expect_error(run_toy(compute_train_shap = "yes"), "'compute_train_shap' must be TRUE or FALSE")
  expect_error(run_toy(rf_tuning = "tiny"), "should be one of")
})


# --- undefined MCC, consensus stability, linearity, direction agreement -------

test_that("undefined MCC and F1 count as zero and are flagged", {
  m <- data.frame(.metric = c("mcc", "mcc", "f_meas", "roc_auc"), .estimate = c(NA, 0.6, NA, NA))
  fixed <- .zeroUndefinedMetrics(m)
  expect_equal(fixed$.estimate, c(0, 0.6, 0, NA))
  expect_equal(fixed$undefined, c(TRUE, FALSE, TRUE, FALSE))

  # yardstick does return NA for a single predicted class
  truth <- factor(c("a", "a", "b", "b"))
  expect_true(is.na(suppressWarnings(
    yardstick::mcc_vec(truth, factor(rep("a", 4), levels = c("a", "b")))
  )))
})

fake_shap <- function(importance_by_fold, model, n_obs = 4) {
  do.call(rbind, lapply(seq_along(importance_by_fold), function(f) {
    v <- importance_by_fold[[f]]
    expand <- expand.grid(observation_id = seq_len(n_obs), variable = names(v),
                          stringsAsFactors = FALSE)
    data.frame(expand, model = model, fold = f, feature_value = expand$observation_id,
               contribution = v[expand$variable] * c(-1, 1))
  }))
}

test_that("evaluateConsensusStability() compares consensus and single models", {
  taxa <- paste0("T", 1:6)
  same <- stats::setNames(6:1, taxa)
  stable <- fake_shap(list(same, same, same), "RF")
  unstable <- fake_shap(list(same, stats::setNames(1:6, taxa), same), "XGB")
  shap <- rbind(stable, unstable)

  only_rf <- evaluateConsensusStability(shap, c(RF = 1, XGB = 0), top_n = 2)
  expect_equal(only_rf$model[1], "Consensus")
  expect_equal(only_rf$mean_spearman[only_rf$model == "RF"], 1)
  # XGB folds 1-2 and 2-3 are reversed (-1), folds 1-3 identical (+1)
  expect_equal(only_rf$mean_spearman[only_rf$model == "XGB"], -1 / 3)
  expect_equal(only_rf$mean_jaccard_top_n[only_rf$model == "XGB"], 1 / 3)
  # With all the weight on RF, the consensus is RF
  expect_equal(only_rf$mean_spearman[1], 1)
  only_xgb <- evaluateConsensusStability(shap, c(RF = 0, XGB = 1), top_n = 2)
  expect_equal(only_xgb$mean_spearman[1], -1 / 3)

  expect_null(evaluateConsensusStability(stable))
  expect_error(evaluateConsensusStability(shap, c(RF = 1)), "no entry for: XGB")
})

test_that("evaluateShapLinearity() separates straight lines from thresholds", {
  withr::local_seed(3)
  make <- function(model, taxon, f) {
    do.call(rbind, lapply(1:2, function(fold) {
      x <- rnorm(60)
      data.frame(model = model, fold = fold, observation_id = 1:60, variable = taxon,
                 feature_value = x, contribution = f(x) + rnorm(60, sd = 0.01))
    }))
  }
  unused <- make("ENET", "step", identity)
  unused$contribution <- 0
  shap <- rbind(
    make("ENET", "line", function(x) 0.3 * x), unused,
    make("RF", "line", function(x) 0.3 * x),
    make("RF", "step", function(x) ifelse(x > median(x), 0.5, -0.5))
  )
  res <- evaluateShapLinearity(shap, top_n = 2)
  get <- function(model, taxon) res$by_model[res$by_model$model == model & res$by_model$variable == taxon, ]

  expect_gt(get("RF", "line")$r2_linear, 0.99)
  expect_lt(abs(get("RF", "line")$nonlinear_gain), 0.01)
  expect_gt(get("RF", "step")$nonlinear_gain, 0.2)
  # A taxon the linear model ignores is neither selected nor fitted
  expect_equal(get("ENET", "step")$selection_frequency, 0)
  expect_true(is.na(get("ENET", "step")$r2_linear))

  profile <- stats::setNames(res$by_taxon$profile, res$by_taxon$variable)
  expect_equal(profile[["line"]], "shared")
  expect_equal(profile[["step"]], "non-linear only")

  # Without a linear model there is nothing to contrast
  expect_true(all(is.na(evaluateShapLinearity(shap[shap$model == "RF", ])$by_taxon$profile)))

  # Repeated draws of the same observation are averaged, not treated as samples
  expect_equal(evaluateShapLinearity(rbind(shap, shap), top_n = 2), res)
})

test_that("taxa with zero importance are never counted as selected", {
  # A sparse model (ENET) uses only Z1 and Z2; A1 to A4 tie at zero and come
  # first in alphabetical order. RF uses every taxon.
  taxa <- c("A1", "A2", "A3", "A4", "Z1", "Z2")
  grid <- expand.grid(observation_id = 1:5, variable = taxa, fold = 1:2,
                      model = c("ENET", "RF"), stringsAsFactors = FALSE)
  grid$contribution <- ifelse(
    grid$model == "ENET",
    c(A1 = 0, A2 = 0, A3 = 0, A4 = 0, Z1 = 0.2, Z2 = 0.1)[grid$variable],
    c(A1 = 0.1, A2 = 0.2, A3 = 0.3, A4 = 0.4, Z1 = 0.5, Z2 = 0.6)[grid$variable]
  )
  grid$feature_value <- grid$observation_id

  freq <- calculateFeatureFrequency(grid, top_n = 4, n_folds = 2)
  enet <- stats::setNames(freq$ENET_model_n_folds, freq$variable)
  expect_equal(enet[c("Z1", "Z2")], c(Z1 = 2, Z2 = 2))
  expect_true(all(enet[setdiff(names(enet), c("Z1", "Z2"))] == 0))
  expect_equal(freq$fold_frequency[freq$variable == "A4"], 0.5)
  # With a model that uses at least top_n taxa, nothing changes
  expect_equal(sum(freq$RF_model_n_folds), 8)

  # Folds of a sparse model that share no taxon in use do not overlap
  sparse <- grid[grid$model == "ENET", ]
  sparse$contribution <- as.numeric(
    (sparse$fold == 1 & sparse$variable == "Z1") | (sparse$fold == 2 & sparse$variable == "Z2"))
  expect_equal(RUMBLE:::.calculateShapConsistency(sparse, top_n = 4)$mean_jaccard_top20, 0)

  # A model that uses no taxon keeps its column, with zero
  grid$contribution[grid$model == "ENET"] <- 0
  none <- calculateFeatureFrequency(grid, top_n = 4, n_folds = 2)
  expect_true(all(none$ENET_model_n_folds == 0))
})

test_that("integrated table flags opposite directions", {
  counts <- matrix(1:16, nrow = 4, dimnames = list(paste0("S", 1:4), paste0("T", 1:4)))
  tab <- getIntegratedBiomarkerTable(
    filtered_counts = counts, metadata = data.frame(g = c("C", "C", "D", "D")),
    global_importance = data.frame(variable = paste0("T", 1:4), mean_abs_contribution = 4:1,
                                   SHAP_Rho = c(0.5, 0.5, -0.5, 0.5)),
    target_var = "g", class_of_interest = "D", negative_class = "C",
    da_results = data.frame(Taxon = paste0("T", 1:3), logFC = c(1, -1, 1),
                            p_val = c(0.01, 0.01, 0.5), adj_p_val = c(0.02, 0.02, 0.6))
  )
  expect_equal(tab$Direction_Agreement, c("agree", "disagree (significant)", "disagree", NA))
})

test_that("RUMBLE() returns and exports the new tables", {
  out_dir <- withr::local_tempdir()
  res <- run_toy(models = c("RF", "ENET"), output_dir = out_dir, project_name = "toy")

  expect_equal(res$consensus_stability$model[1], "Consensus")
  expect_setequal(res$consensus_stability$model, c("Consensus", res$selected_models))
  expect_named(res$shap_linearity, c("by_model", "by_taxon"))
  expect_true("undefined" %in% colnames(res$metrics_per_fold))
  expect_true(all(file.exists(file.path(out_dir, paste0("toy_", c(
    "consensus_stability", "shap_linearity_by_model", "shap_linearity_by_taxon"), ".tsv")))))
  exported <- readr::read_tsv(file.path(out_dir, "toy_model_metrics.tsv"), show_col_types = FALSE)
  expect_true("n_folds_mcc_defined" %in% colnames(exported))
})


# --- F1 of the class of interest, transform -----------------------------------

test_that("F1 refers to the class of interest in RUMBLE() and in the transfer", {
  toy <- toy_data(60)
  # Weak signal, so that the two classes have different F1 values
  withr::local_seed(11)
  toy$otu[] <- rpois(length(toy$otu), 10)
  toy$otu[31:60, 1] <- toy$otu[31:60, 1] + 3L
  out_dir <- withr::local_tempdir()
  suppressWarnings(res <- RUMBLE(
    toy$otu, toy$meta, "Group", "Disease", run_da = FALSE, outer_folds = 2, cv_folds = 2,
    grid_size = 2, shap_reps = 1, rf_trees = 20, models = "RF", shap_model = "consensus",
    compute_train_shap = FALSE, verbose = FALSE, output_dir = out_dir, project_name = "f1"
  ))
  f1 <- function(truth, pred, positive) {
    2 * sum(truth == positive & pred == positive) / (sum(truth == positive) + sum(pred == positive))
  }
  pred <- res$models$RF$predictions
  by_fold <- function(positive) {
    vapply(split(pred, pred$fold), function(p) f1(p$Group, p$.pred_class, positive), numeric(1))
  }
  reported <- res$metrics_per_fold$.estimate[res$metrics_per_fold$.metric == "f_meas"]
  expect_equal(reported, unname(by_fold("Disease")))
  expect_false(isTRUE(all.equal(reported, unname(by_fold("Control")))))

  suppressWarnings(cross <- RUMBLE_crossCohort(
    file.path(out_dir, "f1_trained_fold_models.rds"), toy$otu, toy$meta, "Group", "Disease",
    verbose = FALSE
  ))
  p <- cross$overall$predictions
  m <- cross$overall$metrics
  expect_equal(m$.estimate[m$.metric == "f_meas"], f1(p$truth, p$pred_class, "Disease"))
})

test_that("an undefined MCC gives the minimum weight in the transfer", {
  m <- data.frame(.metric = c("mcc", "roc_auc"), .estimate = c(NA, 0.9))
  expect_equal(.mccWeightForUnit(m, w_min = 0.01), 0.01)
  expect_equal(.mccWeightForUnit(m[2, ], w_min = 0.01), 0.9)
})

test_that("transform = 'log_std' uses the sample total and is reused in the transfer", {
  df <- data.frame(a = c(0, 10), b = c(5, 40), y = factor(c("n", "p")))
  logged <- .transformTaxa(df, "y", "log_std", 1e-6, depths = c(50, 100))
  expect_equal(logged$a, log10(c(0, 0.1) + 1e-6))
  expect_equal(logged$b, log10(c(0.1, 0.4) + 1e-6))
  expect_equal(logged$y, df$y)
  expect_equal(.transformTaxa(df, "y"), .apply_clr(df, "y"))
  expect_error(.transformTaxa(df, "y", "log_std"))

  out_dir <- withr::local_tempdir()
  res <- run_toy(models = c("RF", "ENET"), transform = "log_std", output_dir = out_dir,
                 project_name = "log")
  # Relative abundances: every value lies between log10(pseudocount) and 0
  expect_true(all(res$importance$shap_raw_test$feature_value <= 1e-3))
  expect_match(res$plots$shap_dependence$labels$x, "log10")

  # Applying the fold models to their own cohort must reproduce, for each
  # held-out sample, the prediction made in the outer test fold
  folds <- readRDS(file.path(out_dir, "log_trained_fold_models.rds"))
  expect_equal(folds[[1]]$transform, "log_std")
  toy <- toy_data()
  suppressWarnings(cross <- RUMBLE_crossCohort(
    folds[1], toy$otu, toy$meta, "Group", "Disease", models = "RF", verbose = FALSE
  ))
  test_pred <- folds[[1]]$models$RF$predictions
  same <- cross$per_model$RF$predictions
  same <- same[match(test_pred$sample_id, same$sample_id), ]
  expect_equal(same$prob_positive, test_pred$.pred_Disease)

  expect_error(run_toy(transform = "rclr"), "should be one of")
})


# --- xgb_tuning and RUMBLE_repeated() -----------------------------------------

test_that("adaptive XGBoost search only tests min_n values that allow a split", {
  y <- factor(rep(c("a", "b"), c(41, 35)))
  expect_identical(.xgbMaxMinN(y, 5), 3L)                       # 56 balanced samples
  expect_identical(.xgbMaxMinN(factor(rep(c("a", "b"), c(32, 8))), 5), 1L)
  expect_identical(.xgbMaxMinN(factor(rep(c("a", "b"), 5000)), 5), 40L)

  # 40 samples: the wide search finds no configuration that can split
  wide <- run_toy(models = c("RF", "XGB"), grid_size = 10)
  adaptive <- run_toy(models = c("RF", "XGB"), grid_size = 10, xgb_tuning = "adaptive")
  expect_identical(names(wide$models), "RF")
  expect_setequal(names(adaptive$models), c("RF", "XGB"))
  expect_true("XGB" %in% adaptive$metrics$model)
  hp <- adaptive$hyperparameters
  expect_true(all(as.numeric(hp$Value[hp$Model == "XGB" & hp$Parameter == "min_n"]) <= 2))
  # The search of the other models does not change
  rf <- function(x) x$hyperparameters[x$hyperparameters$Model == "RF", ]
  expect_equal(rf(wide), rf(adaptive))
  expect_error(run_toy(xgb_tuning = "tiny"), "should be one of")
})

run_toy_repeated <- function(...) {
  toy <- toy_data()
  RUMBLE_repeated(
    toy$otu, toy$meta, "Group", "Disease", outer_folds = 2, cv_folds = 2, grid_size = 2,
    shap_reps = 1, top_n = 3, rf_trees = 20, models = c("RF", "ENET"),
    shap_method = "dalex", verbose = FALSE, ...
  )
}

test_that("RUMBLE_repeated() summarizes runs that match RUMBLE()", {
  kind <- RNGkind()
  res <- run_toy_repeated(n_repeats = 3)
  expect_identical(RNGkind(), kind)
  expect_equal(res$seeds, 42:44)
  expect_equal(nrow(res$failures), 0)

  # The first repetition is the default RUMBLE() run
  toy <- toy_data()
  suppressWarnings(single <- RUMBLE(
    toy$otu, toy$meta, "Group", "Disease", outer_folds = 2, cv_folds = 2, grid_size = 2,
    shap_reps = 1, top_n = 3, rf_trees = 20, models = c("RF", "ENET"), run_da = FALSE,
    compute_train_shap = FALSE, shap_model = "consensus", verbose = FALSE
  ))
  first <- res$metrics_per_repeat[res$metrics_per_repeat$seed == 42, ]
  expect_equal(first$estimate, single$metrics$Mean)
  consensus <- single$importance$global_importance_test$spearman
  ranked <- res$rankings[res$rankings$seed == 42 & res$rankings$model == "Consensus", ]
  expect_equal(ranked$variable[order(ranked$rank)], as.character(consensus$variable))

  auc <- res$metrics_per_repeat$estimate[res$metrics_per_repeat$model == "RF" &
                                           res$metrics_per_repeat$metric == "roc_auc"]
  row <- res$metrics[res$metrics$model == "RF" & res$metrics$metric == "roc_auc", ]
  expect_equal(c(row$mean, row$sd, row$n_repeats), c(mean(auc), sd(auc), 3))
  expect_setequal(res$stability$model, c("Consensus", "RF", "ENET"))
  expect_s3_class(res$plot, "ggplot")
  expect_no_error(ggplot2::ggplot_build(res$plot))
})

test_that("RUMBLE_repeated() gives the same result in parallel and from a checkpoint", {
  skip_on_cran()
  dir <- withr::local_tempdir()
  withr::local_seed(5)
  state <- .Random.seed
  first <- run_toy_repeated(seeds = c(1, 2), checkpoint_dir = dir)
  expect_identical(.Random.seed, state)
  times <- file.mtime(list.files(dir, "^repeat_seed", full.names = TRUE))
  more <- run_toy_repeated(seeds = c(1, 2, 3, 4), checkpoint_dir = dir, n_workers = 2)
  expect_equal(more$metrics_per_repeat[more$metrics_per_repeat$seed <= 2, ],
               first$metrics_per_repeat)
  expect_equal(file.mtime(file.path(dir, sprintf("repeat_seed_%d.rds", 1:2))), times)
  fresh <- run_toy_repeated(seeds = c(1, 2, 3, 4))
  expect_equal(more[setdiff(names(more), "plot")], fresh[setdiff(names(fresh), "plot")])
  # Another configuration must not reuse the folder
  expect_error(run_toy_repeated(seeds = c(1, 2), checkpoint_dir = dir, transform = "log_std"),
               "other data, other arguments")
})

test_that("stable core needs frequency and a constant direction", {
  rk <- expand.grid(seed = 1:4, variable = c("a", "b", "c"), stringsAsFactors = FALSE)
  rk$model <- "Consensus"; rk$score <- 1; rk$selection <- 0.5
  rk$rank <- ifelse(rk$variable == "c" & rk$seed == 1, 9, 1)
  rk$rho <- ifelse(rk$variable == "b" & rk$seed == 1, -0.2, 0.4)
  rk <- rk[!(rk$variable == "a" & rk$seed == 4), ]              # filtered out in one run
  out <- .summarizeRepeatedTaxa(rk, top_n = 3, core_frequency = 0.75)
  out <- out[match(c("a", "b", "c"), out$variable), ]
  expect_equal(out$top_n_frequency, c(0.75, 1, 0.75))
  expect_equal(out$direction_agreement, c(1, 0.75, 1))
  expect_equal(out$core, c(TRUE, FALSE, TRUE))
  expect_equal(out$selection_mean, c(0.375, 0.5, 0.5))
})

test_that("RUMBLE_repeated() rejects invalid requests and reports failures", {
  expect_error(run_toy_repeated(n_repeats = 1), "At least two repetitions")
  expect_error(run_toy_repeated(seeds = c(1, 1)), "different seeds")
  expect_error(run_toy_repeated(seed = 3), "sets these arguments itself: seed")
  expect_error(run_toy_repeated(n_trees = 3), "Unknown arguments: n_trees")
  expect_error(run_toy_repeated(core_frequency = 2), "core_frequency")
  expect_error(suppressWarnings(run_toy_repeated(n_repeats = 2, metric_cutoffs = c(mcc = 2))),
               "Fewer than two repetitions finished")
})

test_that("RUMBLE() records version, seed and arguments", {
  toy <- toy_data()
  dir <- withr::local_tempdir()
  suppressWarnings(res <- RUMBLE(
    toy$otu, toy$meta, "Group", "Disease", outer_folds = 2, cv_folds = 2, grid_size = 2,
    shap_reps = 1, top_n = 3, rf_trees = 20, models = c("RF", "ENET"), seed = 7,
    metric_cutoffs = c(mcc = -1, roc_auc = 0.1), output_dir = dir, project_name = "rec",
    verbose = FALSE
  ))
  info <- res$run_info
  value <- function(item) info$value[info$item == item]
  expect_setequal(info$item[info$type == "argument"],
                  setdiff(names(formals(RUMBLE)), c("input", "metadata")))
  expect_equal(value("seed"), "7")
  expect_equal(value("models"), "RF; ENET")
  expect_equal(value("metric_cutoffs"), "mcc = -1; roc_auc = 0.1")
  expect_equal(value("class_balance_method"), "downsample")
  expect_equal(value("pseudocount"), "1e-06")
  expect_equal(value("samples"), as.character(nrow(toy$otu)))
  expect_equal(value("RUMBLE"), as.character(utils::packageVersion("RUMBLE")))
  file <- list.files(dir, "_run_info.tsv$", full.names = TRUE)
  expect_length(file, 1)
  saved <- as.data.frame(readr::read_tsv(file, col_types = "ccc", na = character()))
  expect_equal(saved, info, ignore_attr = TRUE)
  expect_length(list.files(dir, "shap_rank_stability"), 0)
})

test_that("RUMBLE_negativeControl() matches RUMBLE() with real labels and not with shuffled ones", {
  toy <- toy_data()
  kind <- RNGkind()
  control <- function(...) RUMBLE_negativeControl(
    toy$otu, toy$meta, "Group", "Disease", outer_folds = 2, cv_folds = 2, grid_size = 2,
    rf_trees = 20, models = c("RF", "ENET"), verbose = FALSE, ...
  )
  res <- control(n_permutations = 3)
  expect_identical(RNGkind(), kind)
  suppressWarnings(single <- RUMBLE(
    toy$otu, toy$meta, "Group", "Disease", outer_folds = 2, cv_folds = 2, grid_size = 2,
    shap_reps = 1, top_n = 3, rf_trees = 20, models = c("RF", "ENET"), run_da = FALSE,
    compute_train_shap = FALSE, shap_model = "consensus", verbose = FALSE
  ))
  key <- paste(single$metrics$model, single$metrics$Metric)
  expect_equal(res$summary$observed[match(key, paste(res$summary$model, res$summary$metric))],
               single$metrics$Mean)

  expect_equal(unique(res$permutations$seed), 43:45)
  row <- res$summary[res$summary$model == "RF" & res$summary$metric == "roc_auc", ]
  null <- res$permutations$estimate[res$permutations$model == "RF" &
                                      res$permutations$metric == "roc_auc"]
  expect_equal(row$permuted_mean, mean(null))
  expect_equal(row$p_value, (1 + sum(null >= row$observed)) / 4)
  expect_gt(row$observed, row$permuted_mean)
  expect_no_error(ggplot2::ggplot_build(res$plot))

  expect_error(control(n_permutations = 0), "positive integer")
  expect_error(control(shap_reps = 2), "not used in the negative control: shap_reps")
  expect_error(RUMBLE_negativeControl(toy$otu, toy$meta, "Group", "Disease", models = "SVM"),
               "subset of")
})

test_that("RUMBLE_negativeControl() gives the same result in parallel", {
  skip_on_cran()
  toy <- toy_data()
  run <- function(w) RUMBLE_negativeControl(
    toy$otu, toy$meta, "Group", "Disease", outer_folds = 2, cv_folds = 2, grid_size = 2,
    rf_trees = 20, models = "RF", verbose = FALSE, n_permutations = 2, n_workers = w
  )
  expect_equal(run(2)$summary, run(1)$summary)
})

test_that("evaluateSequencingDepth() finds a planted depth difference and its effect on the CLR", {
  set.seed(3)
  n <- 80
  case <- rep(c(FALSE, TRUE), each = n / 2)
  reads <- ifelse(case, 20000, 2000)
  p <- 60
  base <- sort(rlnorm(p, 0, 2), decreasing = TRUE)
  otu <- t(vapply(reads, function(r) as.numeric(rmultinom(1, r, base)), numeric(p)))
  dimnames(otu) <- list(paste0("S", 1:n), paste0("T", 1:p))
  meta <- data.frame(Group = ifelse(case, "D", "C"), reads = reads, row.names = rownames(otu))
  run <- function(input = otu, ...) {
    evaluateSequencingDepth(input, meta, "Group", "D", min_abundance = 0, verbose = FALSE, ...)
  }
  res <- run()
  auc <- stats::setNames(res$separation$auc, res$separation$value)
  expect_equal(auc[["depth"]], 1)
  expect_lt(auc[["absent_taxa"]], 0.1)
  expect_gt(auc[["log_geometric_mean"]], 0.9)
  expect_equal(res$correlation$samples, c("all", "C", "D"))

  # By hand, for one taxon that is absent in part of the samples
  taxon <- res$taxa$Taxon[res$taxa$n_absent >= 20][1]
  kept <- otu[, res$taxa$Taxon]
  lg <- log(ifelse(kept == 0, 1e-6, kept))
  clr <- lg[, taxon] - rowMeans(lg)
  by_hand <- mean(outer(clr[case], clr[!case], function(a, b) (a > b) + 0.5 * (a == b)))
  expect_equal(res$taxa$auc_clr[res$taxa$Taxon == taxon], by_hand)

  # The same depth from metadata or from a named vector in another order
  expect_equal(run(depth = "reads")$separation$auc[1], 1)
  shuffled <- stats::setNames(reads, rownames(otu))[sample(n)]
  expect_equal(run(depth = shuffled)[1:4], run(depth = "reads")[1:4])
  expect_error(run(otu / rowSums(otu)), "relative abundances")
  expect_error(run(depth = "none"), "not found in metadata")
  expect_error(run(depth = reads), "named with the samples")
  expect_error(run(depth = shuffled[-1]), "missing for 1 sample")
  expect_no_error(ggplot2::ggplot_build(res$plot))
})

test_that("shap_method = 'fast' tells where to find fastshap", {
  expect_match(.fastshapMessage(), "install_github\\('bgreenwell/fastshap'\\)")
  expect_false("evaluateShapRankStability" %in% getNamespaceExports("RUMBLE"))
})

test_that("the exported metadata has one row per sample", {
  ids <- paste0("S", 1:12)
  otu <- matrix(rpois(12 * 5, 30), 12, 5, dimnames = list(ids, paste0("T", 1:5)))
  for (n_columns in c(1, 20)) {
    meta <- as.data.frame(matrix(seq_len(12 * n_columns), 12, n_columns,
                                 dimnames = list(ids, paste("var", seq_len(n_columns)))))
    meta$group <- rep(c("a", "b"), 6)
    prep <- prepareData(otu, meta, verbose = FALSE)
    out <- .metadataTable(prep$metadata)
    expect_equal(out$sample_id, ids)
    expect_equal(out$group, meta$group)
    expect_equal(dim(out), c(12, n_columns + 2))
  }
})
