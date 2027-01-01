#' Run the Complete RUMBLE Analysis Pipeline
#'
#' Executes the complete RUMBLE analysis pipeline with publication-quality
#' settings. This function performs data preparation, model training with
#' hyperparameter tuning via nested cross-validation, evaluation on held-out
#' test folds, and model-agnostic interpretability via SHAP values and
#' permutation importance.
#'
#' \strong{Default Parameters:} The default values are configured for
#' publication-quality analysis. All parameters are fully adjustable to allow
#' for exploratory analysis or more conservative/aggressive tuning as needed.
#'
#' All results, including plots and tables, are returned in a structured list
#' and optionally saved to disk.
#'
#' @param input A \code{phyloseq} object OR a numeric matrix/data.frame
#'   with samples as rows and taxa as columns.
#' @param metadata A data.frame of sample metadata. Required when
#'   \code{input} is a matrix or data.frame. Must have rownames
#'   matching the sample identifiers in \code{input}.
#' @param outcome_var Character. Name of the binary outcome variable in
#'   the metadata (e.g., \code{"ses"}).
#' @param class_of_interest Character. Label of the class of interest for
#'   disease/condition association analysis (e.g., \code{"CRC"}, \code{"disease"}).
#'   This parameter is mandatory and must match one of the levels in the
#'   \code{outcome_var} variable. SHAP values and feature directions will be
#'   calculated with respect to this class.
#' @param tax_level Character or \code{NULL}. Taxonomic rank for
#'   aggregation (e.g., \code{"Genus"}). Set to \code{NULL} to skip
#'   aggregation (default).
#' @param correlation_threshold Numeric or \code{NULL}. Threshold for removing
#'   highly correlated features during preprocessing. Default is \code{NULL}
#'   (no filtering), which is highly recommended for microbiome data to preserve
#'   biological consortia/guilds.
#' @param project_name Character. A label for the analysis, used in
#'   output file names (default \code{"RUMBLE_analysis"}).
#' @param output_dir Character. Directory path where output files
#'   (plots, tables) are saved. If \code{NULL}, no files are written
#'   (default \code{NULL}).
#' @param n_cores Integer. Number of CPU cores for parallel
#'   hyperparameter tuning (default 1).
#' @param outer_folds Integer. Number of outer cross-validation folds for
#'   testing (default 5).
#' @param cv_folds Integer. Number of cross-validation folds for tuning
#'   (default 5).
#' @param grid_size Integer. Number of hyperparameter combinations to
#'   evaluate per model during hyperparameter tuning (default 30).
#' @param top_n Integer. Number of top features to display in
#'   interpretability plots (default 20).
#' @param shap_reps Integer. Number of repetitions for SHAP and
#'   permutation importance calculations (default 25).
#' @param shap_method Character. Method for SHAP calculation. Options are
#'   \code{"dalex"} (default; DALEX sampling-based approximation of the
#'   Shapley values, averaging over \code{shap_reps} random feature orderings
#'   per observation) or \code{"fast"} (optional \pkg{fastshap}).
#'   \code{"exact"} is kept as a backward-compatible alias of \code{"dalex"}.
#' @param shap_model Character vector controlling which model-specific SHAP
#'   profiles are generated. Use \code{"all"} (default) to generate for every
#'   model, \code{"consensus"} to skip model-specific plots, or provide
#'   specific model names (e.g., \code{c("RF", "XGB")}).
#' @param models Character vector restricting which of the four base
#'   learners (\code{"RF"}, \code{"XGB"}, \code{"ENET"}, \code{"KNN"}) are
#'   trained, tuned, and carried through to the consensus and explainability
#'   stages. Use \code{"all"} (default) to train the full pool, or a subset
#'   (e.g., \code{models = c("RF", "XGB")}) to restrict training to only
#'   those algorithms -- useful when an analysis is scoped to a specific
#'   subset of models, or when the cost of fitting all four is not
#'   warranted. Filtering happens once, right after workflow construction
#'   and before tuning, so every downstream step (metric aggregation,
#'   \code{metric_cutoffs}, SHAP, consensus, and all diagnostics) operates
#'   transparently on however many models remain, exactly as it already
#'   does when a model is dropped by \code{metric_cutoffs}.
#' @param xgb_trees Integer. Number of trees for XGBoost (default 1000).
#' @param rf_trees Integer. Number of trees for Random Forest (default 500).
#' @param rf_tuning Character. Hyperparameter search for Random Forest.
#'   \code{"wide"} (default) explores \code{grid_size} combinations over the
#'   full range of \code{mtry}; \code{"narrow"} tests only \code{mtry} equal
#'   to half, one and two times the square root of the number of taxa, with
#'   \code{min_n} of 5 or 10; \code{"fixed"} uses the \pkg{ranger} defaults
#'   (\code{mtry} = square root of the number of taxa, \code{min_n} = 10). The
#'   last two are meant for small cohorts, where the wide search tends to
#'   select very different values across folds.
#' @param xgb_tuning Character. Hyperparameter search for XGBoost. \code{"wide"}
#'   (default) lets \code{min_n} go up to 40, whatever the cohort size.
#'   \code{"adaptive"} limits it to values with which a cohort of this size can
#'   still split. In \pkg{xgboost} this parameter is a sum of Hessians, about one
#'   quarter of the number of samples in the node, so in small cohorts most of
#'   the wide range yields models that predict a constant.
#' @param ensemble_inner Logical. If \code{FALSE} (default), each algorithm is
#'   refitted once on the whole outer training set with the selected
#'   hyperparameters. If \code{TRUE}, one model is fitted per inner fold
#'   (\code{cv_folds} models) and their predicted probabilities are averaged.
#'   Metrics, SHAP values and permutation importance then all refer to the
#'   averaged model, and prediction-heavy steps such as SHAP take roughly
#'   \code{cv_folds} times longer.
#' @param compute_train_shap Logical. Whether to also compute SHAP values on
#'   the training folds (default \code{TRUE}). The consensus uses only the test
#'   folds; the training values feed the magnitude stability diagnostic,
#'   which is not produced when this is \code{FALSE}. Because
#'   SHAP is sampled, turning this off also changes the random draws used for
#'   the test folds, so those values differ slightly between the two settings.
#' @param min_prevalence Numeric. Minimum prevalence threshold for
#'   taxa filtering (default 0.05).
#' @param min_abundance Numeric. Minimum relative abundance to
#'   consider a taxon present (default 0.0001).
#' @param pseudocount Numeric. Pseudocount added to exact zeros before the
#'   Centered Log-Ratio (CLR) transformation (default 1e-6). Re-exposed as a
#'   top-level parameter after having been hardcoded at the three
#'   \code{.apply_clr()} call sites inside the pipeline; see
#'   \code{vignette("RUMBLE_tutorial")} or the manuscript's Section 2.1.1 for
#'   the rationale behind the default value and its numerical effect on the
#'   separation between structural zeros and rare biological signal.
#' @param transform Character. Transformation applied to the taxa that pass the
#'   intra-fold filter. \code{"clr"} (default) is the Centered Log-Ratio.
#'   \code{"log_std"} is the base-10 logarithm of the relative abundance plus
#'   \code{pseudocount}; the standardization to zero mean and unit variance is
#'   done afterwards by the preprocessing recipe, with training statistics only.
#'   Relative abundances use the total of all taxa in the sample. Unlike CLR,
#'   \code{"log_std"} does not remove the compositional constraint, but each
#'   value depends only on the taxon and the sample total, not on which other
#'   taxa are absent. The choice is stored with the fold models, so
#'   \code{\link{RUMBLE_crossCohort}} applies the same transformation.
#' @param min_fold_frequency Numeric. Minimum fraction of outer folds in which
#'   a feature must appear in the top-N to be included in the consensus ranking
#'   (default 0.7, i.e., 70 percent of folds). This filters out unstable
#'   features that appear sporadically (only applied if \code{apply_stability_filter = TRUE}).
#' @param remove_unclassified Logical. Whether to remove taxa with
#'   names matching common unclassified patterns (default \code{FALSE}).
#' @param unclassified_patterns Character. Regex pattern for identifying
#'   unclassified taxa. Only used when \code{remove_unclassified = TRUE}.
#'   Default: \code{"uncultured|unknown|unclassified"}.

#' @param class_balance_method Character. Method for handling class imbalance during
#'   model training. Options are \code{"downsample"} (default, reduces majority
#'   class to match minority class size), \code{"upsample"} (duplicates
#'   minority-class rows up to majority class size -- keeps all data, no
#'   synthetic values, the most robust option when the minority class is very
#'   small), \code{"smote"} (generates synthetic minority-class rows by
#'   interpolating between nearest neighbors -- keeps all majority-class data,
#'   but requires at least \code{neighbors + 1}, 6 by default, minority-class
#'   samples in every resample; can fail under severe imbalance, in which case
#'   the failure is recorded rather than silent, see \code{tuning_failures} in
#'   the return value), or \code{"none"} (no balancing, useful for
#'   already-balanced data). All four options are recipe-level and therefore
#'   act identically on all four base learners (RF, XGB, ENET, KNN); an
#'   earlier engine-level \code{"class_weights"} mode was removed after
#'   empirical testing showed it had no measurable practical effect for RF
#'   and no native equivalent for ENET/KNN (see \code{.buildWorkflows()} for
#'   the full empirical detail).
#' @param apply_stability_filter Logical. Whether to filter features based on
#'   \code{min_fold_frequency} in the final biomarker table and plots (default \code{FALSE}).
#'   When \code{FALSE}, all features are retained; when \code{TRUE}, only features
#'   appearing in at least \code{min_fold_frequency} fraction of folds are included.
#' @param seed Integer. Random seed for reproducibility (default 42).
#' @param verbose Logical. Whether to print progress messages (default TRUE).
#' @param metric_cutoffs Named numeric vector. Optional quality filter for
#'   models based on performance metrics. Default is \code{NULL} (no filtering).
#' @param run_da Logical. Whether to run differential abundance analysis
#'   (default \code{TRUE}).
#' @param da_method Character. Differential abundance method to use.
#'   Options are \code{"wilcoxon"} (default), \code{"ancombc"}, or
#'   \code{"aldex2"}.
#'
#' @return A named list with the following elements:
#'   \itemize{
#'     \item \code{models}: Named list of fitted model objects and predictions.
#'     \item \code{metrics}: Data.frame summarising performance metrics.
#'     \item \code{importance}: List containing SHAP and permutation results.
#'     \item \code{plots}: List of ggplot objects.
#'     \item \code{selected_models}: Character vector of models used for
#'       interpretability after applying \code{metric_cutoffs}.
#'     \item \code{da_results}: Data.frame with differential abundance results.
#'     \item \code{model_consistency}: Inter-model agreement metrics.
#'     \item \code{shap_consistency}: Inter-fold SHAP stability metrics.
#'     \item \code{consensus_stability}: Fold-to-fold agreement of the consensus
#'       ranking next to that of each model (see
#'       \code{\link{evaluateConsensusStability}}). \code{NULL} when fewer than two
#'       models or two folds are available.
#'     \item \code{shap_linearity}: List with \code{by_model} and \code{by_taxon}
#'       tables describing linear and non-linear signatures (see
#'       \code{\link{evaluateShapLinearity}}).
#'     \item \code{metrics_per_fold}: Metrics of each model in each outer fold.
#'       F1 (\code{f_meas}) refers to \code{class_of_interest}. MCC and F1 can
#'       be undefined when a model predicts a single class; they are then
#'       reported as 0 and flagged in the \code{undefined} column.
#'     \item \code{feature_frequency}: Feature selection frequency across folds.
#'     \item \code{hyperparameter_stability}: Hyperparameter variance summary.
#'     \item \code{tuning_failures}: Data.frame logging every model/fold
#'       combination whose inner-loop tuning failed (columns \code{fold},
#'       \code{model}, \code{error}), with the real underlying error
#'       message. Empty (0 rows) if every model tuned successfully in
#'       every fold. See also the \code{n_folds_used}/\code{n_folds_total}
#'       columns added to the exported \verb{*_model_metrics.tsv} file,
#'       which record, per model, how many of the outer folds actually
#'       produced a usable fit.
#'     \item \code{run_info}: Data.frame (\code{type}, \code{item},
#'       \code{value}) with every argument used, including the seed, the number of
#'       samples and taxa, the R session and the package versions. Exported as
#'       \verb{*_run_info.tsv}.
#'   }
#'
#'   If every model fails to tune/evaluate in every single outer fold (total
#'   failure, e.g. \code{class_balance_method = "smote"} with a minority
#'   class too small for \code{step_smote()} to run at all), \code{RUMBLE()}
#'   stops with an informative error listing the captured per-fold failures,
#'   instead of returning a result list.
#'
#' @examples
#'   ps_path <- system.file("extdata",
#'                          "PRJEB38465_phyloseq_com_metadados_completos.rds",
#'                          package = "RUMBLE")
#'
#'   if (file.exists(ps_path)) {
#'     ps <- readRDS(ps_path)
#'
#'     results <- RUMBLE(
#'       input = ps,
#'       outcome_var = "ses",
#'       class_of_interest = "Low",
#'       tax_level = "Genus",
#'       project_name = "Demo_Analysis",
#'       output_dir = tempdir(),
#'       cv_folds = 2,
#'       grid_size = 2,
#'       shap_reps = 1,
#'       n_cores = 1,
#'       verbose = FALSE,
#'       outer_folds = 3,
#'       xgb_trees = 5,
#'       rf_trees = 5
#'     )
#'
#'     print(results$metrics)
#'   }
#'
#' @importFrom readr write_tsv
#' @importFrom ggplot2 ggsave
#' @export
RUMBLE <- function(input,
                   metadata = NULL,
                   outcome_var,
                   class_of_interest,
                   tax_level = NULL,
                   correlation_threshold = NULL,
                   project_name = "RUMBLE_analysis",
                   output_dir = NULL,
                   n_cores = 1L,
                   outer_folds = 5L,
                   cv_folds = 5L,
                   grid_size = 30L,
                   top_n = 20L,
                   shap_reps = 25L,
                   xgb_trees = 1000L,
                   rf_trees = 500L,
                   min_prevalence = 0.05,
                   min_abundance = 0.0001,
                   pseudocount = 1e-6,
                   min_fold_frequency = 0.7,
                   remove_unclassified = FALSE,
                   unclassified_patterns = "uncultured|unknown|unclassified",
                   class_balance_method = c("downsample", "upsample", "smote",
                                            "none"),
                   apply_stability_filter = FALSE,
                   seed = 42L,
                   verbose = TRUE,
                   shap_method = "dalex",
                   shap_model = "all",
                   models = "all",
                   metric_cutoffs = NULL,
                   run_da = TRUE,
                   da_method = c("wilcoxon", "ancombc", "aldex2"),
                   rf_tuning = c("wide", "narrow", "fixed"),
                   ensemble_inner = FALSE,
                   compute_train_shap = TRUE,
                   transform = c("clr", "log_std"),
                   xgb_tuning = c("wide", "adaptive")) {

  msg <- function(...) {
    if (verbose) message(...)
  }

  ## ==================================================================
  ## 0. EARLY VALIDATION & CLEANUP
  ## ==================================================================

  # Ensure parallel workers are cleaned up on exit, even in case of
  # error. This prevents zombie workers from lingering between RUMBLE()
  # calls, which can cause hangs.
  on.exit(future::plan("sequential"), add = TRUE)

  # Validate da_method parameter
  da_method <- match.arg(da_method)

  # Validate class_balance_method parameter
  class_balance_method <- match.arg(class_balance_method)

  # Validate rf_tuning, xgb_tuning, transform and the logical switches
  rf_tuning <- match.arg(rf_tuning)
  xgb_tuning <- match.arg(xgb_tuning)
  transform <- match.arg(transform)
  for (arg in c("ensemble_inner", "compute_train_shap")) {
    value <- get(arg)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      stop("'", arg, "' must be TRUE or FALSE.")
    }
  }

  # Validate shap_method ("exact" is a legacy alias of "dalex")
  shap_method <- match.arg(shap_method, c("dalex", "exact", "fast"))
  # "exact" is the pre-rename name of the DALEX option. It never enumerated
  # all feature coalitions (it averages over `repetitions` random feature
  # orderings), so it is kept only as a silent alias of "dalex" and results
  # are identical.
  if (identical(shap_method, "exact")) shap_method <- "dalex"

  # Early validation: Check if input is relative abundance when DA requires counts

  if (run_da && da_method != "wilcoxon") {
    if (is.matrix(input) || is.data.frame(input)) {
      input_check <- as.matrix(input)
      if (any(input_check > 0 & input_check < 1, na.rm = TRUE)) {
        stop("ANCOM-BC and ALDEx2 require raw integer counts, not relative abundances. ",
             "Your input contains values between 0 and 1. ",
             "Either provide raw counts or use da_method = 'wilcoxon'.")
      }
    }
  }

  # Validate shap_model parameter early
  valid_shap_model_keywords <- c("all", "consensus")
  if (!all(shap_model %in% valid_shap_model_keywords)) {
    # Will be validated after models are trained (against actual model names)
    shap_model_is_custom <- TRUE
  } else {
    shap_model_is_custom <- FALSE
  }

  # Validate 'models' parameter early. Unlike shap_model (whose valid custom
  # values depend on which models end up trained), the pool of algorithms
  # RUMBLE() knows how to build is fixed (.buildWorkflows() always
  # constructs all four specs), so this can be validated immediately rather
  # than deferred.
  all_available_models <- c("RF", "XGB", "ENET", "KNN")
  if (identical(models, "all")) {
    models <- all_available_models
  } else {
    if (length(models) == 0L || !is.character(models)) {
      stop("'models' must be \"all\" or a character vector naming a subset of: ",
           paste(all_available_models, collapse = ", "), ".")
    }
    invalid_models <- setdiff(models, all_available_models)
    if (length(invalid_models) > 0L) {
      stop("Invalid 'models' selection: ", paste(invalid_models, collapse = ", "),
           ". Available models: ", paste(all_available_models, collapse = ", "), ".")
    }
    models <- unique(models)
  }

  # Arguments as used, after validation; see 'run_info' in the return value
  run_args <- mget(setdiff(names(formals(RUMBLE)), c("input", "metadata", "outcome_var",
                                                     "class_of_interest")))

  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)

  ## ==================================================================
  ## 1. Data preparation
  ## ==================================================================
  msg("======================================================")
  msg("RUMBLE Pipeline: ", project_name)
  msg("======================================================")
  msg("[1/5] Preparing data...")

  prepared <- .prepareAnalysis(
    input = input, metadata = metadata, outcome_var = outcome_var,
    class_of_interest = class_of_interest, tax_level = tax_level,
    min_abundance = min_abundance, remove_unclassified = remove_unclassified,
    unclassified_patterns = unclassified_patterns, verbose = verbose
  )
  prep <- prepared$prep
  analysis_df <- prepared$analysis_df
  filtered_counts <- prepared$filtered_counts
  negative_class <- prepared$negative_class

  msg("Reordered factor levels: '", negative_class, "' (reference) vs '",
      class_of_interest, "' (class of interest)")
  msg("Target: '", outcome_var, "' (",
      negative_class, " vs ", class_of_interest, ")")
  msg("Samples for analysis: ", nrow(analysis_df))

  ## ==================================================================
  ## 1.5 Differential Abundance Analysis
  ## ==================================================================
  da_results <- NULL

  if (run_da) {
    msg("[1.5/5] Running differential abundance analysis (", da_method, ")...")

    da_results <- runDifferentialAbundance(
      counts = filtered_counts,
      metadata = prep$metadata,
      target_var = outcome_var,
      method = da_method,
      verbose = verbose
    )

    msg("Differential abundance analysis complete. Found ",
        nrow(da_results), " features.")
  } else {
    msg("Skipping differential abundance analysis (run_da = FALSE)")
  }

  ## ==================================================================
  ## 2. Nested Cross-Validation Setup
  ## ==================================================================
  msg("[2/5] Creating ", outer_folds, " outer folds for Nested CV...")
  outer_folds_obj <- .createOuterFolds(analysis_df, outcome_var, folds = outer_folds, seed = seed)

  ## ==================================================================
  ## 3 & 4. Train, Tune, and Evaluate across Folds
  ## ==================================================================
  msg("[3/5] & [4/5] Running Nested CV (Tuning and Evaluating)...")

  fold_results <- .runOuterFolds(
    outer_folds_obj, filtered_counts, outcome_var, models = models,
    min_prevalence = min_prevalence, min_abundance = min_abundance,
    transform = transform, pseudocount = pseudocount,
    class_balance_method = class_balance_method,
    correlation_threshold = correlation_threshold,
    xgb_trees = xgb_trees, rf_trees = rf_trees, grid_size = grid_size,
    cv_folds = cv_folds, rf_tuning = rf_tuning, xgb_tuning = xgb_tuning,
    ensemble_inner = ensemble_inner, n_cores = n_cores, seed = seed,
    verbose = verbose
  )

  ## ==================================================================
  ## 4.5 Aggregate Metrics and Apply Cutoffs
  ## ==================================================================
  run_info <- .runInfo(
    c(list(outcome_var = outcome_var, class_of_interest = class_of_interest), run_args),
    analysis_df, outcome_var, fold_results
  )

  msg("\nAggregating metrics across all ", outer_folds, " outer folds...")

  all_metrics <- .collectFoldMetrics(fold_results)

  # -------------------------------------------------------------------------
  # Per-model, per-fold tuning outcome (including complete failures). This
  # is what lets model_metrics.tsv show n_folds_used/n_folds_total instead
  # of a model that failed in some (or all) outer folds silently collapsing
  # into an aggregate that looks the same as a model that succeeded in
  # every fold -- see .tuneModels()/res$tuning_failures below and the
  # 14/09 forced-imbalance test that first surfaced this (XGB succeeding in
  # only 1 of 3 outer folds, indistinguishable from a real 3-fold average).
  # -------------------------------------------------------------------------
  model_fold_status <- purrr::map_dfr(fold_results, function(res) {
    purrr::imap_dfr(res$tuned, function(obj, name) {
      data.frame(model = name, fold = res$fold_id, tuning_ok = !is.null(obj),
                stringsAsFactors = FALSE)
    })
  })

  # Real per-failure diagnostics (fold, model, underlying error message from
  # the engine/tune_grid() itself, not just the generic
  # "No results are available" message tune::select_best() raises).
  all_tuning_failures <- .collectTuningFailures(fold_results)

  # -------------------------------------------------------------------------
  # Guard: every model failed to tune/evaluate in every single outer fold.
  # Without this, all_metrics is a genuinely empty tibble (no "model"/
  # ".metric" columns at all, since nothing was ever bound into it), and the
  # dplyr::group_by(model, .metric) below fails with an opaque internal
  # error ("Column `model` is not found") that gives no hint this was a
  # total tuning/evaluation failure rather than a code bug. This branch is
  # additive only: it changes nothing for any run in which at least one
  # model produced metrics in at least one fold (the case for every result
  # used in the manuscript so far), and only replaces a confusing crash
  # with an informative one for the previously-uncovered total-failure
  # case. Surfaced by the 15/09 commit3 severe-imbalance test (SMOTE with
  # too few minority-class samples for step_smote() to run, for any model,
  # in any fold).
  # -------------------------------------------------------------------------
  if (nrow(all_metrics) == 0) {
    failure_detail <- if (nrow(all_tuning_failures) > 0) {
      paste(utils::capture.output(print(all_tuning_failures)), collapse = "\n")
    } else {
      "(nenhum detalhe de falha foi capturado; verifique os warnings/mensagens acima)"
    }
    stop(
      "RUMBLE(): nenhum modelo produziu metricas validas em nenhum outer fold ",
      "(falha total de tuning/avaliacao). Isso costuma indicar que o ",
      "class_balance_method escolhido (ex.: \"smote\") nao e' viavel para o ",
      "tamanho/desbalanceamento da amostra fornecida (classe minoritaria ",
      "pequena demais). Falhas capturadas por fold/modelo:\n", failure_detail,
      call. = FALSE
    )
  }

  # Calculate mean and SD of metrics across outer test folds
  metrics_summary <- all_metrics %>%
    dplyr::group_by(model, .metric) %>%
    dplyr::summarize(
      mean_estimate = mean(.estimate, na.rm = TRUE),
      sd_estimate = sd(.estimate, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::rename(Metric = .metric, Mean = mean_estimate, SD = sd_estimate)

  # Extract hyperparameters from each fold for full transparency
  best_hyperparameters <- purrr::map_dfr(fold_results, function(res) {
    purrr::map_dfr(names(res$tuned), function(name) {
      obj <- res$tuned[[name]]
      if (is.null(obj) || is.null(obj$best_params)) return(NULL)
      obj$best_params %>%
        dplyr::select(-dplyr::any_of(".config")) %>%
        dplyr::mutate(dplyr::across(dplyr::everything(), as.character)) %>%
        tidyr::pivot_longer(cols = dplyr::everything(),
                            names_to = "Parameter", values_to = "Value") %>%
        dplyr::mutate(Model = name, Fold = res$fold_id) %>%
        dplyr::select(Model, Fold, Parameter, Value)
    })
  })

  # Apply metric_cutoffs based on AVERAGE performance across K-Folds
  models_to_keep <- unique(metrics_summary$model)

  if (!is.null(metric_cutoffs)) {
    msg("Applying metric cutoffs (based on outer folds average)...")
    msg("Cutoff thresholds: ", paste(names(metric_cutoffs), "=", metric_cutoffs, collapse = ", "))

    metrics_for_filter <- metrics_summary %>%
      dplyr::select(model, Metric, Mean) %>%
      tidyr::pivot_wider(names_from = Metric, values_from = Mean)

    models_to_keep <- character(0)
    for (model_name in unique(metrics_summary$model)) {
      model_metrics <- metrics_for_filter[metrics_for_filter$model == model_name, ]
      passes_all_cutoffs <- TRUE

      for (metric_name in names(metric_cutoffs)) {
        if (metric_name %in% colnames(model_metrics)) {
          metric_value <- model_metrics[[metric_name]]
          cutoff_value <- metric_cutoffs[[metric_name]]

          if (is.na(metric_value) || metric_value < cutoff_value) {
            msg("  Model '", model_name, "' failed cutoff for ", metric_name,
                ": ", round(metric_value, 3), " < ", cutoff_value)
            passes_all_cutoffs <- FALSE
            break
          }
        }
      }

      if (passes_all_cutoffs) {
        models_to_keep <- c(models_to_keep, model_name)
        msg("  Model '", model_name, "' passed all cutoffs")
      }
    }

    if (length(models_to_keep) == 0) {
      stop("All models were filtered out by metric_cutoffs. Consider relaxing the thresholds.")
    }
  }

  selected_shap_models <- models_to_keep

  # Validate custom shap_model names against actual trained models
  if (shap_model_is_custom) {
    invalid_models <- setdiff(shap_model, selected_shap_models)
    if (length(invalid_models) > 0) {
      stop("Invalid 'shap_model' selection: ",
           paste(invalid_models, collapse = ", "),
           ". Available models: ", paste(selected_shap_models, collapse = ", "))
    }
  }

  ## ==================================================================
  ## 5. Interpretability (SHAP)
  ## ==================================================================
  # The test-set signature is the primary consensus source and is always
  # computed. The train-set signature (compute_train_shap) is kept for
  # audit/debugging and for the magnitude stability diagnostic.
  compute_train <- compute_train_shap
  compute_test  <- TRUE

  msg("[5/5] Computing feature importance (SHAP)...")

  fold_importances <- purrr::map(fold_results, function(res) {
    fold_name <- paste0("Fold_", res$fold_id)
    msg("  -> Processing ", fold_name)

    explainable_models <- res$models[names(res$models) %in% selected_shap_models]
    if (length(explainable_models) == 0) return(NULL)

    # Explainers created on Training data
    explainers <- createExplainers(
      explainable_models, res$train_data, outcome_var,
      class_of_interest = class_of_interest,
      verbose = verbose
    )

    #%% [ORIGINAL -- pre-commit1] Per-fold model_weights removed: it used
    #%% the current fold's bal_accuracy/roc_auc (not the MCC aggregated
    #%% across outer folds), without the w_min documented in Equation 5,
    #%% and it only fed the dead global_importance field of
    #%% computeFeatureImportance() -- it never reached the consensus
    #%% tables reported in the manuscript. The only performance-weighting
    #%% mechanism now is global_weights (Section 5.5 below), which
    #%% faithfully implements Equation 5.
    #%%
    #%% model_weights <- purrr::map_dbl(explainable_models, function(mod) {
    #%%   metrics_df <- mod$metrics
    #%%   bal_acc_row <- metrics_df[metrics_df$.metric == "bal_accuracy", ]
    #%%   if (nrow(bal_acc_row) > 0 && !is.na(bal_acc_row$.estimate[1])) return(bal_acc_row$.estimate[1])
    #%%   auc_row <- metrics_df[metrics_df$.metric == "roc_auc", ]
    #%%   if (nrow(auc_row) > 0 && !is.na(auc_row$.estimate[1])) return(auc_row$.estimate[1])
    #%%   return(1.0)
    #%% })
    #%% model_weights <- pmax(model_weights, 0.01)
    #%% model_weights <- model_weights / sum(model_weights)

    imp_train <- NULL
    imp_test <- NULL

    # SHAP on Training set (optional)
    if (compute_train) {
      msg("    - Computing SHAP on Train set...")
      imp_train <- computeFeatureImportance(
        explainers, res$train_data, outcome_var,
        class_of_interest = class_of_interest, top_n = top_n,
        repetitions = shap_reps, n_cores = n_cores, shap_method = shap_method,
        verbose = FALSE
      )
    }
    if (!is.null(imp_train) && nrow(imp_train$shap_raw) > 0) {
      imp_train$shap_raw$fold <- res$fold_id
    }

    msg("    - Computing SHAP on Test set...")
    imp_test <- computeFeatureImportance(
      explainers, res$test_data, outcome_var,
      class_of_interest = class_of_interest, top_n = top_n,
      repetitions = shap_reps, n_cores = n_cores, shap_method = shap_method,
      verbose = FALSE
    )
    if (!is.null(imp_test) && nrow(imp_test$shap_raw) > 0) {
      imp_test$shap_raw$fold <- res$fold_id
      imp_test$permutation_raw$fold <- res$fold_id
      imp_test$permutation_top$fold <- res$fold_id
    }

    list(train = imp_train, test = imp_test)
  })

  fold_importances <- fold_importances[!vapply(fold_importances, is.null, logical(1L))]

  ## ==================================================================
  ## 5.5 Consolidate and Summarize Explainability
  ## ==================================================================

  # Consolidate raw SHAP data across folds
  all_shap_raw_train <- purrr::map_dfr(fold_importances, ~ .x$train$shap_raw)
  all_shap_raw_test  <- purrr::map_dfr(fold_importances, ~ .x$test$shap_raw)
  # Determine primary SHAP source for consensus
  primary_shap <- if (compute_test && nrow(all_shap_raw_test) > 0) {
    all_shap_raw_test
  } else {
    all_shap_raw_train
  }

  # SAFETY GATE
  if (nrow(primary_shap) == 0 || !"model" %in% colnames(primary_shap)) {
    msg("  [WARNING] SHAP signatures are empty. Models may have learned nothing.")
    model_consistency <- NULL
    selected_shap_models <- character(0)
    feature_frequency <- data.frame()

    importance <- list(
      permutation_raw = data.frame(),
      permutation_top = data.frame(),
      shap_raw_test = data.frame(),
      shap_raw_train = data.frame(),
      shap_top = list(spearman = data.frame()),
      global_importance_test = list(spearman = data.frame()),
      global_importance_train = list(spearman = data.frame())
    )
  } else {

    # =========================================================================
    # A. MODEL-SPECIFIC SUMMARY (Based on primary SHAP source)
    # =========================================================================
    shap_model_summary <- primary_shap %>%
      dplyr::group_by(model, variable) %>%
      dplyr::summarize(
        mean_abs_contribution = mean(abs(contribution), na.rm = TRUE),
        sd_abs_contribution = sd(abs(contribution), na.rm = TRUE),
        SHAP_Rho = .compute_direction_internal(feature_value, contribution),
        .groups = "drop"
      ) %>%
      dplyr::group_by(model) %>%
      dplyr::arrange(model, dplyr::desc(mean_abs_contribution))

    top_shap_spearman_aggregated <- shap_model_summary %>%
      dplyr::group_by(model) %>%
      dplyr::slice_head(n = top_n) %>%
      dplyr::ungroup()

    # =========================================================================
    # B. WEIGHTED CONSENSUS SUMMARY
    # =========================================================================
    global_weights <- metrics_summary %>%
      dplyr::filter(Metric == "mcc") %>%
      dplyr::select(model, Mean) %>%
      tibble::deframe()

    if (length(global_weights) == 0 || any(is.na(global_weights))) {
      global_weights <- metrics_summary %>%
        dplyr::filter(Metric == "roc_auc") %>%
        dplyr::select(model, Mean) %>%
        tibble::deframe()
    }
    if (length(global_weights) == 0) {
      global_weights <- stats::setNames(rep(1, length(selected_shap_models)), selected_shap_models)
    }

    global_weights <- pmax(global_weights, 0.01)
    global_weights <- global_weights / sum(global_weights)

    # -------------------------------------------------------------------------
    # B.1 FEATURE SELECTION FREQUENCY (Inter-Folds)
    # -------------------------------------------------------------------------
    msg("Calculating feature selection frequency across folds...")

    feature_frequency <- calculateFeatureFrequency(
      primary_shap, top_n = top_n, n_folds = outer_folds, min_fold_frequency = min_fold_frequency
    )

    # Filter features by min_fold_frequency
    stable_features <- feature_frequency$variable[
      feature_frequency$fold_frequency >= min_fold_frequency
    ]

    msg("  Features passing min_fold_frequency (", min_fold_frequency * 100, "%): ",
        length(stable_features), " / ", nrow(feature_frequency))

    # ---------------------------------------------------------------
    # min_fold_frequency is defined over model x fold evaluations (see
    # calculateFeatureFrequency()), not over outer_folds alone: with M
    # models admitted by metric_cutoffs and outer_folds folds, the only
    # frequencies a feature can actually take are multiples of
    # 1 / (M * outer_folds). A requested min_fold_frequency that is not
    # one of those multiples is silently rounded down in effect (a feature
    # needs ceiling(min_fold_frequency * M * outer_folds) evaluations to
    # pass). This generalizes the fix requested for the specific case of
    # outer_folds = 3, where 0.7 was mistakenly read as "70% of folds"
    # instead of "70% of model x fold evaluations".
    #
    # Gated behind apply_stability_filter: min_fold_frequency only
    # affects the reported results when the filter is actually enabled
    # (see the analogous isTRUE(apply_stability_filter) gate further
    # below, where the filter is applied to primary_global_importance).
    # With apply_stability_filter = FALSE (the default), min_fold_frequency
    # is not used to prune anything, so warning about its reachability
    # unconditionally would print noise for the common case of users who
    # never touch the stability filter at all.
    # ---------------------------------------------------------------
    if (isTRUE(apply_stability_filter) &&
        nrow(feature_frequency) > 0 && "total_possible_evaluations" %in% colnames(feature_frequency)) {
      total_evals <- feature_frequency$total_possible_evaluations[1]
      if (total_evals > 0) {
        step <- 1 / total_evals
        nearest_reachable <- floor((min_fold_frequency + 1e-9) / step) * step
        if (abs(nearest_reachable - min_fold_frequency) > 1e-9) {
          msg("  NOTE: min_fold_frequency = ", min_fold_frequency,
              " is not an exact multiple of 1/", total_evals,
              " (", total_evals, " model x fold evaluations in this run). ",
              "The nearest reachable threshold at or below the requested value is ",
              round(nearest_reachable, 4), " (i.e., a feature must appear in at least ",
              ceiling(min_fold_frequency * total_evals), " of ", total_evals,
              " model x fold evaluations to pass).")
        }
      }
    }

    # -------------------------------------------------------------------------
    # B.2 CONSENSUS FROM TEST (Gold Standard)
    # -------------------------------------------------------------------------
    if (compute_test && nrow(all_shap_raw_test) > 0) {

      # Step 1: Intra-Model Normalization
      all_shap_weighted_test <- all_shap_raw_test %>%
        dplyr::group_by(model) %>%
        dplyr::mutate(
          abs_contribution = abs(contribution),
          # Min-Max Scaling (rescales the absolute SHAP values of all models onto a common 0-1 scale)
          scaled_abs_contribution = (abs_contribution - min(abs_contribution, na.rm = TRUE)) /
            (max(abs_contribution, na.rm = TRUE) - min(abs_contribution, na.rm = TRUE) + 1e-9),
          weight = global_weights[model]
        ) %>%
        dplyr::ungroup()

      # Step 2: Weighted Inter-Model Consensus
      global_importance_spearman_aggregated_test <- all_shap_weighted_test %>%
        dplyr::group_by(variable) %>%
        dplyr::summarise(
          # Uses the scaled variable here!
          mean_abs_contribution = stats::weighted.mean(scaled_abs_contribution, w = weight, na.rm = TRUE),
          #%% [ORIGINAL -- pre-commit1] SHAP_Rho = .compute_direction_internal(feature_value, contribution),
          #%% Unweighted: the direction metric ignored the MCC weight that
          #%% already weighted the magnitude alongside it (line above),
          #%% breaking Equation 5 of the manuscript, which defines a
          #%% single MCC-based weighting scheme applied to the consensus.
          # Computes direction on-the-fly from the original vectors, now
          # weighted by the same `weight` (MCC-based, Eq. 5) used for the magnitude
          SHAP_Rho = .compute_direction_internal(feature_value, contribution, weight = weight),
          n_models  = dplyr::n_distinct(model),
          n_folds   = dplyr::n_distinct(fold),
          .groups   = "drop"
        ) %>%
        dplyr::left_join(
          feature_frequency[, c("variable", "fold_frequency", "n_folds_present", "is_stable")],
          by = "variable"
        ) %>%
        dplyr::arrange(dplyr::desc(mean_abs_contribution))

    } else {
      global_importance_spearman_aggregated_test <- data.frame()
    }

    # -------------------------------------------------------------------------
    # B.3 CONSENSUS FROM TRAIN (Audit / Debugging)
    # -------------------------------------------------------------------------
    if (compute_train && nrow(all_shap_raw_train) > 0) {

      # Step 1: Intra-Model Normalization, replicated for the Training set
      all_shap_weighted_train <- all_shap_raw_train %>%
        dplyr::group_by(model) %>%
        dplyr::mutate(
          abs_contribution = abs(contribution),
          scaled_abs_contribution = (abs_contribution - min(abs_contribution, na.rm = TRUE)) /
            (max(abs_contribution, na.rm = TRUE) - min(abs_contribution, na.rm = TRUE) + 1e-9),
          weight = global_weights[model]
        ) %>%
        dplyr::ungroup()

      # Step 2: Weighted Inter-Model Consensus for the Training set
      global_importance_spearman_aggregated_train <- all_shap_weighted_train %>%
        dplyr::group_by(variable) %>%
        dplyr::summarise(
          # Uses the scaled variable here as well!
          mean_abs_contribution = stats::weighted.mean(scaled_abs_contribution, w = weight, na.rm = TRUE),
          #%% [ORIGINAL -- pre-commit1] SHAP_Rho = .compute_direction_internal(feature_value, contribution),
          #%% Same fix as the test block above: direction is now weighted
          #%% by the MCC-based `weight` (Eq. 5), consistent with the
          #%% magnitude on the previous line.
          SHAP_Rho = .compute_direction_internal(feature_value, contribution, weight = weight),
          n_models  = dplyr::n_distinct(model),
          n_folds   = dplyr::n_distinct(fold),
          .groups   = "drop"
        ) %>%
        dplyr::left_join(
          feature_frequency[, c("variable", "fold_frequency", "n_folds_present", "is_stable")],
          by = "variable"
        ) %>%
        dplyr::arrange(dplyr::desc(mean_abs_contribution))

    } else {
      global_importance_spearman_aggregated_train <- data.frame()
    }

    # =========================================================================
    # FINAL PACKAGING
    # =========================================================================
    importance <- list(
      permutation_raw = if (compute_test) purrr::map_dfr(fold_importances, ~ .x$test$permutation_raw) else data.frame(),

      permutation_top = if (compute_test) {
        purrr::map_dfr(fold_importances, ~ .x$test$permutation_top) %>%
          dplyr::group_by(model, variable) %>%
          # 1. Computes the mean raw delta loss across folds
          dplyr::summarize(mean_delta_loss = mean(mean_delta_loss, na.rm = TRUE), .groups = "drop") %>%
          # 2. Groups by model to apply Min-Max Scaling
          dplyr::group_by(model) %>%
          dplyr::mutate(
            # Normalizes the scale (0 to 1) to ensure a fair inter-model comparison
            mean_delta_loss = (mean_delta_loss - min(mean_delta_loss, na.rm = TRUE)) /
              (max(mean_delta_loss, na.rm = TRUE) - min(mean_delta_loss, na.rm = TRUE) + 1e-9)
          ) %>%
          dplyr::ungroup() %>%
          dplyr::arrange(model, dplyr::desc(mean_delta_loss))
      } else { data.frame() },

      shap_raw_test = all_shap_raw_test,
      shap_raw_train = all_shap_raw_train,
      shap_top = list(spearman = top_shap_spearman_aggregated),
      global_importance_test = list(spearman = global_importance_spearman_aggregated_test),
      global_importance_train = list(spearman = global_importance_spearman_aggregated_train)
    )
  }

  # ==================================================================
  # SHAP CONSISTENCY (Inter-Folds)
  # ==================================================================
  msg("Calculating SHAP signature consistency across folds...")

  shap_consistency <- if (nrow(primary_shap) > 0 && "fold" %in% colnames(primary_shap)) {
    .calculateShapConsistency(primary_shap, top_n = top_n)
  } else {
    data.frame(model = character(0), mean_spearman = numeric(0), mean_jaccard_top20 = numeric(0))
  }

  # Is the consensus ranking more reproducible across folds than each model's
  # own ranking? And is each taxon's effect carried by the linear model, by the
  # non-linear ones, or by both?
  consensus_stability <- NULL
  shap_linearity <- NULL
  if (nrow(primary_shap) > 0 && all(c("model", "fold") %in% colnames(primary_shap))) {
    consensus_stability <- evaluateConsensusStability(
      primary_shap, model_weights = global_weights, top_n = top_n
    )
    shap_linearity <- evaluateShapLinearity(primary_shap, top_n = top_n)
  }

  # C. CONSOLIDATE MODELS FOR PLOTTING (Out-of-Fold)
  final_models_consolidated <- purrr::map(
    stats::setNames(unique(all_metrics$model), unique(all_metrics$model)),
    function(model_name) {
      combined_preds <- purrr::map_dfr(fold_results, function(res) {
        if (model_name %in% names(res$models)) {
          preds <- res$models[[model_name]]$predictions
          preds$fold <- res$fold_id
          return(preds)
        }
        return(NULL)
      })
      formatted_metrics <- metrics_summary %>%
        dplyr::filter(model == model_name) %>%
        dplyr::transmute(.metric = Metric, .estimate = Mean)

      list(predictions = combined_preds, metrics = formatted_metrics)
    }
  )

  # Inner loop CV metrics
  cv_metrics_summary <- purrr::map_dfr(fold_results, function(res) {
    purrr::map_dfr(names(res$tuned), function(name) {
      obj <- res$tuned[[name]]
      if (is.null(obj) || !inherits(obj$tuning_results, "tune_results")) return(NULL)

      # 1. Isolates the ID of the configuration that actually won the tuning
      best_config_id <- obj$best_params$.config[1]

      tune::collect_metrics(obj$tuning_results) %>%
        # 2. STRICT FILTER: keeps only the metrics tied to the winning hyperparameters
        dplyr::filter(.config == best_config_id) %>%
        dplyr::select(.metric, mean, std_err) %>%
        dplyr::rename(Metric = .metric, CV_Mean = mean, CV_StdErr = std_err) %>%
        dplyr::mutate(Model = name, Fold = res$fold_id) %>%
        dplyr::select(Model, Fold, Metric, CV_Mean, CV_StdErr)
    })
  })

  # Inter-Model Consistency
  msg("Evaluating Inter-Model Consistency (Jaccard & Spearman)...")
  model_consistency <- if (nrow(primary_shap) > 0) {
    evaluateInterModelConsistency(primary_shap, top_n_jaccard = top_n)
  } else {
    NULL
  }

  # Hyperparameter Stability Summary
  hyperparameter_stability <- .summarizeHyperparameterStability(best_hyperparameters)

  ## ==================================================================
  ## Plot and Table Generation
  ## ==================================================================
  msg("Generating plots based on consolidated out-of-fold data...")

  plot_filtered_counts <- filtered_counts
  plot_metadata <- prep$metadata

  # Determine primary importance for plotting
  primary_global_importance <- if (nrow(importance$global_importance_test$spearman) > 0) {
    importance$global_importance_test$spearman
  } else {
    importance$global_importance_train$spearman
  }

  if (isTRUE(apply_stability_filter) && "is_stable" %in% colnames(primary_global_importance)) {
    n_before <- nrow(primary_global_importance)
    primary_global_importance <- primary_global_importance %>%
      dplyr::filter(is_stable)
    msg("Stability filter ON: retained ", nrow(primary_global_importance),
        " / ", n_before, " features (fold_frequency >= ", min_fold_frequency, ")")
  }

  # Integrated biomarker table (primary)
  integrated_table_consensus <- if (nrow(primary_global_importance) > 0) {
    getIntegratedBiomarkerTable(
      filtered_counts = plot_filtered_counts,
      metadata = plot_metadata,
      global_importance = primary_global_importance,
      target_var = outcome_var,
      top_n = top_n,
      class_of_interest = class_of_interest,
      negative_class = negative_class,
      da_results = da_results,
      metric_name = "Spearman",
      min_abundance = min_abundance
    )
  } else {
    data.frame()
  }

  # Model-specific plots
  if (length(shap_model) == 1L && identical(shap_model, "all")) {
    shap_models_to_plot <- selected_shap_models
  } else if (length(shap_model) == 1L && identical(shap_model, "consensus")) {
    shap_models_to_plot <- character(0)
  } else {
    shap_models_to_plot <- intersect(shap_model, selected_shap_models)
  }

  model_specific_plots <- list(
    shap_spearman = setNames(vector("list", length(shap_models_to_plot)), shap_models_to_plot),
    shap_beeswarm = setNames(vector("list", length(shap_models_to_plot)), shap_models_to_plot),
    shap_dependence = setNames(vector("list", length(shap_models_to_plot)), shap_models_to_plot),
    biomarker_integrated_spearman = setNames(vector("list", length(shap_models_to_plot)), shap_models_to_plot)
  )

  if (length(shap_models_to_plot) > 0L && nrow(primary_global_importance) > 0) {
    for (model_name in shap_models_to_plot) {
      model_specific_plots$shap_spearman[[model_name]] <- plotShapGlobal(
        importance$shap_top$spearman, outcome_var,
        class_of_interest = class_of_interest, negative_class = negative_class,
        top_n = top_n, metric_name = "Spearman", model = model_name
      )
      model_specific_plots$shap_beeswarm[[model_name]] <- plotShapBeeswarm(
        primary_shap, prediction_data = NULL, target_var = outcome_var,
        top_n = top_n, model = model_name
      )
      model_specific_plots$shap_dependence[[model_name]] <- plotShapDependence(
        primary_shap, top_n = top_n, model = model_name, transform = transform
      )
      model_specific_plots$biomarker_integrated_spearman[[model_name]] <- plotBiomarkerIntegrated(
        filtered_counts = plot_filtered_counts, metadata = plot_metadata,
        global_importance = importance$shap_top$spearman, target_var = outcome_var,
        top_n = top_n, class_of_interest = class_of_interest, negative_class = negative_class,
        da_results = da_results, metric_name = "Spearman", min_abundance = min_abundance, model = model_name
      )
    }
  }

  # Build main plots list
  plots <- list(
    metrics   = plotMetricsComparison(final_models_consolidated, fold_metrics = all_metrics),
    roc       = plotRocCurves(final_models_consolidated, outcome_var),
    cm        = plotConfusionMatrices(final_models_consolidated, outcome_var),
    oof_density = plotOOFDensity(final_models_consolidated, outcome_var),
    shap_spearman = if (nrow(primary_global_importance) > 0) {
      plotShapGlobal(
        primary_global_importance, outcome_var,
        class_of_interest = class_of_interest, negative_class = negative_class,
        top_n = top_n, metric_name = "Spearman"
      )
    } else { NULL },
    shap_beeswarm = if (nrow(primary_shap) > 0) {
      plotShapBeeswarm(
        primary_shap, prediction_data = NULL, target_var = outcome_var, top_n = top_n
      )
    } else { NULL },
    shap_dependence = if (nrow(primary_shap) > 0) {
      plotShapDependence(primary_shap, top_n = top_n, transform = transform)
    } else { NULL },
    shap_prevalence = if (nrow(primary_global_importance) > 0) {
      plotTaxaPrevalence(
        filtered_counts = plot_filtered_counts, metadata = plot_metadata,
        global_importance = primary_global_importance, target_var = outcome_var,
        min_abundance = min_abundance, top_n = top_n
      )
    } else { NULL },
    biomarker_integrated_spearman = if (nrow(primary_global_importance) > 0) {
      plotBiomarkerIntegrated(
        filtered_counts = plot_filtered_counts, metadata = plot_metadata,
        global_importance = primary_global_importance, target_var = outcome_var,
        top_n = top_n, class_of_interest = class_of_interest, negative_class = negative_class,
        da_results = da_results, metric_name = "Spearman", min_abundance = min_abundance
      )
    } else { NULL },
    shap_vs_permutation = if (nrow(primary_global_importance) > 0 && nrow(importance$permutation_top) > 0) {
      plotSHAPvsPermutation(primary_global_importance, importance$permutation_top, feature_frequency)
    } else { NULL },
    model_specific = model_specific_plots
  )

  metrics_summary_table <- summariseMetrics(final_models_consolidated)

  # -------------------------------------------------------------------------
  # Attach fold-reliability columns to the exported metrics table, and make
  # a model that failed to tune in EVERY outer fold show up as an explicit
  # row (NA metrics) instead of not appearing at all. This is done here,
  # after final_models_consolidated/metrics_summary/global_weights have
  # already been computed from the original (narrower) tables above, so
  # this enrichment cannot perturb any of that upstream logic (in
  # particular the mcc-based consensus weighting, which would break if fed
  # an unexpected NA).
  # -------------------------------------------------------------------------
  fold_counts <- model_fold_status %>%
    dplyr::group_by(model) %>%
    dplyr::summarize(
      n_folds_used  = sum(tuning_ok),
      n_folds_total = dplyr::n(),
      .groups = "drop"
    )

  missing_models <- setdiff(fold_counts$model, metrics_summary_table$model)
  if (length(missing_models) > 0) {
    na_rows <- tibble::tibble(model = missing_models)
    for (col in setdiff(colnames(metrics_summary_table), "model")) {
      na_rows[[col]] <- NA_real_
    }
    metrics_summary_table <- dplyr::bind_rows(metrics_summary_table, na_rows)
  }

  # Folds in which MCC was defined, i.e. the model predicted both classes
  mcc_counts <- all_metrics %>%
    dplyr::filter(.metric == "mcc") %>%
    dplyr::group_by(model) %>%
    dplyr::summarize(n_folds_mcc_defined = sum(!undefined), .groups = "drop")

  metrics_summary_table <- metrics_summary_table %>%
    dplyr::left_join(fold_counts, by = "model") %>%
    dplyr::left_join(mcc_counts, by = "model")

  ## ==================================================================
  ## Export Files
  ## ==================================================================
  if (!is.null(output_dir)) {
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
    prefix <- file.path(output_dir, project_name)
    msg("Saving outputs to: ", output_dir)

    plot_names <- c("metrics", "roc", "cm", "oof_density",
                    "shap_spearman", "shap_beeswarm", "shap_dependence",
                    "shap_prevalence", "biomarker_integrated_spearman",
                    "shap_vs_permutation")

    plot_sizes <- list(
      metrics = c(8, 5), roc = c(8, 5), cm = c(10, 8),
      oof_density = c(10, 6), shap_spearman = c(9, 8),
      shap_beeswarm = c(10, 8), shap_dependence = c(12, 10),
      shap_prevalence = c(9, 8),
      biomarker_integrated_spearman = c(12, 9),
      shap_vs_permutation = c(9, 7)
    )

    for (pname in plot_names) {
      if (!is.null(plots[[pname]])) {
        sz <- plot_sizes[[pname]]
        ggplot2::ggsave(
          filename = paste0(prefix, "_", pname, ".png"),
          plot = plots[[pname]], width = sz[1L], height = sz[2L], dpi = 300
        )
      }
    }

    if (length(shap_models_to_plot) > 0L) {
      for (model_name in shap_models_to_plot) {
        model_slug <- gsub("[^A-Za-z0-9]+", "_", model_name)

        # 1. Saves the model's global SHAP bar plot
        if (!is.null(plots$model_specific$shap_spearman[[model_name]])) {
          ggplot2::ggsave(filename = paste0(prefix, "_", model_slug, "_shap_spearman.png"), plot = plots$model_specific$shap_spearman[[model_name]], width = 9, height = 8, dpi = 300)
        }

        # 2. Saves the model's beeswarm plot
        if (!is.null(plots$model_specific$shap_beeswarm[[model_name]])) {
          ggplot2::ggsave(filename = paste0(prefix, "_", model_slug, "_shap_beeswarm.png"), plot = plots$model_specific$shap_beeswarm[[model_name]], width = 10, height = 8, dpi = 300)
        }

        # 3. Saves the model's SHAP dependence plot
        if (!is.null(plots$model_specific$shap_dependence[[model_name]])) {
          ggplot2::ggsave(filename = paste0(prefix, "_", model_slug, "_shap_dependence.png"), plot = plots$model_specific$shap_dependence[[model_name]], width = 12, height = 10, dpi = 300)
        }

        # 4. FIX: saves the model's Integrated Biomarker Dashboard
        if (!is.null(plots$model_specific$biomarker_integrated_spearman[[model_name]])) {
          ggplot2::ggsave(filename = paste0(prefix, "_", model_slug, "_biomarker_integrated_spearman.png"), plot = plots$model_specific$biomarker_integrated_spearman[[model_name]], width = 12, height = 9, dpi = 300)
        }
      }
    }

    # =========================================================================
    # TSV EXPORTS
    # =========================================================================

    # 1. Sample-level Out-of-Fold (OOF) predictions
    # Version, seed and arguments, so that every table can be traced to the run
    readr::write_tsv(run_info, paste0(prefix, "_run_info.tsv"))

    msg("Exporting Out-of-Fold predictions...")
    oof_preds <- purrr::imap_dfr(final_models_consolidated, function(mod_data, model_name) {
      df <- mod_data$predictions
      df$model <- model_name
      return(df)
    })

    # Reordering columns for a cleaner, more readable layout
    oof_preds <- oof_preds %>%
      dplyr::select(sample_id, fold, model, !!rlang::sym(outcome_var), .pred_class, dplyr::starts_with(".pred_"))

    readr::write_tsv(oof_preds, paste0(prefix, "_oof_predictions.tsv"))
    # --- NEW BLOCK: AUTOMATED PREDICTIVE DIAGNOSTICS ---
    oof_diagnostics <- analyzeOOFPredictions(oof_preds, outcome_var)
    if (!is.null(oof_diagnostics)) {
      readr::write_tsv(oof_diagnostics$confidence, paste0(prefix, "_oof_confidence_summary.tsv"))
      if (nrow(oof_diagnostics$hard_samples) > 0) {
        readr::write_tsv(oof_diagnostics$hard_samples, paste0(prefix, "_oof_hard_samples.tsv"))
      }
    }
    # -------------------------------------------------------
    readr::write_tsv(metrics_summary_table, paste0(prefix, "_model_metrics.tsv"))
    readr::write_tsv(best_hyperparameters, paste0(prefix, "_best_hyperparameters.tsv"))
    readr::write_tsv(cv_metrics_summary, paste0(prefix, "_cv_metrics.tsv"))
    readr::write_tsv(all_metrics, paste0(prefix, "_model_metrics_per_fold.tsv"))
    if (nrow(all_tuning_failures) > 0) {
      msg("  [WARNING] ", nrow(all_tuning_failures), " model/fold tuning failure(s) recorded -- see ",
          basename(paste0(prefix, "_tuning_failures.tsv")))
      readr::write_tsv(all_tuning_failures, paste0(prefix, "_tuning_failures.tsv"))
    }

    # Unified Tabular Export: SHAP vs. Permutation
    if (nrow(primary_global_importance) > 0 && nrow(importance$permutation_top) > 0) {
      shap_vs_perm_df <- dplyr::inner_join(
        primary_global_importance %>% dplyr::rename(shap_importance = mean_abs_contribution),
        importance$permutation_top %>%
          dplyr::group_by(variable) %>%
          dplyr::summarize(perm_importance = mean(mean_delta_loss, na.rm = TRUE), .groups = "drop"),
        by = "variable"
      ) %>%
        dplyr::arrange(dplyr::desc(shap_importance), dplyr::desc(perm_importance))

      readr::write_tsv(shap_vs_perm_df, paste0(prefix, "_shap_vs_permutation.tsv"))
    }

    # 2. Hyperparameter Stability
    if (nrow(hyperparameter_stability) > 0) {
      readr::write_tsv(hyperparameter_stability, paste0(prefix, "_hyperparameter_stability.tsv"))
    }

    # 3. SHAP & Biomarkers (primary source)
    if (nrow(primary_global_importance) > 0) {
      readr::write_tsv(primary_global_importance, paste0(prefix, "_shap_global_consensus.tsv"))
      readr::write_tsv(integrated_table_consensus, paste0(prefix, "_integrated_biomarkers.tsv"))
    }
    if (nrow(importance$shap_top$spearman) > 0) {
      readr::write_tsv(importance$shap_top$spearman, paste0(prefix, "_shap_model_specific.tsv"))
    }
    if (nrow(importance$permutation_top) > 0) {
      readr::write_tsv(importance$permutation_top, paste0(prefix, "_permutation_top.tsv"))
    }

    # 4. Raw SHAP data
    if (nrow(all_shap_raw_test) > 0) {
      readr::write_tsv(all_shap_raw_test, paste0(prefix, "_shap_raw_TEST.tsv"))
    }
    if (nrow(all_shap_raw_train) > 0) {
      readr::write_tsv(all_shap_raw_train, paste0(prefix, "_shap_raw_TRAIN.tsv"))
    }
    # --- NEW BLOCK: SHAP MAGNITUDE STABILITY (STEP 4) ---
    if (nrow(all_shap_raw_train) > 0 && nrow(all_shap_raw_test) > 0) {
      shap_magnitude_stab <- evaluateShapMagnitudeStability(
        shap_raw_train = all_shap_raw_train,
        shap_raw_test = all_shap_raw_test,
        top_n = top_n
      )
      if (!is.null(shap_magnitude_stab)) {
        readr::write_tsv(shap_magnitude_stab, paste0(prefix, "_shap_magnitude_stability_top", top_n, ".tsv"))
      }
    }
    # ------------------------------------------------------------

    # 5. Consistency & Stability Metrics
    if (nrow(shap_consistency) > 0) {
      readr::write_tsv(shap_consistency, paste0(prefix, "_shap_stability_across_folds.tsv"))
    }
    if (!is.null(consensus_stability)) {
      readr::write_tsv(consensus_stability, paste0(prefix, "_consensus_stability.tsv"))
    }
    if (!is.null(shap_linearity)) {
      readr::write_tsv(shap_linearity$by_model, paste0(prefix, "_shap_linearity_by_model.tsv"))
      readr::write_tsv(shap_linearity$by_taxon, paste0(prefix, "_shap_linearity_by_taxon.tsv"))
    }
    if (!is.null(model_consistency)) {
      readr::write_tsv(model_consistency, paste0(prefix, "_inter_model_consistency.tsv"))
    }
    if (nrow(feature_frequency) > 0) {
      readr::write_tsv(feature_frequency, paste0(prefix, "_feature_selection_frequency.tsv"))
    }

    # 6. Differential Abundance
    if (run_da && !is.null(da_results) && nrow(integrated_table_consensus) > 0) {
      top_da_results <- da_results %>%
        dplyr::filter(Taxon %in% integrated_table_consensus$Taxon)
      readr::write_tsv(top_da_results, paste0(prefix, "_top_differential_abundance.tsv"))

      # Full DA table (mandatory supplementary file for submission)
      readr::write_tsv(da_results, paste0(prefix, "_full_differential_abundance.tsv"))
    }

    # 7. Cleaned and Aligned Data Matrices (Data Availability / Reproducibility)
    msg("Exporting cleaned data matrices (Data Availability)...")

    # 7.1 Filtered abundance matrix (Raw/Relative)
    readr::write_tsv(plot_filtered_counts %>% tibble::rownames_to_column("sample_id"),
                     paste0(prefix, "_filtered_counts.tsv"))

    # 7.2 Final aligned metadata (excluding samples that had NA in the outcome)
    readr::write_tsv(.metadataTable(plot_metadata),
                     paste0(prefix, "_aligned_metadata.tsv"))

    # 7.3 Global CLR matrix (computed without leakage, for use in PCoA, PERMANOVA, or network analyses in Python)
    global_clr <- .apply_clr(analysis_df, outcome_var, pseudocount = pseudocount) %>%
      dplyr::select(-!!rlang::sym(outcome_var)) %>%
      tibble::rownames_to_column("sample_id")
    readr::write_tsv(global_clr, paste0(prefix, "_global_clr_features.tsv"))

    # Build the publication-formatted tables
    outer_summary <- summarizeOuterCV(all_metrics)
    inner_summary <- summarizeInnerCV(cv_metrics_summary)

    if (!is.null(outer_summary)) {
      readr::write_tsv(outer_summary$publication_table, paste0(prefix, "_publication_outer_cv_consistency.tsv"))
      readr::write_tsv(outer_summary$raw_stats, paste0(prefix, "_raw_outer_cv_discrepancy.tsv"))
    }

    if (!is.null(inner_summary)) {
      readr::write_tsv(inner_summary$publication_table, paste0(prefix, "_publication_inner_cv_consistency.tsv"))
    }
    # --- NEW BLOCK: THE GENERALIZATION GAP ---
    if (!is.null(outer_summary) && !is.null(inner_summary)) {
      gap_summary <- evaluateGeneralizationGap(
        outer_raw = outer_summary$raw_stats,
        inner_raw = inner_summary$raw_stats
      )
      if (!is.null(gap_summary)) {
        msg("Exporting Generalization Gap (Predictive Overfitting) table...")
        readr::write_tsv(gap_summary, paste0(prefix, "_publication_generalization_gap.tsv"))
      }
    }
    # -----------------------------------------------------------
    # --- NEW BLOCK: CORE CONSENSUS BIOMARKERS (STEP 5) ---
    if (!is.null(importance$shap_top$spearman) && nrow(importance$shap_top$spearman) > 0) {
      core_consensus_res <- extractCoreConsensus(importance$shap_top$spearman, top_n = top_n)

      if (!is.null(core_consensus_res) && nrow(core_consensus_res$core_consensus) > 0) {
        msg("Exporting Core Consensus Biomarkers (Intersect across ", core_consensus_res$n_models, " models)...")
        # Persist the pool size alongside the consensus itself: a smaller
        # pool (e.g. one model dropped out of all folds) makes the
        # intersection easier to hit, so a bigger consensus is not
        # comparable across runs without knowing how many models fed it.
        core_consensus_export <- core_consensus_res$core_consensus
        core_consensus_export$n_models_in_pool <- core_consensus_res$n_models
        core_consensus_export$models_included <- if (is.null(core_consensus_res$models_included)) {
          NA_character_
        } else {
          core_consensus_res$models_included
        }
        readr::write_tsv(core_consensus_export, paste0(prefix, "_core_consensus_biomarkers.tsv"))
      } else {
        msg("No core consensus features found across all models in the top ", top_n, ".")
      }
    }
    # ------------------------------------------------------------

    # 8. Trained Model Objects and R Structures (Serialization)
    msg("Serializing trained models and objects to RDS...")

    # 8.1 Saves the consolidated outputs (OOF predictions, summary metrics, and generated plots)
    pipeline_outputs <- list(
      models = final_models_consolidated,
      metrics = metrics_summary,
      plots = plots,
      integrated_table = integrated_table_consensus
    )
    saveRDS(pipeline_outputs, paste0(prefix, "_pipeline_outputs.rds"))

    # 8.2 Saves the object holding the actual fitted models per fold (essential for inference/external validation)
    saveRDS(fold_results, paste0(prefix, "_trained_fold_models.rds"))

    msg("All outputs saved.")
  }

  msg("======================================================")
  msg("RUMBLE Pipeline complete (Nested CV Mode).")
  msg("======================================================")

  # Final return value of the RUMBLE function
  list(
    models              = final_models_consolidated,
    metrics             = metrics_summary,
    importance          = importance,
    cv_metrics          = cv_metrics_summary,
    hyperparameters     = best_hyperparameters,
    plots               = plots,
    selected_models     = selected_shap_models,
    model_consistency   = model_consistency,
    da_results          = da_results,
    integrated_table    = integrated_table_consensus,
    shap_consistency    = shap_consistency,
    consensus_stability = consensus_stability,
    shap_linearity      = shap_linearity,
    feature_frequency   = feature_frequency,
    hyperparameter_stability = hyperparameter_stability,
    metrics_per_fold    = all_metrics,
    tuning_failures     = all_tuning_failures,
    run_info            = run_info
  )
}

## ==================================================================
## Internal Helper Functions
## ==================================================================

#' Metadata as a plain table, one row per sample
#'
#' \code{prepareData()} keeps the \code{sample_data} class of phyloseq, and
#' \code{tibble::rownames_to_column()} takes the number of rows of that class
#' from its number of columns.
#' @noRd
.metadataTable <- function(metadata) {
  tibble::rownames_to_column(data.frame(metadata, check.names = FALSE), "sample_id")
}

#' Prepare the data of an analysis and order the classes
#'
#' Shared by \code{RUMBLE()}, \code{RUMBLE_negativeControl()} and
#' \code{evaluateSequencingDepth()}, so that all start from the same samples and
#' taxa. The class of interest becomes the second factor level.
#' @noRd
.prepareAnalysis <- function(input, metadata, outcome_var, class_of_interest,
                             tax_level = NULL, min_abundance = 0.0001,
                             remove_unclassified = FALSE,
                             unclassified_patterns = "uncultured|unknown|unclassified",
                             verbose = TRUE) {
  msg <- function(...) {
    if (verbose) message(...)
  }

  prep <- prepareData(
    input = input,
    metadata = metadata,
    tax_level = tax_level,
    min_prevalence = 0.0,
    min_abundance = min_abundance,
    remove_unclassified = remove_unclassified,
    unclassified_patterns = unclassified_patterns,
    verbose = verbose
  )

  # Store filtered_counts for later use in plotting and DA analysis
  filtered_counts <- prep$filtered_counts

  ## Build analysis data.frame
  if (!outcome_var %in% colnames(prep$metadata)) {
    stop("Variable '", outcome_var,
         "' not found in metadata. Available: ",
         paste(colnames(prep$metadata), collapse = ", "))
  }

  # Add outcome variable as a new column
  analysis_df <- prep$features
  analysis_df[[outcome_var]] <- prep$metadata[[outcome_var]]

  ## Remove samples with NA in outcome
  valid_idx <- !is.na(analysis_df[[outcome_var]])
  n_before <- nrow(analysis_df)

  analysis_df <- analysis_df[valid_idx, , drop = FALSE]
  filtered_counts <- filtered_counts[valid_idx, , drop = FALSE]
  prep$metadata <- prep$metadata[valid_idx, , drop = FALSE]

  n_after <- nrow(analysis_df)

  if (n_before > n_after) {
    msg("Removed ", n_before - n_after,
        " samples with NA in '", outcome_var, "'")
  }

  analysis_df[[outcome_var]] <- droplevels(
    as.factor(analysis_df[[outcome_var]])
  )

  lvls <- levels(analysis_df[[outcome_var]])
  if (length(lvls) != 2L) {
    stop("RUMBLE currently supports binary classification only. ",
         "Found ", length(lvls), " levels in '", outcome_var, "'.")
  }

  # Validate class_of_interest parameter
  if (missing(class_of_interest)) {
    stop("'class_of_interest' is required. Specify which class you want to study ",
         "(e.g., class_of_interest = 'CRC').")
  }

  if (!class_of_interest %in% lvls) {
    stop("'", class_of_interest, "' not found in '", outcome_var, "'. ",
         "Available classes: ", paste(lvls, collapse = ", "))
  }

  # Reorder factor levels to ensure class_of_interest is the second level
  negative_class <- lvls[lvls != class_of_interest]

  if (length(negative_class) != 1L) {
    stop("Expected exactly one negative class, but found ", length(negative_class), ".")
  }

  analysis_df[[outcome_var]] <- factor(
    analysis_df[[outcome_var]],
    levels = c(negative_class, class_of_interest)
  )

  prep$metadata[[outcome_var]] <- analysis_df[[outcome_var]]

  list(prep = prep, analysis_df = analysis_df, filtered_counts = filtered_counts,
       negative_class = negative_class)
}

#' Tune and evaluate the models in each outer fold
#'
#' Every step that depends on the samples (taxa filter, transformation, recipe
#' and tuning) uses only the training partition of the fold.
#' @noRd
.runOuterFolds <- function(outer_folds_obj, filtered_counts, outcome_var, models,
                           min_prevalence, min_abundance, transform, pseudocount,
                           class_balance_method, correlation_threshold, xgb_trees,
                           rf_trees, grid_size, cv_folds, rf_tuning, xgb_tuning,
                           ensemble_inner, n_cores, seed, verbose) {
  msg <- function(...) {
    if (verbose) message(...)
  }

  purrr::imap(outer_folds_obj$splits, function(split_obj, fold_idx) {
    fold_name <- paste0("Fold_", fold_idx)
    msg("\n=====================================")
    msg("  Processing ", fold_name)
    msg("=====================================")

    train_data <- rsample::training(split_obj)
    test_data  <- rsample::testing(split_obj)

    msg("  Train: ", nrow(train_data), " | Test: ", nrow(test_data))

    # ---------------------------------------------------------------
    #%% [ORIGINAL -- pre-commit1] CLR was applied BEFORE the intra-fold
    #%% prevalence filter, violating what Section 2.1.1 of the manuscript
    #%% promises. The per-sample geometric mean used in the CLR included
    #%% taxa that would be discarded immediately afterward by the filter.
    #%%
    #%% # ---------------------------------------------------------------
    #%% # STRICT SEPARATION: CLR applied intra-fold to avoid Data Leakage criticism
    #%% # ---------------------------------------------------------------
    #%% train_data <- .apply_clr(train_data, outcome_var, pseudocount = 1e-6)
    #%% test_data  <- .apply_clr(test_data, outcome_var, pseudocount = 1e-6)
    #%% # ---------------------------------------------------------------
    #%% # STRICT ANTI-LEAKAGE FILTER: Dynamic Prevalence based on Train only
    #%% # ---------------------------------------------------------------
    #%% train_ids <- rownames(train_data)
    #%% train_counts <- filtered_counts[rownames(filtered_counts) %in% train_ids, , drop = FALSE]
    #%% train_depths <- rowSums(train_counts)
    #%% train_depths[train_depths == 0] <- 1
    #%% train_rel <- sweep(train_counts, 1, train_depths, "/")
    #%% prev_train <- colMeans(train_rel > min_abundance)
    #%% valid_taxa <- names(prev_train)[prev_train >= min_prevalence]
    #%% cols_to_keep <- c(valid_taxa, outcome_var)
    #%% train_data_filtered <- train_data[, colnames(train_data) %in% cols_to_keep, drop = FALSE]
    #%% test_data_filtered  <- test_data[, colnames(test_data) %in% cols_to_keep, drop = FALSE]
    # ---------------------------------------------------------------
    # STRICT ANTI-LEAKAGE FILTER: Dynamic Prevalence based on Train only
    # Executed BEFORE the CLR (post-submission fix): Section 2.1.1 of the
    # manuscript promises that the CLR operates only on taxa that survive
    # the intra-fold prevalence filter. Before this fix, the CLR was
    # computed on the full (pre-filter) table, causing the per-sample
    # log-geometric-mean to include taxa that would be discarded next --
    # inconsistent with both the text and the anti-leakage design.
    # ---------------------------------------------------------------
    train_ids <- rownames(train_data)
    train_counts <- filtered_counts[rownames(filtered_counts) %in% train_ids, , drop = FALSE]

    # Calculate relative abundance internally for prevalence assessment
    train_depths <- rowSums(train_counts)
    train_depths[train_depths == 0] <- 1
    train_rel <- sweep(train_counts, 1, train_depths, "/")

    # Calculate prevalence looking only at Training data
    prev_train <- colMeans(train_rel > min_abundance)
    valid_taxa <- names(prev_train)[prev_train >= min_prevalence]

    # Keep only validated taxa + target variable (still pre-CLR here)
    cols_to_keep <- c(valid_taxa, outcome_var)

    train_data_filtered <- train_data[, colnames(train_data) %in% cols_to_keep, drop = FALSE]
    test_data_filtered  <- test_data[, colnames(test_data) %in% cols_to_keep, drop = FALSE]

    msg("  Anti-Leakage: Retained ", length(valid_taxa), " taxa prevalent in training fold.")
    # ---------------------------------------------------------------

    # ---------------------------------------------------------------
    # STRICT SEPARATION: CLR applied intra-fold, now ONLY on the taxa that
    # survived the prevalence filter above. The training set defines the
    # retained taxa (train_data_filtered); the same set of columns is
    # applied to the test set (test_data_filtered) before the CLR,
    # ensuring both sets share the same compositional space.
    # ---------------------------------------------------------------
    # With transform = "log_std" the log replaces the CLR at this same point.
    depths <- rowSums(filtered_counts)
    names(depths) <- rownames(filtered_counts)
    train_data_filtered <- .transformTaxa(
      train_data_filtered, outcome_var, transform = transform,
      pseudocount = pseudocount, depths = depths[rownames(train_data_filtered)]
    )
    test_data_filtered <- .transformTaxa(
      test_data_filtered, outcome_var, transform = transform,
      pseudocount = pseudocount, depths = depths[rownames(test_data_filtered)]
    )
    # ---------------------------------------------------------------

    # Build recipe and workflows. Class balancing (class_balance_method) is
    # entirely recipe-level (see .buildRecipe()) -- no per-fold engine-level
    # weights need to be computed here.
    set.seed(seed)
    recipe <- .buildRecipe(
      train_data_filtered,
      outcome_var,
      class_balance_method = class_balance_method,
      seed = seed,
      correlation_threshold = correlation_threshold
    )
    workflows <- .buildWorkflows(
      recipe, xgb_trees = xgb_trees, rf_trees = rf_trees, seed = seed
    )

    # Restrict to the user-requested subset of the model pool (default:
    # all four). .buildWorkflows() always builds all four specs -- cheap to
    # construct -- so filtering here, once per fold and before tuning, is
    # simpler than threading the subset into .buildWorkflows() itself, and
    # keeps every downstream step (tuning, evaluation, metric_cutoffs,
    # SHAP, consensus) working over "however many models are present",
    # exactly as it already does when metric_cutoffs drops a model later.
    workflows <- workflows[names(workflows) %in% models]

    # Tune models (Inner loop)
    tuned <- .tuneModels(
      workflows, train_data_filtered, outcome_var,
      grid_size = grid_size, cv_folds = cv_folds,
      n_cores = n_cores, seed = seed, fold_id = fold_idx,
      rf_tuning = rf_tuning, xgb_tuning = xgb_tuning
    )

    # Evaluate on the outer fold test set
    final_models <- .evaluateModels(
      tuned, train_data_filtered, test_data_filtered, outcome_var,
      ensemble_inner = ensemble_inner
    )

    list(
      fold_id = fold_idx,
      train_data = train_data_filtered,
      test_data = test_data_filtered,
      tuned = tuned,
      models = final_models,
      transform = transform,
      # Structured tuning-failure diagnostics for this fold (empty list if
      # every model tuned successfully) -- see .tuneModels().
      tuning_failures = attr(tuned, "tuning_failures")
    )
  })
}

#' Metrics of every model in every outer fold
#' @noRd
.collectFoldMetrics <- function(fold_results) {
  all_metrics <- purrr::map_dfr(fold_results, function(res) {
    purrr::imap_dfr(res$models, function(mod, model_name) {
      mod$metrics %>%
        dplyr::mutate(model = model_name, fold = res$fold_id)
    })
  })
  .zeroUndefinedMetrics(all_metrics)
}

#' Errors of the models that could not be tuned
#' @noRd
.collectTuningFailures <- function(fold_results) {
  purrr::map_dfr(fold_results, function(res) {
    if (length(res$tuning_failures) == 0) return(NULL)
    purrr::map_dfr(res$tuning_failures, function(f) {
      data.frame(fold = f$fold_id, model = f$model, error = f$error,
                 stringsAsFactors = FALSE)
    })
  })
}

#' Record what is needed to run an analysis again
#'
#' @param args Named list with the arguments, as used after validation.
#' @return A data.frame with the columns \code{type}, \code{item} and
#'   \code{value}, all as text, so that it can be read without R.
#' @noRd
.runInfo <- function(args, analysis_df, outcome_var, fold_results) {
  as_text <- function(x) {
    if (is.null(x)) return("NULL")
    x_text <- if (is.numeric(x)) format(x, digits = 15, trim = TRUE, scientific = NA) else as.character(x)
    if (length(x) > 1L && is.numeric(x)) {
      x_text <- vapply(x, format, character(1), digits = 15, trim = TRUE)
    }
    if (!is.null(names(x))) x_text <- paste(names(x), x_text, sep = " = ")
    paste(x_text, collapse = "; ")
  }
  packages <- c("RUMBLE", "ranger", "xgboost", "glmnet", "kknn", "DALEX", "fastshap",
                "tune", "parsnip", "recipes", "rsample", "yardstick", "dials", "themis")
  installed <- packages[vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  versions <- vapply(installed, function(p) as.character(utils::packageVersion(p)),
                     character(1))
  classes <- table(analysis_df[[outcome_var]])

  info <- function(type, values) {
    data.frame(type = type, item = names(values), value = unname(unlist(values)),
               stringsAsFactors = FALSE)
  }
  rbind(
    info("argument", lapply(args, as_text)),
    info("data", c(
      list(samples = as.character(nrow(analysis_df)),
           taxa_before_fold_filter = as.character(ncol(analysis_df) - 1L)),
      stats::setNames(as.list(as.character(classes)), paste0("samples_", names(classes))),
      stats::setNames(
        lapply(fold_results, function(f) as.character(ncol(f$train_data) - 1L)),
        paste0("taxa_fold_", vapply(fold_results, function(f) as.character(f$fold_id),
                                    character(1)))
      )
    )),
    info("session", list(
      date = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), R = R.version.string,
      platform = R.version$platform, random_number_generator = paste(RNGkind(), collapse = "; "),
      collation = Sys.getlocale("LC_COLLATE")
    )),
    info("package_version", as.list(versions))
  )
}

#' Count undefined MCC and F1 as zero
#'
#' Both are undefined (NA) in folds in which a model predicts a single class
#' (F1, when that class is not the class of interest). Dropping those folds from
#' the average would reward the model for its worst folds, inflating both the
#' \code{metric_cutoffs} filter and the consensus weights. Zero is the MCC of a
#' predictor with no association with the outcome, and the F1 of one that finds
#' no true positive.
#'
#' @param metrics Data.frame with \code{.metric} and \code{.estimate}.
#' @return \code{metrics} with a logical \code{undefined} column.
#' @noRd
.zeroUndefinedMetrics <- function(metrics) {
  if (nrow(metrics) == 0) return(metrics)
  metrics$undefined <- metrics$.metric %in% c("mcc", "f_meas") & is.na(metrics$.estimate)
  metrics$.estimate[metrics$undefined] <- 0
  metrics
}

# REMOVED: .compute_direction (replaced by .compute_direction_internal in explain_functions.R)


#' Calculate SHAP Consistency Across Folds
#'
#' Computes pairwise Spearman correlation and Jaccard similarity of SHAP
#' rankings between all pairs of outer folds for each model.
#'
#' @param shap_raw Data.frame of raw SHAP values with fold column.
#' @param top_n Integer. Number of top features for Jaccard. Features with zero
#'   importance are left out, so the list of a sparse model can be shorter.
#' @return Data.frame with model, mean_spearman, mean_jaccard_top20.
#' @noRd
.calculateShapConsistency <- function(shap_raw, top_n = 20L) {
  purrr::map_dfr(unique(shap_raw$model), function(mod_name) {
    df_mod <- shap_raw[shap_raw$model == mod_name, ]
    folds <- unique(df_mod$fold)

    if (length(folds) < 2) {
      return(data.frame(model = mod_name, mean_spearman = NA_real_, mean_jaccard_top20 = NA_real_))
    }

    fold_signatures <- purrr::map(folds, function(f) {
      df_f <- df_mod[df_mod$fold == f, ]
      ranked <- df_f %>%
        dplyr::group_by(variable) %>%
        dplyr::summarize(importance = mean(abs(contribution), na.rm = TRUE), .groups = "drop") %>%
        dplyr::arrange(dplyr::desc(importance))

      list(
        fold = f,
        # taxa the model does not use (zero importance) are not part of the list
        top_n = utils::head(ranked$variable[ranked$importance > 0], top_n),
        scores = stats::setNames(ranked$importance, ranked$variable)
      )
    })

    pairs <- utils::combn(length(folds), 2)

    metrics_pair <- purrr::map_dfr(seq_len(ncol(pairs)), function(i) {
      sig1 <- fold_signatures[[pairs[1, i]]]
      sig2 <- fold_signatures[[pairs[2, i]]]

      # Jaccard of Top-N
      intersect_len <- length(intersect(sig1$top_n, sig2$top_n))
      union_len <- length(union(sig1$top_n, sig2$top_n))
      jaccard <- if (union_len > 0) intersect_len / union_len else NA_real_

      # Spearman of full ranking
      common_vars <- intersect(names(sig1$scores), names(sig2$scores))
      rho <- if (length(common_vars) > 3) {
        suppressWarnings(stats::cor(sig1$scores[common_vars], sig2$scores[common_vars], method = "spearman"))
      } else {
        NA_real_
      }

      data.frame(jaccard = jaccard, spearman = rho)
    })

    data.frame(
      model = mod_name,
      mean_spearman = mean(metrics_pair$spearman, na.rm = TRUE),
      mean_jaccard_top20 = mean(metrics_pair$jaccard, na.rm = TRUE)
    )
  })
}

#' Summarize Hyperparameter Stability Across Folds
#'
#' Calculates the mode, variance, and coefficient of variation for each
#' hyperparameter across outer folds.
#'
#' @param best_hyperparameters Data.frame with columns Model, Fold, Parameter, Value.
#' @return Data.frame with stability metrics.
#' @noRd
.summarizeHyperparameterStability <- function(best_hyperparameters) {
  if (nrow(best_hyperparameters) == 0) return(data.frame())

  best_hyperparameters %>%
    dplyr::group_by(Model, Parameter) %>%
    dplyr::summarize(
      n_folds = dplyr::n(),
      n_unique_values = dplyr::n_distinct(Value),
      mode_value = names(sort(table(Value), decreasing = TRUE))[1],
      values_list = paste(Value, collapse = ", "),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      stability_flag = dplyr::case_when(
        n_unique_values == 1 ~ "Stable",
        n_unique_values <= 2 ~ "Moderate",
        TRUE ~ "Unstable"
      )
    ) %>%
    dplyr::arrange(Model, dplyr::desc(n_unique_values))
}
#' Transform the retained taxa of one partition
#'
#' Both options work sample by sample, so nothing is learned from other samples.
#'
#' @param depths Numeric vector with the total of all taxa in each sample, in the
#'   row order of \code{data}. Only used by \code{"log_std"}.
#' @inheritParams .apply_clr
#' @noRd
.transformTaxa <- function(data, target_var, transform = "clr", pseudocount = 1e-6,
                           depths = NULL) {
  if (identical(transform, "clr")) {
    return(.apply_clr(data, target_var, pseudocount = pseudocount))
  }
  stopifnot(identical(transform, "log_std"), length(depths) == nrow(data), !anyNA(depths))

  taxa_cols <- setdiff(colnames(data), target_var)
  depths[depths == 0] <- 1
  data[, taxa_cols] <- log10(as.matrix(data[, taxa_cols]) / unname(depths) + pseudocount)
  data
}

#' Apply Centered Log-Ratio (CLR) Transformation
#'
#' @description Internal function to apply CLR intra-fold to avoid data leakage.
#' @param data Data.frame containing features and target variable.
#' @param target_var Character name of the target variable.
#' @param pseudocount Numeric pseudocount to handle exact zeros.
#'
#' @keywords internal
#' @return A data.frame with CLR-transformed features.
.apply_clr <- function(data, target_var, pseudocount = 1e-6) {
  taxa_cols <- setdiff(colnames(data), target_var)
  mat <- as.matrix(data[, taxa_cols])
  mat[mat == 0] <- pseudocount
  log_mat <- log(mat)
  clr_mat <- sweep(log_mat, 1, rowMeans(log_mat), "-")
  data[, taxa_cols] <- clr_mat
  return(data)
}
