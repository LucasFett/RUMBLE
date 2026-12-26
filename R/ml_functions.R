#' Internal Machine Learning Functions for RUMBLE
#'
#' These functions handle data splitting, recipe building, workflow
#' construction, hyperparameter tuning, and model evaluation. They are
#' called internally by \code{\link{RUMBLE}} and are not exported.
#'
#' @name ml-internal
#' @keywords internal
#' @return No return value. This object is internal and serves only for organization.
#'
#' @importFrom recipes recipe step_zv step_normalize step_corr
#'      all_predictors
#' @importFrom themis step_downsample step_upsample step_smote
#' @importFrom parsnip rand_forest boost_tree logistic_reg
#'      nearest_neighbor set_engine set_mode fit
#' @importFrom workflows workflow add_model add_recipe
#' @importFrom tune tune tune_grid select_best finalize_workflow
#'      control_grid
#' @importFrom yardstick metric_set f_meas roc_auc accuracy
#'      bal_accuracy mcc
#' @importFrom rsample initial_split training testing vfold_cv
#' @importFrom parallel makeCluster stopCluster detectCores
#' @importFrom doParallel registerDoParallel
#' @importFrom purrr map imap
#' @importFrom rlang sym
#' @importFrom dplyr bind_cols select bind_rows
#' @importFrom stats predict as.formula
#' @importFrom withr with_seed
#' @importFrom magrittr "%>%"
NULL


## ------------------------------------------------------------------
## Create Outer Cross-Validation Folds
## ------------------------------------------------------------------
#' @noRd
.createOuterFolds <- function(data, target_var, folds = 5L, seed = 42L) {
  if (!is.factor(data[[target_var]])) {
    data[[target_var]] <- as.factor(data[[target_var]])
  }

  withr::with_seed(seed, {
    folds_obj <- rsample::vfold_cv(
      data, v = folds,
      strata = !!rlang::sym(target_var)
    )
  })

  folds_obj
}

## ------------------------------------------------------------------
## Build preprocessing recipe
## ------------------------------------------------------------------
#' Build a preprocessing recipe for the ML pipeline.
#'
#' The recipe applies:
#' 1. Zero-variance filter (step_zv) to remove constant features.
#' 2. Centering and scaling (step_normalize) for KNN and ENET compatibility.
#'    Note: CLR-transformed data is already on a log-ratio scale, but
#'    step_normalize ensures all features have unit variance, which is
#'    critical for distance-based (KNN) and regularized (ENET) models.
#'    For tree-based models (RF, XGB), normalization is mathematically
#'    irrelevant but does not harm performance.
#' 3. Optional correlation filter (step_corr) if threshold is provided.
#'
#' \strong{Note on Class Imbalance:} Class imbalance can be handled via four
#' methods controlled by \code{class_balance_method}, all of which are
#' recipe-level and therefore act identically on all four base learners:
#' \itemize{
#'   \item \code{"downsample"}: Reduces the majority class to match the
#'     minority class size (\code{themis::step_downsample()}). Discards
#'     majority-class rows.
#'   \item \code{"upsample"}: Duplicates minority-class rows up to the
#'     majority class size (\code{themis::step_upsample()}). Keeps every
#'     majority-class row and does not fabricate any values -- the simplest,
#'     most robust alternative to \code{"downsample"} when the minority
#'     class is very small.
#'   \item \code{"smote"}: Generates synthetic minority-class rows by
#'     interpolating between nearest neighbors (\code{themis::step_smote()},
#'     default \code{neighbors = 5}). Keeps every majority-class row.
#'     Requires at least \code{neighbors + 1} (6 by default) minority-class
#'     samples in every resample it is applied to (inner AND outer folds);
#'     under severe imbalance with very few minority samples this can fail
#'     for some or all models in some or all folds -- that failure is
#'     recorded (not silently masked) in the pipeline's tuning-failure
#'     diagnostics (see \code{.tuneModels()}/\code{tuning_failures} in
#'     \code{RUMBLE()}'s return value). Prefer \code{"upsample"} or
#'     \code{"downsample"} when the minority class is too small for this
#'     requirement.
#'   \item \code{"none"}: No class balancing applied (useful for already-balanced data).
#' }
#'
#' A fifth method, native per-engine \code{"class_weights"}
#' (\code{ranger::class.weights} for RF, \code{xgboost::scale_pos_weight} for
#' XGB), was removed after empirical testing (20 synthetic replicates, plus
#' weights 10x more extreme than the default) showed it had no measurable
#' practical effect for RF -- \code{parsnip} always fits a \code{ranger}
#' \emph{probability} forest for classification, and in that mode
#' \code{class.weights} only nudges the splitting rule, not the
#' terminal-node prediction -- and no native weighting mechanism exists for
#' ENET/KNN at all. It was only ever confirmed effective for XGB, and being
#' engine-level rather than recipe-level, its effect was not uniform across
#' the four base learners. \code{"upsample"} and \code{"smote"} were added
#' specifically to give users methods that work uniformly across all four
#' models, which \code{"class_weights"} could not.
#'
#' @noRd
.buildRecipe <- function(train_data, target_var,
                         class_balance_method = c("downsample", "upsample", "smote",
                                                  "none"),
                         seed = 42L,
                         correlation_threshold = NULL) {

  class_balance_method <- match.arg(class_balance_method)

  rec <- recipes::recipe(
    stats::as.formula(paste(target_var, "~ .")),
    data = train_data
  )

  rec <- rec %>%
    recipes::step_zv(recipes::all_predictors()) %>%
    recipes::step_normalize(recipes::all_predictors())

  # These three are recipe steps (applied after normalization, so distance-
  # based ones like SMOTE operate on a comparable scale across taxa) and
  # therefore act identically regardless of which of the four models
  # consumes the resulting training data.
  if (class_balance_method == "downsample") {
    rec <- rec %>%
      themis::step_downsample(!!rlang::sym(target_var), seed = seed)
  } else if (class_balance_method == "upsample") {
    rec <- rec %>%
      themis::step_upsample(!!rlang::sym(target_var), seed = seed)
  } else if (class_balance_method == "smote") {
    rec <- rec %>%
      themis::step_smote(!!rlang::sym(target_var), seed = seed)
  }
  # "none": nothing to do.

  if (!is.null(correlation_threshold)) {
    rec <- rec %>%
      recipes::step_corr(recipes::all_predictors(), threshold = correlation_threshold)
  }

  return(rec)
}

## ------------------------------------------------------------------
## Define model workflows
## ------------------------------------------------------------------
#' Build model workflows for the four base learners.
#'
#' Class imbalance handling (\code{class_balance_method}) is entirely
#' recipe-level (see \code{.buildRecipe()}: \code{"downsample"},
#' \code{"upsample"}, \code{"smote"}, or \code{"none"}), so it applies
#' uniformly to all four base learners built here. An earlier engine-level
#' \code{"class_weights"} mode (\code{ranger::class.weights} for RF,
#' \code{xgboost::scale_pos_weight} for XGB) was removed: it was only ever
#' confirmed effective for XGB -- RF's weighting reached the engine
#' correctly but had no measurable practical effect, because \code{parsnip}
#' always fits a \code{ranger} \emph{probability} forest for classification,
#' where \code{class.weights} only nudges the splitting rule rather than
#' reweighting the terminal-node prediction -- and ENET/KNN never had a
#' native per-class weighting mechanism to begin with. \code{"upsample"} and
#' \code{"smote"} now cover the "works for every model" use case that
#' \code{"class_weights"} was meant to serve.
#'
#' @noRd
.buildWorkflows <- function(recipe, xgb_trees = 1000L, rf_trees = 500L, seed = 42L) {

  rf_spec <- parsnip::rand_forest(
    mtry = tune::tune(),
    trees = rf_trees,
    min_n = tune::tune()
  ) %>%
    parsnip::set_mode("classification") %>%
    parsnip::set_engine("ranger", num.threads = 1, seed = seed)

  xgb_spec <- parsnip::boost_tree(
    trees = xgb_trees,
    tree_depth = tune::tune(),
    learn_rate = tune::tune(),
    loss_reduction = tune::tune(),
    min_n = tune::tune()
  ) %>%
    parsnip::set_mode("classification") %>%
    parsnip::set_engine("xgboost", nthread = 1)

  models <- list(
    RF = rf_spec,
    XGB = xgb_spec,

    ENET = parsnip::logistic_reg(
      penalty = tune::tune(),
      mixture = tune::tune()
    ) %>%
      parsnip::set_engine("glmnet") %>%
      parsnip::set_mode("classification"),

    KNN = parsnip::nearest_neighbor(
      neighbors = tune::tune(),
      weight_func = tune::tune()
    ) %>%
      parsnip::set_engine("kknn") %>%
      parsnip::set_mode("classification")
  )

  purrr::imap(models, function(mod, model_name) {
    workflows::workflow() %>%
      workflows::add_model(mod) %>%
      workflows::add_recipe(recipe)
  })
}

## ------------------------------------------------------------------
## Random Forest search grid
## ------------------------------------------------------------------
#' Hyperparameter grid for the Random Forest.
#'
#' \itemize{
#'   \item \code{"wide"}: returns \code{grid_size} unchanged, so
#'     \code{tune::tune_grid()} builds its space-filling design over the full
#'     range of \code{mtry} (1 to p) and \code{min_n}.
#'   \item \code{"narrow"}: \code{mtry} in \{sqrt(p)/2, sqrt(p), 2 sqrt(p)\}
#'     crossed with \code{min_n} in \{5, 10\}.
#'   \item \code{"fixed"}: a single configuration, \code{mtry = sqrt(p)} and
#'     \code{min_n = 10}, the \pkg{ranger} defaults for probability forests.
#' }
#'
#' @noRd
.rfGrid <- function(rf_tuning, n_features, grid_size) {
  if (identical(rf_tuning, "wide")) return(grid_size)

  root <- sqrt(n_features)
  mtry <- if (identical(rf_tuning, "fixed")) floor(root) else round(root * c(0.5, 1, 2))
  mtry <- unique(as.integer(pmin(pmax(mtry, 1), n_features)))
  min_n <- if (identical(rf_tuning, "fixed")) 10L else c(5L, 10L)

  tibble::as_tibble(expand.grid(mtry = mtry, min_n = min_n))
}

#' Largest useful min_n for XGBoost in a small cohort
#'
#' For \pkg{xgboost}, \code{min_n} is \code{min_child_weight}, a sum of Hessians
#' and not a number of samples. With the logistic loss each sample contributes at
#' most 0.25 at the start, so a node of \code{n} samples carries at most
#' \code{n / 4}, and any \code{min_n} above half of that forbids the very first
#' split: the model predicts a constant. The limit used here still allows a split
#' that isolates one quarter of the samples.
#'
#' @param y Factor with the outcome of the outer training set.
#' @param cv_folds Integer. Number of inner folds.
#' @return Integer between 1 and 40.
#' @noRd
.xgbMaxMinN <- function(y, cv_folds) {
  # size of the balanced inner training set, the smallest one the model may see
  n_balanced <- 2 * min(table(y)) * (cv_folds - 1) / cv_folds
  as.integer(min(max(floor(n_balanced / 16), 1), 40))
}

## ------------------------------------------------------------------
## Tune hyperparameters
## ------------------------------------------------------------------
#' @param rf_tuning Hyperparameter search used for RF only; see
#'   \code{.rfGrid()}. The other models always use \code{grid_size}.
#' @param xgb_tuning Range of \code{min_n} used for XGB only; see
#'   \code{.xgbMaxMinN()}.
#' @param fold_id Identifier of the outer fold this call belongs to (used
#'   only to label diagnostic entries in the \code{tuning_failures}
#'   attribute below; has no effect on the tuning itself). Optional.
#' @return A named list, one element per model (NULL for a model that
#'   failed to tune). The returned list also carries a
#'   \code{tuning_failures} attribute: a list of \code{list(model, fold_id,
#'   error)} entries, one per model that failed in this call, with the
#'   real underlying error message (not just the generic
#'   \code{tune::select_best()} message that used to be the only thing
#'   visible, and only on the console via \code{warning()}). This lets the
#'   caller persist which model failed, in which fold, and why, instead of
#'   the failure being silently dropped once the session's warnings are
#'   gone.
#' @noRd
.tuneModels <- function(workflows, train_data, target_var,
                        grid_size = 10L, cv_folds = 5L,
                        n_cores = 1L, seed = 42L, fold_id = NA,
                        rf_tuning = c("wide", "narrow", "fixed"),
                        xgb_tuning = c("wide", "adaptive")) {

  rf_tuning <- match.arg(rf_tuning)
  xgb_tuning <- match.arg(xgb_tuning)
  n_features <- sum(colnames(train_data) != target_var)

  withr::with_seed(seed, {
    folds <- rsample::vfold_cv(
      train_data, v = cv_folds,
      strata = !!rlang::sym(target_var)
    )
  })

  metrics <- yardstick::metric_set(
    yardstick::f_meas,
    yardstick::roc_auc,
    yardstick::accuracy,
    yardstick::mcc
  )

  # Setup parallel backend for tuning if requested
  if (n_cores > 1L) {
    cl <- parallel::makeCluster(n_cores)
    doParallel::registerDoParallel(cl)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    message("Parallel tuning active: ", n_cores, " cores")
  }

  # Collected across the purrr::imap() below via <<- and attached to the
  # result as an attribute, so a model that fails to tune leaves a
  # persistent, structured trace (fold, model, real error message) instead
  # of only a warning() that disappears once the R session ends.
  failures <- list()

  results <- purrr::imap(workflows, function(wf, name) {
    message("  Tuning model: ", name)

    tryCatch({
      # NULL lets tune use its own ranges, as before
      param_info <- if (identical(name, "XGB") && identical(xgb_tuning, "adaptive")) {
        upper <- .xgbMaxMinN(train_data[[target_var]], cv_folds)
        stats::update(
          tune::extract_parameter_set_dials(wf),
          min_n = dials::min_n(c(1L, max(upper, 2L)))
        )
      }

      res <- tune::tune_grid(
        wf,
        resamples = folds,
        param_info = param_info,
        grid = if (identical(name, "RF")) {
          .rfGrid(rf_tuning, n_features, grid_size)
        } else {
          grid_size
        },
        metrics = metrics,
        control = tune::control_grid(
          save_pred = TRUE,
          verbose = FALSE,
          event_level = "second",
          allow_par = (n_cores > 1L)
        )
      )

      best_param <- tune::select_best(res, metric = "mcc")

      if (is.null(best_param) || nrow(best_param) == 0) {
        # tune_grid() catches per-resample fitting errors internally rather
        # than raising them (that is what gets us here instead of the
        # error = function(e) branch below), and normally surfaces them via
        # res$.notes / tune::collect_notes(). This is the ".notes column,
        # never inspected" debugging step the class-imbalance investigation
        # flagged as the natural next step for the XGB-under-few-samples
        # failure -- attempted here automatically for every failure from
        # now on. It is a best-effort addition: tune itself sometimes
        # leaves .notes empty even when every model failed (a known tune
        # limitation, see tidymodels/tune#427), so this can legitimately
        # add nothing beyond the generic message.
        notes_detail <- tryCatch({
          notes <- tune::collect_notes(res)
          if (is.null(notes) || nrow(notes) == 0 || !"note" %in% colnames(notes)) {
            NULL
          } else {
            unique_notes <- unique(notes$note)
            paste(utils::head(unique_notes, 3), collapse = " | ")
          }
        }, error = function(e) NULL)

        failure_msg <- if (!is.null(notes_detail) && nzchar(notes_detail)) {
          paste0(
            "select_best() returned no valid hyperparameter configuration ",
            "(no resample produced a usable 'mcc' metric). Underlying notes ",
            "from tune_grid(): ", notes_detail
          )
        } else {
          paste0(
            "select_best() returned no valid hyperparameter configuration ",
            "(no resample produced a usable 'mcc' metric). No further detail ",
            "available from tune::collect_notes() -- tune sometimes leaves ",
            ".notes empty even when every model failed."
          )
        }
        warning("Could not select best parameters for ", name, ": ", failure_msg)
        failures[[name]] <<- list(model = name, fold_id = fold_id, error = failure_msg)
        return(NULL)
      }

      final_wf <- tune::finalize_workflow(wf, best_param)

      list(
        tuning_results = res,
        best_params = best_param,
        final_workflow = final_wf
      )
    }, error = function(e) {
      warning("Tuning failed for ", name, ": ", e$message)
      failures[[name]] <<- list(model = name, fold_id = fold_id, error = e$message)
      return(NULL)
    })
  })

  attr(results, "tuning_failures") <- failures
  results
}


## ------------------------------------------------------------------
## Inner-fold ensemble
## ------------------------------------------------------------------
#' Fit one model per inner cross-validation split and average them.
#'
#' Refits the finalized workflow (winning hyperparameters) on the analysis
#' portion of each inner split already used for tuning. No outer test sample
#' is involved. The result predicts like a fitted workflow, so evaluation,
#' DALEX/fastshap explainers and \code{RUMBLE_crossCohort()} use it as is.
#'
#' @param tuned_model One element of the \code{.tuneModels()} output.
#' @noRd
.fitInnerEnsemble <- function(tuned_model) {
  members <- lapply(tuned_model$tuning_results$splits, function(split) {
    parsnip::fit(tuned_model$final_workflow, data = rsample::analysis(split))
  })
  structure(list(members = members), class = "rumble_ensemble")
}

#' Predict from an Inner-Fold Ensemble
#'
#' Averages the class probabilities of the member models. The predicted class
#' is the one with the highest average probability.
#'
#' @param object A \code{rumble_ensemble} object, as stored in
#'   \code{model_fit} when \code{RUMBLE(ensemble_inner = TRUE)}.
#' @param new_data Data.frame of predictors.
#' @param type Either \code{"prob"} or \code{"class"}.
#' @param ... Not used.
#' @return A tibble in the same format as the \code{predict()} method of a
#'   fitted \pkg{workflows} object.
#' @keywords internal
#' @export
predict.rumble_ensemble <- function(object, new_data, type = c("class", "prob"), ...) {
  type <- match.arg(type)

  member_probs <- lapply(object$members, function(m) {
    as.matrix(stats::predict(m, new_data, type = "prob"))
  })
  avg <- Reduce(`+`, member_probs) / length(member_probs)
  if (type == "prob") return(tibble::as_tibble(avg))

  classes <- sub("^\\.pred_", "", colnames(avg))
  tibble::tibble(
    .pred_class = factor(classes[max.col(avg, ties.method = "first")], levels = classes)
  )
}

## ------------------------------------------------------------------
## Evaluate final models on test set
## ------------------------------------------------------------------
#' @param ensemble_inner If \code{TRUE}, the final model of each algorithm is
#'   the average of the inner-fold models (see \code{.fitInnerEnsemble()})
#'   instead of a single refit on the whole outer training set.
#' @noRd
.evaluateModels <- function(tuned_results, train_data,
                            test_data, target_var, ensemble_inner = FALSE) {

  message("Evaluating models on test set...")
  metrics_fn <- yardstick::metric_set(
    yardstick::f_meas,
    yardstick::accuracy,
    yardstick::bal_accuracy,
    yardstick::mcc
  )

  ## Ensure consistent factor levels
  train_data[[target_var]] <- factor(train_data[[target_var]])
  test_data[[target_var]]  <- factor(
    test_data[[target_var]],
    levels = levels(train_data[[target_var]])
  )

  # Filter out failed models (NULLs from tuning)
  tuned_results <- tuned_results[!vapply(tuned_results, is.null, logical(1L))]

  purrr::imap(tuned_results, function(obj, name) {
    message("  Fitting final model: ", name)

    fitted_wf <- if (isTRUE(ensemble_inner)) {
      .fitInnerEnsemble(obj)
    } else {
      parsnip::fit(obj$final_workflow, data = train_data)
    }

    preds <- dplyr::bind_cols(
      sample_id = rownames(test_data), # <-- Nova linha garantindo o ID da amostra
      stats::predict(fitted_wf, test_data, type = "prob"),
      stats::predict(fitted_wf, test_data, type = "class"),
      test_data[, target_var, drop = FALSE]
    )

    perf <- metrics_fn(
      preds,
      truth = !!rlang::sym(target_var),
      estimate = .pred_class,
      event_level = "second"  # F1 refers to the class of interest
    )

    # Calculate ROC AUC if probability column exists
    pos_class <- levels(train_data[[target_var]])[2L]
    col_prob  <- paste0(".pred_", pos_class)

    if (col_prob %in% colnames(preds)) {
      auc <- yardstick::roc_auc(
        preds,
        truth = !!rlang::sym(target_var),
        !!rlang::sym(col_prob),
        event_level = "second"
      )
      perf <- dplyr::bind_rows(perf, auc)
    }

    list(
      model_fit = fitted_wf,
      predictions = preds,
      metrics = perf
    )
  })
}
