#' Repeat a RUMBLE analysis over several random partitions
#'
#' A single run of \code{\link{RUMBLE}} depends on one random partition of the
#' samples. In small cohorts, another seed gives other folds, other metrics and,
#' above all, a partly different list of taxa. \code{RUMBLE_repeated()} runs the
#' whole analysis once per seed and reports how much each result varies, so that
#' a signature can be reported with a measure of its reproducibility.
#'
#' The intervals are the 2.5 and 97.5 percentiles of the results across seeds.
#' They describe the variation caused by the random partition of \emph{these}
#' samples. They are not confidence intervals for a new cohort, because all
#' repetitions reuse the same samples; use \code{\link{RUMBLE_crossCohort}} to
#' evaluate a model in other samples.
#'
#' @param input,metadata,outcome_var,class_of_interest See \code{\link{RUMBLE}}.
#' @param ... Other arguments of \code{\link{RUMBLE}}, used in every repetition
#'   (for example \code{outer_folds}, \code{models} or \code{transform}).
#' @param n_repeats Integer. Number of repetitions (default 10). Ignored when
#'   \code{seeds} is given.
#' @param seeds Integer vector with one seed per repetition. By default,
#'   \code{42, 43, ...}, so that the first repetition is the one \code{RUMBLE()}
#'   runs by default.
#' @param top_n Integer. Size of the list of taxa compared between repetitions
#'   (default 20).
#' @param core_frequency Numeric between 0 and 1. A taxon belongs to the stable
#'   core when it is among the \code{top_n} taxa of the consensus in at least this
#'   fraction of the repetitions (default 0.9), always with the same direction.
#' @param shap_method Passed to \code{\link{RUMBLE}}. The default here is
#'   \code{"fast"}, which needs the \pkg{fastshap} package, because the analysis
#'   is repeated; \code{"dalex"} is much slower.
#' @param n_workers Integer. Number of repetitions that run at the same time
#'   (default 1). Each repetition uses a single core.
#' @param checkpoint_dir Character or \code{NULL}. Folder in which each finished
#'   repetition is saved. If the analysis stops, calling the function again with
#'   the same folder runs only what is missing.
#' @param verbose Logical. Whether to print progress messages.
#'
#' @details SHAP values are computed on the test folds only and the differential
#'   abundance test is skipped, since it does not depend on the partition. A
#'   repetition that fails (for example, because no model passes
#'   \code{metric_cutoffs}) is reported in \code{failures} and left out of the
#'   summaries.
#'
#' @return A list with:
#' \itemize{
#'   \item \code{biomarkers}: one row per taxon, with the fraction of repetitions
#'     in which it is among the \code{top_n} taxa of the consensus
#'     (\code{top_n_frequency}), the mean and interval of the fraction of model and
#'     fold combinations that select it (\code{selection_mean},
#'     \code{selection_q025}, \code{selection_q975}), its mean consensus score,
#'     its direction, the fraction of repetitions that agree with that direction,
#'     and whether it belongs to the stable core (\code{core}).
#'   \item \code{metrics}: mean, standard deviation and interval of each metric,
#'     per model.
#'   \item \code{stability}: mean, minimum and maximum Jaccard index between the
#'     \code{top_n} lists of every pair of repetitions, for the consensus and for
#'     each model.
#'   \item \code{plot}: selection frequency and interval of the leading taxa.
#'   \item \code{metrics_per_repeat}, \code{rankings}: the values of each
#'     repetition.
#'   \item \code{seeds}, \code{failures}: the seeds used and the errors of the
#'     repetitions that failed.
#' }
#'
#' @examples
#' \dontrun{
#' rep <- RUMBLE_repeated(
#'   counts, metadata, outcome_var = "group", class_of_interest = "CRC",
#'   outer_folds = 3, n_repeats = 10, n_workers = 4, checkpoint_dir = "repeats"
#' )
#' rep$biomarkers[rep$biomarkers$core, ]
#' }
#' @seealso \code{\link{RUMBLE}}, \code{\link{RUMBLE_crossCohort}}
#' @export
RUMBLE_repeated <- function(input, metadata = NULL, outcome_var, class_of_interest, ...,
                            n_repeats = 10L, seeds = NULL, top_n = 20L,
                            core_frequency = 0.9, shap_method = "fast",
                            n_workers = 1L, checkpoint_dir = NULL, verbose = TRUE) {

  msg <- function(...) if (verbose) message(...)

  if (is.null(seeds)) seeds <- 41L + seq_len(n_repeats)
  seeds <- as.integer(seeds)
  if (length(seeds) < 2L || anyNA(seeds) || anyDuplicated(seeds)) {
    stop("At least two repetitions with different seeds are needed.")
  }
  if (!is.numeric(core_frequency) || length(core_frequency) != 1L ||
      is.na(core_frequency) || core_frequency <= 0 || core_frequency > 1) {
    stop("'core_frequency' must be a number above 0 and up to 1.")
  }
  if (identical(shap_method, "fast") && !requireNamespace("fastshap", quietly = TRUE)) {
    stop("The 'fastshap' package is required for shap_method = 'fast'. ",
         "Install it, or use shap_method = 'dalex', which is much slower.")
  }

  extra <- list(...)
  controlled <- intersect(names(extra), c("seed", "output_dir", "n_cores", "run_da",
                                          "compute_train_shap"))
  if (length(controlled) > 0L) {
    stop("RUMBLE_repeated() sets these arguments itself: ",
         paste(controlled, collapse = ", "), ".")
  }
  unknown <- setdiff(names(extra), names(formals(RUMBLE)))
  if (length(unknown) > 0L || (length(extra) > 0L && is.null(names(extra)))) {
    stop("Unknown arguments: ", paste(unknown, collapse = ", "), ".")
  }

  call_args <- utils::modifyList(
    list(shap_model = "consensus"), extra, keep.null = TRUE
  )
  call_args <- c(
    list(input = input, metadata = metadata, outcome_var = outcome_var,
         class_of_interest = class_of_interest, top_n = top_n,
         shap_method = shap_method, compute_train_shap = FALSE, run_da = FALSE,
         n_cores = 1L, output_dir = NULL, verbose = FALSE),
    call_args
  )

  ## RUMBLE() changes the random number generator of the session: restore its kind
  ## and, when there is one, its state (setting the kind draws a new state).
  kind <- RNGkind()
  state <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    RNGkind(kind[1], kind[2], kind[3])
    if (!is.null(state)) assign(".Random.seed", state, envir = globalenv())
  }, add = TRUE)

  ## ------------------------------------------------------------------
  ## 1. Repetitions, resuming from the checkpoint folder
  ## ------------------------------------------------------------------
  runs <- vector("list", length(seeds))
  files <- NULL
  if (!is.null(checkpoint_dir)) {
    dir.create(checkpoint_dir, showWarnings = FALSE, recursive = TRUE)
    files <- file.path(checkpoint_dir, sprintf("repeat_seed_%d.rds", seeds))
    # Results of another analysis in the same folder must never be mixed in
    .checkRepeatFolder(checkpoint_dir, call_args)
    done <- file.exists(files)
    runs[done] <- lapply(files[done], readRDS)
  }

  pending <- which(vapply(runs, is.null, logical(1)))
  msg("RUMBLE_repeated: ", length(seeds), " repetitions, ",
      length(seeds) - length(pending), " already done.")

  run_batch <- function(idx) {
    lapply(idx, function(i) .runOneRepeat(seeds[i], call_args))
  }
  if (n_workers > 1L && length(pending) > 1L) {
    cluster <- .repeatCluster(min(n_workers, length(pending)))
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    run_batch <- function(idx) {
      parallel::parLapply(cluster, seeds[idx], .runOneRepeat, call_args = call_args)
    }
  }

  for (batch in split(pending, ceiling(seq_along(pending) / max(1L, n_workers)))) {
    finished <- run_batch(batch)
    for (k in seq_along(batch)) {
      i <- batch[k]
      runs[[i]] <- finished[[k]]
      # Failures are not saved, so that they are tried again
      if (!is.null(files) && is.null(finished[[k]]$error)) {
        saveRDS(finished[[k]], files[i])
      }
      msg("  seed ", seeds[i], if (is.null(finished[[k]]$error)) ": done" else
        paste0(": failed (", finished[[k]]$error, ")"))
    }
  }

  ## ------------------------------------------------------------------
  ## 2. Summaries
  ## ------------------------------------------------------------------
  failed <- vapply(runs, function(r) !is.null(r$error), logical(1))
  failures <- data.frame(seed = seeds[failed],
                         error = vapply(runs[failed], function(r) r$error, character(1)))
  if (nrow(failures) > 0L) {
    warning(nrow(failures), " of ", length(seeds), " repetitions failed; see 'failures'.")
  }
  if (sum(!failed) < 2L) {
    stop("Fewer than two repetitions finished. First error: ", failures$error[1])
  }

  metrics <- dplyr::bind_rows(lapply(runs[!failed], `[[`, "metrics"))
  rankings <- dplyr::bind_rows(lapply(runs[!failed], `[[`, "rankings"))
  biomarkers <- .summarizeRepeatedTaxa(rankings, top_n, core_frequency)

  list(
    biomarkers = biomarkers,
    metrics = .summarizeRepeatedMetrics(metrics),
    stability = .summarizeRepeatedStability(rankings, top_n),
    plot = .plotRepeatedTaxa(biomarkers, top_n, sum(!failed), class_of_interest),
    metrics_per_repeat = metrics,
    rankings = rankings,
    seeds = seeds[!failed],
    failures = failures
  )
}

#' Record the data, arguments and version of a repeated analysis, or compare them
#' with those already in the folder
#'
#' The content is compared, and not a checksum of the file: R may store the same
#' object in different ways (for example, compact row names).
#' @noRd
.checkRepeatFolder <- function(checkpoint_dir, call_args) {
  path <- file.path(checkpoint_dir, "analysis.rds")
  current <- c(call_args, list(version = as.character(utils::packageVersion("RUMBLE"))))
  if (!file.exists(path)) {
    if (length(list.files(checkpoint_dir, "^repeat_seed_")) > 0L) {
      stop("'", checkpoint_dir, "' has repetitions of an unknown analysis. ",
           "Use another 'checkpoint_dir'.")
    }
    saveRDS(current, path)
  } else if (!identical(readRDS(path), current)) {
    stop("'", checkpoint_dir, "' comes from other data, other arguments or another ",
         "version of RUMBLE. Use another 'checkpoint_dir'.")
  }
}

#' Open worker processes limited to one core each
#'
#' OpenMP (used by \pkg{xgboost}) reads its limit when the process starts, so the
#' variables must be set here, before the workers are opened, and not inside them.
#' Otherwise each worker starts one thread per core of the machine.
#' @noRd
.repeatCluster <- function(n_workers) {
  withr::local_envvar(c(
    OMP_NUM_THREADS = "1", OMP_THREAD_LIMIT = "1", OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1", R_RANGER_NUM_THREADS = "1"
  ))
  cluster <- parallel::makePSOCKcluster(n_workers)
  parallel::clusterCall(cluster, function(paths) .libPaths(paths), .libPaths())
  cluster
}

#' Run RUMBLE() with one seed and keep only what the summaries need
#' @noRd
.runOneRepeat <- function(seed, call_args) {
  tryCatch({
    res <- suppressWarnings(suppressMessages(
      do.call(RUMBLE, c(call_args, list(seed = seed)))
    ))

    consensus <- res$importance$global_importance_test$spearman
    if (is.null(consensus) || nrow(consensus) == 0) {
      stop("no model reached the consensus")
    }
    consensus <- data.frame(
      model = "Consensus", variable = as.character(consensus$variable),
      score = consensus$mean_abs_contribution, rho = consensus$SHAP_Rho,
      selection = dplyr::coalesce(consensus$fold_frequency, 0)
    )
    per_model <- res$importance$shap_raw_test %>%
      dplyr::group_by(model, variable) %>%
      dplyr::summarise(score = mean(abs(contribution), na.rm = TRUE), .groups = "drop") %>%
      dplyr::mutate(variable = as.character(variable))

    rankings <- dplyr::bind_rows(consensus, per_model) %>%
      dplyr::group_by(model) %>%
      dplyr::mutate(rank = rank(-score, ties.method = "first")) %>%
      dplyr::ungroup()

    list(
      metrics = data.frame(seed = seed, model = res$metrics$model,
                           metric = res$metrics$Metric, estimate = res$metrics$Mean),
      rankings = data.frame(seed = seed, rankings),
      error = NULL
    )
  }, error = function(e) list(error = conditionMessage(e)))
}

#' @noRd
.summarizeRepeatedMetrics <- function(metrics) {
  metrics %>%
    dplyr::group_by(model, metric) %>%
    dplyr::summarise(
      mean = mean(estimate), sd = stats::sd(estimate),
      q025 = unname(stats::quantile(estimate, 0.025)),
      q975 = unname(stats::quantile(estimate, 0.975)),
      n_repeats = dplyr::n(), .groups = "drop"
    ) %>%
    as.data.frame()
}

#' @noRd
.summarizeRepeatedTaxa <- function(rankings, top_n, core_frequency) {
  rankings %>%
    dplyr::filter(model == "Consensus") %>%
    # A taxon removed by the prevalence filter in one repetition was not selected in it
    tidyr::complete(seed, variable, fill = list(score = 0, selection = 0, rank = Inf)) %>%
    dplyr::group_by(variable) %>%
    dplyr::summarise(
      top_n_frequency = mean(rank <= top_n),
      selection_mean = mean(selection),
      selection_q025 = unname(stats::quantile(selection, 0.025)),
      selection_q975 = unname(stats::quantile(selection, 0.975)),
      consensus_score = mean(score),
      # share of the repetitions with a positive direction, among those that define one
      positive = if (all(is.na(rho))) NA_real_ else mean(rho > 0, na.rm = TRUE),
      mean_rho = if (all(is.na(rho))) NA_real_ else mean(rho, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      direction = dplyr::case_when(positive > 0.5 ~ "Positive", positive < 0.5 ~ "Negative",
                                   TRUE ~ "Undefined"),
      direction_agreement = pmax(positive, 1 - positive),
      core = top_n_frequency >= core_frequency & direction_agreement %in% 1
    ) %>%
    dplyr::select(-positive) %>%
    dplyr::arrange(dplyr::desc(top_n_frequency), dplyr::desc(selection_mean),
                   dplyr::desc(consensus_score)) %>%
    as.data.frame()
}

#' @noRd
.summarizeRepeatedStability <- function(rankings, top_n) {
  top <- rankings[rankings$rank <= top_n, ]
  dplyr::bind_rows(lapply(unique(rankings$model), function(m) {
    # a model dropped by metric_cutoffs has no list in that repetition
    lists <- split(top$variable[top$model == m], top$seed[top$model == m])
    if (length(lists) < 2L) return(NULL)
    jaccard <- utils::combn(length(lists), 2L, function(p) {
      length(intersect(lists[[p[1]]], lists[[p[2]]])) / length(union(lists[[p[1]]], lists[[p[2]]]))
    })
    data.frame(model = m, top_n = top_n, n_repeats = length(lists),
               mean_jaccard = mean(jaccard), min_jaccard = min(jaccard),
               max_jaccard = max(jaccard))
  }))
}

#' @noRd
.plotRepeatedTaxa <- function(biomarkers, top_n, n_repeats, class_of_interest) {
  shown <- utils::head(biomarkers, top_n)
  shown$label <- .shortenTaxonLabel(shown$variable)
  shown$label <- factor(make.unique(shown$label), levels = rev(make.unique(shown$label)))
  shown$direction <- factor(
    shown$direction, levels = c("Positive", "Negative", "Undefined"),
    labels = c(paste("Toward", class_of_interest), "Toward reference", "Undefined")
  )

  ggplot2::ggplot(shown, ggplot2::aes(x = selection_mean, y = label, color = direction)) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = selection_q025, xmax = selection_q975),
                            linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(shape = core), size = 3, fill = "white", stroke = 1) +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 19, `FALSE` = 21),
                                labels = c(`TRUE` = "Stable core", `FALSE` = "Other")) +
    ggplot2::scale_x_continuous(limits = c(0, 1), labels = scales::percent) +
    ggsci::scale_color_nejm(drop = TRUE) +
    ggplot2::labs(
      title = "Selection frequency across repetitions",
      subtitle = paste0("Mean and 2.5-97.5 percentiles, ", n_repeats, " repetitions"),
      x = "Model x fold combinations that select the taxon", y = NULL,
      color = NULL, shape = NULL
    ) +
    ggplot2::theme_minimal(base_size = 12)
}
