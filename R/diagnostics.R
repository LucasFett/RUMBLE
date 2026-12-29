#' Negative control: the same analysis with permuted labels
#'
#' Runs the nested cross-validation of \code{\link{RUMBLE}} once with the real
#' labels and \code{n_permutations} times with the labels shuffled among the
#' samples. With shuffled labels there is nothing to learn, so the performance
#' should stay at chance level (ROC AUC near 0.5, MCC near 0). Values clearly
#' above chance point to information leaking inside the analysis, and the spread
#' shows how high a model can score by luck in a cohort of this size.
#'
#' The labels are shuffled after the data enter the function. A selection of taxa
#' made \emph{before}, with the real labels of all samples, is therefore not
#' detected: to test such a step, shuffle the labels first, repeat the step and
#' then call \code{RUMBLE()} on the result.
#'
#' Only performance is evaluated. SHAP values are not computed, because a high
#' agreement between explanations is also found with permuted labels and does not
#' separate signal from noise.
#'
#' @param input,metadata,outcome_var,class_of_interest See \code{\link{RUMBLE}}.
#' @param ... Arguments of \code{\link{RUMBLE}} that define the data preparation
#'   and the models (for example \code{outer_folds}, \code{models},
#'   \code{transform} or \code{min_prevalence}). Use the same values as in the
#'   analysis being checked. Arguments that act only on the explanations are not
#'   accepted.
#' @param n_permutations Integer. Number of analyses with shuffled labels
#'   (default 20). The smallest p-value that can be reached is
#'   \code{1 / (n_permutations + 1)}.
#' @param seed Integer. Seed of the analysis with the real labels (default 42, as
#'   in \code{RUMBLE()}). The permutations use the following integers, both to
#'   shuffle the labels and to create the folds.
#' @param n_workers Integer. Number of analyses that run at the same time
#'   (default 1). Each one uses a single core.
#' @param verbose Logical. Whether to print progress messages.
#'
#' @return A list with:
#' \itemize{
#'   \item \code{summary}: one row per model and metric, with the value obtained
#'     with the real labels (\code{observed}), the mean, standard deviation,
#'     minimum and maximum with shuffled labels, the number of permutations and
#'     \code{p_value}, the fraction of analyses, counting the real one, with a
#'     value at least as high as the observed one.
#'   \item \code{permutations}: the values of each permutation.
#'   \item \code{plot}: observed values against those of the permutations.
#'   \item \code{seeds}, \code{failures}: seeds used and errors of the
#'     permutations that failed.
#' }
#'
#' @examples
#' \dontrun{
#' control <- RUMBLE_negativeControl(
#'   counts, metadata, outcome_var = "group", class_of_interest = "CRC",
#'   outer_folds = 3, n_permutations = 20, n_workers = 4
#' )
#' control$summary
#' control$plot
#' }
#' @seealso \code{\link{RUMBLE}}, \code{\link{RUMBLE_repeated}}
#' @export
RUMBLE_negativeControl <- function(input, metadata = NULL, outcome_var, class_of_interest,
                                   ..., n_permutations = 20L, seed = 42L, n_workers = 1L,
                                   verbose = TRUE) {

  msg <- function(...) if (verbose) message(...)

  if (!is.numeric(n_permutations) || length(n_permutations) != 1L ||
      is.na(n_permutations) || n_permutations < 1) {
    stop("'n_permutations' must be a positive integer.")
  }
  args <- .controlArguments(list(...))

  ## The random number generator of the session is restored at the end
  kind <- RNGkind()
  state <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    RNGkind(kind[1], kind[2], kind[3])
    if (!is.null(state)) assign(".Random.seed", state, envir = globalenv())
  }, add = TRUE)

  prepared <- .prepareAnalysis(
    input = input, metadata = metadata, outcome_var = outcome_var,
    class_of_interest = class_of_interest, tax_level = args$tax_level,
    min_abundance = args$min_abundance, remove_unclassified = args$remove_unclassified,
    unclassified_patterns = args$unclassified_patterns, verbose = verbose
  )
  data <- prepared[c("analysis_df", "filtered_counts")]
  runs <- data.frame(seed = as.integer(seed) + 0:as.integer(n_permutations),
                     permuted = c(FALSE, rep(TRUE, n_permutations)))

  msg("RUMBLE_negativeControl: real labels and ", n_permutations, " permutations.")
  if (n_workers > 1L) {
    cluster <- .repeatCluster(min(n_workers, nrow(runs)))
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    results <- parallel::clusterMap(
      cluster, .runOneControl, runs$seed, runs$permuted,
      MoreArgs = list(data = data, outcome_var = outcome_var, args = args),
      .scheduling = "dynamic"
    )
  } else {
    results <- Map(function(s, p) {
      out <- .runOneControl(s, p, data, outcome_var, args)
      msg("  ", if (p) "permutation" else "real labels", ", seed ", s, ": ",
          if (is.null(out$error)) "done" else paste0("failed (", out$error, ")"))
      out
    }, runs$seed, runs$permuted)
  }

  failed <- vapply(results, function(r) !is.null(r$error), logical(1))
  if (failed[1]) stop("The analysis with the real labels failed: ", results[[1]]$error)
  if (all(failed[-1])) stop("Every permutation failed. First error: ", results[[2]]$error)
  failures <- data.frame(seed = runs$seed[failed],
                         error = vapply(results[failed], function(r) r$error, character(1)))
  if (nrow(failures) > 0L) {
    warning(nrow(failures), " of ", n_permutations, " permutations failed; see 'failures'.")
  }

  observed <- results[[1]]$metrics
  permutations <- dplyr::bind_rows(lapply(results[-1][!failed[-1]], `[[`, "metrics"))
  summary <- .summarizeControl(observed, permutations)

  list(summary = summary, permutations = permutations,
       plot = .plotControl(observed, permutations),
       seeds = runs$seed[!failed], failures = failures)
}

#' Arguments of RUMBLE() that matter without explanations, with its defaults
#' @noRd
.controlArguments <- function(extra) {
  used <- c("tax_level", "correlation_threshold", "outer_folds", "cv_folds", "grid_size",
            "xgb_trees", "rf_trees", "min_prevalence", "min_abundance", "pseudocount",
            "remove_unclassified", "unclassified_patterns", "class_balance_method",
            "models", "rf_tuning", "ensemble_inner", "transform", "xgb_tuning")
  if (length(extra) > 0L && (is.null(names(extra)) || !all(names(extra) %in% used))) {
    stop("Arguments not used in the negative control: ",
         paste(setdiff(names(extra), used), collapse = ", "),
         ". Accepted: ", paste(used, collapse = ", "), ".")
  }
  defaults <- lapply(formals(RUMBLE)[used], eval, envir = baseenv())
  args <- defaults
  args[names(extra)] <- extra
  for (choice in c("class_balance_method", "rf_tuning", "transform", "xgb_tuning")) {
    args[[choice]] <- match.arg(args[[choice]], defaults[[choice]])
  }
  pool <- c("RF", "XGB", "ENET", "KNN")
  if (identical(args$models, "all")) args$models <- pool
  if (!is.character(args$models) || length(args$models) == 0L || !all(args$models %in% pool)) {
    stop("'models' must be \"all\" or a subset of: ", paste(pool, collapse = ", "), ".")
  }
  args
}

#' Nested cross-validation with real or shuffled labels, without explanations
#' @noRd
.runOneControl <- function(seed, permuted, data, outcome_var, args) {
  tryCatch({
    # Same generator and order of calls as RUMBLE(), so that the real labels give
    # the metrics that RUMBLE() reports with this seed
    RNGkind("L'Ecuyer-CMRG")
    set.seed(seed)
    df <- data$analysis_df
    if (permuted) df[[outcome_var]] <- sample(df[[outcome_var]])

    folds <- .createOuterFolds(df, outcome_var, folds = args$outer_folds, seed = seed)
    fold_args <- args[setdiff(names(args), c("tax_level", "remove_unclassified",
                                             "unclassified_patterns", "outer_folds"))]
    fold_results <- suppressWarnings(suppressMessages(do.call(.runOuterFolds, c(
      list(outer_folds_obj = folds, filtered_counts = data$filtered_counts,
           outcome_var = outcome_var, n_cores = 1L, seed = seed, verbose = FALSE),
      fold_args
    ))))
    metrics <- .collectFoldMetrics(fold_results)
    if (nrow(metrics) == 0L) {
      failures <- .collectTuningFailures(fold_results)
      stop("no model produced valid metrics. ",
           if (nrow(failures) > 0L) paste("First error:", failures$error[1]))
    }
    metrics <- metrics %>%
      dplyr::group_by(model, .metric) %>%
      dplyr::summarise(estimate = mean(.estimate, na.rm = TRUE), .groups = "drop")
    list(metrics = data.frame(seed = seed, model = metrics$model, metric = metrics$.metric,
                              estimate = metrics$estimate),
         error = NULL)
  }, error = function(e) list(error = conditionMessage(e)))
}

#' @noRd
.summarizeControl <- function(observed, permutations) {
  dplyr::inner_join(
    dplyr::rename(observed[c("model", "metric", "estimate")], observed = estimate),
    permutations[c("model", "metric", "estimate")], by = c("model", "metric")
  ) %>%
    dplyr::group_by(model, metric, observed) %>%
    dplyr::summarise(
      permuted_mean = mean(estimate), permuted_sd = stats::sd(estimate),
      permuted_min = min(estimate), permuted_max = max(estimate),
      n_permutations = dplyr::n(),
      p_value = (1 + sum(estimate >= observed[1])) / (1 + dplyr::n()), .groups = "drop"
    ) %>%
    as.data.frame()
}

#' @noRd
.plotControl <- function(observed, permutations) {
  names_shown <- c(roc_auc = "ROC AUC", mcc = "MCC")
  chance <- data.frame(metric = factor(names_shown, levels = names_shown), value = c(0.5, 0))
  shown <- function(d) {
    d <- d[d$metric %in% names(names_shown), ]
    d$metric <- factor(names_shown[d$metric], levels = names_shown)
    d
  }
  ggplot2::ggplot(shown(permutations), ggplot2::aes(x = model, y = estimate)) +
    ggplot2::geom_hline(data = chance, ggplot2::aes(yintercept = value),
                        linetype = "dashed", color = "grey60") +
    ggplot2::geom_point(ggplot2::aes(shape = "Permuted labels", color = "Permuted labels"),
                        position = ggplot2::position_jitter(width = 0.15, height = 0, seed = 1),
                        size = 1.8, alpha = 0.7) +
    ggplot2::geom_point(data = shown(observed),
                        ggplot2::aes(shape = "Real labels", color = "Real labels"), size = 3.5) +
    ggplot2::facet_wrap(~metric, scales = "free_y") +
    ggplot2::scale_shape_manual(values = c("Permuted labels" = 16, "Real labels" = 18)) +
    ggplot2::scale_color_manual(values = c("Permuted labels" = "grey45",
                                           "Real labels" = "#BC3C29")) +
    ggplot2::labs(title = "Negative control", x = NULL, y = "Mean of the outer folds",
                  color = NULL, shape = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
}

#' Check whether sequencing depth is mixed with the outcome
#'
#' Samples sequenced more deeply show more taxa and fewer zeros. If depth differs
#' between the classes, a model can partly learn depth instead of biology. With
#' the CLR there is a second route: a taxon that is absent gets a value that
#' depends only on the geometric mean of the sample, so any rare taxon can carry
#' the difference in depth or richness. This function measures both.
#'
#' The result is a warning sign, not a correction. A difference in the number of
#' zeros or in the geometric mean can be technical, biological or both. When it is
#' present, compare the consensus obtained with \code{transform = "clr"} and
#' \code{transform = "log_std"}, which does not use the geometric mean.
#'
#' @param input,metadata,outcome_var,class_of_interest See \code{\link{RUMBLE}}.
#' @param depth Sequencing depth of each sample: the name of a column of
#'   \code{metadata}, a numeric vector named with the samples, or \code{NULL}
#'   (default) to use the total of the counts. Relative abundances have no such
#'   total, so \code{depth} is then required.
#' @param min_prevalence,min_abundance,pseudocount,tax_level,remove_unclassified,unclassified_patterns
#'   See \code{\link{RUMBLE}}; use the same values as in the analysis. The
#'   prevalence filter is applied to the whole cohort, because this is a
#'   description of the data and not an estimate of performance.
#' @param min_absent Integer. Minimum number of samples without a taxon needed to
#'   evaluate it in those samples only (default 20).
#' @param verbose Logical. Whether to print progress messages.
#'
#' @return A list with:
#' \itemize{
#'   \item \code{separation}: for the depth, the number of absent taxa and the log
#'     geometric mean of each sample, the ROC AUC with which that single number
#'     separates the classes (above 0.5, higher in \code{class_of_interest}) and
#'     the p-value of the Wilcoxon test.
#'   \item \code{by_class}: median and quartiles of the same three values.
#'   \item \code{correlation}: Spearman correlation of the depth with the other
#'     two, in all samples and within each class.
#'   \item \code{taxa}: for each taxon, in how many samples it is absent, the ROC
#'     AUC of its relative abundance (\code{auc_relative}), of its CLR value
#'     (\code{auc_clr}) and of the CLR value only in the samples without it
#'     (\code{auc_clr_absent}). \code{clr_gain} is how much further from 0.5 the
#'     CLR is than the relative abundance; the table is sorted by it. Taxa with a
#'     high gain owe much of their separation to the geometric mean.
#'   \item \code{plot}: the three values in each class.
#' }
#'
#' @examples
#' set.seed(1)
#' counts <- matrix(rpois(40 * 20, 5), 40, 20,
#'                  dimnames = list(paste0("S", 1:40), paste0("Taxon", 1:20)))
#' counts[21:40, ] <- counts[21:40, ] * 3
#' metadata <- data.frame(group = rep(c("control", "case"), each = 20),
#'                        row.names = rownames(counts))
#' check <- evaluateSequencingDepth(counts, metadata, "group", "case", verbose = FALSE)
#' check$separation
#' @seealso \code{\link{RUMBLE}}
#' @export
evaluateSequencingDepth <- function(input, metadata = NULL, outcome_var, class_of_interest,
                                    depth = NULL, min_prevalence = 0.05,
                                    min_abundance = 0.0001, pseudocount = 1e-6,
                                    tax_level = NULL, remove_unclassified = FALSE,
                                    unclassified_patterns = "uncultured|unknown|unclassified",
                                    min_absent = 20L, verbose = TRUE) {

  prepared <- .prepareAnalysis(
    input = input, metadata = metadata, outcome_var = outcome_var,
    class_of_interest = class_of_interest, tax_level = tax_level,
    min_abundance = min_abundance, remove_unclassified = remove_unclassified,
    unclassified_patterns = unclassified_patterns, verbose = verbose
  )
  counts <- as.matrix(prepared$filtered_counts)
  group <- prepared$analysis_df[[outcome_var]]
  is_case <- group == class_of_interest
  total <- rowSums(counts)

  if (is.null(depth)) {
    if (max(total) <= 101) {
      stop("The input looks like relative abundances, which do not tell the sequencing ",
           "depth. Give the number of reads of each sample in 'depth'.")
    }
    depth <- total
  } else if (is.character(depth) && length(depth) == 1L) {
    if (!depth %in% colnames(prepared$prep$metadata)) {
      stop("Column '", depth, "' not found in metadata.")
    }
    depth <- as.numeric(prepared$prep$metadata[[depth]])
  } else {
    if (!is.numeric(depth) || is.null(names(depth))) {
      stop("'depth' must be a column of metadata or a numeric vector named with the samples.")
    }
    depth <- unname(depth[rownames(counts)])
  }
  if (anyNA(depth)) stop("'depth' is missing for ", sum(is.na(depth)), " sample(s).")

  relative <- counts / ifelse(total == 0, 1, total)
  kept <- colMeans(relative > min_abundance) >= min_prevalence
  if (!any(kept)) stop("No taxon passes the prevalence filter.")
  counts <- counts[, kept, drop = FALSE]
  relative <- relative[, kept, drop = FALSE]
  logs <- log(ifelse(counts == 0, pseudocount, counts))
  log_mean <- rowMeans(logs)
  clr <- logs - log_mean

  values <- list(depth = depth, absent_taxa = rowSums(counts == 0),
                 log_geometric_mean = log_mean)
  separation <- do.call(rbind, lapply(names(values), function(v) {
    data.frame(value = v, auc = .rankAuc(values[[v]], is_case),
               p_val = suppressWarnings(stats::wilcox.test(values[[v]] ~ group)$p.value))
  }))
  by_class <- do.call(rbind, lapply(names(values), function(v) {
    do.call(rbind, lapply(levels(group), function(g) {
      q <- stats::quantile(values[[v]][group == g], c(0.25, 0.5, 0.75), names = FALSE)
      data.frame(value = v, class = g, n = sum(group == g),
                 median = q[2], q25 = q[1], q75 = q[3])
    }))
  }))
  correlation <- do.call(rbind, lapply(c("all", levels(group)), function(g) {
    i <- if (g == "all") rep(TRUE, length(group)) else group == g
    rho <- function(v) {
      suppressWarnings(stats::cor(depth[i], values[[v]][i], method = "spearman"))
    }
    data.frame(samples = g, n = sum(i), rho_absent_taxa = rho("absent_taxa"),
               rho_log_geometric_mean = rho("log_geometric_mean"))
  }))

  taxa <- data.frame(
    Taxon = colnames(counts), n_absent = unname(colSums(counts == 0)),
    auc_relative = unname(apply(relative, 2, .rankAuc, is_case)),
    auc_clr = unname(apply(clr, 2, .rankAuc, is_case)),
    auc_clr_absent = vapply(seq_len(ncol(counts)), function(j) {
      i <- counts[, j] == 0
      if (sum(i) < min_absent) NA_real_ else .rankAuc(clr[i, j], is_case[i])
    }, numeric(1))
  )
  taxa$clr_gain <- abs(taxa$auc_clr - 0.5) - abs(taxa$auc_relative - 0.5)
  taxa <- taxa[order(-taxa$clr_gain), ]
  rownames(taxa) <- NULL

  if (verbose) {
    message("ROC AUC of each value alone: ",
            paste(separation$value, round(separation$auc, 3), sep = " = ", collapse = "; "), ".")
  }
  list(separation = separation, by_class = by_class, correlation = correlation,
       taxa = taxa, plot = .plotDepth(values, group, separation))
}

#' ROC AUC of a single value: probability that a case has a higher one (ties = 1/2)
#' @noRd
.rankAuc <- function(x, is_case) {
  n1 <- sum(is_case)
  n0 <- sum(!is_case)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  (sum(rank(x)[is_case]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

#' @noRd
.plotDepth <- function(values, group, separation) {
  titles <- c(depth = "Sequencing depth (log10)", absent_taxa = "Absent taxa",
              log_geometric_mean = "Log geometric mean")
  values$depth <- log10(pmax(values$depth, 1))
  labels <- paste0(titles[names(values)], "\nROC AUC = ",
                   format(round(separation$auc, 2), nsmall = 2))
  shown <- data.frame(
    value = unlist(values, use.names = FALSE), group = rep(group, length(values)),
    panel = factor(rep(labels, each = length(group)), levels = labels)
  )
  ggplot2::ggplot(shown, ggplot2::aes(x = group, y = value)) +
    ggplot2::geom_boxplot(ggplot2::aes(color = group), outlier.shape = NA, width = 0.55) +
    ggplot2::geom_point(ggplot2::aes(color = group), alpha = 0.5, size = 1.3,
                        position = ggplot2::position_jitter(width = 0.15, height = 0, seed = 1)) +
    ggplot2::facet_wrap(~panel, scales = "free_y") +
    ggsci::scale_color_nejm() +
    ggplot2::labs(title = "Does sequencing depth differ between the classes?",
                  x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "none")
}
