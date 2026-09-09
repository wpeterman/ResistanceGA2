# Internal helpers for ResistanceGA2 result objects -----------------------

resga_add_class <- function(x, class_name) {
  current <- class(x)

  if (is.null(current)) {
    class(x) <- class_name
  } else {
    class(x) <- unique(c(class_name, current))
  }

  x
}

resga_pick_column <- function(x, candidates) {
  hit <- intersect(candidates, names(x))
  if (length(hit) == 0) {
    return(NULL)
  }

  hit[[1]]
}

resga_first_numeric_column <- function(x) {
  numeric_cols <- names(x)[vapply(x, is.numeric, logical(1))]
  if (length(numeric_cols) == 0) {
    return(NULL)
  }

  numeric_cols[[1]]
}

resga_label_column <- function(x) {
  resga_pick_column(x, c("Surface", "surface", "model", "name"))
}

resga_direction <- function(metric) {
  if (is.null(metric)) {
    return("ascending")
  }

  if (metric %in% c("AIC", "AICc", "avg.AIC", "avg.AICc", "avg.rank",
                    "delta", "delta.AICc", "RMSE", "avg.RMSE")) {
    return("ascending")
  }

  "descending"
}

resga_rank_table <- function(x, preferred) {
  x <- resga_plain_table(x)
  metric <- resga_pick_column(x, preferred)

  if (is.null(metric)) {
    metric <- resga_first_numeric_column(x)
  }

  direction <- resga_direction(metric)

  if (!is.null(metric)) {
    ord <- order(x[[metric]], decreasing = identical(direction, "descending"),
                 na.last = TRUE)
    x <- x[ord, , drop = FALSE]
  }

  list(
    table = x,
    metric = metric,
    direction = direction,
    label = resga_label_column(x)
  )
}

resga_head_table <- function(x, n = 6L) {
  n <- as.integer(n)
  if (length(n) != 1L || is.na(n) || n < 1L) {
    stop("'n' must be a single positive integer.", call. = FALSE)
  }

  utils::head(resga_plain_table(x), n = n)
}

resga_plain_table <- function(x) {
  if (!is.data.frame(x)) {
    return(x)
  }

  class(x) <- setdiff(
    class(x),
    grep("^(resga_|summary\\.resga_)", class(x), value = TRUE)
  )

  if (length(class(x)) == 0) {
    class(x) <- "data.frame"
  }

  x
}

resga_minutes <- function(seconds) {
  as.numeric(seconds) / 60
}

resga_barplot <- function(values,
                          labels,
                          main,
                          xlab,
                          default_col = "steelblue",
                          ...) {
  supplied <- list(...)
  defaults <- list(
    height = rev(values),
    names.arg = rev(labels),
    horiz = TRUE,
    las = 1,
    col = default_col,
    border = NA,
    main = main,
    xlab = xlab
  )
  defaults[names(supplied)] <- NULL
  do.call(graphics::barplot, c(defaults, supplied))
}

resga_fixed_effects <- function(fit) {
  if (!inherits(fit, "merMod")) {
    return(NULL)
  }

  out <- as.data.frame(stats::coef(summary(fit)))
  out$term <- rownames(out)
  rownames(out) <- NULL
  out[, c("term", setdiff(names(out), "term")), drop = FALSE]
}

resga_response_data <- function(fit) {
  if (!inherits(fit, "merMod")) {
    stop("No fitted MLPE model is available for a response plot.", call. = FALSE)
  }

  frame <- stats::model.frame(fit)
  observed <- stats::model.response(frame)
  fitted <- stats::predict(fit, re.form = NA)

  data.frame(
    observed = as.numeric(observed),
    fitted = as.numeric(fitted)
  )
}

resga_response_plot <- function(fit,
                                main,
                                xlab = "Marginal fitted response",
                                ylab = "Observed response",
                                ...) {
  response <- resga_response_data(fit)
  supplied <- list(...)
  defaults <- list(
    x = response$fitted,
    y = response$observed,
    xlab = xlab,
    ylab = ylab,
    main = main,
    pch = 16,
    col = grDevices::adjustcolor("steelblue4", alpha.f = 0.55)
  )
  defaults[names(supplied)] <- NULL
  do.call(graphics::plot, c(defaults, supplied))
  graphics::abline(a = 0, b = 1, lty = 2, col = "gray40")
  invisible(response)
}

resga_ss_fit <- function(x, model = NULL) {
  if (is.null(model)) {
    model <- summary(x)$best_surface
  }
  if (length(model) != 1L || is.na(model) || !nzchar(model)) {
    stop("Could not identify a fitted model to plot.", call. = FALSE)
  }
  if (is.null(x$MLPE.list[[model]])) {
    stop("Model '", model, "' is not present in 'x$MLPE.list'.", call. = FALSE)
  }

  list(name = model, fit = x$MLPE.list[[model]])
}

resga_is_replicated_all_comb <- function(x) {
  length(x) > 0 &&
    !is.null(names(x)) &&
    all(startsWith(names(x), "rep_")) &&
    all(vapply(x, function(run) {
      is.list(run) && "summary.table" %in% names(run)
    }, logical(1)))
}

resga_all_comb_runs <- function(x) {
  if (resga_is_replicated_all_comb(x)) {
    return(x)
  }

  list(rep_1 = x)
}

#' S3 methods for ResistanceGA2 result objects
#'
#' S3 methods that provide concise printing, structured summaries, fitted
#' response plots, and model-support plots for outputs returned by
#' \code{\link{Resist.boot}}, \code{\link{SS_optim}}, \code{\link{MS_optim}},
#' and \code{\link{all_comb}}.
#'
#' @param x A ResistanceGA2 result object.
#' @param object A ResistanceGA2 result object.
#' @param n A positive integer giving the maximum number of table rows to print.
#' @param metric Character string naming the model-support metric to plot. Lower
#'   values are better for AIC, AICc, delta AICc, rank, and RMSE. Higher values
#'   are better for model weight, percent top-ranked, R-squared, and
#'   log-likelihood.
#' @param top_n A positive integer giving the maximum number of models or
#'   surfaces to display.
#' @param type Plot to draw. For single-surface results, use
#'   \code{"response"} for observed response against marginal fitted values or
#'   \code{"ranking"} for a model-support bar plot. For multisurface results,
#'   use \code{"response"}, \code{"contribution"}, or \code{"fit"}.
#' @param model Optional model name for a single-surface response plot. The
#'   top-ranked model is used by default.
#' @param main Optional character string used as the plot title.
#' @param ... Additional graphical arguments passed to \code{plot()} or
#'   \code{barplot()}.
#'
#' @return The \code{print()} methods return \code{x} invisibly. The
#'   \code{summary()} methods return a named list with the class shown below:
#'   \itemize{
#'     \item \code{summary.resga_bootstrap}: \code{n_models},
#'       \code{best_surface}, \code{metric}, ranked \code{table}, and print
#'       limit \code{n}.
#'     \item \code{summary.resga_ss_optim}: model counts, top surface and AICc,
#'       run time, ranked \code{table}, the top fitted \code{model}, its
#'       \code{fixed_effects} table, and print limit \code{n}.
#'     \item \code{summary.resga_ms_optim}: top surface, \code{fit_table},
#'       \code{contribution_table}, fitted \code{model},
#'       \code{fixed_effects}, and print limit \code{n}.
#'     \item \code{summary.resga_all_comb}: whether the analysis contains
#'       replicated runs, the number of runs, top models by run, replicate
#'       consensus, and the single-run model and bootstrap tables when
#'       applicable.
#'   }
#'   The \code{plot()} methods return the data shown in the plot invisibly.
#'   Response plots return columns \code{observed} and \code{fitted}, where
#'   \code{fitted} excludes MLPE random effects and is on the response scale.
#'
#' @details
#' The response plot compares observed values with predictions from the fixed
#' effects of the fitted MLPE model. The dashed one-to-one line marks exact
#' agreement. Systematic curvature or changing vertical spread indicates that
#' the fitted mean or variance structure may be inadequate. This plot is a
#' diagnostic, not evidence that an optimized resistance surface will predict
#' new populations or landscapes.
#'
#' Model-support plots retain the scale of the selected metric. AIC and AICc
#' values are meaningful only within the candidate set fitted to the same
#' response and observations. Percent contributions describe the fitted
#' composite surface; they are not independent effect sizes and should not be
#' applied to the component rasters a second time.
#'
#' @examples
#' ss <- readRDS(system.file(
#'   "extdata", "vignette-results", "ss_optim_results.rds",
#'   package = "ResistanceGA2"
#' ))
#' summary(ss)
#' plot(ss, type = "response")
#' plot(ss, type = "ranking", metric = "AICc")
#'
#' ms <- readRDS(system.file(
#'   "extdata", "vignette-results", "ms_optim_results.rds",
#'   package = "ResistanceGA2"
#' ))
#' summary(ms)
#' plot(ms, type = "contribution")
#'
#' @seealso \code{\link{SS_optim}}, \code{\link{MS_optim}},
#'   \code{\link{all_comb}}, \code{\link{Resist.boot}},
#'   \code{\link{Diagnostic.Plots}}
#'
#' @name ResistanceGA2-result-methods
NULL

#' @rdname ResistanceGA2-result-methods
#' @method print resga_bootstrap
#' @export
print.resga_bootstrap <- function(x, n = 6L, ...) {
  print(summary(x, n = n, ...))
  invisible(x)
}

#' @rdname ResistanceGA2-result-methods
#' @method summary resga_bootstrap
#' @export
summary.resga_bootstrap <- function(object, n = 6L, ...) {
  ranked <- resga_rank_table(
    object,
    preferred = c("avg.rank", "avg.AICc", "avg.weight", "Percent.top", "support")
  )

  best_surface <- NA_character_
  if (!is.null(ranked$label) && nrow(ranked$table) > 0) {
    best_surface <- as.character(ranked$table[[ranked$label]][1])
  }

  structure(
    list(
      n_models = nrow(object),
      best_surface = best_surface,
      metric = ranked$metric,
      table = ranked$table,
      n = as.integer(n)
    ),
    class = "summary.resga_bootstrap"
  )
}

#' @rdname ResistanceGA2-result-methods
#' @method print summary.resga_bootstrap
#' @export
print.summary.resga_bootstrap <- function(x, ...) {
  cat("ResistanceGA2 bootstrap results\n")
  cat("  models evaluated:", x$n_models, "\n")

  if (!is.na(x$best_surface)) {
    cat("  top-supported model:", x$best_surface, "\n")
  }

  if (!is.null(x$metric)) {
    cat("  ranked by:", x$metric, "\n")
  }

  cat("\n")
  print(resga_head_table(x$table, x$n), row.names = FALSE)
  invisible(x)
}

#' @rdname ResistanceGA2-result-methods
#' @method plot resga_bootstrap
#' @export
plot.resga_bootstrap <- function(x,
                                 metric = c("avg.weight", "Percent.top", "avg.rank"),
                                 top_n = 10L,
                                 main = NULL,
                                 ...) {
  ranked <- resga_rank_table(x, preferred = metric)

  if (is.null(ranked$metric) || is.null(ranked$label)) {
    stop("No plottable ranking columns were found in this bootstrap result.")
  }

  top <- resga_head_table(ranked$table, top_n)
  if (is.null(main)) {
    main <- "Bootstrap model support"
  }

  xlab <- ranked$metric
  if (identical(ranked$direction, "ascending")) {
    xlab <- paste0(xlab, " (lower is better)")
  }

  resga_barplot(
    values = top[[ranked$metric]],
    labels = as.character(top[[ranked$label]]),
    main = main,
    xlab = xlab,
    ...
  )

  invisible(top)
}

#' @rdname ResistanceGA2-result-methods
#' @method print resga_ss_optim
#' @export
print.resga_ss_optim <- function(x, n = 6L, ...) {
  print(summary(x, n = n, ...))
  invisible(x)
}

#' @rdname ResistanceGA2-result-methods
#' @method summary resga_ss_optim
#' @export
summary.resga_ss_optim <- function(object, n = 6L, ...) {
  ranked <- resga_rank_table(
    object$AICc,
    preferred = c("AICc", "AIC", "R2m", "LL")
  )

  best_surface <- NA_character_
  best_aicc <- NA_real_

  if (!is.null(ranked$label) && nrow(ranked$table) > 0) {
    best_surface <- as.character(ranked$table[[ranked$label]][1])
  }
  if ("AICc" %in% names(ranked$table) && nrow(ranked$table) > 0) {
    best_aicc <- ranked$table$AICc[1]
  }
  best_model <- if (!is.na(best_surface)) object$MLPE.list[[best_surface]] else NULL

  structure(
    list(
      n_models = if (is.null(object$AICc)) 0L else nrow(object$AICc),
      best_surface = best_surface,
      best_aicc = best_aicc,
      run_time = object$Run.Time,
      categorical_surfaces = if (is.null(object$CategoricalResults)) 0L else nrow(object$CategoricalResults),
      continuous_surfaces = if (is.null(object$ContinuousResults)) 0L else nrow(object$ContinuousResults),
      table = ranked$table,
      model = best_model,
      fixed_effects = resga_fixed_effects(best_model),
      n = as.integer(n)
    ),
    class = "summary.resga_ss_optim"
  )
}

#' @rdname ResistanceGA2-result-methods
#' @method print summary.resga_ss_optim
#' @export
print.summary.resga_ss_optim <- function(x, ...) {
  cat("ResistanceGA2 single-surface optimization\n")
  cat("  models evaluated:", x$n_models, "\n")
  cat("  categorical surfaces:", x$categorical_surfaces, "\n")
  cat("  continuous surfaces:", x$continuous_surfaces, "\n")

  if (!is.na(x$best_surface)) {
    cat("  best surface:", x$best_surface, "\n")
  }

  if (!is.na(x$best_aicc)) {
    cat("  best AICc:", signif(x$best_aicc, 6), "\n")
  }

  if (!is.null(x$run_time) && length(x$run_time) == 1L && is.finite(x$run_time)) {
    cat("  run time (min):", signif(resga_minutes(x$run_time), 6), "\n")
  }

  cat("\n")
  print(resga_head_table(x$table, x$n), row.names = FALSE)
  if (!is.null(x$fixed_effects)) {
    cat("\nFixed effects for the top model\n")
    print(x$fixed_effects, row.names = FALSE)
  }
  invisible(x)
}

#' @rdname ResistanceGA2-result-methods
#' @method plot resga_ss_optim
#' @export
plot.resga_ss_optim <- function(x,
                                type = c("response", "ranking"),
                                metric = c("AICc", "delta.AICc", "R2m", "LL"),
                                top_n = 10L,
                                model = NULL,
                                main = NULL,
                                ...) {
  type <- match.arg(type)
  if (identical(type, "response")) {
    selected <- resga_ss_fit(x, model = model)
    if (is.null(main)) {
      main <- paste("MLPE response:", selected$name)
    }
    return(resga_response_plot(selected$fit, main = main, ...))
  }

  tab <- x$AICc

  if (!"delta.AICc" %in% names(tab) && "AICc" %in% names(tab)) {
    tab$delta.AICc <- tab$AICc - min(tab$AICc, na.rm = TRUE)
  }

  ranked <- resga_rank_table(tab, preferred = metric)

  if (is.null(ranked$metric) || is.null(ranked$label)) {
    stop("No plottable ranking columns were found in this SS_optim result.")
  }

  top <- resga_head_table(ranked$table, top_n)
  if (is.null(main)) {
    main <- "Single-surface model ranking"
  }

  xlab <- ranked$metric
  if (identical(ranked$direction, "ascending")) {
    xlab <- paste0(xlab, " (lower is better)")
  }

  resga_barplot(
    values = top[[ranked$metric]],
    labels = as.character(top[[ranked$label]]),
    main = main,
    xlab = xlab,
    ...
  )

  invisible(top)
}

#' @rdname ResistanceGA2-result-methods
#' @method print resga_ms_optim
#' @export
print.resga_ms_optim <- function(x, n = 6L, ...) {
  print(summary(x, n = n, ...))
  invisible(x)
}

#' @rdname ResistanceGA2-result-methods
#' @method summary resga_ms_optim
#' @export
summary.resga_ms_optim <- function(object, n = 6L, ...) {
  ranked <- resga_rank_table(
    object$AICc.tab,
    preferred = c("AICc", "AIC", "R2m", "LL")
  )
  contribution <- resga_rank_table(
    object$percent.contribution,
    preferred = c("mean", "weight")
  )$table

  best_surface <- NA_character_
  if (!is.null(ranked$label) && nrow(ranked$table) > 0) {
    best_surface <- as.character(ranked$table[[ranked$label]][1])
  }

  structure(
    list(
      best_surface = best_surface,
      fit_table = ranked$table,
      contribution_table = contribution,
      model = object$MLPE.model_REML,
      fixed_effects = resga_fixed_effects(object$MLPE.model_REML),
      n = as.integer(n)
    ),
    class = "summary.resga_ms_optim"
  )
}

#' @rdname ResistanceGA2-result-methods
#' @method print summary.resga_ms_optim
#' @export
print.summary.resga_ms_optim <- function(x, ...) {
  cat("ResistanceGA2 multisurface optimization\n")

  if (!is.na(x$best_surface)) {
    cat("  best surface:", x$best_surface, "\n")
  }

  cat("\nBest-fit table\n")
  print(resga_head_table(x$fit_table, 1L), row.names = FALSE)

  if (!is.null(x$contribution_table) && nrow(x$contribution_table) > 0) {
    cat("\nPercent contribution\n")
    print(resga_head_table(x$contribution_table, x$n), row.names = FALSE)
  }
  if (!is.null(x$fixed_effects)) {
    cat("\nFixed effects\n")
    print(x$fixed_effects, row.names = FALSE)
  }

  invisible(x)
}

#' @rdname ResistanceGA2-result-methods
#' @method plot resga_ms_optim
#' @export
plot.resga_ms_optim <- function(x,
                                type = c("response", "contribution", "fit"),
                                metric = c("mean", "AICc", "R2m", "LL"),
                                top_n = 10L,
                                main = NULL,
                                ...) {
  type <- match.arg(type)

  if (identical(type, "response")) {
    if (is.null(main)) {
      main <- "Multisurface MLPE response"
    }
    return(resga_response_plot(x$MLPE.model_REML, main = main, ...))
  }

  if (identical(type, "contribution")) {
    tab <- resga_rank_table(
      x$percent.contribution,
      preferred = c("mean", "weight")
    )

    if (is.null(tab$metric) || is.null(tab$label)) {
      stop("No contribution columns were found in this MS_optim result.")
    }

    top <- resga_head_table(tab$table, top_n)
    if (is.null(main)) {
      main <- "Multisurface percent contribution"
    }

    resga_barplot(
      values = top[[tab$metric]],
      labels = as.character(top[[tab$label]]),
      main = main,
      xlab = tab$metric,
      default_col = "darkolivegreen3",
      ...
    )

    return(invisible(top))
  }

  ranked <- resga_rank_table(x$AICc.tab, preferred = metric)

  if (is.null(ranked$metric) || is.null(ranked$label)) {
    stop("No plottable fit columns were found in this MS_optim result.")
  }

  top <- resga_head_table(ranked$table, top_n)
  if (is.null(main)) {
    main <- "Multisurface model fit"
  }

  xlab <- ranked$metric
  if (identical(ranked$direction, "ascending")) {
    xlab <- paste0(xlab, " (lower is better)")
  }

  resga_barplot(
    values = top[[ranked$metric]],
    labels = as.character(top[[ranked$label]]),
    main = main,
    xlab = xlab,
    default_col = "darkolivegreen3",
    ...
  )

  invisible(top)
}

#' @rdname ResistanceGA2-result-methods
#' @method print resga_all_comb
#' @export
print.resga_all_comb <- function(x, n = 6L, ...) {
  print(summary(x, n = n, ...))
  invisible(x)
}

#' @rdname ResistanceGA2-result-methods
#' @method summary resga_all_comb
#' @export
summary.resga_all_comb <- function(object, n = 6L, ...) {
  runs <- resga_all_comb_runs(object)

  best_by_run <- lapply(seq_along(runs), function(i) {
    run_name <- names(runs)[i]
    run <- runs[[i]]
    summary_ranked <- resga_rank_table(
      run$summary.table,
      preferred = c("AICc", "delta.AICc", "weight")
    )
    boot_ranked <- NULL
    if (is.data.frame(run$boot.results)) {
      boot_ranked <- resga_rank_table(
        run$boot.results,
        preferred = c("avg.rank", "avg.AICc", "avg.weight", "Percent.top", "support")
      )
    }

    data.frame(
      replicate = run_name,
      best_model = if (is.null(summary_ranked$label) || nrow(summary_ranked$table) == 0) {
        NA_character_
      } else {
        as.character(summary_ranked$table[[summary_ranked$label]][1])
      },
      best_bootstrap_model = if (is.null(boot_ranked) || is.null(boot_ranked$label) ||
                                 nrow(boot_ranked$table) == 0) {
        NA_character_
      } else {
        as.character(boot_ranked$table[[boot_ranked$label]][1])
      },
      stringsAsFactors = FALSE
    )
  })

  best_by_run <- do.call(rbind, best_by_run)
  consensus_tab <- sort(table(best_by_run$best_model), decreasing = TRUE)
  consensus <- data.frame(
    best_model = names(consensus_tab),
    n_runs = as.integer(consensus_tab),
    stringsAsFactors = FALSE
  )

  single_run <- !resga_is_replicated_all_comb(object)
  summary_table <- NULL
  bootstrap_table <- NULL

  if (single_run) {
    summary_table <- resga_rank_table(
      object$summary.table,
      preferred = c("AICc", "delta.AICc", "weight")
    )$table
    if (is.data.frame(object$boot.results)) {
      bootstrap_table <- resga_rank_table(
        object$boot.results,
        preferred = c("avg.rank", "avg.AICc", "avg.weight", "Percent.top", "support")
      )$table
    }
  }

  structure(
    list(
      replicated = !single_run,
      n_runs = length(runs),
      best_by_run = best_by_run,
      consensus = consensus,
      summary_table = summary_table,
      bootstrap_table = bootstrap_table,
      n = as.integer(n)
    ),
    class = "summary.resga_all_comb"
  )
}

#' @rdname ResistanceGA2-result-methods
#' @method print summary.resga_all_comb
#' @export
print.summary.resga_all_comb <- function(x, ...) {
  cat("ResistanceGA2 all-combinations analysis\n")
  cat("  replicate runs:", x$n_runs, "\n")

  if (!x$replicated && !is.null(x$summary_table)) {
    cat("\nCandidate models\n")
    print(resga_head_table(x$summary_table, x$n), row.names = FALSE)

    if (!is.null(x$bootstrap_table)) {
      cat("\nBootstrap support\n")
      print(resga_head_table(x$bootstrap_table, x$n), row.names = FALSE)
    }

    return(invisible(x))
  }

  cat("\nBest model by replicate\n")
  print(x$best_by_run, row.names = FALSE)

  if (nrow(x$consensus) > 0) {
    cat("\nConsensus across replicates\n")
    print(x$consensus, row.names = FALSE)
  }

  invisible(x)
}

#' @rdname ResistanceGA2-result-methods
#' @method plot resga_all_comb
#' @export
plot.resga_all_comb <- function(x,
                                metric = c("avg.weight", "Percent.top", "AICc"),
                                top_n = 10L,
                                main = NULL,
                                ...) {
  if (!resga_is_replicated_all_comb(x)) {
    if (is.data.frame(x$boot.results)) {
      boot_ranked <- resga_rank_table(
        x$boot.results,
        preferred = metric
      )

      if (!is.null(boot_ranked$metric) && !is.null(boot_ranked$label)) {
        top <- resga_head_table(boot_ranked$table, top_n)
        if (is.null(main)) {
          main <- "All-combinations bootstrap support"
        }

        xlab <- boot_ranked$metric
        if (identical(boot_ranked$direction, "ascending")) {
          xlab <- paste0(xlab, " (lower is better)")
        }

        resga_barplot(
          values = top[[boot_ranked$metric]],
          labels = as.character(top[[boot_ranked$label]]),
          main = main,
          xlab = xlab,
          default_col = "tan3",
          ...
        )

        return(invisible(top))
      }
    }

    ranked <- resga_rank_table(
      x$summary.table,
      preferred = c("AICc", "delta.AICc", "weight")
    )

    if (is.null(ranked$metric) || is.null(ranked$label)) {
      stop("No plottable ranking columns were found in this all_comb result.")
    }

    top <- resga_head_table(ranked$table, top_n)
    if (is.null(main)) {
      main <- "All-combinations model ranking"
    }

    xlab <- ranked$metric
    if (identical(ranked$direction, "ascending")) {
      xlab <- paste0(xlab, " (lower is better)")
    }

    resga_barplot(
      values = top[[ranked$metric]],
      labels = as.character(top[[ranked$label]]),
      main = main,
      xlab = xlab,
      default_col = "tan3",
      ...
    )

    return(invisible(top))
  }

  runs <- summary(x)$consensus
  if (nrow(runs) == 0) {
    stop("No replicate consensus information is available to plot.")
  }

  if (is.null(main)) {
    main <- "Best model frequency across replicates"
  }

  resga_barplot(
    values = runs$n_runs,
    labels = as.character(runs$best_model),
    main = main,
    xlab = "Number of replicate wins",
    default_col = "tan3",
    ...
  )

  invisible(runs)
}
