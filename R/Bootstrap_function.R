#' Assess optimized resistance surfaces by population subsampling
#'
#' Repeatedly partitions populations into fitting and holdout sets, refits an
#' MLPE model for each candidate resistance-distance matrix, and summarizes how
#' consistently each candidate ranks first.
#'
#' @param mod.names Character vector naming the candidate surfaces. Names must
#'   correspond by position to \code{dist.mat} and \code{n.parameters}.
#' @param dist.mat List of symmetric, \code{obs} by \code{obs}
#'   resistance-distance matrices from previously optimized surfaces.
#' @param n.parameters Numeric vector giving the number of fitted parameters in
#'   each candidate model, including the intercept and variance parameters used
#'   for information-criterion calculations.
#' @param sample.prop Proportion of populations sampled without replacement for
#'   model fitting in each iteration. Must leave at least two populations in
#'   at least four populations in the fitting set and two in the holdout set.
#'   Default is \code{0.75}.
#' @param iters Positive integer giving the number of subsampling iterations.
#' @param obs Positive integer giving the number of populations represented by
#'   each matrix. At least six populations are required.
#' @param rank.method Criterion used to rank candidates within each iteration.
#'   One of \code{"AIC"}, \code{"AICc"}, \code{"R2"}, \code{"LL"}, or
#'   \code{"RMSE"}. Smaller values are preferred for AIC, AICc, and RMSE;
#'   larger values are preferred for marginal R-squared and log likelihood.
#' @param genetic.mat Symmetric, \code{obs} by \code{obs} genetic-distance
#'   matrix in the same population order as every matrix in \code{dist.mat}.
#' @param keep Optional binary vector in lower-triangle order. A value of
#'   \code{1} retains a pairwise observation and \code{0} omits it.
#' @param n.cores Number of parallel workers. \code{NULL} or \code{1} runs
#'   serially. Values greater than one create a temporary PSOCK cluster, which
#'   is supported on Windows, macOS, and Linux.
#' @return A data frame with class \code{resga_bootstrap}. Each row represents a
#'   candidate surface and includes \code{avg.AIC}, \code{avg.AICc}, the mean
#'   AICc weight (\code{avg.weight}), mean within-iteration rank
#'   (\code{avg.rank}), mean marginal R-squared (\code{avg.R2m}), mean log
#'   likelihood (\code{avg.LL}), mean holdout RMSE (\code{avg.RMSE}), the count
#'   and percentage of first-place finishes (\code{n} and
#'   \code{Percent.top}), and the supplied parameter count (\code{k}).
#' 
#' @details This procedure is a population-subsampling stability assessment, not
#'   a nonparametric bootstrap of independent observations. Pairwise distances
#'   are dependent, so whole populations are assigned to fitting or holdout
#'   sets before pairwise vectors are constructed.
#'
#'   AIC, AICc, marginal R-squared, and log likelihood describe fits to the
#'   sampled populations. RMSE is calculated from marginal predictions for the
#'   held-out populations. A candidate with a low average rank and a high
#'   \code{Percent.top} is comparatively stable across the sampled population
#'   sets. These summaries do not establish that a resistance surface is the
#'   true ecological process, and they should be interpreted alongside effect
#'   estimates, uncertainty, diagnostics, and a geographic-distance baseline.
#'
#'   Set a random seed before calling this function when reproducible population
#'   partitions are required. The same seed produces the same partitions for
#'   serial and parallel execution.
#' 
#' @export
#' @author Bill Peterman <Peterman.73@@osu.edu>
#' @seealso [MLPE.lmm()], [SS_optim()], [MS_optim()]
#' @examples
#' \dontrun{
#' set.seed(42)
#' xy <- matrix(stats::runif(12), ncol = 2)
#' genetic <- as.matrix(stats::dist(xy))
#' distance <- as.matrix(stats::dist(xy * cbind(1.2, 0.8)))
#' alternative <- as.matrix(stats::dist(cbind(xy[, 1], xy[, 2]^2)))
#'
#' boot.out <- Resist.boot(
#'   mod.names = c("distance", "alternative"),
#'   dist.mat = list(distance, alternative),
#'   n.parameters = c(4, 4),
#'   sample.prop = 0.67,
#'   iters = 20,
#'   obs = nrow(genetic),
#'   rank.method = "RMSE",
#'   genetic.mat = genetic,
#'   n.cores = 2
#' )
#'
#' boot.out
#' }

Resist.boot <-
  function (mod.names,
            dist.mat,
            n.parameters,
            sample.prop = 0.75,
            iters,
            obs,
            rank.method = 'AIC',
            genetic.mat,
            keep = NULL,
            n.cores = NULL) {

    if (length(obs) != 1L || is.na(obs) || !is.numeric(obs) ||
        obs < 6L || obs != floor(obs)) {
      stop("'obs' must be a single integer greater than or equal to 6.")
    }
    obs <- as.integer(obs)
    if (length(iters) != 1L || is.na(iters) || !is.numeric(iters) ||
        iters < 1L || iters != floor(iters)) {
      stop("'iters' must be a single positive integer.")
    }
    iters <- as.integer(iters)
    if (length(sample.prop) != 1L || is.na(sample.prop) ||
        sample.prop <= 0 || sample.prop >= 1) {
      stop("'sample.prop' must be a single number between 0 and 1.")
    }
    if (length(mod.names) != length(dist.mat) ||
        length(n.parameters) != length(dist.mat)) {
      stop("'mod.names', 'dist.mat', and 'n.parameters' must have equal lengths.")
    }
    if (!is.list(dist.mat) || length(dist.mat) == 0L) {
      stop("'dist.mat' must be a nonempty list of distance matrices.")
    }
    if (anyNA(mod.names) || any(!nzchar(mod.names)) || anyDuplicated(mod.names)) {
      stop("'mod.names' must contain unique, nonempty names.")
    }
    if (!is.numeric(n.parameters) || anyNA(n.parameters) ||
        any(n.parameters < 1) || any(n.parameters != floor(n.parameters))) {
      stop("'n.parameters' must contain positive integer counts.")
    }
    valid_matrix <- function(x) {
      is.matrix(x) && is.numeric(x) && identical(dim(x), c(obs, obs))
    }
    if (!valid_matrix(genetic.mat)) {
      stop("'genetic.mat' must be a numeric 'obs' by 'obs' matrix.")
    }
    if (!all(vapply(dist.mat, valid_matrix, logical(1)))) {
      stop("Every element of 'dist.mat' must be a numeric 'obs' by 'obs' matrix.")
    }
    rank.method <- match.arg(rank.method, c("AIC", "AICc", "R2", "LL", "RMSE"))
    n.cores <- .resist_boot_cores(n.cores)

    if(!is.null(keep)) {
      expected_pairs <- obs * (obs - 1) / 2
      if (length(keep) != expected_pairs) {
        stop("'keep' must have one value for each lower-triangle pair: ",
             expected_pairs, " values for 'obs = ", obs, "'.")
      }
      keep.mat <- matrix(0, obs, obs)
      keep.mat[lower.tri(keep.mat)] <- keep
    } else {
      keep.mat <- NULL
    }
    
    sample.n <- floor(sample.prop * obs)
    holdout.n <- obs - sample.n
    if (sample.n < 4L || holdout.n < 2L) {
      stop(
        "'sample.prop' must retain at least four populations for fitting and ",
        "at least two populations for holdout assessment."
      )
    }
    ID <- To.From.ID(sample.n)
    ZZ <- ZZ.mat(ID)

    ho.ID <- To.From.ID(holdout.n)
    
    k.mod <- data.frame(surface = mod.names, k = n.parameters)
    
    sample.list <-
      replicate(iters, sample(obs, size = sample.n, replace = F), simplify = F)
    holdout.list <- plyr::llply(sample.list, function(x) c(1:obs)[!(c(1:obs) %in% x)] )
    names(dist.mat) <- mod.names

    # Execute iterations ------------------------------------------------------
    iteration_args <- list(
      sample.list = sample.list,
      holdout.list = holdout.list,
      genetic.mat = genetic.mat,
      dist.mat = dist.mat,
      keep.mat = keep.mat,
      ID = ID,
      ZZ = ZZ,
      ho.ID = ho.ID,
      n.parameters = n.parameters,
      mod.names = mod.names,
      rank.method = rank.method
    )

    if (n.cores > 1L) {
      cl <- parallel::makeCluster(n.cores)
      on.exit(parallel::stopCluster(cl), add = TRUE)

      package_path <- find.package("ResistanceGA2")
      parallel::clusterCall(
        cl,
        .resist_boot_worker_init,
        package_path = package_path,
        library_paths = .libPaths()
      )
      AIC.tab.list <- parallel::parLapply(
        cl,
        seq_len(iters),
        function(i, args) {
          worker <- get(".resist_boot_iteration", asNamespace("ResistanceGA2"))
          do.call(worker, c(list(i = i), args))
        },
        args = iteration_args
      )
    } else {
      progress_bar <- plyr::progress_text()
      progress_bar$init(iters * length(mod.names))
      AIC.tab.list <- lapply(seq_len(iters), function(i) {
        out <- do.call(.resist_boot_iteration, c(list(i = i), iteration_args))
        for (j in seq_along(dist.mat)) progress_bar$step()
        out
      })
    }

    # Get average weight, rank, and model metrics -----------------------------
    group.list <- AIC.tab.list %>% plyr::ldply(.) %>% dplyr::group_by(., surface)
    boot.avg <-
      group.list %>%
      dplyr::summarise(.,
                       avg.AIC = mean(AIC, na.rm = TRUE),
                       avg.AICc = mean(AICc, na.rm = TRUE),
                       avg.weight = mean(weight, na.rm = TRUE),
                       avg.rank = mean(rank, na.rm = TRUE),
                       avg.R2m = mean(R2m, na.rm = TRUE),
                       avg.LL = mean(LL, na.rm = TRUE),
                       avg.RMSE = mean(RMSE, na.rm = TRUE)) %>%
      plyr::arrange(., avg.rank)

    Freq_Percent <-
      group.list %>%
      dplyr::filter(., rank == 1) %>%
      dplyr::tally(.) %>%
      dplyr::mutate(Percent.top = (100 * n) / iters)

    boot.avg <- dplyr::left_join(boot.avg, Freq_Percent, "surface") %>%
      dplyr::left_join(., k.mod, "surface")
    boot.avg[is.na(boot.avg$n), "n"] <- 0L
    boot.avg[is.na(boot.avg$Percent.top), "Percent.top"] <- 0

    boot.avg <- resga_add_class(boot.avg, "resga_bootstrap")
    return(boot.avg)

  } # End function

.resist_boot_cores <- function(n.cores) {
  if (is.null(n.cores)) {
    return(1L)
  }

  if (length(n.cores) != 1L || is.na(n.cores) || !is.numeric(n.cores) ||
      n.cores < 1L || n.cores != floor(n.cores)) {
    stop("'n.cores' must be NULL or a single positive integer.")
  }
  n.cores <- as.integer(n.cores)

  available <- parallel::detectCores(logical = TRUE)
  if (is.finite(available) && n.cores > available) {
    warning("'n.cores' exceeds the detected logical-core count; using ", available, ".")
    n.cores <- available
  }

  n.cores
}

.resist_boot_worker_init <- function(package_path, library_paths) {
  .libPaths(library_paths)

  installed <- file.exists(file.path(package_path, "Meta", "package.rds"))
  if (installed) {
    library("ResistanceGA2", character.only = TRUE, lib.loc = dirname(package_path))
  } else {
    if (!requireNamespace("pkgload", quietly = TRUE)) {
      stop("Parallel source-tree testing requires the 'pkgload' package.")
    }
    pkgload::load_all(package_path, quiet = TRUE)
  }

  invisible(TRUE)
}

.resist_boot_iteration <- function(i,
                                   sample.list,
                                   holdout.list,
                                   genetic.mat,
                                   dist.mat,
                                   keep.mat,
                                   ID,
                                   ZZ,
                                   ho.ID,
                                   n.parameters,
                                   mod.names,
                                   rank.method) {
      samp <- sort(sample.list[[i]])
      ho <- sort(holdout.list[[i]])
      genetic.samp <- lower(genetic.mat[samp, samp])
      keep.samp <- try(lower(keep.mat[samp, samp]), silent = TRUE)
      if(inherits(keep.samp, "try-error")) {
        keep.samp <- NULL
      } 
      
      ho_genetic.samp <- lower(genetic.mat[ho, ho])
      keep.ho <- try(lower(keep.mat[ho, ho]), silent = TRUE)
      if (inherits(keep.ho, "try-error")) {
        keep.ho <- NULL
      }
      AICc.tab <- vector(mode = "list", length = length(dist.mat))
      
      for (j in seq_along(dist.mat)) {
        # composite model
        dat <- lower(dist.mat[[j]][samp, samp])
        ho.dat <- lower(dist.mat[[j]][ho, ho])
        
        pred.dat <- data.frame(ho.ID, 
                               resistance = ho.dat, 
                               response = ho_genetic.samp)
        colnames(pred.dat) <- c("pop1", "pop2", "resistance", "response")
        
        keep_pred <- pred.dat$response != -1
        if (!is.null(keep.ho)) {
          keep_pred <- keep_pred & keep.ho == 1
        }
        pred.dat <- pred.dat[keep_pred, , drop = FALSE]
        
        AICc <- boot.AICc(
          response = genetic.samp,
          resistance = dat,
          ID = ID,
          ZZ = ZZ,
          k = n.parameters[j],
          pred.dat = pred.dat,
          obs = length(samp),
          keep = keep.samp
        )
        
        mod.aic <- data.frame(mod.names[j], n.parameters[j], AICc)
        names(mod.aic) <- c("surface", "k", "AIC","AICc", "R2m", "LL", 'RMSE')
        
        AICc.tab[[j]] <- mod.aic
        
      } # Close composite loop
      # Calculate Delta AICc, weight, and rank
      AICc.tab <- plyr::ldply(AICc.tab, "identity")
      
        AICc.tab <- AICc.tab %>%
        plyr::mutate(., delta = AICc - min(AICc, na.rm = TRUE)) %>%
        dplyr::mutate(., weight = (exp(-0.5 * delta)) / sum(exp(-0.5 * delta))) %>%
        dplyr::mutate(., iteration = i)
      
      if(rank.method == 'LL') {
        AICc.tab <- dplyr::mutate(
          AICc.tab,
          rank = dplyr::dense_rank(dplyr::desc(LL))
        )
      } else if (rank.method == 'AIC') {
        AICc.tab <- dplyr::mutate(AICc.tab, rank = dplyr::dense_rank(AIC))
      } else if(rank.method == 'R2'){
        AICc.tab <- dplyr::mutate(
          AICc.tab,
          rank = dplyr::dense_rank(dplyr::desc(R2m))
        )
      } else if(rank.method == 'RMSE'){
        AICc.tab <- dplyr::mutate(AICc.tab, rank = dplyr::dense_rank(RMSE))
      } else {
        AICc.tab <- dplyr::mutate(AICc.tab, rank = dplyr::dense_rank(AICc))
      }
      
      AICc.tab
}

#!#!#!#!#!#!#!#!#!#!#!#!
# Other necessary functions
#!#!#!#!#!#!#!#!#!#!#!#!

# Make to-from population list
# To.From.ID <- function(POPS) {
#   tmp <- matrix(nrow = POPS, ncol = POPS)
#   dimnames(tmp) <- list(1:POPS, 1:POPS)
#   tmp2 <- as.data.frame(which(row(tmp) < col(tmp), arr.ind = TRUE))
#   tmp2[[2]] <- dimnames(tmp)[[2]][tmp2$col]
#   tmp2[[1]] <- dimnames(tmp)[[2]][tmp2$row]
#   colnames(tmp2) <- c("pop1", "pop2")
#   as.numeric(tmp2$pop1)
#   as.numeric(tmp2$pop2)
#   ID <- plyr::arrange(tmp2, as.numeric(pop1), as.numeric(pop2))
#   #   ID<-tmp2[with(tmp2, order(pop1, pop2)), ]
#   p1 <- ID[POPS - 1, 1]
#   p2 <- ID[POPS - 1, 2]
#   ID[POPS - 1, 1] <- p2
#   ID[POPS - 1, 2] <- p1
#   ID$pop1 <- factor(ID$pop1)
#   ID$pop2 <- factor(ID$pop2)
#   return(ID)
# }

# Create ZZ matrix for mixed effects model
ZZ.mat <- function(ID) {
  Zl <-
    lapply(c("pop1", "pop2"), function(nm)
      Matrix::fac2sparse(ID[[nm]], "d", drop = FALSE))
  ZZ <- Reduce("+", Zl[-1], Zl[[1]])
  return(ZZ)
}

# Bootstrap MLPE
boot.AICc <- function(response, resistance, ID, ZZ, k, obs, pred.dat, keep = NULL) {
  resistance <- scale(resistance, center = TRUE, scale = TRUE)
  dat <- data.frame(ID, resistance = resistance, response = response)
  colnames(dat) <- c("pop1", "pop2", "resistance", "response")
  dat <- .mlpe_attach_workflow_pairs(dat, ID)

  formula <- .mlpe_formula_from_data(
    data = dat,
    response = "response",
    predictor = "resistance",
    fallback = response ~ resistance + (1 | pop1)
  )
  
  fit.mod <- .rga_fit_mlpe(formula = formula,
                           data = dat,
                           REML = FALSE,
                           ZZ = ZZ,
                           keep = keep)
  
  R.sq <- MuMIn::r.squaredGLMM(fit.mod)[[1]]
  LL <- logLik(fit.mod)
  mod.AIC <- (-2 * LL) + (2 * k)
  AICc <- mod.AIC + ((2 * k * (k + 1)) / max((obs - k - 1), 1))
  
  pred.dat$resistance <-
    (pred.dat$resistance - attr(resistance, "scaled:center")) /
    attr(resistance, "scaled:scale")

  if (nrow(pred.dat) > 0L) {
    pred <- stats::predict(
      fit.mod,
      newdata = pred.dat,
      re.form = NA,
      allow.new.levels = TRUE
    )
    RMSE_mod <- sqrt(mean((pred - pred.dat$response) ^ 2, na.rm = TRUE))
  } else {
    RMSE_mod <- NA_real_
  }
  
  out <- data.frame(AIC = mod.AIC, 
                    AICc = AICc, 
                    R2m = R.sq,
                    LL = LL,
                    RMSE = RMSE_mod)
  return(out)
}
