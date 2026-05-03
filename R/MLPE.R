# Run Mixed effects models, recover parameter estimates
#' Legacy convenience wrapper for a single MLPE resistance predictor
#'
#' This function accepts a vector, matrix, \code{dist} object, or file path for a
#' single pairwise resistance-distance predictor and fits a one-predictor MLPE
#' model. It is retained for backward compatibility. For new analyses, prefer
#' \code{\link[ResistanceGA2]{mlpe_data}} and \code{\link[ResistanceGA2]{mlpe}},
#' which support explicit endpoint-pair columns, omitted observations, and
#' multiple dyadic random-intercept terms.
#'
#' @param resistance Path to a Circuitscape resistance output file, or a
#'   vector, matrix, or \code{dist} object of pairwise resistance distances.
#' @param pairwise.genetic Lower half of pairwise genetic distance matrix
#' @param REML Logical. If TRUE, mixed effects model will be fit using restricted maximum likelihood. Default = FALSE
#' @param ID The to_from ID list for the MLPE model. The function will automatically create this object, but it can be specified directly from the output of \code{gdist.prep} or \code{jl.prep} (Default = NULL)
#' @param ZZ The sparse matrix object for the MLPE model. The function will automatically create this object, but it can be specified directly from the output of \code{gdist.prep} or \code{jl.prep} (Default = NULL)
#' @param scale Specify whether the pairwise distance values be scaled and centered (Default = TRUE)
#' @return A lmer object from the fitted model
#' @details An AIC value will only be returned if \code{REML = FALSE}

#' @export
#' @keywords internal
#' @author Bill Peterman <Peterman.73@@osu.edu>
#' @usage MLPE.lmm(resistance, 
#'                 pairwise.genetic, 
#'                 REML = FALSE, 
#'                 ID = NULL, 
#'                 ZZ = NULL,
#'                 scale = TRUE)
#' @references Clarke, R. T., P. Rothery, and A. F. Raybould. 2002. Confidence limits for regression relationships between distance matrices: Estimating gene flow with distance. Journal of Agricultural, Biological, and Environmental Statistics 7:361-372.
#' 
#' 
#' @examples
#' \dontrun{
#' fit <- MLPE.lmm(
#'   resistance = lower(resist_list[[1]]),
#'   pairwise.genetic = lower(Dc_list[[1]])
#' )
#'
#' summary(fit)
#' }

MLPE.lmm <-
  function(resistance,
           pairwise.genetic,
           REML = FALSE,
           ID = NULL,
           ZZ = NULL,
           scale = TRUE) {
    response = pairwise.genetic
    use_legacy_structure <- !is.null(ID) || !is.null(ZZ)
    
    if (class(resistance)[[1]] == 'dist') {
      mm <- as.vector(resistance)
      m <- attr(resistance, "Size")
      mm <- mm[which(mm != -1)]
      
      if (is.null(ID)) {
        ID <- To.From.ID(m)
      }
      if (is.null(ZZ)) {
        ZZ <- ZZ.mat(ID = ID)
      }
      
      if(scale == T) {
        cs.matrix <- scale(mm, center = TRUE, scale = TRUE)
      } else {
        cs.matrix <- mm
      }
      
    } else if(!is.character(resistance)) {
      if(is.vector(resistance)) {
        mm <- resistance
        m <- 0.5 * (sqrt((8 * length(mm)) + 1) + 1)
        mm <- mm[which(mm != -1)]
      } else {
        mm <- resistance
        m <- nrow(mm)
        mm <- lower(mm)
        mm <- mm[which(mm != -1)]
      }
      
      if (is.null(ID)) {
        ID <- To.From.ID(m)
      }
      if (is.null(ZZ)) {
        ZZ <- ZZ.mat(ID = ID)
      }
      
      if(scale == T) {
        cs.matrix <- scale(mm, center = TRUE, scale = TRUE)
      } else {
        cs.matrix <- mm
      }  
      
    } else {
      mm <- (read.table(resistance)[-1, -1])
      m <- nrow(mm)
      mm <- lower(mm)
      mm <- mm[which(mm != -1)]
      
      if (is.null(ID)) {
        ID <- To.From.ID(m)
      }
      if (is.null(ZZ)) {
        ZZ <- ZZ.mat(ID = ID)
      }
      
      if(scale == T) {
        cs.matrix <- scale(mm, center = TRUE, scale = TRUE)
      } else {
        cs.matrix <- mm
      }
    }
    
    if (!use_legacy_structure) {
      dat <- data.frame(ID, resistance = c(cs.matrix), response = response)
      colnames(dat) <- c("pop1", "pop2", "resistance", "response")
      dat <- .mlpe_attach_workflow_pairs(dat, ID)

      formula <- .mlpe_formula_from_data(
        data = dat,
        response = "response",
        predictor = "resistance",
        fallback = response ~ resistance + (1 | pop1)
      )

      return(
        .rga_fit_mlpe(
          formula = formula,
          data = dat,
          ZZ = ZZ,
          REML = REML
        )
      )
    }

    dat <- data.frame(ID, resistance = cs.matrix, response = response)
    colnames(dat) <- c("pop1", "pop2", "resistance", "response")

    mlpe_rga(formula = response ~ resistance + (1 | pop1),
             data = dat,
             REML = REML,
             ZZ = ZZ)
  }


MLPE.lmm2 <- function(resistance, response, REML = FALSE, ID, ZZ) {
  if (class(resistance)[1] != 'dist') {
    res <- resistance[which(resistance != -1)]
    
    dat <- data.frame(ID, resistance = res, response = response)
    colnames(dat) <- c("pop1", "pop2", "resistance", "response")
  } else {
    resistance <- as.vector(resistance)
    resistance <- resistance[which(resistance != -1)]
    
    dat <- data.frame(ID, resistance = resistance, response = response)
    colnames(dat) <- c("pop1", "pop2", "resistance", "response")
    
  }

  dat <- .mlpe_attach_workflow_pairs(dat, ID)
  pair_terms <- attr(dat, "mlpe_pairs", exact = TRUE)

  formula <- .mlpe_formula_from_data(data = dat,
                                     response = "response",
                                     predictor = "scale(resistance)",
                                     fallback = response ~ scale(resistance) + (1 | pop1))

  .rga_fit_mlpe(formula = formula,
                data = dat,
                REML = REML,
                ZZ = ZZ)
}


.mlpe_coef_files <- function(resistance, method) {
  if (identical(method, "cs")) {
    paths <- list.files(resistance,
                        pattern = "_csResistMat\\.csv$",
                        full.names = TRUE)
    names <- sub("_csResistMat\\.csv$", "", basename(paths))
  } else if (identical(method, "jl")) {
    paths <- list.files(resistance,
                        pattern = "_jlResistMat\\.csv$",
                        full.names = TRUE)
    names <- sub("_jlResistMat\\.csv$", "", basename(paths))
  } else {
    paths <- list.files(resistance,
                        pattern = "_distMat\\.csv$",
                        full.names = TRUE)
    names <- sub("_distMat\\.csv$", "", basename(paths))
    names <- sub("_(commuteDistance|costDistance)$", "", names)
  }

  list(paths = paths, names = names)
}


.mlpe_coef_read_file <- function(path) {
  mat <- as.matrix(read.csv(path, header = FALSE))
  vec <- lower(mat)
  vec <- vec[vec != -1]

  list(matrix = mat, vector = vec)
}


.mlpe_coef_input_data <- function(inputs = NULL, dat = NULL) {
  if (is.data.frame(inputs)) {
    return(inputs)
  }

  if (is.list(inputs) && is.data.frame(inputs$df)) {
    return(inputs$df)
  }

  if (is.data.frame(dat)) {
    return(dat)
  }

  if (is.list(dat) && is.data.frame(dat$df)) {
    return(dat$df)
  }

  NULL
}


.mlpe_coef_input_ZZ <- function(ZZ = NULL, inputs = NULL, dat = NULL) {
  if (!is.null(ZZ)) {
    return(ZZ)
  }

  if (is.list(inputs) && !is.null(inputs$ZZ)) {
    return(inputs$ZZ)
  }

  if (is.list(dat) && !is.null(dat$ZZ)) {
    return(dat$ZZ)
  }

  NULL
}


.mlpe_coef_prepare_fit <- function(file_data,
                                   response,
                                   formula = NULL,
                                   inputs = NULL,
                                   dat = NULL,
                                   ID = NULL,
                                   ZZ = NULL) {
  scaled_resistance <- c(scale(file_data$vector, center = TRUE, scale = TRUE))
  fit_data <- .mlpe_coef_input_data(inputs = inputs, dat = dat)
  fit_ZZ <- .mlpe_coef_input_ZZ(ZZ = ZZ, inputs = inputs, dat = dat)

  if (!is.null(fit_data)) {
    if (!is.data.frame(fit_data)) {
      fit_data <- as.data.frame(fit_data, stringsAsFactors = FALSE)
    }

    if (nrow(fit_data) != length(scaled_resistance)) {
      stop(
        "Workflow coefficient extraction data and resistance matrix do not contain the same number of pairwise observations."
      )
    }

    fit_data$cd <- scaled_resistance
    fit_data$cs.matrix <- scaled_resistance

    if (is.null(attr(fit_data, "mlpe_pairs", exact = TRUE)) &&
        !is.null(ID) &&
        nrow(fit_data) == nrow(ID)) {
      fit_data <- .mlpe_attach_workflow_pairs(fit_data, ID)
    }

    return(list(data = fit_data, formula = formula, ZZ = fit_ZZ))
  }

  fit_ID <- ID
  if (is.null(fit_ID)) {
    fit_ID <- To.From.ID(nrow(file_data$matrix))
  }

  if (is.null(fit_ZZ)) {
    fit_ZZ <- ZZ.mat(ID = fit_ID)
  }

  fit_data <- data.frame(fit_ID, cs.matrix = scaled_resistance, response = response)
  fit_data <- .mlpe_attach_workflow_pairs(fit_data, fit_ID)

  fit_formula <- .mlpe_formula_from_data(
    data = fit_data,
    response = "response",
    predictor = "cs.matrix",
    fallback = response ~ cs.matrix + (1 | pop1)
  )

  list(data = fit_data, formula = fit_formula, ZZ = fit_ZZ)
}


.mlpe_coef_label_rows <- function(coef_table, layer_name) {
  if (nrow(coef_table) > 2L) {
    row.names(coef_table)[nrow(coef_table)] <- layer_name
  } else {
    row.names(coef_table) <- c("Intercept", layer_name)
  }

  coef_table
}


MLPE.lmm_coef <-
  function(resistance,
           genetic.dist,
           out.dir = NULL,
           method,
           dat = NULL,
           formula = NULL,
           inputs = NULL,
           ID = NULL,
           ZZ = NULL) {
    response <- genetic.dist
    files <- .mlpe_coef_files(resistance = resistance, method = method)
    COEF.Table <- NULL

    for (i in seq_along(files$paths)) {
      fit_input <- .mlpe_coef_prepare_fit(
        file_data = .mlpe_coef_read_file(files$paths[i]),
        response = response,
        formula = formula,
        inputs = inputs,
        dat = dat,
        ID = ID,
        ZZ = ZZ
      )

      mod <- .rga_fit_mlpe(formula = fit_input$formula,
                           data = fit_input$data,
                           ZZ = fit_input$ZZ,
                           REML = TRUE)

      COEF <- .mlpe_coef_label_rows(summary(mod)$coefficients, files$names[i])
      COEF.Table <- rbind(COEF.Table, COEF)
    }

    if (!is.null(out.dir)) {
      write.table(
        COEF.Table,
        file = paste0(out.dir, "MLPE_coeff_Table.csv"),
        sep = ",",
        row.names = T,
        col.names = NA
      )
      return(COEF.Table)
    }

    COEF.Table
  }
