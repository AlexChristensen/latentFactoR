#' Confirmatory Factor Analysis
#'
#' Confirmatory factor analysis (CFA) with the estimation performed in C.
#' Estimators and fit measures follow \pkg{lavaan}.
#' The model is \eqn{\Sigma = \Lambda \Phi \Lambda' + \Theta}
#' with each loading, factor (co)variance, and residual (co)variance
#' either free or fixed
#'
#' @param data Numeric matrix or data frame.
#' Raw data (rows are cases) or a covariance matrix
#' (symmetric; requires \code{sample_size}). Cases with missing values are
#' removed (listwise). Ordinal data (\code{ordered = TRUE}) must be raw data
#'
#' @param model List or numeric matrix.
#' The loading structure. Either
#'
#' \itemize{
#'
#' \item A named list with one element per factor containing the variables
#' (names or column numbers) that load on it, for example
#' \code{list(F1 = c("V1", "V2", "V3"), F2 = 4:6)}. These loadings are free
#'
#' \item A variables by factors matrix (with variable names as row names
#' and factor names as column names): \code{NA} is a free loading,
#' \code{0} is no loading, and any other number is a loading fixed to that value
#'
#' }
#'
#' @param estimator Character (length = 1).
#' Estimator (the names and definitions are those of
#' \pkg{lavaan}). Available options:
#'
#' \itemize{
#'
#' \item \code{"ML"} --- maximum likelihood (default)
#'
#' \item \code{"MLR"} --- maximum likelihood with Huber-White standard errors
#' (observed information) and the Yuan-Bentler test
#'
#' \item \code{"MLM"}, \code{"MLMV"}, \code{"MLMVS"} --- maximum likelihood
#' with robust standard errors and a Satorra-Bentler, scaled-and-shifted,
#' or mean-and-variance adjusted test, respectively
#'
#' \item \code{"GLS"} --- generalized least squares
#'
#' \item \code{"WLS"} --- weighted least squares (asymptotically
#' distribution free)
#'
#' \item \code{"ULS"}, \code{"ULSM"}, \code{"ULSMV"}, \code{"ULSMVS"} ---
#' unweighted least squares (robust standard errors; the test is the Browne
#' residual-based test, Satorra-Bentler, scaled-and-shifted, or
#' mean-and-variance adjusted, respectively)
#'
#' \item \code{"DWLS"}, \code{"WLSM"}, \code{"WLSMV"}, \code{"WLSMVS"} ---
#' diagonally weighted least squares (the test is as for \code{"ULS"})
#'
#' }
#'
#' All estimators except \code{"ML"}, \code{"GLS"}, \code{"ULS"},
#' and \code{"DWLS"} need raw data (for the asymptotic covariance matrix
#' of the sample covariances)
#'
#' @param ordered Logical (length = 1).
#' Whether all variables are ordinal. Defaults to \code{FALSE}.
#' When \code{TRUE}, \code{data} must be the raw data (integer or numeric
#' categories), polychoric correlations and their asymptotic covariance matrix
#' are estimated, and the model is fit to the correlations with the
#' \code{"delta"} parameterization (thresholds are saturated; residual
#' variances follow from the unit variances). The default \code{estimator}
#' is then \code{"WLSMV"}; the available estimators are \code{"WLS"},
#' \code{"ULS"}, \code{"ULSM"}, \code{"ULSMV"}, \code{"ULSMVS"},
#' \code{"DWLS"}, \code{"WLSM"}, \code{"WLSMV"}, and \code{"WLSMVS"}
#'
#' @param std_lv Logical (length = 1).
#' Whether factor variances are fixed to one (\code{TRUE}, default) or
#' the first loading of each factor is fixed to one (\code{FALSE}).
#' A factor with a loading already fixed to a non-zero value in
#' \code{model} is scaled by that loading and its variance is free
#'
#' @param cross_loadings List.
#' Additional free loadings in the same form as the list \code{model}
#'
#' @param factor_correlations Logical (length = 1) or numeric matrix.
#' \code{TRUE} (default) estimates all factor correlations,
#' \code{FALSE} fixes them to zero, and a factors by factors matrix
#' sets each (\code{NA} = free, number = fixed)
#'
#' @param residual_correlations List or numeric matrix.
#' A list of variable pairs, for example \code{list(c("V1", "V2"))},
#' or a variables by variables matrix (\code{NA} = free, number = fixed)
#' of residual covariances to estimate. Defaults to none
#'
#' @param sample_size Numeric (length = 1).
#' Number of cases. Only needed when \code{data} is a covariance matrix
#'
#' @param max_iter Numeric (length = 1).
#' Maximum number of iterations.
#' Defaults to \code{1000}
#'
#' @details
#' As in \pkg{lavaan}, the maximum likelihood family uses the
#' covariance matrix with the number of cases (\eqn{N}) in the denominator and
#' \eqn{\chi^2 = N F}, while the other estimators use the unbiased
#' covariance matrix and \eqn{\chi^2 = (N - 1) F}.
#' The solution is the optimum of the fit function
#' (damped Gauss-Newton with analytic derivatives), not a loosely
#' converged one.
#' The estimation always runs on a single thread
#'
#' For ordinal data (\code{ordered = TRUE}), thresholds are estimated from the
#' marginal proportions and each polychoric correlation by maximum likelihood
#' given the thresholds. A 2 x 2 table with a single empty cell is adjusted as
#' in \pkg{lavaan} (0.5 is added to the empty cell and its
#' diagonal partner and subtracted from the other two). The asymptotic
#' covariance matrix of the correlations accounts for the estimated
#' thresholds. The model is fit to the off-diagonal correlations (thresholds
#' are saturated, so they do not affect the other parameters), the test
#' statistic uses \eqn{N - 1}, and the standard errors of the robust
#' estimators use the observed information, as in \code{lavaan}
#'
#' @return Returns a list containing:
#'
#' \item{parameters}{Data frame of estimates (\code{lhs}, \code{op}, \code{rhs},
#' \code{est}, \code{se}, \code{z}, \code{pvalue})}
#'
#' \item{loadings}{Estimated loadings}
#'
#' \item{Phi}{Estimated factor covariance matrix}
#'
#' \item{Theta}{Estimated residual covariance matrix (for ordinal data, the
#' residual variances are one minus the communalities)}
#'
#' \item{implied}{Model-implied covariance matrix}
#'
#' \item{fit}{Named vector of fit measures: \code{chisq}, \code{df},
#' \code{pvalue}, \code{baseline.chisq}, \code{baseline.df}, \code{cfi},
#' \code{tli}, \code{rmsea}, \code{rmsea.ci.lower}, \code{rmsea.ci.upper},
#' \code{rmsea.pvalue}, and \code{srmr}. The same measures with a
#' \code{.scaled} suffix are added when the estimator has a scaled test}
#'
#' \item{estimator, factors, sample_size}{Settings used}
#'
#' \item{converged}{Whether the estimation converged}
#'
#' \item{iterations}{Number of iterations}
#'
#' @examples
#' # Generate factor data
#' two_factor <- simulate_factors(
#'   factors = 2, # factors = 2
#'   variables = 6, # variables per factor = 6
#'   loadings = 0.55, # loadings between = 0.45 to 0.65
#'   cross_loadings = 0.05, # cross-loadings N(0, 0.05)
#'   correlations = 0.30, # correlation between factors = 0.30
#'   sample_size = 1000 # number of cases = 1000
#' )
#'
#' # Variable names in the data
#' variables <- colnames(two_factor$data)
#'
#' # Two-factor model
#' cfa(
#'   data = two_factor$data,
#'   model = list(F1 = variables[1:6], F2 = variables[7:12])
#' )
#'
#' @author
#' Alexander P. Christensen <alexpaulchristensen@gmail.com>
#'
#' @references
#' \strong{Software} \cr
#' Rosseel, Y. (2012).
#' lavaan: An R package for structural equation modeling.
#' \emph{Journal of Statistical Software}, \emph{48}(2), 1--36.
#'
#' \strong{Ordinal data} \cr
#' Muthen, B. (1984).
#' A general structural equation model with dichotomous, ordered categorical, and continuous latent variable indicators.
#' \emph{Psychometrika}, \emph{49}(1), 115-132.
#'
#' Joreskog, K. G. (1994).
#' On the estimation of polychoric correlations and their asymptotic covariance matrix.
#' \emph{Psychometrika}, \emph{59}(3), 381-389.
#'
#' \strong{Scaled test statistics} \cr
#' Asparouhov, T., & Muthen, B. (2010).
#' Simple second order chi-square correction.
#' \emph{Mplus Technical Appendix}.
#'
#' Satorra, A., & Bentler, P. M. (1994).
#' Corrections to test statistics and standard errors in covariance structure analysis.
#' In A. von Eye & C. C. Clogg (Eds.), \emph{Latent variables analysis: Applications for developmental research} (pp. 399-419).
#' Sage.
#'
#' Yuan, K.-H., & Bentler, P. M. (2000).
#' Three likelihood-based methods for mean and covariance structure analysis with nonnormal missing data.
#' \emph{Sociological Methodology}, \emph{30}(1), 165-200.
#'
#' @export
#'
# Confirmatory factor analysis
# Updated 10.12.2026
cfa <- function(
    data, model,
    estimator = c(
      "ML", "MLR", "MLM", "MLMV", "MLMVS", "GLS", "WLS",
      "ULS", "ULSM", "ULSMV", "ULSMVS",
      "DWLS", "WLSM", "WLSMV", "WLSMVS"
    ),
    ordered = FALSE, std_lv = TRUE, cross_loadings = NULL,
    factor_correlations = TRUE, residual_correlations = NULL,
    sample_size = NULL, max_iter = 1000
)
{

  # Check for appropriate data
  object_error(data, c("matrix", "data.frame", "array"))
  data <- as.matrix(data)
  if(!is.numeric(data)){
    stop("Input into 'data' must be numeric")
  }
  if(is.null(colnames(data))){
    colnames(data) <- paste0("V", seq_len(ncol(data)))
  }
  variables <- colnames(data)
  total_variables <- length(variables)

  # Check for estimator and other arguments
  estimator_missing <- missing(estimator)
  estimator <- match.arg(estimator)
  type_error(ordered, "logical"); length_error(ordered, 1)
  if(ordered){
    if(estimator_missing){estimator <- "WLSMV"}
    if(!estimator %in% names(cfa_ordinal_estimators)){
      stop(
        "Estimator '", estimator, "' is not available for ordinal data. ",
        "Use one of: ", paste0("\"", names(cfa_ordinal_estimators), "\"", collapse = ", ")
      )
    }
  }
  type_error(std_lv, "logical"); length_error(std_lv, 1)
  type_error(max_iter, "numeric"); length_error(max_iter, 1)
  range_error(max_iter, c(1, Inf))

  # Sample covariance matrix and sample size
  if(is_symmetric(data)){

    if(ordered){
      stop("Ordinal data require the raw data, not a covariance matrix")
    }
    if(is.null(sample_size)){
      stop("`sample_size` is required when `data` is a covariance matrix")
    }
    type_error(sample_size, "numeric"); length_error(sample_size, 1)
    range_error(sample_size, c(2, Inf))
    unbiased <- unname(data)
    raw <- NULL
    if(anyNA(unbiased)){
      stop("Missing values (NAs) in the covariance matrix are not allowed")
    }

  }else{

    data <- data[stats::complete.cases(data), , drop = FALSE]
    sample_size <- nrow(data)
    if(sample_size <= total_variables){
      stop("The number of cases must exceed the number of variables")
    }
    unbiased <- unname(stats::cov(data))
    raw <- unname(data)

  }

  # Estimator definition (fit function, standard errors, and test)
  gamma <- NULL
  if(ordered){

    # Polychoric correlations and their asymptotic covariance matrix
    definition <- cfa_ordinal_estimators[[estimator]]
    codes <- ordinal_codes(data)
    ordinal <- .Call(
      "r_polychoric", codes$codes, codes$categories, TRUE,
      PACKAGE = "latentFactoR"
    )
    S <- ordinal$cor
    gamma <- ordinal$gamma
    multiplier <- sample_size - 1

  }else{

    definition <- cfa_estimators[[estimator]]
    likelihood <- estimator %in% c("ML", "MLR", "MLM", "MLMV", "MLMVS")

    # Raw data are needed for the asymptotic covariance matrix
    if(definition$gamma && is.null(raw)){
      stop("Estimator '", estimator, "' requires raw data, not a covariance matrix")
    }

    # Statistic used by the fit function and its multiplier
    # (as in lavaan: `likelihood = "normal"` for ML, otherwise unbiased)
    if(likelihood){
      S <- unbiased * (sample_size - 1) / sample_size
      multiplier <- sample_size
    }else{
      S <- unbiased
      multiplier <- sample_size - 1
    }

  }

  # Model specification
  spec <- cfa_specification(
    model, cross_loadings, variables, std_lv,
    factor_correlations, residual_correlations
  )
  factors <- ncol(spec$loadings_pattern)

  # Free parameters and identification
  # (ordinal data: residual variances follow from the unit variances)
  if(ordered){diag(spec$theta_pattern) <- 0}
  parameters <- cfa_parameters(spec, S)
  moments <- total_variables * (total_variables + swiftelse(ordered, -1, 1)) / 2
  df <- moments - length(parameters$start)
  if(df < 0){
    stop(
      "The model has more free parameters (", length(parameters$start),
      ") than there are variances and covariances (", moments, ")"
    )
  }

  # Estimate
  estimate <- function(start){
    .Call(
      "r_cfa", S, factors,
      parameters$lambda_index, parameters$lambda_value,
      parameters$phi_index, parameters$phi_value,
      parameters$theta_index, parameters$theta_value,
      start, definition$fit,
      as.numeric(multiplier), as.integer(max_iter), 1e-10,
      if(definition$gamma){raw}else{NULL}, definition$se, definition$test, gamma,
      PACKAGE = "latentFactoR"
    )
  }
  result <- estimate(parameters$start)

  # Retry from perturbed start values when the estimation did not converge
  # (symmetric starts can stall in flat regions of models such as ESEM);
  # perturbations are deterministic so the random number stream is untouched
  attempt <- 0L
  while(result$convergence != 0 && attempt < 10L){
    attempt <- attempt + 1L
    retry <- estimate(parameters$start * cfa_perturbation(length(parameters$start), attempt))
    if(retry$convergence == 0){
      result <- retry
    }else if(isTRUE(retry$objective < result$objective)){
      result <- retry
    }
  }

  # Check for convergence
  converged <- result$convergence == 0
  if(!converged){
    warning(
      "The estimation did not converge",
      if(result$convergence == 1){" (maximum number of iterations reached)"}else{""},
      ". Examine the results carefully"
    )
  }

  # Estimates in matrices
  estimates <- result$est
  loadings <- cfa_fill(parameters$lambda_index, parameters$lambda_value, estimates)
  Phi <- cfa_fill(parameters$phi_index, parameters$phi_value, estimates)
  Theta <- cfa_fill(parameters$theta_index, parameters$theta_value, estimates)
  dimnames(loadings) <- list(variables, spec$factor_names)
  dimnames(Phi) <- list(spec$factor_names, spec$factor_names)
  dimnames(Theta) <- list(variables, variables)
  implied <- result$sigma
  if(ordered){
    diag(Theta) <- 1 - diag(loadings %*% Phi %*% t(loadings))
    diag(implied) <- 1
    result$sigma <- implied
  }
  dimnames(implied) <- list(variables, variables)

  # Parameter table
  table <- parameters$table
  table$est <- estimates
  table$se <- result$se
  table$z <- table$est / table$se
  table$pvalue <- 2 * stats::pnorm(-abs(table$z))
  rownames(table) <- NULL

  # Fit measures
  fit <- cfa_fit_measures(
    result$statistic, df, result$baseline_statistic, total_variables * (total_variables - 1) / 2,
    multiplier, S, result$sigma
  )
  if(!is.na(result$scaled[1])){
    # RMSEA interval and test: lavaan uses the scaled statistic for the
    # scaled-and-shifted test and the standard statistic (with tr(U Gamma)
    # degrees of freedom) for the other scaled tests
    scaled <- cfa_fit_measures(
      result$scaled[1], result$scaled[2], result$baseline_scaled[1], result$baseline_scaled[2],
      multiplier, S, result$sigma,
      interval = swiftelse(
        definition$test == 2L, result$scaled, c(result$statistic, result$trace)
      )
    )
    scaled <- scaled[c(
      "chisq", "df", "pvalue", "baseline.chisq", "baseline.df", "cfi", "tli",
      "rmsea", "rmsea.ci.lower", "rmsea.ci.upper", "rmsea.pvalue"
    )]
    names(scaled) <- paste0(names(scaled), ".scaled")
    fit <- c(fit, scaled)
  }

  # Set up results
  results <- list(
    parameters = table, loadings = loadings, Phi = Phi, Theta = Theta,
    implied = implied, fit = fit, estimator = estimator, factors = factors,
    sample_size = sample_size, converged = converged,
    iterations = result$iterations
  )

  # Add class
  class(results) <- "lf_cfa"

  # Return results
  return(results)

}

#' @noRd
# Resolve variables given as names or numbers
# Updated 10.12.2026
cfa_variable_index <- function(x, variables, argument)
{

  index <- if(is.character(x)){match(x, variables)}else{as.integer(x)}

  if(anyNA(index) || any(index < 1 | index > length(variables))){
    stop("Variables in `", argument, "` were not found in `data`")
  }

  return(index)

}

#' @noRd
# Model specification: free/fixed structure of Lambda, Phi, and Theta
# Updated 10.12.2026
cfa_specification <- function(
    model, cross_loadings, variables, std_lv,
    factor_correlations, residual_correlations
)
{

  total_variables <- length(variables)

  # Loading pattern (NA = free, number = fixed) and marker variables
  markers <- NULL
  if(is.list(model)){

    if(is.null(names(model)) || any(names(model) == "")){
      stop("`model` must be a named list (one named element per factor)")
    }
    factor_names <- names(model)
    pattern <- matrix(
      0, nrow = total_variables, ncol = length(model),
      dimnames = list(variables, factor_names)
    )
    markers <- integer(length(model))
    for(k in seq_along(model)){
      index <- cfa_variable_index(model[[k]], variables, "model")
      pattern[index, k] <- NA
      markers[k] <- index[1]
    }

    # Cross-loadings
    if(!is.null(cross_loadings)){
      object_error(cross_loadings, "list")
      if(!all(names(cross_loadings) %in% factor_names)){
        stop("Names of `cross_loadings` must be factors in `model`")
      }
      for(name in names(cross_loadings)){
        pattern[cfa_variable_index(cross_loadings[[name]], variables, "cross_loadings"), name] <- NA
      }
    }

  }else if(is.matrix(model) && (is.numeric(model) || is.logical(model))){

    if(!is.null(cross_loadings)){
      stop("`cross_loadings` can only be used when `model` is a list")
    }
    if(!is.null(rownames(model))){
      if(!all(variables %in% rownames(model)) || nrow(model) != total_variables){
        stop("Row names of `model` must match the variables in `data`")
      }
      model <- model[variables, , drop = FALSE]
    }else if(nrow(model) != total_variables){
      stop("`model` must have one row per variable in `data`")
    }
    pattern <- matrix(as.numeric(model), nrow = nrow(model), dimnames = dimnames(model))
    factor_names <- colnames(model)
    if(is.null(factor_names)){
      factor_names <- paste0("F", seq_len(ncol(model)))
    }
    colnames(pattern) <- factor_names
    rownames(pattern) <- variables

  }else{
    stop("`model` must be a named list or a numeric matrix")
  }

  factors <- ncol(pattern)
  if(any(colSums(is.na(pattern) | pattern != 0) == 0)){
    stop("Every factor needs at least one loading")
  }

  # Scaling: fixed non-zero loading (marker) or fixed factor variance
  phi_pattern <- matrix(NA_real_, factors, factors)
  fixed_nonzero <- (!is.na(pattern)) & (pattern != 0)
  scaled_by_loading <- colSums(fixed_nonzero) > 0
  for(k in seq_len(factors)){
    if(scaled_by_loading[k]){
      next
    }else if(std_lv){
      phi_pattern[k, k] <- 1
    }else{
      # First free loading is the marker
      marker <- swiftelse(
        is.null(markers), which(is.na(pattern[, k]))[1], markers[k]
      )
      pattern[marker, k] <- 1
    }
  }

  # Factor correlations
  if(is.logical(factor_correlations)){
    length_error(factor_correlations, 1)
    if(!factor_correlations){
      phi_pattern[upper.tri(phi_pattern) | lower.tri(phi_pattern)] <- 0
    }
  }else if(is.matrix(factor_correlations) && all(dim(factor_correlations) == factors)){
    off <- upper.tri(phi_pattern) | lower.tri(phi_pattern)
    phi_pattern[off] <- factor_correlations[off]
    if(!isSymmetric(unname(phi_pattern), check.attributes = FALSE)){
      stop("`factor_correlations` must be symmetric")
    }
  }else{
    stop("`factor_correlations` must be TRUE, FALSE, or a factors by factors matrix")
  }

  # Residual covariances
  theta_pattern <- matrix(0, total_variables, total_variables)
  diag(theta_pattern) <- NA
  if(!is.null(residual_correlations)){
    if(is.list(residual_correlations)){
      for(pair in residual_correlations){
        index <- cfa_variable_index(pair, variables, "residual_correlations")
        if(length(index) != 2 || index[1] == index[2]){
          stop("Each element of `residual_correlations` must be two different variables")
        }
        theta_pattern[index[1], index[2]] <- NA
        theta_pattern[index[2], index[1]] <- NA
      }
    }else if(is.matrix(residual_correlations) &&
             all(dim(residual_correlations) == total_variables)){
      off <- upper.tri(theta_pattern) | lower.tri(theta_pattern)
      theta_pattern[off] <- residual_correlations[off]
      if(!isSymmetric(unname(theta_pattern), check.attributes = FALSE)){
        stop("`residual_correlations` must be symmetric")
      }
    }else{
      stop("`residual_correlations` must be a list of variable pairs or a variables by variables matrix")
    }
  }

  return(list(
    loadings_pattern = pattern, phi_pattern = phi_pattern,
    theta_pattern = theta_pattern, factor_names = factor_names,
    variables = variables
  ))

}

#' @noRd
# Parameter indices (0-based; -1 = fixed), fixed values, start values, and
# the parameter table
# Updated 10.12.2026
cfa_parameters <- function(spec, S)
{

  pattern <- spec$loadings_pattern
  phi_pattern <- spec$phi_pattern
  theta_pattern <- spec$theta_pattern
  total_variables <- nrow(pattern); factors <- ncol(pattern)
  variables <- spec$variables; factor_names <- spec$factor_names

  # Indices
  lambda_index <- matrix(-1L, total_variables, factors)
  free <- which(is.na(pattern))
  lambda_index[free] <- seq_along(free) - 1L
  count <- length(free)

  phi_index <- matrix(-1L, factors, factors)
  phi_free <- which(is.na(phi_pattern) & upper.tri(phi_pattern, diag = TRUE))
  phi_index[phi_free] <- count + seq_along(phi_free) - 1L
  phi_index[lower.tri(phi_index)] <- t(phi_index)[lower.tri(phi_index)]
  count <- count + length(phi_free)

  theta_index <- matrix(-1L, total_variables, total_variables)
  theta_free <- which(is.na(theta_pattern) & upper.tri(theta_pattern, diag = TRUE))
  theta_index[theta_free] <- count + seq_along(theta_free) - 1L
  theta_index[lower.tri(theta_index)] <- t(theta_index)[lower.tri(theta_index)]
  count <- count + length(theta_free)

  # Fixed values
  lambda_value <- pattern; lambda_value[is.na(lambda_value)] <- 0
  phi_value <- phi_pattern; phi_value[is.na(phi_value)] <- 0
  theta_value <- theta_pattern; theta_value[is.na(theta_value)] <- 0

  # Start values
  deviations <- sqrt(diag(S))
  row_free <- pmax(rowSums(is.na(pattern)), 1)
  factor_deviation <- numeric(factors)
  for(k in seq_len(factors)){
    if(!is.na(phi_pattern[k, k])){
      factor_deviation[k] <- sqrt(phi_pattern[k, k])
    }else{
      fixed <- which(!is.na(pattern[, k]) & pattern[, k] != 0)[1]
      factor_deviation[k] <- 0.6 * deviations[fixed] / abs(pattern[fixed, k])
    }
  }
  start <- numeric(count)
  start[lambda_index[free] + 1L] <- 0.6 * deviations[row(pattern)[free]] /
    (factor_deviation[col(pattern)[free]] * sqrt(row_free[row(pattern)[free]]))
  for(position in phi_free){
    k <- (position - 1) %% factors + 1; l <- (position - 1) %/% factors + 1
    start[phi_index[position] + 1L] <- swiftelse(
      k == l, factor_deviation[k]^2, 0.3 * factor_deviation[k] * factor_deviation[l]
    )
  }
  for(position in theta_free){
    i <- (position - 1) %% total_variables + 1
    j <- (position - 1) %/% total_variables + 1
    start[theta_index[position] + 1L] <- swiftelse(i == j, 0.5 * S[i, i], 0)
  }

  # Parameter table
  table <- rbind(
    data.frame(
      lhs = factor_names[col(pattern)[free]], op = rep("=~", length(free)),
      rhs = variables[row(pattern)[free]], stringsAsFactors = FALSE
    ),
    data.frame(
      lhs = factor_names[(phi_free - 1) %% factors + 1], op = rep("~~", length(phi_free)),
      rhs = factor_names[(phi_free - 1) %/% factors + 1], stringsAsFactors = FALSE
    ),
    data.frame(
      lhs = variables[(theta_free - 1) %% total_variables + 1], op = rep("~~", length(theta_free)),
      rhs = variables[(theta_free - 1) %/% total_variables + 1], stringsAsFactors = FALSE
    )
  )

  return(list(
    lambda_index = lambda_index, lambda_value = lambda_value,
    phi_index = phi_index, phi_value = phi_value,
    theta_index = theta_index, theta_value = theta_value,
    start = start, table = table
  ))

}

#' @noRd
# Fill a matrix from indices (>= 0 are free), fixed values, and estimates
# Updated 10.12.2026
cfa_fill <- function(index, value, estimates)
{
  filled <- value
  free <- index >= 0
  filled[free] <- estimates[index[free] + 1L]
  return(filled)
}

#' @noRd
# Estimator definitions: fit function, standard errors, and test
# (fit: 0 ML, 1 GLS, 2 ULS, 3 WLS, 4 DWLS with normal theory weights, 5 DWLS
# with ADF weights; se: 0 standard, 1 robust, 2 robust with normal theory,
# 3 Huber-White with observed information, 4 robust with the observed
# information of a least squares fit function (ordinal data); test: 0 standard,
# 1 Satorra-Bentler, 2 scaled-and-shifted, 3 mean-and-variance adjusted,
# 4 Browne residual-based, 5 Yuan-Bentler)
# Updated 10.12.2026
cfa_estimators <- list(
  ML = list(fit = 0L, se = 0L, test = 0L, gamma = FALSE),
  MLR = list(fit = 0L, se = 3L, test = 5L, gamma = TRUE),
  MLM = list(fit = 0L, se = 1L, test = 1L, gamma = TRUE),
  MLMV = list(fit = 0L, se = 1L, test = 2L, gamma = TRUE),
  MLMVS = list(fit = 0L, se = 1L, test = 3L, gamma = TRUE),
  GLS = list(fit = 1L, se = 0L, test = 0L, gamma = FALSE),
  WLS = list(fit = 3L, se = 0L, test = 0L, gamma = TRUE),
  ULS = list(fit = 2L, se = 2L, test = 4L, gamma = FALSE),
  ULSM = list(fit = 2L, se = 1L, test = 1L, gamma = TRUE),
  ULSMV = list(fit = 2L, se = 1L, test = 2L, gamma = TRUE),
  ULSMVS = list(fit = 2L, se = 1L, test = 3L, gamma = TRUE),
  DWLS = list(fit = 4L, se = 2L, test = 4L, gamma = FALSE),
  WLSM = list(fit = 5L, se = 1L, test = 1L, gamma = TRUE),
  WLSMV = list(fit = 5L, se = 1L, test = 2L, gamma = TRUE),
  WLSMVS = list(fit = 5L, se = 1L, test = 3L, gamma = TRUE)
)

#' @noRd
# Estimator definitions for ordinal data (least squares on the polychoric
# correlations; same codes as `cfa_estimators`, with fit 6 = unit weights)
# Updated 10.12.2026
cfa_ordinal_estimators <- list(
  WLS = list(fit = 3L, se = 0L, test = 0L, gamma = FALSE),
  ULS = list(fit = 6L, se = 4L, test = 0L, gamma = FALSE),
  ULSM = list(fit = 6L, se = 4L, test = 1L, gamma = FALSE),
  ULSMV = list(fit = 6L, se = 4L, test = 2L, gamma = FALSE),
  ULSMVS = list(fit = 6L, se = 4L, test = 3L, gamma = FALSE),
  DWLS = list(fit = 5L, se = 4L, test = 0L, gamma = FALSE),
  WLSM = list(fit = 5L, se = 4L, test = 1L, gamma = FALSE),
  WLSMV = list(fit = 5L, se = 4L, test = 2L, gamma = FALSE),
  WLSMVS = list(fit = 5L, se = 4L, test = 3L, gamma = FALSE)
)

#' @noRd
# Fit measures (lavaan definitions) from a test statistic and the statistic
# of the independence model
# Updated 10.12.2026
cfa_fit_measures <- function(
    chisq, df, baseline_chisq, baseline_df, multiplier, S, sigma,
    interval = c(chisq, df)
)
{

  # Test of the model
  pvalue <- swiftelse(df > 0, stats::pchisq(chisq, df, lower.tail = FALSE), NA_real_)

  # Comparative fit indices
  denominator <- max(baseline_chisq - baseline_df, chisq - df, 0)
  cfi <- swiftelse(
    df > 0 && denominator > 0, 1 - max(chisq - df, 0) / denominator, 1
  )
  tli <- swiftelse(
    df > 0,
    (baseline_chisq / baseline_df - chisq / df) / (baseline_chisq / baseline_df - 1),
    1
  )

  # RMSEA with confidence interval and test of close fit
  # (`interval`: statistic and degrees of freedom used for the interval and
  # test; as in lavaan, the Satorra-Bentler and mean-and-variance adjusted
  # tests use the standard statistic with tr(U Gamma) degrees of freedom)
  rmsea <- swiftelse(df > 0, sqrt(max(chisq - df, 0) / (multiplier * df)), 0)
  ci <- c(NA_real_, NA_real_)
  close <- NA_real_
  statistic <- interval[1]; freedom <- interval[2]
  if(df > 0 && is.finite(freedom) && freedom > 0){

    noncentrality <- function(probability){
      if(stats::pchisq(statistic, freedom, ncp = 0) < probability){return(0)}
      stats::uniroot(
        function(ncp){stats::pchisq(statistic, freedom, ncp = ncp) - probability},
        lower = 0, upper = max(statistic * 4, 100), extendInt = "downX"
      )$root
    }
    ci <- sqrt(c(noncentrality(0.95), noncentrality(0.05)) / (multiplier * freedom))
    close <- 1 - stats::pchisq(statistic, freedom, ncp = multiplier * freedom * 0.05^2)

  }

  # Standardized root mean square residual (diagonal included)
  residual <- (S - sigma) / sqrt(outer(diag(S), diag(S)))
  srmr <- sqrt(mean(residual[lower.tri(residual, diag = TRUE)]^2))

  return(c(
    chisq = chisq, df = df, pvalue = pvalue,
    baseline.chisq = baseline_chisq, baseline.df = baseline_df,
    cfi = cfi, tli = tli, rmsea = rmsea,
    rmsea.ci.lower = ci[1], rmsea.ci.upper = ci[2], rmsea.pvalue = close,
    srmr = srmr
  ))

}

#' @noRd
# Deterministic multiplicative perturbations (log-scale SD of 0.5)
# Updated 10.12.2026
cfa_perturbation <- function(n, attempt)
{

  # Pseudo-uniform values in [0, 1)
  uniform <- (sin(seq_len(n) * 12.9898 + attempt * 78.233) * 43758.5453) %% 1

  # Return perturbations
  return(exp(0.5 * (2 * uniform - 1) * sqrt(3)))

}
