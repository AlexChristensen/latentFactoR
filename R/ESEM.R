#' Estimates Exploratory Structural Equation Model
#'
#' A general function to estimate an Exploratory Structural
#' Equation Model (ESEM) using \code{\link[latentFactoR]{cfa}}.
#' With \code{\link{latentFactoR}} objects,
#' the function requires fewer inputs
#'
#' @param data Numeric matrix, data frame, or \code{\link{latentFactoR}} object
#'
#' @param factors Numeric (length = 1).
#' Number of ESEM factors to estimate
#'
#' @param variables Numeric (length = 1 or \code{factors}).
#' Number of variables per factor. A vector the length of the
#' number of factors can be specified to allow varying
#' number of variables on each factor (necessary for some
#' \code{wording_factor} arguments)
#'
#' @param estimator Character (length = 1).
#' Estimator to be used in \code{\link[latentFactoR]{cfa}}.
#' Defaults to \code{"MLR"}.
#' Set to \code{"WLSMV"} for categorical/ordinal data
#' (the estimator is not automatically detected from
#' the data and must be set explicitly)
#'
#' @param fit_measures Character.
#' Fit measures to be reported from the model's
#' \code{fit} (see \code{\link[latentFactoR]{cfa}}).
#' Defaults to: \code{"chisq"}, \code{"df"}, \code{"pvalue"}, \code{"cfi"},
#' \code{"tli"}, \code{"rmsea"}, \code{"rmsea.ci.lower"},
#' \code{"rmsea.ci.upper"}, \code{"rmsea.pvalue"}, and \code{"srmr"}.
#' Other measures reported by \code{\link[latentFactoR]{cfa}}
#' (\code{"baseline.chisq"} and \code{"baseline.df"}) can be added
#' but these measures will always be produced.
#'
#' If scaled values are available (not \code{NA}), then scaled fit measures
#' will be used.
#'
#' @param variable_polarity Numeric/character (length = 1 or total variables).
#' Whether all (length = 1) or each variable (length = total variables) are
#' positive (\code{1}, \code{"p"}, \code{"pos"}, \code{"positive"}) or
#' negative (\code{-1}, \code{"n"}, \code{"neg"}, \code{"negative"})
#' polarity on the factor
#'
#' @param wording_factor Character (length = 1).
#' Whether wording factor(s) should be estimated.
#' Defaults to \code{"none"}.
#' Options include:
#'
#' \itemize{
#'
#' \item \code{"CTCM1"} --- Description coming soon...
#'
#' \item \code{"CTCM1_each"} --- Description coming soon...
#'
#' \item \code{"RI"} --- Description coming soon...
#'
#' \item \code{"RI_each"} --- Description coming soon...
#'
#' }
#'
#' @param CTCM1_polarity Character.
#' Polarity of the CTCM1 wording factor(s).
#' Defaults to \code{"negative"} for negative
#' polarity variables
#'
#' @param ... Additional arguments to be passed on to
#' \code{\link[latentFactoR]{cfa}} (e.g., \code{max_iter})
#'
#' @return Returns a list containing:
#'
#' \item{model}{Estimated ESEM model (a \code{\link[latentFactoR]{cfa}} object
#' with unrotated loadings; fit does not depend on rotation)}
#'
#' \item{fit}{Fit measures of estimated ESEM model}
#'
#' @examples
#' # Generate factor data
#' two_factor <- simulate_factors(
#'   factors = 2, # factors = 2
#'   variables = 6, # variables per factor = 6
#'   loadings = 0.55, # loadings between = 0.45 to 0.65
#'   cross_loadings = 0.05, # cross-loadings N(0, 0.05)
#'   correlations = 0.30, # correlation between factors = 0.30
#'   sample_size = 1000, # number of cases = 1000
#'   variable_categories = 5 # 5-point Likert scale
#' )
#'
#' \donttest{
#' # Estimate ESEM model with no wording effects
#' esem_no_wording_effects <- ESEM(
#'   data = two_factor,
#'   estimator = "WLSMV"
#' )
#'
#' # Add wording effects using acquiescence method
#' two_factor_acquiescence <- add_wording_effects(
#'   lf_object = two_factor,
#'   proportion_negative = 0.50,
#'   proportion_biased_cases = 0.10,
#'   method = "acquiescence"
#' )
#'
#' # Estimate ESEM model with wording effects
#' esem_wording_effects <- ESEM(
#'   data = two_factor_acquiescence,
#'   estimator = "WLSMV",
#'   wording_factor = "RI"
#' )}
#'
#' @author
#' Alexander P. Christensen <alexpaulchristensen@gmail.com>,
#' Luis Eduardo Garrido <luisgarrido@pucmm.edu>
#'
#' @export
#'
# Exploratory Structural Equation Modeling
# Updated 10.12.2026
ESEM <- function(
    data, factors, variables,
    estimator = c("MLR", "WLSMV"),
    fit_measures = NULL,
    variable_polarity = NULL,
    wording_factor = c(
      "none", "CTCM1", "CTCM1_each", "RI", "RI_each"
    ),
    CTCM1_polarity = c("negative", "positive"),
    ...
)
{

  # Initialize parameters (only available for {latentFactoR} objects)
  parameters <- NULL

  # Check for {latentFactoR} class
  if(is(data, "lf_simulate")){

    # Switch data to `lf_object`
    lf_object <- data

    # Obtain values
    data <- lf_object$data

    # Obtain number of variables and factors
    if(is(lf_object, "lf_we")){
      parameters <- lf_object$adjusted_results$parameters
    }else{
      parameters <- lf_object$parameters
    }

    # Obtain number of variables
    variables <- parameters$variables

    # Obtain number of factors
    factors <- length(variables)

  }

  # Check for missing wording factor
  if(missing(wording_factor)){
    wording_factor <- "none"
  }else{
    wording_factor <- tolower(match.arg(wording_factor))
  }

  # Resolve estimator (defaults to "MLR" when not supplied)
  estimator <- match.arg(estimator)

  # Check for arguments that `cfa` does not accept
  extra_arguments <- names(list(...))
  if(length(extra_arguments) > 0 && any(!extra_arguments %in% names(formals(cfa)))){
    stop(
      "Arguments not available in `cfa`: ",
      paste0("\"", setdiff(extra_arguments, names(formals(cfa))), "\"", collapse = ", ")
    )
  }

  # Check for available fit measures
  if(!is.null(fit_measures)){

    type_error(fit_measures, "character")
    available_measures <- c(
      "chisq", "df", "pvalue", "baseline.chisq", "baseline.df",
      "cfi", "tli", "rmsea", "rmsea.ci.lower", "rmsea.ci.upper",
      "rmsea.pvalue", "srmr"
    )
    fit_measures <- gsub(".scaled", "", fit_measures, fixed = TRUE)

    if(any(!fit_measures %in% available_measures)){
      stop(
        "Fit measures not available: ",
        paste0("\"", setdiff(fit_measures, available_measures), "\"", collapse = ", "),
        ". Available measures: ",
        paste0("\"", available_measures, "\"", collapse = ", ")
      )
    }

  }

  # Ensure data is a matrix
  data <- as.matrix(data)

  # Ensure data has column names (see `utils-latentFactoR` for function)
  data <- ensure_column_names(data)

  # Check for appropriate types
  apply(data, 2, type_error, "numeric"); type_error(factors, "numeric");
  type_error(variables, "numeric"); type_error(wording_factor, "character");

  # Check for appropriate lengths
  length_error(factors, 1); length_error(variables, c(1, factors));

  # Check for appropriate ranges
  range_error(factors, c(1, Inf)); range_error(variables, c(3, Inf))

  # Total number of variables
  total_variables <- ncol(data)

  # Variables per factor and their positions in the data
  variables_per_factor <- rep_len(variables, factors)
  end_variables <- cumsum(variables_per_factor)
  start_variables <- (end_variables + 1) - variables_per_factor

  # ESEM factors: all loadings are free with zeros in
  # the first variables of later factors for identification
  # (the fit does not depend on rotation)
  pattern <- matrix(NA_real_, nrow = total_variables, ncol = factors)
  for(i in seq_len(factors)[-1]){
    pattern[seq_len(i - 1), i] <- 0
  }
  esem_names <- paste0("Fac", seq_len(factors))

  # Check for CTCM1
  if(wording_factor == "ctcm1" | wording_factor == "ctcm1_each"){

    # Check for CTCM1 polarity
    if(missing(CTCM1_polarity)){
      CTCM1_polarity <- "negative"
    }else{
      CTCM1_polarity <- match.arg(CTCM1_polarity)
    }

    # Ensure proper polarity lengths
    length_error(variable_polarity, c(0, 1, sum(rep_len(variables, factors))));

    # Check for variable polarity
    if(is.null(variable_polarity)){

      # Check for parameters ({latentFactoR} class)
      if(!is.null(parameters)){

        # Obtain loadings
        loadings <- parameters$loadings

        # Initialize signs
        variable_polarity <- numeric(nrow(loadings))

        # Make all dominant loadings positive
        for(i in 1:ncol(loadings)){

          # Target dominant loadings
          target_loadings <- start_variables[i]:end_variables[i]

          # Determine sign
          variable_polarity[target_loadings] <- sign(loadings[target_loadings, i])

        }

      }else{

        stop(
          paste(
            "CTCM1 methods require that each variable's polarity",
            '(e.g., 1/-1, "p"/"n", "pos"/"neg", "positive"/"negative")',
            "be specified."
          )
        )

      }

    }

    # Set variable polarity as characters
    variable_polarity <- tolower(as.character(variable_polarity))

    # Homogenize variable polarity
    ## Positive
    positive_possible_polarity <- c("1", "p", "pos", "positive")

    # Loop through possible polarities
    for(possible in positive_possible_polarity){
      variable_polarity <- ifelse(
        variable_polarity == possible,
        "1", variable_polarity
      )
    }

    ## Negative
    negative_possible_polarity <- c("-1", "n", "neg", "negative")

    # Loop through possible polarities
    for(possible in negative_possible_polarity){
      variable_polarity <- ifelse(
        variable_polarity == possible,
        "-1", variable_polarity
      )
    }

    # Convert variable polarity to numeric
    variable_polarity <- as.numeric(variable_polarity)

    # Polarity for every variable
    variable_polarity <- rep_len(variable_polarity, total_variables)

    # Set target sign
    target_sign <- ifelse(CTCM1_polarity == "negative", -1, 1)

  }

  # Wording factors (fixed loadings of 1)
  wording_columns <- list()

  if(wording_factor == "ctcm1"){

    # One factor for all target-polarity variables
    wording_columns$CTCM1 <- as.numeric(variable_polarity == target_sign)

    # Check that target-polarity variables exist
    if(!any(wording_columns$CTCM1 == 1)){
      stop("No variables have the target polarity of the CTCM1 factor")
    }

  }else if(wording_factor == "ctcm1_each"){

    # One factor per ESEM factor (only for factors with target-polarity variables)
    for(i in seq_len(factors)){

      # Target-polarity variables of the factor
      target_variables <- start_variables[i]:end_variables[i]
      target_variables <- target_variables[variable_polarity[target_variables] == target_sign]

      # Check for target-polarity variables
      if(length(target_variables) > 0){
        column <- numeric(total_variables)
        column[target_variables] <- 1
        wording_columns[[paste0("CTCM1", i)]] <- column
      }

    }

  }else if(wording_factor == "ri"){

    # One random-intercept factor for all variables
    wording_columns$RI <- rep(1, total_variables)

  }else if(wording_factor == "ri_each"){

    # One random-intercept factor per ESEM factor
    for(i in seq_len(factors)){
      column <- numeric(total_variables)
      column[start_variables[i]:end_variables[i]] <- 1
      wording_columns[[paste0("RI", i)]] <- column
    }

  }

  # Add wording factors to the pattern
  if(length(wording_columns) > 0){
    pattern <- cbind(pattern, do.call(cbind, wording_columns))
  }
  colnames(pattern) <- c(esem_names, names(wording_columns))
  rownames(pattern) <- colnames(data)

  # Factor correlations: ESEM factors have unit variance and are
  # orthogonal to the wording factors (which are free among themselves)
  factor_pattern <- matrix(0, nrow = ncol(pattern), ncol = ncol(pattern))
  diag(factor_pattern)[seq_len(factors)] <- 1
  if(length(wording_columns) > 0){
    wording_index <- factors + seq_along(wording_columns)
    factor_pattern[wording_index, wording_index] <- NA
  }

  # Perform ESEM
  # (categorical data are only supported when all variables are
  # categorical; mixed continuous and categorical data are not)
  esem_mod <- try(
    suppressWarnings(
      cfa(
        data = data, model = pattern, estimator = estimator,
        ordered = estimator == "WLSMV",
        factor_correlations = factor_pattern, ...
      )
    ),
    silent = TRUE
  )

  # Check for error or non-convergence
  if(is(esem_mod, "try-error") || !esem_mod$converged){

    # Return results
    return(
      structure(
        list(
          model = "Model could not converge.",
          fit = NA
        ), class = "lf_esem"
      )
    )

  }

  # Summary of fit
  esem_fit <- esem_mod$fit

  # Set fit measures
  if(is.null(fit_measures)){

    fit_measures <- c(
      "chisq", "df", "pvalue",
      "cfi", "tli",
      "rmsea", "rmsea.ci.lower",
      "rmsea.ci.upper", "rmsea.pvalue"
    )

  }else{

    fit_measures <- unique(c(
      fit_measures,
      "chisq", "df", "pvalue",
      "cfi", "tli",
      "rmsea", "rmsea.ci.lower",
      "rmsea.ci.upper", "rmsea.pvalue"
    ))

  }

  # Determine whether scaled measures are available
  scaled <- !is.na(esem_fit["chisq.scaled"])

  # Obtain scaled fit measures
  if(isTRUE(scaled)){

    # Add scaled to measures
    fit_measures <- paste0(fit_measures, ".scaled")

    # Check if scaled exist
    no_scaled_exists <- is.na(match(fit_measures, names(esem_fit)))

    # Remove scale from measures that don't have it
    if(any(no_scaled_exists)){

      fit_measures[which(no_scaled_exists)] <-
        gsub(
          ".scaled", "", fit_measures[which(no_scaled_exists)]
        )

    }

  }

  # Add SRMR
  fit_measures <- unique(c(fit_measures, "srmr"))

  # Obtain fit measures
  final_fit <- round(esem_fit[fit_measures], 3)

  # Return results
  return(
    structure(
      list(
        model = esem_mod,
        fit = final_fit
      ), class = "lf_esem"
    )
  )

}
