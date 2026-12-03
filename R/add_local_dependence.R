#' Adds Local Dependence to \code{\link[latentFactoR]{simulate_factors}} Data
#'
#' Adds local dependence to simulated data from \code{\link[latentFactoR]{simulate_factors}}.
#' See examples to get started
#'
#' @param lf_object Data object from \code{\link[latentFactoR]{simulate_factors}}
#'
#' @param method Character (length = 1).
#' Method to generate local dependence between variables.
#' Only \code{"correlate_residuals"} at the moment.
#' Future developments will include minor factor
#' and threshold-shift methods. Description of methods:
#'
#' \itemize{
#'
#' \item \code{"correlate_residuals"} --- Adds residual covariances directly to the population
#' correlation matrix prior to data generation (uses population correlation matrix
#' from \code{\link[latentFactoR]{simulate_factors}}). The residual covariance of
#' a locally dependent pair is the residual correlation (\code{add_residuals})
#' times the square root of the product of the two variables' uniquenesses, so
#' the correlation between the variables' residuals (what is left after the
#' factors are partialled out) equals \code{add_residuals}
#'
#' \item \code{"minor_factors"} --- Coming soon...
#'
#' \item \code{"threshold_shifts"} --- Coming soon...
#'
#' }
#'
#' @param proportion_LD Numeric (length = 1 or \code{factors}).
#' Proportion of variables that should be locally dependent across all
#' or each factor. Accepts number of locally dependent values as well
#'
#' @param proportion_LD_range Numeric (length = 2).
#' Range of proportion of variables that are randomly selected from
#' a random uniform distribution. Accepts number of locally dependent values as well.
#' Defaults to \code{NULL}
#'
#' @param add_residuals Numeric (length = 1, \code{factors}, or total number of locally dependent variables).
#' Standardized residual correlation (between 0 and 1) between the residuals of two
#' locally dependent variables (the correlation that remains after the factors are
#' partialled out). The \emph{observed} correlation between the variables increases by
#' this value times the square root of the product of their uniquenesses.
#' Only used when \code{method = "correlated_residuals"}. Magnitudes are drawn from
#' a random uniform distribution using +/- 0.05 of value input.
#' Can also be specified directly (same length as total number of locally dependent variables).
#' General effect sizes range from small (0.20), moderate (0.30), to large (0.40)
#'
#' @param add_residuals_range Numeric (length = 2).
#' Range of the standardized residual correlations that are randomly selected from
#' a random uniform distribution.
#' Defaults to \code{NULL}
#'
#' @param allow_multiple Boolean.
#' Whether a variable should be allowed to be locally dependent with
#' more than one other variable.
#' Defaults to \code{FALSE}.
#' Set to \code{TRUE} for more complex locally dependence patterns
#'
#' @param proportion_negative Numeric (length = 1).
#' Proportion of locally dependent pairs that have a \emph{negative} residual
#' correlation (e.g., items with opposite wording or content).
#' Defaults to \code{0} (all positive)
#'
#' @param proportion_cross Numeric (length = 1).
#' Proportion of locally dependent pairs in which the second variable comes from
#' a \emph{different} factor (e.g., items on different scales with similar
#' wording). Requires at least two factors.
#' Defaults to \code{0} (all pairs within a factor)
#'
#' @param seed Numeric (length = 1).
#' Seed for reproducible results. The same \code{seed} gives the same results
#' (and does not change the random number stream of the R session).
#' Defaults to \code{NULL} (random seed)
#'
#' @return Returns a list containing:
#'
#' \item{data}{Simulated data from the specified factor model}
#'
#' \item{population_correlation}{Population correlation matrix with local dependence added}
#'
#' \item{local_dependence}{Residual covariance matrix (observed correlation metric)
#' that was added to the population correlation matrix, accumulated over repeated
#' calls (zeros on the diagonal)}
#'
#' \item{original_correlation}{Original population correlation matrix \emph{before}
#' local dependence was added}
#'
#' \item{correlated_residuals}{A data frame with the first two columns specifying
#' the variables that are locally dependent, the third column
#' (\code{residual_correlation}) specifying the standardized residual correlation
#' of each locally dependent pair, and the fourth column
#' (\code{residual_covariance}) specifying the residual covariance that was added
#' to the population correlation matrix}
#'
#' \item{original_results}{Original \code{lf_object} input into function}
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
#' # Add local dependence
#' two_factor_LD <- add_local_dependence(
#'   lf_object = two_factor,
#'   proportion_LD = 0.25,
#'   add_residuals = 0.20,
#'   allow_multiple = FALSE
#' )
#'
#' # Randomly vary proportions
#' two_factor_LD <- add_local_dependence(
#'   lf_object = two_factor,
#'   proportion_LD_range = c(0.10, 0.50),
#'   add_residuals = 0.20,
#'   allow_multiple = FALSE
#' )
#'
#' # Randomly vary residuals
#' two_factor_LD <- add_local_dependence(
#'   lf_object = two_factor,
#'   proportion_LD = 0.25,
#'   add_residuals_range = c(0.20, 0.40),
#'   allow_multiple = FALSE
#' )
#'
#' # Negative and cross-factor local dependence
#' two_factor_LD <- add_local_dependence(
#'   lf_object = two_factor,
#'   proportion_LD = 0.25,
#'   add_residuals = 0.20,
#'   proportion_negative = 0.50,
#'   proportion_cross = 0.50
#' )
#'
#' # Randomly vary proportions, residuals, and allow multiple
#' two_factor_LD <- add_local_dependence(
#'   lf_object = two_factor,
#'   proportion_LD_range = c(0.10, 0.50),
#'   add_residuals_range = c(0.20, 0.40),
#'   allow_multiple = TRUE
#' )
#'
#' @author
#' Alexander P. Christensen <alexpaulchristensen@gmail.com>,
#' Hudson Golino <hfg9s@virginia.edu>,
#' Luis Eduardo Garrido <luisgarrido@pucmm.edu>
#'
#' @references
#' Christensen, A. P., Garrido, L. E., & Golino, H. (2023).
#' Unique variable analysis: A network psychometrics method to detect local dependence.
#' \emph{Multivariate Behavioral Research}, 1–18.
#'
#' @export
#'
# Add local dependence to simulated data
# Updated 03.12.2026
add_local_dependence <- function(
    lf_object,
    method = c(
      "correlate_residuals",
      "minor_factors",
      "threshold_shifts"
    ),
    proportion_LD, proportion_LD_range = NULL,
    add_residuals = NULL, add_residuals_range = NULL,
    allow_multiple = FALSE,
    proportion_negative = 0, proportion_cross = 0,
    seed = NULL
)
{

  # Set seed (reproducible results)
  seed_token <- lf_seed_start(seed)
  on.exit(lf_seed_end(seed_token), add = TRUE)


  # Check for missing method
  if(missing(method)){
    method <- "correlate_residuals"
  }else{method <- tolower(match.arg(method))}

  # Check inputs
  inputs <- add_local_dependence_errors(
    lf_object, proportion_LD, proportion_LD_range
  )

  # Collect inputs
  proportion_LD <- inputs$proportion_LD

  # Add local dependence
  if(method == "correlate_residuals"){

    # Obtain results
    results <- correlate_residuals(
      lf_object = lf_object,
      proportion_LD = proportion_LD,
      allow_multiple = allow_multiple,
      add_residuals = add_residuals,
      add_residuals_range = add_residuals_range,
      proportion_negative = proportion_negative,
      proportion_cross = proportion_cross
    )

  }else{

    stop(
      paste0(
        "'", method, "' is not available yet and will be implemented in the future.",
        "\nFor now, use `method = \"correlate_residuals\""
      )
    )

  }

  # Add class
  class(results) <- c(class(lf_object), "lf_ld")

  # Return results
  return(results)

}

# Input checking ----
#' @noRd
# Updated 03.12.2026
add_local_dependence_errors <- function(
    lf_object, proportion_LD, proportion_LD_range = NULL
)
{

  # Check for appropriate class
  # (population error must be added after any local dependence)
  check_lf_object(
    lf_object, "add_local_dependence",
    forbid = c("lf_we", "lf_pe", "lf_zipfs"), flat = TRUE
  )

  # Obtain parameters from simulated data
  parameters <- lf_object$parameters

  # Resolve proportions (or numbers of variables)
  proportion_LD <- resolve_proportion(
    proportion_LD, proportion_LD_range, parameters$variables,
    "proportion_LD", one_is_count = TRUE
  )

  # Return checked input
  return(list(proportion_LD = proportion_LD))

}

#' @noRd
# Adds correlated residuals to generated data
# `add_residuals` are standardized residual correlations (rho). The residual
# covariance added to the population correlation matrix is
# rho * sqrt(psi_i * psi_j), where psi are the uniquenesses (the part of each
# variable's variance not explained by the factors), so the correlation
# between the residuals of the two variables equals rho
# Updated 03.12.2026
correlate_residuals <- function(
    lf_object,
    proportion_LD, allow_multiple = FALSE,
    add_residuals, add_residuals_range,
    proportion_negative = 0, proportion_cross = 0
)
{

  # Obtain parameters
  parameters <- lf_object$parameters

  # Check inputs
  inputs <- correlate_residuals_errors(
    parameters, proportion_LD, allow_multiple,
    add_residuals, add_residuals_range,
    proportion_negative, proportion_cross
  )

  # Collect inputs
  variables_LD <- inputs$variables_LD
  add_residuals <- inputs$add_residuals

  # Set parameters
  factors <- parameters$factors
  variables <- parameters$variables
  loadings <- parameters$loadings
  total_variables <- sum(variables)
  sample_size <- nrow(lf_object$data)
  variable_categories <- parameters$categories
  categorical_limit <- parameters$categorical_limit
  skew <- parameters$skew
  original_correlation <- lf_object$population_correlation
  population_correlation <- original_correlation

  # Uniquenesses (variance not explained by the factors)
  uniquenesses <- 1 - rowSums(
    (loadings %*% parameters$factor_correlations) * loadings
  )

  # Residual covariances from previous local dependence
  # (repeated calls accumulate)
  previous_covariance <- lf_object$local_dependence
  if(is.null(previous_covariance)){
    previous_covariance <- matrix(0, nrow = total_variables, ncol = total_variables)
  }

  # Set start and end points for variables
  variable_sequence <- factor_variable_sequence(variables)
  start_variables <- variable_sequence$start
  end_variables <- variable_sequence$end

  # Set factor sequence
  factor_sequence <- seq_len(factors)

  # Check for cross-loading class
  has_cross_loadings <- is(lf_object, "lf_cl")

  # Available variables for each factor
  pools <- lapply(factor_sequence, function(f){

    # Determine available variables
    available_variables <- start_variables[f]:end_variables[f]

    # Check for cross-loading class
    if(has_cross_loadings){

      # Collect sum of cross-loadings (substantive factors only)
      sum_cross_loadings <- rowSums(
        loadings[
          available_variables, setdiff(factor_sequence, f), drop = FALSE
        ]
      )

      # Remove variables with non-zero cross-loadings
      available_variables <- available_variables[sum_cross_loadings == 0]

    }

    # Return available variables
    return(available_variables)

  })

  # Redraws the second variable of pairs (`rows`) from the appropriate pool
  # (own factor, or other factors for pairs that cross factors) without
  # allowing the same variable or, when variables cannot be reused, a variable
  # already in another pair. Uses `owner` (factor of each pair) and `cross`
  # (whether each pair crosses factors) from the loop below.
  # Returns `NULL` when no variable is available
  redraw_columns <- function(pairs, rows){

    # Loop through rows
    for(r in rows){

      # Candidate variables
      candidates <- if(isTRUE(cross[r])){
        unlist(pools[-owner[r]])
      }else{
        pools[[owner[r]]]
      }
      candidates <- setdiff(candidates, pairs[r, 1])

      # Variables cannot be reused
      if(!isTRUE(allow_multiple)){
        candidates <- setdiff(
          candidates, as.vector(pairs[-r, , drop = FALSE])
        )
      }

      # Check for available variables
      if(length(candidates) == 0){
        return(NULL)
      }

      # Draw new variable
      pairs[r, 2] <- shuffle(candidates, 1)

    }

    # Return pairs
    return(pairs)

  }

  # Initialize checks
  check_eigenvalues <- TRUE

  # Initialize iteration counter (guards against an infinite loop when the
  # supplied structure leaves no randomness to escape an inadmissible solution)
  iterations <- 0
  max_iterations <- 1000

  # Run through loop
  while(isTRUE(check_eigenvalues)){

    # Increment iteration counter and check against maximum
    iterations <- iterations + 1
    if(iterations > max_iterations){
      stop(
        paste0(
          "Could not find an admissible (positive semi-definite) solution after ",
          max_iterations, " attempts. The supplied local dependence structure may ",
          "be inadmissible. Try adjusting `proportion_LD`/`add_residuals` values"
        )
      )
    }

    # Initialize pairs, the factor of each pair, whether the pair crosses
    # factors, the number of pairs for each factor, and residual covariances
    correlated_residuals <- matrix(0, nrow = 0, ncol = 2)
    owner <- integer(0)
    cross <- logical(0)
    pairs_LD <- variables_LD
    local_dependence <- previous_covariance

    # Loop through factors and add local dependence
    for(f in factor_sequence){

      # Determine available variables
      available_variables <- pools[[f]]

      # Variables cannot be reused: remove variables in other pairs
      # (only matters when pairs cross factors)
      if(!isTRUE(allow_multiple)){
        available_variables <- setdiff(
          available_variables, as.vector(correlated_residuals)
        )
      }

      # The pool of available variables may have been depleted (cross-loadings
      # or variables already used); each local dependence pair needs two
      # distinct variables, so cap the number of pairs to what the pool can
      # actually supply
      if(!isTRUE(allow_multiple) || has_cross_loadings){
        pairs_LD[f] <- min(pairs_LD[f], floor(length(available_variables) / 2))
      }else if(length(available_variables) < 2){
        pairs_LD[f] <- 0
      }

      # Item rows
      item_rows <- if(isTRUE(allow_multiple)){
        shuffle_replace(available_variables, pairs_LD[f])
      }else{
        shuffle(available_variables, pairs_LD[f])
      }

      # Set remaining variables
      if(isTRUE(allow_multiple)){

        # Do not remove variables
        remaining_variables <- available_variables

      }else{

        # Remove already included variables
        remaining_variables <- setdiff(
          available_variables, item_rows
        )

      }

      # Item columns
      item_columns <- if(isTRUE(allow_multiple)){
        shuffle_replace(remaining_variables, pairs_LD[f])
      }else{
        shuffle(remaining_variables, pairs_LD[f])
      }

      # Bind to correlated residual matrix
      start_row <- nrow(correlated_residuals)
      correlated_residuals <- rbind(
        correlated_residuals,
        cbind(item_rows, item_columns)
      )
      new_rows <- start_row + seq_along(item_rows)

      # Determine pairs that cross factors
      new_cross <- rep(FALSE, length(new_rows))
      cross_count <- round(proportion_cross * length(new_rows))
      if(cross_count > 0){
        new_cross[shuffle(seq_along(new_rows), cross_count)] <- TRUE
      }
      owner <- c(owner, rep(f, length(new_rows)))
      cross <- c(cross, new_cross)

      # Draw second variable of pairs that cross factors
      if(any(new_cross)){

        redrawn <- redraw_columns(correlated_residuals, new_rows[new_cross])
        if(is.null(redrawn)){
          stop(
            paste(
              "Could not find enough variables for locally dependent pairs",
              "that cross factors.",
              "Try decreasing `proportion_LD` or `proportion_cross`"
            ), call. = FALSE
          )
        }
        correlated_residuals <- redrawn

      }

      # Replace pairs that are the same variable or duplicate another
      # pair (in either order) until all pairs are unique
      bad_rows <- invalid_residual_pairs(correlated_residuals)
      replacement_count <- 0
      while(length(bad_rows) != 0){

        # Guard against impossible configurations
        replacement_count <- replacement_count + 1
        if(replacement_count > 1000){
          stop(
            paste(
              "Could not find unique pairs of locally dependent variables.",
              "Try decreasing `proportion_LD`"
            ), call. = FALSE
          )
        }

        # Replace second column with new variable
        redrawn <- redraw_columns(correlated_residuals, bad_rows)
        if(is.null(redrawn)){
          stop(
            paste(
              "Could not find unique pairs of locally dependent variables.",
              "Try decreasing `proportion_LD`"
            ), call. = FALSE
          )
        }
        correlated_residuals <- redrawn

        # Re-check pairs
        bad_rows <- invalid_residual_pairs(correlated_residuals)

      }

    }

    # Add column names
    colnames(correlated_residuals) <- c("item_rows", "item_columns")

    # Number of pairs
    pair_count <- nrow(correlated_residuals)

    # Initialize residual correlations (signed) and covariances
    residual_correlation <- numeric(pair_count)
    residual_covariance <- numeric(pair_count)

    # Loop through correlated residuals
    if(pair_count != 0){

      # Residual for each pair: one value, one value per factor, or one
      # value per pair (kept separate from `add_residuals` so that retries
      # and capped numbers of pairs are expanded correctly)
      residual_values <- if(length(add_residuals) == pair_count){
        add_residuals
      }else if(length(add_residuals) == 1){
        rep(add_residuals, pair_count)
      }else if(length(add_residuals) == factors){
        rep(add_residuals, times = pairs_LD)
      }else{
        add_residuals[seq_len(pair_count)]
      }

      # Random sign for each pair
      pair_signs <- rep(1, pair_count)
      negative_count <- round(proportion_negative * pair_count)
      if(negative_count > 0){
        pair_signs[shuffle(seq_len(pair_count), negative_count)] <- -1
      }

      # Loop through correlated residuals
      for(i in seq_len(pair_count)){

        # Insert or compute random residual correlation
        if(!is.null(add_residuals_range)){
          random_residual <- residual_values[i]
        }else{
          random_residual <- runif_xoshiro(
            1,
            min = residual_values[i] - 0.05,
            max = residual_values[i] + 0.05
          )
        }

        # Keep residual correlation within bounds
        random_residual <- min(max(random_residual, 0.001), 0.999)

        # Obtain signed residual correlation
        residual_correlation[i] <- pair_signs[i] * random_residual

        # Obtain residual covariance
        row_variable <- correlated_residuals[i, 1]
        column_variable <- correlated_residuals[i, 2]
        residual_covariance[i] <- residual_correlation[i] *
          sqrt(uniquenesses[row_variable] * uniquenesses[column_variable])

        # Add residual covariance (symmetric)
        local_dependence[row_variable, column_variable] <-
          local_dependence[row_variable, column_variable] + residual_covariance[i]
        local_dependence[column_variable, row_variable] <-
          local_dependence[row_variable, column_variable]

      }

    }

    # Add residual covariances to the population correlation matrix
    population_correlation <- original_correlation + (local_dependence - previous_covariance)

    # Check eigenvalues
    check_eigenvalues <- any(matrix_eigenvalues(population_correlation) <= 0)

  }

  # Collect correlated residuals (accumulates across calls)
  correlated_residuals <- data.frame(
    item_rows = correlated_residuals[, 1],
    item_columns = correlated_residuals[, 2],
    residual_correlation = residual_correlation,
    residual_covariance = residual_covariance,
    row.names = NULL
  )
  previous_residuals <- lf_object$correlated_residuals
  if(!is.null(previous_residuals) && nrow(previous_residuals) > 0){

    # Older objects do not have residual covariances
    if(is.null(previous_residuals$residual_covariance)){
      previous_residuals$residual_covariance <- NA_real_
    }
    correlated_residuals <- rbind(
      previous_residuals[, names(correlated_residuals), drop = FALSE],
      correlated_residuals
    )

  }

  # Per-variable skew
  if(length(skew) == 1){
    skew <- rep(skew, total_variables)
  }

  # Ensure skew is in the appropriate direction for correlated residuals
  # (variables in a chain of correlated residuals are skewed in the same
  # direction as their dominant loadings; variables with a negative
  # residual correlation are skewed in the opposite direction)
  if(nrow(correlated_residuals) != 0 && length(skew) == total_variables){

    # Obtain loading signs
    signs <- dominant_signs(loadings, variables)

    # Obtain all pairs and orient variables relative to each other
    # (negative residual correlation flips the direction)
    all_pairs <- as.matrix(correlated_residuals[, c("item_rows", "item_columns")])
    signs <- signs * residual_orientations(
      all_pairs, sign(correlated_residuals$residual_correlation), total_variables
    )

    # Obtain correlated residual chains (connected variables)
    residual_chain <- residual_chains(all_pairs)

    # Ensure skew in the same direction
    for(i in seq_along(residual_chain)){

      # Handle skew
      skew[residual_chain[[i]]] <- handle_skew_signs(
        skews = skew[residual_chain[[i]]],
        signs = signs[residual_chain[[i]]]
      )

    }

  }

  # Generate data (categorize and skew variables)
  generated <- generate_lf_data(
    population_correlation, sample_size, variable_categories,
    categorical_limit, skew
  )
  data <- generated$data

  # Update skews
  parameters$skew <- generated$skew

  # Add names
  dimnames(local_dependence) <- dimnames(original_correlation)

  # Populate results
  results <- list(
    data = data,
    population_correlation = population_correlation,
    parameters = parameters,
    original_correlation = original_correlation,
    correlated_residuals = correlated_residuals,
    local_dependence = local_dependence,
    original_results = lf_object
  )

  # Return results
  return(results)

}

# Input checking ----
#' @noRd
# Updated 03.12.2026
correlate_residuals_errors <- function(
    parameters, proportion_LD, allow_multiple,
    add_residuals, add_residuals_range,
    proportion_negative = 0, proportion_cross = 0
)
{

  # Obtain number of local dependencies
  variables_LD <- round(proportion_LD * parameters$variables)

  # If variables cannot have multiple local dependencies,
  # then number of local dependencies needs to be cut in half (per factor)
  if(!isTRUE(allow_multiple)){
    variables_LD <- ifelse(
      variables_LD == 1, variables_LD,
      floor(variables_LD / 2)
    )
  }

  # Check for add residual range
  if(!is.null(add_residuals_range)){
    type_error(add_residuals_range, "numeric") # object type error
    length_error(add_residuals_range, 2) # object length error
    range_error(add_residuals_range, c(0, 1)) # object range error
    add_residuals <- runif_xoshiro(
      sum(variables_LD),
      min = min(add_residuals_range),
      max = max(add_residuals_range)
    )
  }

  # Ensure appropriate types
  type_error(add_residuals, "numeric")

  # Ensure appropriate lengths
  length_error(add_residuals, c(1, parameters$factors, sum(variables_LD)))

  # Ensure appropriate ranges
  range_error(add_residuals, c(0, 1))

  # Check proportion of negative and cross-factor local dependence
  type_error(proportion_negative, "numeric")
  length_error(proportion_negative, 1)
  range_error(proportion_negative, c(0, 1))
  type_error(proportion_cross, "numeric")
  length_error(proportion_cross, 1)
  range_error(proportion_cross, c(0, 1))
  if(proportion_cross > 0 && parameters$factors < 2){
    stop(
      "`proportion_cross` requires at least two factors", call. = FALSE
    )
  }

  # Return checked input
  return(
    list(
      variables_LD = variables_LD,
      add_residuals = add_residuals
    )
  )

}

#' @noRd
# Relative direction of variables connected by correlated residuals
# (+1 or -1; a negative residual correlation flips the direction of the
# variable relative to the variable it is paired with)
# Updated 03.12.2026
residual_orientations <- function(pairs, edge_signs, total_variables)
{

  # Initialize orientation
  orientation <- rep(NA_real_, total_variables)

  # Loop through variables in pairs
  for(start in unique(as.vector(pairs))){

    # Skip variables that are already oriented
    if(!is.na(orientation[start])){
      next
    }

    # Orient the starting variable and traverse connected variables
    orientation[start] <- 1
    queue <- start
    while(length(queue) > 0){

      # Next variable in queue
      current <- queue[1]
      queue <- queue[-1]

      # Loop through pairs that include the variable
      for(edge in which(pairs[, 1] == current | pairs[, 2] == current)){

        # Obtain other variable in pair
        other <- if(pairs[edge, 1] == current){pairs[edge, 2]}else{pairs[edge, 1]}

        # Orient other variable
        if(is.na(orientation[other])){
          orientation[other] <- orientation[current] * edge_signs[edge]
          queue <- c(queue, other)
        }

      }

    }

  }

  # Unpaired variables keep their direction
  orientation[is.na(orientation)] <- 1

  # Return orientation
  return(orientation)

}

#' @noRd
# Rows of correlated residual pairs that are the same variable or
# that duplicate another pair (in either order)
# Updated 20.11.2026
invalid_residual_pairs <- function(pairs)
{

  # Same variable
  same <- pairs[, 1] == pairs[, 2]

  # Duplicated pairs (unordered)
  keys <- paste(
    pmin(pairs[, 1], pairs[, 2]), pmax(pairs[, 1], pairs[, 2])
  )
  duplicate <- duplicated(keys)

  # Return rows
  return(which(same | duplicate))

}

#' @noRd
# Chains of variables connected by correlated residuals
# (connected components of the residual pairs)
# Updated 20.11.2026
residual_chains <- function(pairs)
{

  # Initialize chains
  chains <- list()

  # Loop through pairs
  for(k in seq_len(nrow(pairs))){

    # Variables in pair
    members <- unique(as.vector(pairs[k, ]))

    # Chains that share a variable with the pair
    connected <- which(
      vapply(chains, function(x){any(members %in% x)}, logical(1))
    )

    # Merge all connected chains with the pair
    if(length(connected) == 0){
      chains[[length(chains) + 1]] <- members
    }else{
      merged <- unique(c(unlist(chains[connected]), members))
      chains <- chains[-connected]
      chains[[length(chains) + 1]] <- merged
    }

  }

  # Return chains
  return(chains)

}
