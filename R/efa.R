#' Exploratory Factor Analysis
#'
#' Exploratory factor analysis (EFA) with the estimation performed in C
#' and the rotation performed in R using \code{\link[GPArotation]{GPArotation}}.
#' The factor methods are those of \code{\link[psych]{fa}}
#' (except \code{"minrank"}). See examples to get started
#'
#' The uniqueness-based methods (\code{"minres"}, \code{"uls"}, \code{"ols"},
#' \code{"old.min"}, \code{"wls"}, \code{"gls"}, \code{"ml"}, and \code{"minchi"})
#' minimize their discrepancy function with a bounded quasi-Newton algorithm
#' (L-BFGS-B) using analytic gradients, so the solution is the optimum of the
#' objective. \code{"pa"} (principal axis) and \code{"alpha"} (alpha factor
#' analysis) are iterative procedures that follow \code{\link[psych]{fa}}.
#'
#' The estimation always runs on a single thread. The package contains no
#' parallel code, and while the C routine runs it sets a multithreaded BLAS
#' (OpenBLAS, MKL, or BLIS, when detected) to one thread and restores the
#' previous setting when it returns, including on error. This keeps repeated
#' calls inside simulations from oversubscribing cores and is faster for the
#' matrix sizes typical of EFA.
#'
#' Differences from \code{\link[psych]{fa}}: \code{"wls"}, \code{"gls"},
#' \code{"minchi"}, and \code{"old.min"} converge to the minimum of their
#' discrepancy function (\code{\link[psych]{fa}} uses a gradient that is not
#' exact for these methods and can stop before the minimum). \code{"ols"}
#' and \code{"old.min"} have the same objective as \code{"minres"}, and
#' \code{"minchi"} (equal sample sizes for all pairs of variables)
#' is proportional to it.
#'
#' @param data Matrix or data frame.
#' Either a dataset with all numeric values
#' (rows = cases, columns = variables) or
#' a symmetric correlation matrix. Datasets are converted to a
#' correlation matrix with pairwise complete observations
#'
#' @param factors Numeric (length = 1).
#' Number of factors to extract.
#' Defaults to \code{1}
#'
#' @param method Character (length = 1).
#' Factor extraction method. Available options:
#'
#' \itemize{
#'
#' \item \code{"minres"} --- minimum residual (default)
#'
#' \item \code{"uls"} --- unweighted least squares
#'
#' \item \code{"ols"} --- ordinary least squares
#'
#' \item \code{"old.min"} --- original minimum residual
#'
#' \item \code{"wls"} --- weighted least squares
#'
#' \item \code{"gls"} --- generalized least squares
#'
#' \item \code{"ml"} --- maximum likelihood
#'
#' \item \code{"minchi"} --- minimum chi-square (requires \code{sample_size})
#'
#' \item \code{"pa"} --- principal axis
#'
#' \item \code{"alpha"} --- alpha factor analysis
#'
#' }
#'
#' @param rotation Character (length = 1).
#' Rotation applied to the loadings. Available options:
#'
#' \itemize{
#'
#' \item \code{"none"} --- no rotation (default)
#'
#' \item \code{"varimax"} --- \code{\link[stats]{varimax}}
#'
#' \item \code{"promax"} and \code{"Promax"} --- Promax with and without
#' Kaiser normalization, respectively
#' (power set with \code{m} in \code{rotation_args}; default \code{4})
#'
#' \item \code{"equamax"}, \code{"varimin"}, \code{"biquartimin"},
#' and \code{"bifactor"} --- as in \code{\link[psych]{fa}}
#' (\code{"bifactor"} uses \code{\link[GPArotation]{bifactorT}})
#'
#' \item Any other function exported by \code{GPArotation}
#' (e.g., \code{"oblimin"}, \code{"quartimin"}, \code{"simplimax"},
#' \code{"geominQ"}, \code{"geominT"}, \code{"bentlerQ"}, \code{"quartimax"},
#' \code{"targetQ"}, \code{"Varimax"}, \code{"cfT"}, \code{"cfQ"})
#'
#' }
#'
#' @param sample_size Numeric (length = 1).
#' Sample size. Only needed for \code{method = "minchi"} when
#' \code{data} is a correlation matrix. If not provided, \code{"minchi"}
#' falls back to \code{"minres"}
#'
#' @param smc Logical (length = 1) or numeric (length = variables).
#' Starting communalities. \code{TRUE} (default) uses squared multiple
#' correlations, \code{FALSE} uses ones, and a numeric vector
#' provides the starting values
#'
#' @param min_err Numeric (length = 1).
#' Convergence criterion for the change in communalities
#' for \code{"pa"} and \code{"alpha"}.
#' Defaults to \code{0.001}
#'
#' @param max_iter Numeric (length = 1).
#' Maximum number of iterations for \code{"pa"} and \code{"alpha"}.
#' Defaults to \code{50}
#'
#' @param rotation_args List.
#' Additional arguments passed to the rotation function
#' (e.g., \code{list(Target = ...)} for \code{"targetQ"})
#'
#' @return Returns a list containing:
#'
#' \item{loadings}{Factor loadings (rotated if \code{rotation} is not
#' \code{"none"}). Columns are signed so that their sums are non-negative and
#' ordered by variance explained}
#'
#' \item{Phi}{Factor correlations (\code{NULL} for unrotated and
#' orthogonal solutions)}
#'
#' \item{rotation_matrix}{Matrix that rotates \code{unrotated} into \code{loadings}
#' (\code{NULL} if no rotation)}
#'
#' \item{unrotated}{Unrotated factor loadings (ordered by variance explained)}
#'
#' \item{communalities}{Communalities from the loadings (\code{rowSums(unrotated^2)})}
#'
#' \item{uniquenesses}{Uniquenesses from the loadings (\code{1 - communalities})}
#'
#' \item{psi}{Estimated uniquenesses (the parameters optimized or
#' iterated on; equal to \code{uniquenesses} for \code{"minres"},
#' \code{"uls"}, \code{"ols"}, \code{"old.min"}, \code{"ml"}, \code{"minchi"},
#' \code{"pa"}, and \code{"alpha"})}
#'
#' \item{eigenvalues}{Eigenvalues of the correlation matrix with the
#' model-implied communalities on the diagonal (reduced matrix for
#' \code{"pa"} and \code{"alpha"})}
#'
#' \item{eigenvalues_unreduced}{Eigenvalues of the correlation matrix}
#'
#' \item{variance}{Sums of squared loadings and proportion of variance}
#'
#' \item{method, rotation, factors}{Settings used}
#'
#' \item{objective}{Value of the discrepancy function at the solution
#' (\code{NA} for \code{"pa"} and \code{"alpha"})}
#'
#' \item{converged}{Whether the estimation converged}
#'
#' \item{iterations}{Number of iterations (gradient evaluations for the
#' uniqueness-based methods)}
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
#' # Minimum residual with an oblique rotation
#' efa(two_factor$data, factors = 2, rotation = "oblimin")
#'
#' # Maximum likelihood on a correlation matrix without rotation
#' efa(two_factor$population_correlation, factors = 2, method = "ml")
#'
#' @author
#' Alexander P. Christensen <alexpaulchristensen@gmail.com>
#'
#' @references
#' Revelle, W. (2024).
#' psych: Procedures for psychological, psychometric, and personality research.
#' R package.
#'
#' Bernaards, C. A., & Jennrich, R. I. (2005).
#' Gradient projection algorithms and software for arbitrary rotation criteria in factor analysis.
#' \emph{Educational and Psychological Measurement}, \emph{65}(5), 676–696.
#'
#' @export
#'
# Exploratory factor analysis
# Updated 10.12.2026
efa <- function(
    data, factors = 1,
    method = c(
      "minres", "uls", "ols", "old.min", "wls",
      "gls", "ml", "minchi", "pa", "alpha"
    ),
    rotation = "none", sample_size = NULL, smc = TRUE,
    min_err = 0.001, max_iter = 50, rotation_args = list()
)
{

  # Check for appropriate data
  object_error(data, c("matrix", "data.frame", "array"))
  data <- as.matrix(data)
  if(!is.numeric(data)){
    stop("Input into 'data' must be numeric")
  }

  # Check for variable names
  if(is.null(colnames(data))){
    colnames(data) <- paste0("V", seq_len(ncol(data)))
  }

  # Check for method
  method <- match.arg(method)

  # Check for factors
  type_error(factors, "numeric"); length_error(factors, 1)
  factors <- as.integer(factors)

  # Check for rotation
  type_error(rotation, "character"); length_error(rotation, 1)
  object_error(rotation_args, "list")

  # Check for iteration controls
  type_error(min_err, "numeric"); length_error(min_err, 1)
  type_error(max_iter, "numeric"); length_error(max_iter, 1)
  range_error(min_err, c(0, Inf)); range_error(max_iter, c(1, Inf))

  # Obtain correlation matrix (if not already)
  if(!is_symmetric(data)){

    # Sample size from data
    sample_size <- nrow(data)

    # Compute correlations
    correlation <- suppressWarnings(cor(data, use = "pairwise.complete.obs"))

  }else{

    # Standardize (as in psych)
    correlation <- cov2cor(data)

  }

  # Obtain number of variables
  variables <- ncol(correlation)

  # Check for missing values
  if(anyNA(correlation)){
    stop(
      "Missing values (NAs) in the correlation matrix do not allow for factor analysis. ",
      "Please drop the affected variables and try again."
    )
  }

  # Check for number of factors
  range_error(factors, c(1, variables))

  # Check for sample size
  if(method == "minchi"){

    if(is.null(sample_size) || is.na(sample_size)){
      message(
        "Method 'minchi' requires `sample_size`. ",
        "Method 'minres' used instead"
      )
      method <- "minres"
    }else{
      type_error(sample_size, "numeric"); length_error(sample_size, 1)
      range_error(sample_size, c(2, Inf))
    }

  }

  # Check for starting communalities
  if(is.logical(smc)){

    length_error(smc, 1)
    start <- if(smc){NULL}else{rep(1, variables)}

  }else{

    type_error(smc, "numeric"); length_error(smc, variables)
    start <- as.numeric(smc)

  }

  # Estimate (unrotated)
  result <- .Call(
    "r_efa",
    unname(correlation), factors,
    match(method, c(
      "minres", "uls", "ols", "old.min", "wls",
      "gls", "ml", "minchi", "pa", "alpha"
    )) - 1L,
    start,
    swiftelse(is.null(sample_size), 0, as.numeric(sample_size)),
    as.numeric(min_err), as.integer(max_iter), 1e3,
    PACKAGE = "latentFactoR"
  )

  # Check for convergence
  if(result$convergence != 0){

    if(method %in% c("pa", "alpha")){

      if(result$convergence == 3){
        warning(
          "Negative eigenvalues were encountered in the reduced correlation matrix. ",
          "Try again with `smc = FALSE`"
        )
      }else{
        message("Maximum number of iterations exceeded")
      }

    }else if(result$convergence == 1){
      warning("Maximum number of iterations exceeded")
    }else if(result$convergence != 52){ # 52: line search cannot improve (at optimum)
      warning("The optimization did not converge (code ", result$convergence, ")")
    }

  }

  # Unrotated loadings (ordered by variance explained)
  unrotated <- result$loadings
  dimnames(unrotated) <- list(colnames(correlation), NULL)
  if(factors > 1){
    unrotated <- unrotated[, order(colSums(unrotated^2), decreasing = TRUE), drop = FALSE]
  }

  # Rotate loadings
  rotated <- efa_rotate(unrotated, rotation, rotation_args)

  # Sign and order factors (as in psych)
  loadings <- rotated$loadings
  signs <- sign(colSums(loadings)); signs[signs == 0] <- 1
  loadings <- loadings %*% diag(signs, factors)
  Phi <- rotated$Phi
  rotation_matrix <- rotated$rotation_matrix
  if(!is.null(Phi)){
    Phi <- diag(signs, factors) %*% Phi %*% diag(signs, factors)
  }
  if(!is.null(rotation_matrix)){
    rotation_matrix <- rotation_matrix %*% diag(signs, factors)
  }

  # Sums of squares (variance accounted for by each factor)
  sums <- function(L, Phi){
    swiftelse(is.null(Phi), colSums(L^2), diag(Phi %*% crossprod(L)))
  }

  # Order factors
  if(factors > 1){

    order_factors <- order(sums(loadings, Phi), decreasing = TRUE)
    loadings <- loadings[, order_factors, drop = FALSE]
    if(!is.null(Phi)){Phi <- Phi[order_factors, order_factors, drop = FALSE]}
    if(!is.null(rotation_matrix)){
      rotation_matrix <- rotation_matrix[, order_factors, drop = FALSE]
    }

  }

  # Factor names (as in psych)
  prefix <- switch(
    method, "alpha" = "alpha", "wls" = "WLS", "pa" = "PA", "gls" = "GLS",
    "ml" = "ML", "minres" = "MR", "uls" = "ULS", "old.min" = "oldmin",
    "minchi" = "MC", "ols" = "MR"
  )
  factor_names <- paste0(prefix, seq_len(factors))
  colnames(loadings) <- factor_names
  if(!is.null(Phi)){dimnames(Phi) <- list(factor_names, factor_names)}
  if(!is.null(rotation_matrix)){
    dimnames(rotation_matrix) <- list(factor_names, factor_names)
  }

  colnames(unrotated) <- factor_names

  # Communalities and uniquenesses
  communalities <- result$communalities
  names(communalities) <- colnames(correlation)
  if(any(communalities > 1 + 1e-8)){
    warning("An ultra-Heywood case was detected. Examine the results carefully")
  }

  # Variance accounted for
  vx <- sums(loadings, Phi)
  names(vx) <- factor_names
  variance <- rbind(
    "SS loadings" = vx,
    "Proportion Var" = vx / variables
  )
  if(factors > 1){
    variance <- rbind(
      variance,
      "Cumulative Var" = cumsum(vx / variables),
      "Proportion Explained" = vx / sum(vx),
      "Cumulative Proportion" = cumsum(vx / sum(vx))
    )
  }

  # Set up results
  psi <- result$psi
  names(psi) <- colnames(correlation)
  results <- list(
    loadings = loadings, Phi = Phi, rotation_matrix = rotation_matrix,
    unrotated = unrotated, communalities = communalities,
    uniquenesses = 1 - communalities, psi = psi,
    eigenvalues = result$values, eigenvalues_unreduced = result$e.values,
    variance = variance, method = method, rotation = rotation,
    factors = factors, objective = result$objective,
    converged = result$convergence %in% c(0, 52),
    iterations = result$iterations
  )

  # Add class
  class(results) <- "lf_efa"

  # Return results
  return(results)

}

#' @noRd
# Rotation of loadings (GPArotation) ----
# Returns the rotated loadings, factor correlations (oblique), and
# rotation matrix such that `rotated = unrotated %*% rotation_matrix`
# Updated 10.12.2026
efa_rotate <- function(loadings, rotation, rotation_args = list())
{

  # No rotation (or nothing to rotate)
  if(rotation == "none" || ncol(loadings) < 2){
    return(list(loadings = loadings, Phi = NULL, rotation_matrix = NULL))
  }

  # Stock rotation from `stats`
  if(rotation == "varimax"){

    rotated <- do.call(stats::varimax, c(list(x = loadings), rotation_args))

    return(list(
      loadings = unclass(rotated$loadings), Phi = NULL,
      rotation_matrix = rotated$rotmat
    ))

  }

  # Remaining rotations need GPArotation
  if(!requireNamespace("GPArotation", quietly = TRUE)){
    stop("Package 'GPArotation' is required for rotations. Please install it.")
  }

  # Promax rotations
  if(rotation %in% c("promax", "Promax")){

    # Power
    power <- swiftelse(is.null(rotation_args$m), 4, rotation_args$m)

    if(rotation == "promax"){ # Kaiser normalization

      communality <- rowSums(loadings^2)
      rotated <- efa_promax(loadings / sqrt(communality), power)
      rotated$loadings <- rotated$loadings * sqrt(communality)

    }else{
      rotated <- efa_promax(loadings, power)
    }

    return(list(
      loadings = rotated$loadings, Phi = rotated$Phi,
      rotation_matrix = rotated$rotation_matrix
    ))

  }

  # Rotation function (as in psych where not a GPArotation function)
  rotated <- switch(
    rotation,
    "equamax" = do.call(
      GPArotation::cfT,
      c(
        list(
          A = loadings,
          kappa = ncol(loadings) / (2 * nrow(loadings))
        ), rotation_args
      )
    ),
    "varimin" = do.call(
      GPArotation::GPForth,
      c(list(A = loadings, method = "varimin"), rotation_args)
    ),
    "biquartimin" = do.call(
      GPArotation::GPFoblq,
      c(list(A = loadings, method = "bimin"), rotation_args)
    ),
    "bifactor" = do.call(
      GPArotation::bifactorT,
      c(list(A = loadings), rotation_args)
    ),
    {

      # Any other function in GPArotation
      if(!rotation %in% getNamespaceExports("GPArotation")){
        stop(
          "Rotation '", rotation, "' was not found. ",
          "Use 'none', 'varimax', 'promax', 'Promax', 'equamax', ",
          "'varimin', 'biquartimin', 'bifactor', or a function in GPArotation."
        )
      }

      do.call(
        getExportedValue("GPArotation", rotation),
        c(list(loadings), rotation_args)
      )

    }
  )

  # Return rotated loadings
  return(list(
    loadings = unclass(rotated$loadings),
    Phi = rotated$Phi, # NULL for orthogonal rotations
    rotation_matrix = t(solve(rotated$Th))
  ))

}

#' @noRd
# Promax (Varimax followed by power target; as in `psych::Promax`) ----
# Updated 10.12.2026
efa_promax <- function(loadings, power = 4)
{

  # Varimax
  varimax <- GPArotation::Varimax(loadings)
  rotated <- unclass(varimax$loadings)

  # Power target
  target <- rotated * abs(rotated)^(power - 1)
  U <- stats::lm.fit(rotated, target)$coefficients
  U_inverse <- try(solve(crossprod(U)), silent = TRUE)

  if(inherits(U_inverse, "try-error")){

    warning(
      "Factors are exactly uncorrelated and the model produces a singular matrix. ",
      "An approximation is used"
    )

    eigen_U <- eigen(crossprod(U))
    eigen_U$values[eigen_U$values < .Machine$double.eps] <- 100 * .Machine$double.eps
    approximation <- eigen_U$vectors %*% diag(eigen_U$values) %*% t(eigen_U$vectors)
    diag(approximation) <- 1
    U_inverse <- solve(approximation)

  }

  # Rescale
  U <- U %*% diag(sqrt(diag(U_inverse)), ncol(U))
  dimnames(U) <- NULL

  # Combine with Varimax rotation
  rotation_matrix <- varimax$Th %*% U
  inverse <- solve(rotation_matrix)

  # Return results
  return(list(
    loadings = rotated %*% U, Phi = inverse %*% t(inverse),
    rotation_matrix = rotation_matrix
  ))

}
