# Monotone Copula Smoother - R Implementation
#
# Dan Short Gianotti
# gianotti at mit.edu
#
# This package provides functions for fitting monotonic curves to 2D data using
# copula-based quantile smoothing.

#' Monotone Copula Smoother
#'
#' Fit a monotonic curve to 2D data using copula-based quantile smoothing.
#'
#' This function fits a monotonic function to 2D data without treating
#' either variable as strictly independent or dependent. It uses a copula-based
#' approach that smooths the relationship by averaging the quantile positions
#' of each point in both marginal distributions.
#'
#' @param xy_in A matrix or data frame with 2 columns representing [X, Y] coordinates
#' @param monotonicity Character string: either "increasing" or "decreasing"
#'
#' @return A list with two elements:
#' \itemize{
#'   \item{\code{xy_out}}{Matrix of smoothed data points (original order)}
#'   \item{\code{xy_out_sorted}}{Matrix of smoothed data points (sorted by X)}
#' }
#'
#' @details
#' Algorithm:
#' \enumerate{
#'   \item Sort X and Y independently and assign quantiles
#'   \item Average the quantiles for each point
#'   \item Interpolate back to create a smoothed monotonic relationship
#' }
#'
#' @examples
#' # Generate noisy monotonic data
#' set.seed(42)
#' X <- sort(runif(100))
#' Y <- X^2 + 0.1 * rnorm(100)
#' result <- monotone_copula_smoother(cbind(X, Y), "increasing")
#' plot(X, Y)
#' lines(result$xy_out_sorted[,1], result$xy_out_sorted[,2], col="red", lwd=2)
#'
#' @seealso \code{\link{interpolate_monotone_copula_smoother}},
#'          \code{\link{estimate_confidence_ints_monotone_copula_smoother}}
#'
#' @export
monotone_copula_smoother <- function(xy_in, monotonicity = "increasing") {
  # Input validation
  if (!is.matrix(xy_in) && !is.data.frame(xy_in)) {
    stop("xy_in must be a matrix or data frame")
  }
  
  xy_in <- as.matrix(xy_in)
  
  if (ncol(xy_in) != 2) {
    stop("xy_in must have exactly 2 columns")
  }
  
  if (!(monotonicity %in% c("increasing", "decreasing"))) {
    stop("monotonicity must be 'increasing' or 'decreasing'")
  }
  
  # Remove NA and Inf values
  keepers <- !apply(is.na(xy_in) | is.infinite(xy_in), 1, any)
  xy_in <- xy_in[keepers, , drop = FALSE]
  
  # Handle decreasing monotonicity
  if (monotonicity == "decreasing") {
    xy_in[, 2] <- -xy_in[, 2]
  }
  
  N <- nrow(xy_in)
  
  # Sort X and Y independently
  x_in_sort_idcs <- order(xy_in[, 1])
  y_in_sort_idcs <- order(xy_in[, 2])
  
  x_in_sort <- xy_in[x_in_sort_idcs, 1]
  y_in_sort <- xy_in[y_in_sort_idcs, 2]
  
  # Assign quantiles
  all_quantiles <- seq(1/N, 1 - 1/N, length.out = N)
  x_quantiles <- numeric(N)
  y_quantiles <- numeric(N)
  
  x_quantiles[x_in_sort_idcs] <- all_quantiles
  y_quantiles[y_in_sort_idcs] <- all_quantiles
  
  # Average quantiles
  new_quantiles <- (x_quantiles + y_quantiles) / 2
  
  # Interpolate back
  X <- approx(all_quantiles, x_in_sort, new_quantiles, rule = 2)$y
  Y <- approx(all_quantiles, y_in_sort, new_quantiles, rule = 2)$y
  
  xy_out <- cbind(X, Y)
  
  # Restore original scale if decreasing
  if (monotonicity == "decreasing") {
    xy_out[, 2] <- -xy_out[, 2]
  }
  
  # Sort output by X
  x_out_sort_idcs <- order(xy_out[, 1])
  xy_out_sorted <- xy_out[x_out_sort_idcs, , drop = FALSE]
  
  return(list(xy_out = xy_out, xy_out_sorted = xy_out_sorted))
}


#' Interpolate Monotone Copula Smoother
#'
#' Evaluate monotone copula smoother at specified points.
#'
#' This function transforms input XY data into a fully monotonic set of
#' coordinates using copula-based quantile smoothing, then evaluates the
#' smoothed relationship at specified points.
#'
#' @param xy_in A matrix or data frame with 2 columns representing [X, Y] coordinates
#' @param monotonicity Character string: either "increasing" or "decreasing"
#' @param n_or_xi Either a scalar (number of evenly-spaced points) or a vector
#'        (specific X-values at which to evaluate)
#' @param force_extrapolation Logical: if TRUE, extrapolate beyond data range (default: FALSE)
#' @param interp_y_vals Logical: if TRUE, interpolate on Y instead of X (default: FALSE)
#'
#' @return Matrix of interpolated points [X, Y]. Returns NA for points outside
#'         range unless force_extrapolation is TRUE.
#'
#' @details
#' When \code{interp_y_vals = TRUE}, \code{n_or_xi} should contain Y-values,
#' and the function will return interpolated X-values for those Y-values.
#'
#' Output X range may differ slightly from input X range due to smoothing.
#' Extrapolation uses simple linear extrapolation (use with caution).
#'
#' @examples
#' # Evaluate at 50 evenly-spaced points
#' set.seed(42)
#' data <- cbind(sort(runif(100)), rnorm(100))
#' xy_smooth <- interpolate_monotone_copula_smoother(data, "increasing", 50)
#'
#' # Evaluate at specific X values
#' xi <- c(0.1, 0.3, 0.5, 0.7, 0.9)
#' xy_smooth <- interpolate_monotone_copula_smoother(data, "increasing", xi)
#'
#' @seealso \code{\link{monotone_copula_smoother}},
#'          \code{\link{estimate_confidence_ints_monotone_copula_smoother}}
#'
#' @export
interpolate_monotone_copula_smoother <- function(xy_in, monotonicity, n_or_xi,
                                                   force_extrapolation = FALSE,
                                                   interp_y_vals = FALSE) {
  # Convert to matrix if needed
  xy_in <- as.matrix(xy_in)
  
  # Handle Y-val focused analysis
  if (interp_y_vals) {
    xy_in <- xy_in[, c(2, 1)]
  }
  
  # Get smoothed data
  result <- monotone_copula_smoother(xy_in, monotonicity)
  xy <- result$xy_out_sorted
  
  # Determine evaluation points
  if (length(n_or_xi) == 1) {
    xi <- seq(min(xy[, 1]), max(xy[, 1]), length.out = n_or_xi)
  } else {
    xi <- as.numeric(n_or_xi)
  }
  
  # Remove duplicate X values (can occur due to machine precision)
  xy_df <- as.data.frame(xy)
  names(xy_df) <- c("X", "Y")
  xy_unique <- aggregate(Y ~ X, data = xy_df, FUN = mean)
  xy <- as.matrix(xy_unique)
  
  # Interpolate
  if (force_extrapolation) {
    y_out <- approx(xy[, 1], xy[, 2], xi, rule = 2)$y
  } else {
    y_out <- approx(xy[, 1], xy[, 2], xi, rule = 1)$y
  }
  
  xy_out <- cbind(xi, y_out)
  
  # Handle Y-val focused analysis
  if (interp_y_vals) {
    xy_out <- xy_out[, c(2, 1)]
  }
  
  return(xy_out)
}


#' Estimate Confidence Intervals for Monotone Copula Smoother
#'
#' Bootstrap confidence intervals for monotone copula smoother.
#'
#' Estimates a monotonic curve fit in 2D space using bootstrapping to generate
#' confidence intervals. The confidence intervals are conditioned on one variable
#' (default: X), treating it as the independent variable for uncertainty estimation.
#'
#' @param xy_in A matrix or data frame with 2 columns representing [X, Y] coordinates
#' @param monotonicity Character string: either "increasing" or "decreasing"
#' @param n_or_xi Either a scalar (number of evenly-spaced points) or a vector
#'        (specific X-values at which to evaluate)
#' @param quantiles Numeric vector of quantiles for CIs (default: c(0.025, 0.975) for 95% CI)
#' @param force_extrapolation Logical: if TRUE, extrapolate beyond data range (default: FALSE)
#' @param interp_y_vals Logical: if TRUE, condition on Y instead of X (default: FALSE)
#' @param n_boot Integer: number of bootstrap samples (default: 1000)
#' @param verbose Logical: if TRUE, print progress messages (default: TRUE)
#'
#' @return A list with two elements:
#' \itemize{
#'   \item{\code{xy_mean}}{Matrix containing [X, mean(Y)] or [mean(X), Y] if interp_y_vals=TRUE}
#'   \item{\code{xy_cis}}{Matrix with one column per quantile containing CI bounds}
#' }
#'
#' @details
#' Bootstrapping uses resampling with replacement. Small jitter is added to
#' bootstrap samples to allow multiplicity to affect confidence intervals.
#'
#' If quantiles are too extreme for n_boot, extrapolation is used with a warning.
#' Recommended: n_boot > 1/min(quantiles) and n_boot > 1/(1-max(quantiles))
#'
#' Using scalar n_or_xi may leave NA values at ends due to bootstrap sampling.
#'
#' @examples
#' # 95% confidence interval at 50 points
#' set.seed(42)
#' X <- sort(runif(100))
#' Y <- X^2 + 0.1 * rnorm(100)
#' data <- cbind(X, Y)
#' result <- estimate_confidence_ints_monotone_copula_smoother(data, "increasing", 50)
#' 
#' # Plot results
#' plot(X, Y, pch=16, col="gray")
#' lines(result$xy_mean[,1], result$xy_mean[,2], col="blue", lwd=2)
#' lines(result$xy_mean[,1], result$xy_cis[,1], col="red", lty=2)
#' lines(result$xy_mean[,1], result$xy_cis[,2], col="red", lty=2)
#'
#' @seealso \code{\link{monotone_copula_smoother}},
#'          \code{\link{interpolate_monotone_copula_smoother}}
#'
#' @export
estimate_confidence_ints_monotone_copula_smoother <- function(xy_in, monotonicity, n_or_xi,
                                                                quantiles = c(0.025, 0.975),
                                                                force_extrapolation = FALSE,
                                                                interp_y_vals = FALSE,
                                                                n_boot = 1000,
                                                                verbose = TRUE) {
  # Convert to matrix if needed
  xy_in <- as.matrix(xy_in)
  
  # Remove NA and Inf values
  keepers <- !apply(is.na(xy_in) | is.infinite(xy_in), 1, any)
  xy_in <- xy_in[keepers, , drop = FALSE]
  
  M <- nrow(xy_in)
  
  # Handle Y-val focused analysis
  if (interp_y_vals) {
    xy_in <- xy_in[, c(2, 1)]
  }
  
  # Determine evaluation points
  if (length(n_or_xi) == 1) {
    xi <- seq(min(xy_in[, 1]), max(xy_in[, 1]), length.out = n_or_xi)
  } else {
    xi <- as.numeric(n_or_xi)
  }
  
  N <- length(xi)
  
  # Check if quantiles are too extreme
  if (min(quantiles) < 1/n_boot || max(quantiles) > 1 - 1/n_boot) {
    if (verbose) {
      cat(sprintf("Warning: The number of bootstrapped samples (%d) is too small\n", n_boot))
      cat(sprintf("to properly characterize the quantiles requested (%s).\n",
                  paste(quantiles, collapse=", ")))
      cat("Will use extrapolation as a stop-gap. Recommend increasing n_boot\n")
      cat(sprintf("to be greater than %d and %d.\n",
                  ceiling(1/min(quantiles)), ceiling(1/(1-max(quantiles)))))
    }
  }
  
  # Initialize bootstrap array
  y_boot <- matrix(NA, nrow = N, ncol = n_boot)
  
  # Bootstrap loop
  for (i_samp in 1:n_boot) {
    if (verbose && (i_samp %% 100 == 1)) {
      cat(sprintf("Calculating bootstrapped values for sample %d of %d...\n",
                  i_samp, n_boot))
    }
    
    # Resample with replacement
    idcs <- sample(M, M, replace = TRUE)
    this_xy_sample <- xy_in[idcs, , drop = FALSE]
    
    # Add small jitter to allow multiplicity to affect CIs
    jitter <- matrix(rnorm(M * 2), nrow = M) * 
              matrix(colMeans(xy_in), nrow = M, ncol = 2, byrow = TRUE) * 1e-6
    this_xy_sample <- this_xy_sample + jitter
    
    # Smooth and interpolate
    xy <- interpolate_monotone_copula_smoother(this_xy_sample, monotonicity, xi,
                                                 force_extrapolation, FALSE)
    y_boot[, i_samp] <- xy[, 2]
  }
  
  # Calculate mean
  y_mean <- rowMeans(y_boot, na.rm = TRUE)
  xy_mean <- cbind(xi, y_mean)
  
  # Calculate quantiles
  xy_cis <- t(apply(y_boot, 1, function(x) quantile(x, quantiles, na.rm = TRUE)))
  
  if (interp_y_vals) {
    xy_mean <- xy_mean[, c(2, 1)]
  }
  
  # Handle extreme quantiles with extrapolation if needed
  if (min(quantiles) < 1/n_boot || max(quantiles) > 1 - 1/n_boot) {
    n_calc <- rowSums(!is.na(y_boot))
    
    # Handle too-small quantiles
    too_small <- which(quantiles < 1/N)
    if (length(too_small) > 0) {
      y_boot_sorted <- t(apply(y_boot, 1, sort, na.last = TRUE))
      
      for (iq in too_small) {
        q1 <- 1 / n_calc
        q2 <- 2 / n_calc
        q_interp <- quantiles[iq]
        v1 <- y_boot_sorted[, 1]
        v2 <- y_boot_sorted[, 2]
        v_out <- (v2 - v1) / (q2 - q1) * (q_interp - q1) + v1
        xy_cis[, iq] <- v_out
      }
    }
    
    # Handle too-large quantiles
    too_big <- which(quantiles > 1 - 1/N)
    if (length(too_big) > 0) {
      y_boot_sorted <- t(apply(y_boot, 1, sort, decreasing = TRUE, na.last = TRUE))
      
      for (iq in too_big) {
        q1 <- 1 / n_calc
        q2 <- 2 / n_calc
        q_interp <- quantiles[iq]
        v1 <- y_boot_sorted[, 1]
        v2 <- y_boot_sorted[, 2]
        v_out <- (v2 - v1) / (q2 - q1) * (q_interp - q1) + v1
        xy_cis[, iq] <- v_out
      }
    }
  }
  
  return(list(xy_mean = xy_mean, xy_cis = xy_cis))
}


# Simple test if run directly
if (FALSE) {
  set.seed(42)
  X <- sort(runif(100))
  Y <- X^2 + 0.1 * rnorm(100)
  data <- cbind(X, Y)
  
  result <- monotone_copula_smoother(data, "increasing")
  cat(sprintf("Smoothed %d points\n", nrow(result$xy_out)))
  
  xy_interp <- interpolate_monotone_copula_smoother(data, "increasing", 50)
  cat(sprintf("Interpolated to %d points\n", nrow(xy_interp)))
}
