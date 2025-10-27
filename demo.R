# Monotone Copula Smoother - R Demo
# Dan Short Gianotti
# gianotti at mit.edu
# 
# This script demonstrates the use of the monotone copula smoother functions
# for fitting monotonic curves to 2D data.

# Source the functions
source("../../R/monotone_copula_smoother.R")

# Set up plotting parameters
par(mfrow = c(1, 1))

## Example 1: Basic Usage with Increasing Relationship ----
cat(" Example 1: Basic Increasing Relationship \n")

# Generate synthetic data
set.seed(42)
n <- 100
X <- sort(runif(n))
Y <- X^2 + 0.1 * rnorm(n)
data <- cbind(X, Y)

# Apply monotone copula smoother
result <- monotone_copula_smoother(data, "increasing")
xy_sorted <- result$xy_out_sorted

# Visualize
par(mfrow = c(1, 3))
plot(X, Y, pch = 16, cex = 0.6, col = rgb(0.5, 0.5, 0.5, 0.6),
     xlab = "X", ylab = "Y", main = "Basic Smoothing")
lines(xy_sorted[, 1], xy_sorted[, 2], col = "red", lwd = 2)
legend("topleft", legend = c("Original Data", "Smoothed Curve"),
       col = c(rgb(0.5, 0.5, 0.5, 0.6), "red"), pch = c(16, NA), lty = c(NA, 1), lwd = c(NA, 2))
grid()

## Example 2: Interpolation at Specific Points ----
cat("\n Example 2: Interpolation \n")

# Interpolate at specific X values
xi <- seq(0, 1, length.out = 50)
xy_interp <- interpolate_monotone_copula_smoother(data, "increasing", xi)

plot(X, Y, pch = 16, cex = 0.6, col = rgb(0.5, 0.5, 0.5, 0.6),
     xlab = "X", ylab = "Y", main = "Interpolation at Specific Points")
lines(xy_interp[, 1], xy_interp[, 2], col = "blue", lwd = 2)
points(xy_interp[, 1], xy_interp[, 2], pch = 20, cex = 0.4, col = "blue")
legend("topleft", legend = c("Original Data", "Interpolated Curve"),
       col = c(rgb(0.5, 0.5, 0.5, 0.6), "blue"), pch = c(16, 20), lty = c(NA, 1), lwd = c(NA, 2))
grid()

cat(sprintf("Interpolated at %d specific points\n", length(xi)))

## Example 3: Bootstrap Confidence Intervals ----
cat("\n Example 3: Confidence Intervals \n")

# Estimate 95% confidence intervals
result_ci <- estimate_confidence_ints_monotone_copula_smoother(
  data, "increasing", 50, quantiles = c(0.025, 0.975),
  n_boot = 500, verbose = FALSE
)
xy_mean <- result_ci$xy_mean
xy_cis <- result_ci$xy_cis

plot(X, Y, pch = 16, cex = 0.6, col = rgb(0.5, 0.5, 0.5, 0.6),
     xlab = "X", ylab = "Y", main = "95% Confidence Intervals",
     ylim = range(c(Y, xy_cis), na.rm = TRUE))
polygon(c(xy_mean[, 1], rev(xy_mean[, 1])), 
        c(xy_cis[, 1], rev(xy_cis[, 2])),
        col = rgb(0, 0, 1, 0.2), border = NA)
lines(xy_mean[, 1], xy_mean[, 2], col = "blue", lwd = 2)
lines(xy_mean[, 1], xy_cis[, 1], col = "blue", lty = 2, lwd = 1)
lines(xy_mean[, 1], xy_cis[, 2], col = "blue", lty = 2, lwd = 1)
legend("topleft", legend = c("Original Data", "95% CI", "Mean Curve"),
       col = c(rgb(0.5, 0.5, 0.5, 0.6), rgb(0, 0, 1, 0.2), "blue"), 
       pch = c(16, 15, NA), lty = c(NA, NA, 1), lwd = c(NA, NA, 2))
grid()

## Example 4: Decreasing Relationship ----
cat("\n Example 4: Decreasing Relationship \n")

# Generate data with decreasing trend
Y_dec <- 1 - X^1.5 + 0.1 * rnorm(n)
data_dec <- cbind(X, Y_dec)

# Apply smoother with decreasing constraint
result_dec <- monotone_copula_smoother(data_dec, "decreasing")
xy_sorted_dec <- result_dec$xy_out_sorted

par(mfrow = c(1, 1))
plot(X, Y_dec, pch = 16, cex = 0.6, col = rgb(0.5, 0.5, 0.5, 0.6),
     xlab = "X", ylab = "Y", main = "Decreasing Monotonic Relationship")
lines(xy_sorted_dec[, 1], xy_sorted_dec[, 2], col = "red", lwd = 2)
legend("topright", legend = c("Original Data", "Smoothed Curve"),
       col = c(rgb(0.5, 0.5, 0.5, 0.6), "red"), pch = c(16, NA), lty = c(NA, 1), lwd = c(NA, 2))
grid()

## Example 5: Real-World Application - Dose-Response Curve ----
cat("\n Example 5: Dose-Response Curve \n")

# Simulate a dose-response relationship (sigmoidal)
set.seed(123)
dose <- 10^(rnorm(80, mean = 1, sd = 0.5))
dose <- sort(dose)
response <- 100 / (1 + exp(-2 * (log10(dose) - 1))) + 5 * rnorm(80)
response <- pmax(0, pmin(100, response))  # Bound between 0 and 100

dose_response_data <- cbind(log10(dose), response)

# Smooth with confidence intervals
dr_result <- estimate_confidence_ints_monotone_copula_smoother(
  dose_response_data, "increasing", 100,
  quantiles = c(0.025, 0.5, 0.975),
  n_boot = 1000, verbose = FALSE
)
dr_mean <- dr_result$xy_mean
dr_cis <- dr_result$xy_cis

plot(log10(dose), response, pch = 16, cex = 0.8, col = rgb(0.5, 0.5, 0.5, 0.6),
     xlab = expression(log[10](Dose)), ylab = "Response (%)",
     main = "Dose-Response Curve with Confidence Intervals",
     ylim = range(c(response, dr_cis), na.rm = TRUE))
polygon(c(dr_mean[, 1], rev(dr_mean[, 1])), 
        c(dr_cis[, 1], rev(dr_cis[, 3])),
        col = rgb(0.8, 0.9, 1, 0.3), border = NA)
lines(dr_mean[, 1], dr_cis[, 2], col = "blue", lwd = 2)  # Median
legend("topleft", legend = c("Observed Data", "95% CI", "Median Response"),
       col = c(rgb(0.5, 0.5, 0.5, 0.6), rgb(0.8, 0.9, 1, 0.3), "blue"), 
       pch = c(16, 15, NA), lty = c(NA, NA, 1), lwd = c(NA, NA, 2))
grid()

cat("Dose-response analysis complete.\n")

## Example 6: Comparison of Methods ----
cat("\n Example 6: Method Comparison \n")

# Generate more challenging data
set.seed(456)
X_chal <- sort(runif(50))
Y_chal <- sqrt(X_chal) + 0.15 * rnorm(50)
data_chal <- cbind(X_chal, Y_chal)

# Linear fit
linear_model <- lm(Y_chal ~ X_chal)
Y_linear <- predict(linear_model)

# Copula smoother
result_copula <- monotone_copula_smoother(data_chal, "increasing")
xy_copula_sorted <- result_copula$xy_out_sorted

plot(X_chal, Y_chal, pch = 16, cex = 0.8, col = rgb(0.5, 0.5, 0.5, 0.6),
     xlab = "X", ylab = "Y", main = "Method Comparison")
lines(X_chal, Y_linear, col = "green", lwd = 2, lty = 2)
lines(xy_copula_sorted[, 1], xy_copula_sorted[, 2], col = "red", lwd = 2)
legend("topleft", legend = c("Data", "Linear Regression", "Copula Smoother"),
       col = c(rgb(0.5, 0.5, 0.5, 0.6), "green", "red"), 
       pch = c(16, NA, NA), lty = c(NA, 2, 1), lwd = c(NA, 2, 2))
grid()

cat("Comparison of linear regression vs. copula smoother complete.\n")

## Summary ----
cat("\n Demo Complete \n")
cat("The monotone copula smoother provides:\n")
cat("  - Robust monotonic curve fitting\n")
cat("  - No assumption of independent/dependent variables\n")
cat("  - Bootstrap confidence intervals\n")
cat("  - Flexibility for increasing or decreasing relationships\n")
