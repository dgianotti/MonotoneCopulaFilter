"""
Monotone Copula Smoother - Python Demo
Dan Short Gianotti
gianotti at mit.edu

This script demonstrates the use of the monotone copula smoother functions
for fitting monotonic curves to 2D data.
"""

import numpy as np
import matplotlib.pyplot as plt
import sys
import os

# Add parent directory to path to import the module
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../../python')))

from monotone_copula_smoother import (
    monotone_copula_smoother,
    interpolate_monotone_copula_smoother,
    estimate_confidence_ints_monotone_copula_smoother
)


def example_1_basic():
    """Example 1: Basic Usage with Increasing Relationship"""
    print(" Example 1: Basic Increasing Relationship ")
    
    # Generate synthetic data
    np.random.seed(42)
    n = 100
    X = np.sort(np.random.rand(n))
    Y = X**2 + 0.1 * np.random.randn(n)
    data = np.column_stack([X, Y])
    
    # Apply monotone copula smoother
    xy_smooth, xy_sorted = monotone_copula_smoother(data, 'increasing')
    
    # Visualize
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    
    axes[0].plot(X, Y, 'o', markersize=4, alpha=0.6, label='Original Data')
    axes[0].plot(xy_sorted[:, 0], xy_sorted[:, 1], 'r-', linewidth=2, label='Smoothed Curve')
    axes[0].set_xlabel('X')
    axes[0].set_ylabel('Y')
    axes[0].set_title('Basic Smoothing')
    axes[0].legend()
    axes[0].grid(True, alpha=0.3)
    
    return fig, axes


def example_2_interpolation(axes):
    """Example 2: Interpolation at Specific Points"""
    print("\n Example 2: Interpolation ")
    
    # Generate data
    np.random.seed(42)
    n = 100
    X = np.sort(np.random.rand(n))
    Y = X**2 + 0.1 * np.random.randn(n)
    data = np.column_stack([X, Y])
    
    # Interpolate at specific X values
    xi = np.linspace(0, 1, 50)
    xy_interp = interpolate_monotone_copula_smoother(data, 'increasing', xi)
    
    axes[1].plot(X, Y, 'o', markersize=4, alpha=0.6, label='Original Data')
    axes[1].plot(xy_interp[:, 0], xy_interp[:, 1], 'b.-', linewidth=2, 
                 markersize=4, label='Interpolated Curve')
    axes[1].set_xlabel('X')
    axes[1].set_ylabel('Y')
    axes[1].set_title('Interpolation at Specific Points')
    axes[1].legend()
    axes[1].grid(True, alpha=0.3)
    
    print(f"Interpolated at {len(xi)} specific points")


def example_3_confidence_intervals(axes):
    """Example 3: Bootstrap Confidence Intervals"""
    print("\n Example 3: Confidence Intervals ")
    
    # Generate data
    np.random.seed(42)
    n = 100
    X = np.sort(np.random.rand(n))
    Y = X**2 + 0.1 * np.random.randn(n)
    data = np.column_stack([X, Y])
    
    # Estimate 95% confidence intervals
    xy_mean, xy_cis = estimate_confidence_ints_monotone_copula_smoother(
        data, 'increasing', 50, quantiles=np.array([0.025, 0.975]),
        n_boot=500, verbose=False
    )
    
    axes[2].plot(X, Y, 'o', markersize=4, alpha=0.6, label='Original Data')
    axes[2].fill_between(xy_mean[:, 0], xy_cis[:, 0], xy_cis[:, 1],
                         alpha=0.2, color='blue', label='95% CI')
    axes[2].plot(xy_mean[:, 0], xy_mean[:, 1], 'b-', linewidth=2, label='Mean Curve')
    axes[2].plot(xy_mean[:, 0], xy_cis[:, 0], 'b--', linewidth=1, alpha=0.7)
    axes[2].plot(xy_mean[:, 0], xy_cis[:, 1], 'b--', linewidth=1, alpha=0.7)
    axes[2].set_xlabel('X')
    axes[2].set_ylabel('Y')
    axes[2].set_title('95% Confidence Intervals')
    axes[2].legend()
    axes[2].grid(True, alpha=0.3)


def example_4_decreasing():
    """Example 4: Decreasing Relationship"""
    print("\n Example 4: Decreasing Relationship ")
    
    # Generate data with decreasing trend
    np.random.seed(42)
    n = 100
    X = np.sort(np.random.rand(n))
    Y_dec = 1 - X**1.5 + 0.1 * np.random.randn(n)
    data_dec = np.column_stack([X, Y_dec])
    
    # Apply smoother with decreasing constraint
    xy_smooth_dec, xy_sorted_dec = monotone_copula_smoother(data_dec, 'decreasing')
    
    plt.figure(figsize=(8, 5))
    plt.plot(X, Y_dec, 'o', markersize=4, alpha=0.6, label='Original Data')
    plt.plot(xy_sorted_dec[:, 0], xy_sorted_dec[:, 1], 'r-', linewidth=2, label='Smoothed Curve')
    plt.xlabel('X')
    plt.ylabel('Y')
    plt.title('Decreasing Monotonic Relationship')
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()


def example_5_dose_response():
    """Example 5: Real-World Application - Dose-Response Curve"""
    print("\n Example 5: Dose-Response Curve ")
    
    # Simulate a dose-response relationship (sigmoidal)
    np.random.seed(123)
    dose = 10 ** (np.random.randn(80) * 0.5 + 1)
    dose = np.sort(dose)
    response = 100 / (1 + np.exp(-2 * (np.log10(dose) - 1))) + 5 * np.random.randn(80)
    response = np.clip(response, 0, 100)
    
    dose_response_data = np.column_stack([np.log10(dose), response])
    
    # Smooth with confidence intervals
    dr_mean, dr_cis = estimate_confidence_ints_monotone_copula_smoother(
        dose_response_data, 'increasing', 100,
        quantiles=np.array([0.025, 0.5, 0.975]),
        n_boot=1000, verbose=False
    )
    
    plt.figure(figsize=(8, 5))
    plt.plot(np.log10(dose), response, 'o', markersize=6, alpha=0.6, label='Observed Data')
    plt.fill_between(dr_mean[:, 0], dr_cis[:, 0], dr_cis[:, 2],
                     alpha=0.3, color='lightblue', label='95% CI')
    plt.plot(dr_mean[:, 0], dr_cis[:, 1], 'b-', linewidth=2, label='Median Response')
    plt.xlabel('log₁₀(Dose)')
    plt.ylabel('Response (%)')
    plt.title('Dose-Response Curve with Confidence Intervals')
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    
    print("Dose-response analysis complete.")


def example_6_comparison():
    """Example 6: Comparison of Methods"""
    print("\n Example 6: Method Comparison ")
    
    # Generate more challenging data
    np.random.seed(456)
    X_chal = np.sort(np.random.rand(50))
    Y_chal = np.sqrt(X_chal) + 0.15 * np.random.randn(50)
    data_chal = np.column_stack([X_chal, Y_chal])
    
    # Linear fit
    coeffs = np.polyfit(X_chal, Y_chal, 1)
    Y_linear = np.polyval(coeffs, X_chal)
    
    # Copula smoother
    xy_copula, xy_copula_sorted = monotone_copula_smoother(data_chal, 'increasing')
    
    plt.figure(figsize=(8, 5))
    plt.plot(X_chal, Y_chal, 'ko', markersize=6, alpha=0.6, label='Data')
    plt.plot(X_chal, Y_linear, 'g--', linewidth=2, label='Linear Regression')
    plt.plot(xy_copula_sorted[:, 0], xy_copula_sorted[:, 1], 'r-', 
             linewidth=2, label='Copula Smoother')
    plt.xlabel('X')
    plt.ylabel('Y')
    plt.title('Method Comparison')
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    
    print("Comparison of linear regression vs. copula smoother complete.")


def main():
    """Run all examples"""
    print("Monotone Copula Smoother - Python Demo\n")
    
    # Create first figure with three subplots
    fig, axes = example_1_basic()
    example_2_interpolation(axes)
    example_3_confidence_intervals(axes)
    plt.tight_layout()
    
    # Additional examples in separate figures
    example_4_decreasing()
    example_5_dose_response()
    example_6_comparison()
    
    # Summary
    print("\n Demo Complete ")
    print("The monotone copula smoother provides:")
    print("  - Robust monotonic curve fitting")
    print("  - No assumption of independent/dependent variables")
    print("  - Bootstrap confidence intervals")
    print("  - Flexibility for increasing or decreasing relationships")
    
    plt.show()


if __name__ == "__main__":
    main()
