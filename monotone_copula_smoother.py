"""
Monotone Copula Smoother - Python Implementation

Dan Short Gianotti
gianotti at mit.edu

This module provides functions for fitting monotonic curves to 2D data using
copula-based quantile smoothing.
"""

import numpy as np
from scipy.interpolate import interp1d
from typing import Tuple, Literal, Union


def monotone_copula_smoother(
    xy_in: np.ndarray,
    monotonicity: Literal['increasing', 'decreasing'] = 'increasing'
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Fit a monotonic curve to 2D data using copula-based quantile smoothing.
    
    This function fits a monotonic function to 2D data without treating
    either variable as strictly independent or dependent. It uses a copula-based
    approach that smooths the relationship by averaging the quantile positions
    of each point in both marginal distributions.
    
    Parameters
    ----------
    xy_in : np.ndarray
        M x 2 array of input data points [X, Y]
    monotonicity : {'increasing', 'decreasing'}, default='increasing'
        Direction of monotonicity constraint
        
    Returns
    -------
    xy_out : np.ndarray
        M x 2 array of smoothed data points (original order)
    xy_out_sorted : np.ndarray
        M x 2 array of smoothed data points (sorted by X)
        
    Algorithm
    ---------
    1. Sort X and Y independently and assign quantiles
    2. Average the quantiles for each point
    3. Interpolate back to create a smoothed monotonic relationship
    
    Examples
    --------
    >>> # Generate noisy monotonic data
    >>> X = np.sort(np.random.rand(100))
    >>> Y = X**2 + 0.1*np.random.randn(100)
    >>> xy_smooth, xy_sorted = monotone_copula_smoother(
    ...     np.column_stack([X, Y]), 'increasing')
    >>> # Plot: plt.plot(X, Y, '.', xy_sorted[:,0], xy_sorted[:,1], '-')
    
    See Also
    --------
    interpolate_monotone_copula_smoother : Evaluate at specific points
    estimate_confidence_ints_monotone_copula_smoother : Bootstrap confidence intervals
    """
    if not isinstance(xy_in, np.ndarray):
        xy_in = np.array(xy_in)
    
    if xy_in.shape[1] != 2:
        raise ValueError("Input must be M x 2 array")
    
    if monotonicity not in ['increasing', 'decreasing']:
        raise ValueError("monotonicity must be 'increasing' or 'decreasing'")
    
    # Remove NaN and Inf values
    keepers = ~(np.isnan(xy_in).any(axis=1) | np.isinf(xy_in).any(axis=1))
    xy_in = xy_in[keepers, :]
    
    if monotonicity == 'decreasing':
        xy_in = xy_in.copy()
        xy_in[:, 1] = -xy_in[:, 1]
    
    N = xy_in.shape[0]
    
    # Sort X and Y independently
    x_in_sort_idcs = np.argsort(xy_in[:, 0])
    y_in_sort_idcs = np.argsort(xy_in[:, 1])
    
    x_in_sort = xy_in[x_in_sort_idcs, 0]
    y_in_sort = xy_in[y_in_sort_idcs, 1]
    
    # Assign quantiles
    all_quantiles = np.linspace(1/N, 1-1/N, N)
    x_quantiles = np.empty(N)
    y_quantiles = np.empty(N)
    
    x_quantiles[x_in_sort_idcs] = all_quantiles
    y_quantiles[y_in_sort_idcs] = all_quantiles
    
    # Average quantiles
    new_quantiles = (x_quantiles + y_quantiles) / 2
    
    # Interpolate back
    X = np.interp(new_quantiles, all_quantiles, x_in_sort)
    Y = np.interp(new_quantiles, all_quantiles, y_in_sort)
    
    xy_out = np.column_stack([X, Y])
    
    if monotonicity == 'decreasing':
        xy_out[:, 1] = -xy_out[:, 1]
    
    # Sort output by X
    x_out_sort_idcs = np.argsort(xy_out[:, 0])
    xy_out_sorted = xy_out[x_out_sort_idcs, :]
    
    return xy_out, xy_out_sorted


def interpolate_monotone_copula_smoother(
    xy_in: np.ndarray,
    monotonicity: Literal['increasing', 'decreasing'],
    n_or_xi: Union[int, np.ndarray],
    force_extrapolation: bool = False,
    interp_y_vals: bool = False
) -> np.ndarray:
    """
    Evaluate monotone copula smoother at specified points.
    
    This function transforms input XY data into a fully monotonic set of
    coordinates using copula-based quantile smoothing, then evaluates the
    smoothed relationship at specified points.
    
    Parameters
    ----------
    xy_in : np.ndarray
        M x 2 array of input data points [X, Y]
    monotonicity : {'increasing', 'decreasing'}
        Direction of monotonicity constraint
    n_or_xi : int or np.ndarray
        Either:
        - int: Number of evenly-spaced evaluation points
        - array: Specific X-values (or Y-values if interp_y_vals=True) at which to evaluate
    force_extrapolation : bool, default=False
        If True, extrapolate beyond data range using linear extrapolation
    interp_y_vals : bool, default=False
        If True, interpolate on Y instead of X (n_or_xi should contain Y-values)
        
    Returns
    -------
    xy_out : np.ndarray
        N x 2 array of interpolated points [X, Y]
        Returns NaN for points outside range unless force_extrapolation is True
        
    Notes
    -----
    - Output X range may differ slightly from input X range due to smoothing
    - Extrapolation uses simple linear extrapolation (use with caution)
    - When interp_y_vals is True, n_or_xi should contain Y-values
    
    Examples
    --------
    >>> # Evaluate at 50 evenly-spaced points
    >>> xy_smooth = interpolate_monotone_copula_smoother(data, 'increasing', 50)
    
    >>> # Evaluate at specific X values
    >>> xi = np.array([0.1, 0.3, 0.5, 0.7, 0.9])
    >>> xy_smooth = interpolate_monotone_copula_smoother(data, 'increasing', xi)
    
    >>> # With extrapolation
    >>> xy_smooth = interpolate_monotone_copula_smoother(
    ...     data, 'increasing', xi, force_extrapolation=True)
    
    See Also
    --------
    monotone_copula_smoother : Core smoothing function
    estimate_confidence_ints_monotone_copula_smoother : Bootstrap confidence intervals
    """
    if not isinstance(xy_in, np.ndarray):
        xy_in = np.array(xy_in)
    
    if interp_y_vals:
        xy_in = np.fliplr(xy_in)
    
    # Get smoothed data
    _, xy = monotone_copula_smoother(xy_in, monotonicity)
    
    # Determine evaluation points
    if np.isscalar(n_or_xi):
        xi = np.linspace(xy[:, 0].min(), xy[:, 0].max(), int(n_or_xi))
    else:
        xi = np.asarray(n_or_xi).flatten()
    
    # Remove duplicate X values (can occur due to machine precision)
    x_uniq, unique_idcs = np.unique(xy[:, 0], return_inverse=True)
    if len(x_uniq) != xy.shape[0]:
        # Average Y values for duplicate X values
        y_avg = np.array([xy[unique_idcs == i, 1].mean() for i in range(len(x_uniq))])
        xy = np.column_stack([x_uniq, y_avg])
    
    # Interpolate
    if force_extrapolation:
        f = interp1d(xy[:, 0], xy[:, 1], kind='linear', fill_value='extrapolate')
        y_out = f(xi)
    else:
        f = interp1d(xy[:, 0], xy[:, 1], kind='linear', bounds_error=False, fill_value=np.nan)
        y_out = f(xi)
    
    xy_out = np.column_stack([xi, y_out])
    
    if interp_y_vals:
        xy_out = np.fliplr(xy_out)
    
    return xy_out


def estimate_confidence_ints_monotone_copula_smoother(
    xy_in: np.ndarray,
    monotonicity: Literal['increasing', 'decreasing'],
    n_or_xi: Union[int, np.ndarray],
    quantiles: np.ndarray = np.array([0.025, 0.975]),
    force_extrapolation: bool = False,
    interp_y_vals: bool = False,
    n_boot: int = 1000,
    verbose: bool = True
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Bootstrap confidence intervals for monotone copula smoother.
    
    Estimates a monotonic curve fit in 2D space using bootstrapping to generate
    confidence intervals. The confidence intervals are conditioned on one variable
    (default: X), treating it as the independent variable for uncertainty estimation.
    
    Parameters
    ----------
    xy_in : np.ndarray
        M x 2 array of input data points [X, Y]
    monotonicity : {'increasing', 'decreasing'}
        Direction of monotonicity constraint
    n_or_xi : int or np.ndarray
        Either:
        - int: Number of evenly-spaced evaluation points
        - array: Specific X-values (or Y-values if interp_y_vals=True)
    quantiles : np.ndarray, default=[0.025, 0.975]
        Quantiles for confidence intervals (default gives 95% CI)
    force_extrapolation : bool, default=False
        If True, extrapolate beyond data range
    interp_y_vals : bool, default=False
        If True, condition on Y instead of X
    n_boot : int, default=1000
        Number of bootstrap samples
    verbose : bool, default=True
        If True, print progress messages
        
    Returns
    -------
    xy_mean : np.ndarray
        N x 2 array containing [X, mean(Y)] or [mean(X), Y] if interp_y_vals=True
    xy_cis : np.ndarray
        N x len(quantiles) array of confidence interval bounds
        
    Notes
    -----
    - Bootstrapping uses resampling with replacement
     - If quantiles are too extreme for n_boot, extrapolation is used with a warning
    - Recommended: n_boot > 1/min(quantiles) and n_boot > 1/(1-max(quantiles))
    - Using scalar n_or_xi may leave NaN values at ends due to bootstrap sampling
    
    Examples
    --------
    >>> # 95% confidence interval at 50 points
    >>> mean_curve, ci = estimate_confidence_ints_monotone_copula_smoother(
    ...     data, 'increasing', 50)
    
    >>> # Custom quantiles (90% CI with median)
    >>> mean_curve, ci = estimate_confidence_ints_monotone_copula_smoother(
    ...     data, 'increasing', 100, quantiles=np.array([0.05, 0.5, 0.95]))
    
    >>> # More bootstrap samples for higher precision
    >>> mean_curve, ci = estimate_confidence_ints_monotone_copula_smoother(
    ...     data, 'increasing', 100, n_boot=5000)
    
    See Also
    --------
    monotone_copula_smoother : Core smoothing function
    interpolate_monotone_copula_smoother : Evaluate at specific points
    """
    if not isinstance(xy_in, np.ndarray):
        xy_in = np.array(xy_in)
    
    quantiles = np.asarray(quantiles)
    
    # Remove NaN and Inf values
    keepers = ~(np.isnan(xy_in).any(axis=1) | np.isinf(xy_in).any(axis=1))
    xy_in = xy_in[keepers, :]
    
    M = xy_in.shape[0]
    
    # Handle Y-val focused analysis
    if interp_y_vals:
        xy_in = np.fliplr(xy_in)
    
    # Determine evaluation points
    if np.isscalar(n_or_xi):
        xi = np.linspace(xy_in[:, 0].min(), xy_in[:, 0].max(), int(n_or_xi))
    else:
        xi = np.asarray(n_or_xi).flatten()
    
    N = len(xi)
    
    # Check if quantiles are too extreme
    if quantiles.min() < 1/n_boot or quantiles.max() > 1 - 1/n_boot:
        if verbose:
            print(f"Warning: The number of bootstrapped samples ({n_boot}) is too small")
            print(f"to properly characterize the quantiles requested ({quantiles}).")
            print("Will use extrapolation as a stop-gap. Recommend increasing n_boot")
            print(f"to be greater than {int(1/quantiles.min())} and {int(1/(1-quantiles.max()))}.")
    
    # Initialize bootstrap array
    y_boot = np.full((N, n_boot), np.nan)
    
    # Bootstrap loop
    for i_samp in range(n_boot):
        if verbose and (i_samp % 100 == 0):
            print(f"Calculating bootstrapped values for sample {i_samp+1} of {n_boot}...")
        
        # Resample with replacement
        idcs = np.random.choice(M, size=M, replace=True)
        this_xy_sample = xy_in[idcs, :].copy()
        
        # Add small jitter
        jitter = np.random.randn(M, 2) * xy_in.mean(axis=0) * 1e-6
        this_xy_sample += jitter
        
        # Smooth and interpolate
        xy = interpolate_monotone_copula_smoother(
            this_xy_sample, monotonicity, xi, force_extrapolation, False
        )
        y_boot[:, i_samp] = xy[:, 1]
    
    # Calculate mean
    y_mean = np.nanmean(y_boot, axis=1)
    xy_mean = np.column_stack([xi, y_mean])
    
    # Calculate quantiles
    xy_cis = np.nanquantile(y_boot, quantiles, axis=1).T
    
    if interp_y_vals:
        xy_mean = np.fliplr(xy_mean)
    
    # Handle extreme quantiles with extrapolation if needed
    if quantiles.min() < 1/n_boot or quantiles.max() > 1 - 1/n_boot:
        n_calc = np.sum(~np.isnan(y_boot), axis=1)
        
        # Handle too-small quantiles
        too_small = np.where(quantiles < 1/N)[0]
        if len(too_small) > 0:
            y_boot_sorted = np.sort(y_boot, axis=1)
            
            for iq in too_small:
                q1 = 1 / n_calc
                q2 = 2 / n_calc
                q_interp = quantiles[iq]
                v1 = y_boot_sorted[:, 0]
                v2 = y_boot_sorted[:, 1]
                v_out = (v2 - v1) / (q2 - q1) * (q_interp - q1) + v1
                xy_cis[:, iq] = v_out
        
        # Handle too-large quantiles
        too_big = np.where(quantiles > 1 - 1/N)[0]
        if len(too_big) > 0:
            y_boot_sorted = np.sort(y_boot, axis=1)[:, ::-1]  # descending
            
            for iq in too_big:
                q1 = 1 / n_calc
                q2 = 2 / n_calc
                q_interp = quantiles[iq]
                v1 = y_boot_sorted[:, 0]
                v2 = y_boot_sorted[:, 1]
                v_out = (v2 - v1) / (q2 - q1) * (q_interp - q1) + v1
                xy_cis[:, iq] = v_out
    
    return xy_mean, xy_cis


if __name__ == "__main__":
    # Simple test
    np.random.seed(42)
    X = np.sort(np.random.rand(100))
    Y = X**2 + 0.1 * np.random.randn(100)
    data = np.column_stack([X, Y])
    
    xy_smooth, xy_sorted = monotone_copula_smoother(data, 'increasing')
    print(f"Smoothed {len(xy_smooth)} points")
    
    xy_interp = interpolate_monotone_copula_smoother(data, 'increasing', 50)
    print(f"Interpolated to {len(xy_interp)} points")
