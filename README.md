# Monotone Copula Filter

A statistical method for fitting monotonic curves to 2D data using copula-based quantile filtering. Available in Matlab, Python, and R.

## Overview

The **monotone copula filter** fits monotonic relationships to bivariate data without treating either variable as strictly independent or dependent. Unlike traditional regression methods, it uses a copula-based approach that averages the quantile positions of each point in both marginal distributions, resulting in a symmetric treatment of both variables.

### Key Features

- **Symmetric**: Neither variable treated as explicitly dependent or independent
- **Nonparametric**: No assumptions about functional form
- **Monotonicity Constraints**: Enforces increasing or decreasing relationships
- **Quantile-Based**: Robust to outliers and extreme values
- **Bootstrap Confidence Intervals**: Estimate uncertainty in fitted curves
- **Multi-Language Support**: Identical functionality in Matlab, Python, and R

## Quick Start

### Matlab
```matlab
% Load data
data = [X, Y];

% Fit monotonic curve
[xy_filtered, xy_sorted] = monotone_copula_filter(data, 'increasing');

% Plot
plot(X, Y, '.', xy_sorted(:,1), xy_sorted(:,2), '-');
```

### Python
```python
import numpy as np
from monotone_copula_filter import monotone_copula_filter

# Load data
data = np.column_stack([X, Y])

# Fit monotonic curve
xy_filtered, xy_sorted = monotone_copula_filter(data, 'increasing')

# Plot
plt.plot(X, Y, '.', xy_sorted[:, 0], xy_sorted[:, 1], '-')
```

### R
```r
source("monotone_copula_filter.R")

# Load data
data <- cbind(X, Y)

# Fit monotonic curve
result <- monotone_copula_filter(data, "increasing")

# Plot
plot(X, Y)
lines(result$xy_out_sorted[,1], result$xy_out_sorted[,2])
```

## Installation

### Matlab
1. Download the three `.m` files from the `matlab/` directory
2. Add them to your Matlab path or working directory
3. No additional toolboxes required

### Python
```bash
# Copy the module to your project
cp python/monotone_copula_filter.py your_project/

# Or add to Python path
export PYTHONPATH="${PYTHONPATH}:/path/to/monotone-copula-filter/python"
```

Requirements:
- Python 3.7+
- NumPy
- SciPy

Install dependencies:
```bash
pip install numpy scipy matplotlib
```

### R
```r
# Source the file in your R session
source("path/to/monotone_copula_filter.R")
```

No additional packages required (uses base R only).

## Method Overview

The monotone copula filter algorithm:

1. **Quantile Assignment**: Independently sort X and Y values, assigning quantile positions to each observation
2. **Quantile Averaging**: For each point, average its X-quantile and Y-quantile
3. **Interpolation**: Map the averaged quantiles back to the original data space

This creates a monotonic relationship that respects both variables equally.

### When to Use This Method

The monotone copula filter is ideal when:

- Neither variable should be treated as strictly independent (coupled systems)
- You need to enforce monotonicity (increasing or decreasing)
- Your data has outliers or heavy tails
- You want avoid distributional / parametric assumptions

### Comparison to Other Methods

| Method | Monotonicity | Symmetric | Parametric | Outlier Robust |
|--------|--------------|-----------|------------|----------------|
| Copula Filter | ✓ | ✓ | ✗ | ✓ |
| Linear Regression | ✗ | ✗ | ✓ | ✗ |
| Isotonic Regression | ✓ | ✗ | ✗ | Moderate |
| LOESS/Splines | ✗ | ✗ | ✗ | Moderate |

## Functions

### Core Functions

1. **monotone_copula_filter**: Fit a monotonic curve to data
2. **interpolate_monotone_copula_filter**: Evaluate the fitted curve at specific points
3. **estimate_confidence_ints_monotone_copula_filter**: Bootstrap confidence intervals

All functions are available in all three languages with identical interfaces (adapted to language conventions).

## Real-World Applications

### Examples Included in Demos

1. **Pharmacology**: Dose-response curves
2. **Environmental Science**: Soil water retention curves
3. **Ecology**: Gross Primary Productivity (GPP) vs NDVI
4. **General**: Learning curves, climate relationships, economic data

## Documentation

- [Matlab Documentation](matlab/README.md)
- [Python Documentation](python/README.md)
- [R Documentation](R/README.md)
- [Comprehensive Guide](docs/method_guide.md)

## Examples

See the `examples/` directory for detailed demos in each language:

- [Matlab Examples](examples/matlab/demo.m)
- [Python Examples](examples/python/demo.py)
- [R Examples](examples/R/demo.R)

## License

This project is licensed under the GNU General Public License v3.0. See the [LICENSE](LICENSE) file for details.

### GPL v3 Key Points

- Free to use, modify, and distribute
- Source code must be made available
- Derivative works must also be GPL v3
- No warranty provided

## Citation

If you use this method in your research, please cite the repository as follows: 
[![DOI](https://zenodo.org/badge/1084490243.svg)](https://doi.org/10.5281/zenodo.17460262)

Short Gianotti, D. J. (2025). *Monotone Copula Filter* (Version 1.0.0) [Software]. Zenodo. doi:10.5281/zenodo.17460262.

Or, in BibTeX:
@software{MonotoneCopulaFilterSoftware2025,
  author = {Short Gianotti, Daniel J},
  title = {Monotone Copula Filter},
  month = Oct,
  year = 2025,
  publisher = {Zenodo},
  version = {1.0.0},
  doi = {10.5281/zenodo.17460262},
  url = {https://doi.org/10.5281/zenodo.17460262}
}

## Contributing

Contributions are welcome! Please feel free to submit issues or pull requests.

## Contact

For questions or issues, please open an issue on GitHub.