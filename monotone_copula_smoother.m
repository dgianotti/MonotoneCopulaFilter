function [XY_out, XY_out_sorted] = monotone_copula_smoother(XY_in, monotonicity)
% MONOTONE_COPULA_SMOOTHER Fit a monotonic curve to 2D data using copula-based quantile smoothing
%
% SYNTAX:
%   [XY_out, XY_out_sorted] = monotone_copula_smoother(XY_in, monotonicity)
%
% DESCRIPTION:
%   This function fits a monotonic function to 2D data without treating
%   either variable as strictly independent or dependent. It uses a copula-based
%   approach that smooths the relationship by averaging the quantile positions
%   of each point in both marginal distributions.
%
% INPUTS:
%   XY_in        - M x 2 matrix of input data points [X, Y]
%   monotonicity - String: 'increasing' or 'decreasing' (default: 'increasing')
%
% OUTPUTS:
%   XY_out        - M x 2 matrix of smoothed data points (original order)
%   XY_out_sorted - M x 2 matrix of smoothed data points (sorted by X)
%
% ALGORITHM:
%   1. Sort X and Y independently and assign quantiles
%   2. Average the quantiles for each point
%   3. Interpolate back to create a smoothed monotonic relationship
%
% EXAMPLE:
%   % Generate noisy monotonic data
%   X = sort(rand(100,1));
%   Y = X.^2 + 0.1*randn(100,1);
%   [XY_smooth, XY_sorted] = monotone_copula_smoother([X, Y], 'increasing');
%   plot(X, Y, '.', XY_sorted(:,1), XY_sorted(:,2), '-')
%
% Dan Short Gianotti
% gianotti at mit.edu
%
% SEE ALSO:
%   interpolate_monotone_copula_smoother, estimate_confidence_ints_monotone_copula_smoother

arguments
	XY_in (:,2) 
	monotonicity {mustBeMember(monotonicity,{'increasing', 'decreasing'})} = 'increasing'
end

keepers = ~any(isnan(XY_in),2);
XY_in = XY_in(keepers,:);

if strcmp(monotonicity,'decreasing')
	XY_in(:,2) = -XY_in(:,2);
end

N = size(XY_in,1);

[X_in_sort, X_in_sort_idcs] = sort(XY_in(:,1));
[Y_in_sort, Y_in_sort_idcs] = sort(XY_in(:,2));

all_quantiles = linspace(1/N, 1-1/N, N)';
x_quantiles(X_in_sort_idcs) = all_quantiles;
y_quantiles(Y_in_sort_idcs) = all_quantiles;

new_quantiles = (x_quantiles + y_quantiles)/2;
X = interp1(all_quantiles(:),X_in_sort,new_quantiles(:));
Y = interp1(all_quantiles(:),Y_in_sort,new_quantiles(:));

XY_out = [X,Y];

if strcmp(monotonicity,'decreasing')
	XY_out(:,2) = -XY_out(:,2);
end

[~, X_out_sort_idcs] = sort(XY_out(:,1));
XY_out_sorted = XY_out(X_out_sort_idcs,:);

end
