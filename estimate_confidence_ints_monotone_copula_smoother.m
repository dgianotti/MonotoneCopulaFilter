function [XY_mean, XY_CIs] = estimate_confidence_ints_monotone_copula_smoother(XY_in, ...
	monotonicity, N_or_Xi, quantiles, ForceExtrapolation, InterpYVals, nBoot)
% ESTIMATE_CONFIDENCE_INTS_MONOTONE_COPULA_SMOOTHER Bootstrap confidence intervals for monotone copula smoother
%
% SYNTAX:
%   [XY_mean, XY_CIs] = estimate_confidence_ints_monotone_copula_smoother(XY_in, monotonicity, N_or_Xi)
%   [XY_mean, XY_CIs] = estimate_confidence_ints_monotone_copula_smoother(..., quantiles, ForceExtrapolation, InterpYVals, nBoot)
%
% DESCRIPTION:
%   Estimates a monotonic curve fit in 2D space using bootstrapping to generate
%   confidence intervals. The confidence intervals are conditioned on one variable
%   (default: X), treating it as the independent variable for the purpose of
%   uncertainty estimation.
%
% INPUTS:
%   XY_in              - M x 2 matrix of input data points [X, Y]
%   monotonicity       - String: 'increasing' or 'decreasing'
%   N_or_Xi            - Scalar N for N evenly-spaced points, or vector Xi of specific X-values
%   quantiles          - Vector of quantiles for CIs (default: [0.025, 0.975] for 95% CI)
%   ForceExtrapolation - Logical: true to extrapolate beyond data range (default: false)
%   InterpYVals        - Logical: true to condition on Y instead of X (default: false)
%   nBoot              - Number of bootstrap samples (default: 1000)
%
% OUTPUTS:
%   XY_mean - N x 2 matrix containing [X, mean(Y)] or [mean(X), Y] if InterpYVals is true
%   XY_CIs  - N x length(quantiles) matrix of confidence interval bounds
%
% NOTES:
%   - Bootstrapping uses resampling with replacement
%   - If quantiles are too extreme for nBoot, extrapolation is used with a warning
%   - Recommended: nBoot > 1/min(quantiles) and nBoot > 1/(1-max(quantiles))
%   - Using scalar N may leave NaN values at ends due to bootstrap sampling
%
% EXAMPLES:
%   % 95% confidence interval at 50 points
%   [mean_curve, CI] = estimate_confidence_ints_monotone_copula_smoother(...
%       data, 'increasing', 50);
%
%   % Custom quantiles (90% CI with median)
%   [mean_curve, CI] = estimate_confidence_ints_monotone_copula_smoother(...
%       data, 'increasing', 100, [0.05, 0.5, 0.95]);
%
%   % High-resolution CIs with more bootstrap samples
%   [mean_curve, CI] = estimate_confidence_ints_monotone_copula_smoother(...
%       data, 'increasing', 100, [0.025, 0.975], false, false, 5000);
%
% Dan Short Gianotti
% gianotti at mit.edu
% SEE ALSO:
%   monotone_copula_smoother, interpolate_monotone_copula_smoother


arguments
	XY_in (:,2)
	monotonicity {mustBeMember(monotonicity,{'increasing','decreasing'})}
	N_or_Xi  {mustBeNumeric}
	quantiles double {mustBeVector} = [0.025, 0.975]
	ForceExtrapolation logical = false
	InterpYVals logical = false
	nBoot {isscalar,isnumeric} = 1000
end

% Remove nans and infs
keepers = ~any(isnan(XY_in),2) & ~any(isinf(XY_in),2);
XY_in = XY_in(keepers,:);

% Data length:
M = size(XY_in,1);

% Deal with Y-val focused analysis
if InterpYVals
	XY_in = fliplr(XY_in);
end

if isscalar(N_or_Xi) % Set to data range for consistent X-vals:	
	Xi = linspace(min(XY_in(:,1)),max(XY_in(:,1)), N_or_Xi)';
else
	Xi = N_or_Xi(:);
end

% Output data size:
N = length(Xi);

% Issue warning if quantiles are too extreme:
if min(quantiles) < 1/nBoot || max(quantiles) > 1-1/nBoot
	warning(['The number of bootstrapped samples is too small to properly', ...
		' characterize the quantiles requested. Will use extrapolation', ...
		' method as stop-gap. Recommend increasing nBoot to be greater', ...
		' than 1/min(quantiles) and greater than 1/(1-max(quantiles)).']);
end

% Initialize the bootstrapped array:
Y_boot = nan(N,nBoot);

for i_samp = 1:nBoot
	if mod(i_samp,100) == 1
		fprintf('Calculating bootstrapped values for sample %i of %i...\n',i_samp,nBoot);
	end
	idcs = randsample(M,M,true);
	this_xy_sample = XY_in(idcs,:) + randn(M,2) .* mean(XY_in,1) .* 1e-6; % Adds jitter to allow bootstrap multiplicity to impact CIs
	xy = interpolate_monotone_copula_smoother(this_xy_sample, monotonicity, ...
		Xi, ForceExtrapolation, false);
	Y_boot(:,i_samp) = xy(:,2);
end

Y_mean = mean(Y_boot,2,'omitmissing');

XY_mean = [Xi,Y_mean];

XY_CIs = quantile(Y_boot,quantiles,2);

if InterpYVals
	XY_mean = fliplr(XY_mean);
end

if min(quantiles) < 1/nBoot || max(quantiles) > 1-1/nBoot
	% Interpolate those quantiles which are un-calculable from our bootstrap
	% smaple size, linear in quantile space from last points:

	N_calc = sum(~isnan(Y_boot,2)); % Nx1

	too_small = find(quantiles < 1/N);
	if ~isempty(too_small)
		Y_boot_sorted = sort(Y_boot,2,'ascend','MissingPlacement','last');

		for iq = 1:length(too_small)
			% find the smallest two numbers in the vector and interp from their
			% qs to the new q
			q1 = 1/N_calc;
			q2 = 2/N_calc;
			q_interp = quantiles(too_small(iq));
			v1 = Y_boot_sorted(:,1);
			v2 = Y_boot_sorted(:,2);
			v_out = (v2-v1)./(q2-q1) .* (q_interp - q1) + v1;
			XY_CIs(:,too_small(iq)) = v_out;
		end
	end

	too_big = quantiles > 1 - 1/N;
	if ~isempty(too_big)
		Y_boot_sorted = sort(Y_boot,2,'descend','MissingPlacement','last');

		for iq = 1:length(too_big)
			% find the smallest two numbers in the vector and interp from their
			% qs to the new q
			q1 = 1/N_calc;
			q2 = 2/N_calc;
			q_interp = quantiles(too_big(iq));
			v1 = Y_boot_sorted(:,1);
			v2 = Y_boot_sorted(:,2);
			v_out = (v2-v1)./(q2-q1) .* (q_interp - q1) + v1;
			XY_CIs(:,too_big(iq)) = v_out;
		end
	end
end
