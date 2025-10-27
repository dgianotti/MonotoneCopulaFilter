function XY_out = interpolate_monotone_copula_smoother(XY_in,monotonicity,N_or_Xi,ForceExtrapolation,InterpYVals)
% INTERPOLATE_MONOTONE_COPULA_SMOOTHER Evaluate monotone copula smoother at specified points
%
% SYNTAX:
%   XY_out = interpolate_monotone_copula_smoother(XY_in, monotonicity, N)
%   XY_out = interpolate_monotone_copula_smoother(XY_in, monotonicity, Xi)
%   XY_out = interpolate_monotone_copula_smoother(XY_in, monotonicity, N_or_Xi, ForceExtrapolation, InterpYVals)
%
% DESCRIPTION:
%   This function transforms input XY data into a fully monotonic set of
%   coordinates using copula-based quantile smoothing, then evaluates the
%   smoothed relationship at specified points.
%
% INPUTS:
%   XY_in              - M x 2 matrix of input data points [X, Y]
%   monotonicity       - String: 'increasing' or 'decreasing'
%   N_or_Xi            - Scalar N for N evenly-spaced points, or vector Xi of specific X-values
%   ForceExtrapolation - Logical: true to extrapolate beyond data range (default: false)
%   InterpYVals        - Logical: true to interpolate on Y instead of X (default: false)
%
% OUTPUTS:
%   XY_out - N x 2 matrix of interpolated points [X, Y]
%            Returns NaN for points outside range unless ForceExtrapolation is true
%
% NOTES:
%   - Output X range may differ slightly from input X range due to smoothing
%   - Extrapolation uses simple linear extrapolation (use with caution)
%   - When InterpYVals is true, N_or_Xi should contain Y-values
%
% EXAMPLES:
%   % Evaluate at 50 evenly-spaced points
%   XY_smooth = interpolate_monotone_copula_smoother(data, 'increasing', 50);
%
%   % Evaluate at specific X values
%   Xi = [0.1, 0.3, 0.5, 0.7, 0.9]';
%   XY_smooth = interpolate_monotone_copula_smoother(data, 'increasing', Xi);
%
%   % Evaluate with extrapolation
%   XY_smooth = interpolate_monotone_copula_smoother(data, 'increasing', Xi, true);
%
% Dan Short Gianotti
% gianotti at mit.edu
%
% SEE ALSO:
%   monotone_copula_smoother, estimate_confidence_ints_monotone_copula_smoother

arguments
	XY_in (:,2)
	monotonicity {mustBeMember(monotonicity,{'increasing','decreasing'})}
	N_or_Xi double
	ForceExtrapolation logical = false
	InterpYVals logical = false
end

if InterpYVals
	XY_in = fliplr(XY_in);
end

[~,XY] = monotone_copula_smoother(XY_in,monotonicity); % Sorted output

if isscalar(N_or_Xi)
	Xi = linspace(min(XY(:,1)),max(XY(:,1)),N_or_Xi);
else
	Xi = N_or_Xi;
end

% Sometimes there can be points that are identical up to machine precision,
% so we need to remove them. Going to average the Y values, although they
% are almost certainly also equal to machine precision except in extreme
% cases:

[Xuniq, ~, ic] = unique(XY(:,1));
if length(Xuniq) ~= size(XY,1)
	Y_avg = accumarray(ic, XY(:,2), [], @mean);
	XY = [Xuniq, Y_avg]; % Update XY with unique X values and averaged Y values
end

% Interpolate the XY data at the specified Xi values
if ~ForceExtrapolation
	Y_out = interp1(XY(:,1), XY(:,2), Xi(:), 'linear', NaN);
else
	% I would ideally want to do the extrapolation within the transformed
	% quantile-quantile space, but that would require at least knowledge of
	% the support of both variables (easy enough to ask for), but really
	% should probably involve a better sense of the data model for each
	% variable. So here we are using the absolute simplest linear
	% extrapolation in the untransformed data space from the last two
	% points of the curve:
	Y_out = interp1(XY(:,1), XY(:,2), Xi(:), 'linear', 'extrap');
end

XY_out = [Xi(:),Y_out(:)];

if InterpYVals
	% switch variable order back:
	XY_out = fliplr(XY_out);
end

end
