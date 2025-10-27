%% Monotone Copula Filter - Matlab Demo
% Dan Short Gianotti
% gianotti at mit.edu
%
% This script demonstrates the use of the monotone copula filter functions
% for fitting monotonic curves to 2D data.

clear; 
close all; 
clc;

%% Example 1: Basic Usage with Increasing Relationship
fprintf(' Example 1: Basic Increasing Relationship \n');

% Generate synthetic data with monotonic trend plus noise
rng(42);  % For reproducibility
n = 100;
X = sort(rand(n, 1));
Y = X.^2 + 0.1 * randn(n, 1);
data = [X, Y];

% Apply monotone copula filter
[xy_filtered, xy_sorted] = monotone_copula_filter(data, 'increasing');

% Visualize
figure('Position', [100, 100, 1200, 400]);

subplot(1, 3, 1);
plot(X, Y, 'o', 'MarkerSize', 4, 'MarkerFaceColor', [0.7 0.7 0.7]);
hold on;
plot(xy_sorted(:,1), xy_sorted(:,2), 'r-', 'LineWidth', 2);
xlabel('X'); ylabel('Y');
title('Basic Filtering');
legend('Original Data', 'Filtered Curve', 'Location', 'best');
grid on;

%% Example 2: Interpolation at Specific Points
fprintf('\n Example 2: Interpolation \n');

% Interpolate at 10 specific X values (reduced sampling)
xi = linspace(0, 1, 10)';
xy_interp = interpolate_monotone_copula_filter(data, 'increasing', xi);

subplot(1, 3, 2);
plot(X, Y, 'o', 'MarkerSize', 4, 'MarkerFaceColor', [0.7 0.7 0.7]);
hold on;
plot(xy_interp(:,1), xy_interp(:,2), 'b-', 'LineWidth', 2, 'Marker', '.', 'MarkerSize', 15);
xlabel('X'); ylabel('Y');
title('Interpolation at Reduced Sampling (10 points)');
legend('Original Data', 'Interpolated Curve', 'Location', 'best');
grid on;

fprintf('Interpolated at %d points (reduced from %d data points)\n', length(xi), n);

%% Example 3: Bootstrap Confidence Intervals
fprintf('\n Example 3: Confidence Intervals \n');

% Estimate 95% confidence intervals and include basic filtered curve
[xy_mean, xy_cis] = estimate_confidence_ints_monotone_copula_filter(...
    data, 'increasing', 50, [0.025, 0.975], false, false, 500);

% Also get the basic filtered curve for comparison
xy_basic = interpolate_monotone_copula_filter(data, 'increasing', 50);

subplot(1, 3, 3);
plot(X, Y, 'o', 'MarkerSize', 4, 'MarkerFaceColor', [0.7 0.7 0.7]);
hold on;
% Plot confidence bands
fill([xy_mean(:,1); flipud(xy_mean(:,1))], ...
     [xy_cis(:,1); flipud(xy_cis(:,2))], ...
     'b', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
plot(xy_basic(:,1), xy_basic(:,2), 'r-', 'LineWidth', 1.5, 'DisplayName', 'Filtered');
plot(xy_mean(:,1), xy_mean(:,2), 'b-', 'LineWidth', 2, 'DisplayName', 'Mean');
plot(xy_mean(:,1), xy_cis(:,1), 'b--', 'LineWidth', 1);
plot(xy_mean(:,1), xy_cis(:,2), 'b--', 'LineWidth', 1);
xlabel('X'); ylabel('Y');
title('95% Confidence Intervals');
legend('Original Data', '95% CI', 'Filtered', 'Mean', 'Location', 'best');
grid on;

%% Example 4: Decreasing Relationship
fprintf('\n Example 4: Decreasing Relationship \n');

% Generate data with decreasing trend
Y_dec = 1 - X.^1.5 + 0.1 * randn(n, 1);
data_dec = [X, Y_dec];

% Apply filter with decreasing constraint
[xy_filtered_dec, xy_sorted_dec] = monotone_copula_filter(data_dec, 'decreasing');

figure('Position', [100, 600, 600, 400]);
plot(X, Y_dec, 'o', 'MarkerSize', 4, 'MarkerFaceColor', [0.7 0.7 0.7]);
hold on;
plot(xy_sorted_dec(:,1), xy_sorted_dec(:,2), 'r-', 'LineWidth', 2);
xlabel('X'); ylabel('Y');
title('Decreasing Monotonic Relationship');
legend('Original Data', 'Filtered Curve', 'Location', 'best');
grid on;

%% Example 5: Soil Water Retention Curve
fprintf('\n Example 5: Soil Water Retention Curve \n');

% Simulate soil water retention data (water content vs. matric potential)
% Typically follows van Genuchten model
rng(234);
psi = sort(10.^(randn(60, 1) * 0.8 + 1.5));  % Matric potential (kPa)
% True relationship approximately follows van Genuchten
theta_s = 0.45;  % Saturated water content
theta_r = 0.08;  % Residual water content
alpha = 0.05;
n_vg = 1.5;
m = 1 - 1/n_vg;
theta_true = theta_r + (theta_s - theta_r) ./ (1 + (alpha * psi).^n_vg).^m;
theta = theta_true + 0.02 * randn(60, 1);  % Add noise
theta = max(theta_r, min(theta_s, theta)); % Bound values

swrc_data = [log10(psi), theta];

% Filter with decreasing constraint and get confidence intervals
[swrc_mean, swrc_cis] = estimate_confidence_ints_monotone_copula_filter(...
    swrc_data, 'decreasing', 100, [0.025, 0.5, 0.975], false, false, 1000);

% Get basic filtered curve
swrc_filtered = interpolate_monotone_copula_filter(swrc_data, 'decreasing', 100);

figure('Position', [750, 600, 600, 400]);
plot(log10(psi), theta, 'o', 'MarkerSize', 6, 'MarkerFaceColor', [0.5 0.5 0.5]);
hold on;
% Confidence band
fill([swrc_mean(:,1); flipud(swrc_mean(:,1))], ...
     [swrc_cis(:,1); flipud(swrc_cis(:,3))], ...
     [0.8 0.9 1], 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'DisplayName', '95% CI');
plot(swrc_filtered(:,1), swrc_filtered(:,2), 'r-', 'LineWidth', 1.5, 'DisplayName', 'Filtered');
plot(swrc_mean(:,1), swrc_cis(:,2), 'b-', 'LineWidth', 2, 'DisplayName', 'Median');
xlabel('log_{10}(Matric Potential, kPa)'); ylabel('Water Content (m³/m³)');
title('Soil Water Retention Curve');
legend('Observed Data', '95% CI', 'Filtered', 'Median', 'Location', 'best');
grid on;

fprintf('Soil water retention curve analysis complete.\n');

%% Example 6: GPP vs NDVI Relationship
fprintf('\n Example 6: GPP vs NDVI \n');

% Simulate Gross Primary Productivity (GPP) vs NDVI data
% Typically shows increasing relationship with saturation
rng(345);
ndvi = sort(0.2 + 0.6 * rand(80, 1));  % NDVI typically 0.2-0.8 for vegetation
% GPP often shows saturation at high NDVI
gpp_max = 12;  % g C m^-2 day^-1
gpp_true = gpp_max * (1 - exp(-5 * (ndvi - 0.2)));
gpp = max(0, gpp_true + 0.8 * randn(80, 1));  % Add noise

gpp_ndvi_data = [ndvi, gpp];

% Filter with increasing constraint and confidence intervals
[gpp_mean, gpp_cis] = estimate_confidence_ints_monotone_copula_filter(...
    gpp_ndvi_data, 'increasing', 100, [0.025, 0.5, 0.975], false, false, 1000);

% Get basic filtered curve
gpp_filtered = interpolate_monotone_copula_filter(gpp_ndvi_data, 'increasing', 100);

figure('Position', [100, 100, 600, 400]);
plot(ndvi, gpp, 'o', 'MarkerSize', 6, 'MarkerFaceColor', [0.4 0.7 0.4]);
hold on;
% Confidence band
fill([gpp_mean(:,1); flipud(gpp_mean(:,1))], ...
     [gpp_cis(:,1); flipud(gpp_cis(:,3))], ...
     [0.8 1 0.8], 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'DisplayName', '95% CI');
plot(gpp_filtered(:,1), gpp_filtered(:,2), 'r-', 'LineWidth', 1.5, 'DisplayName', 'Filtered');
plot(gpp_mean(:,1), gpp_cis(:,2), 'g-', 'LineWidth', 2, 'DisplayName', 'Median');
xlabel('NDVI'); ylabel('GPP (g C m^{-2} day^{-1})');
title('Gross Primary Productivity vs NDVI');
legend('Observed Data', '95% CI', 'Filtered', 'Median', 'Location', 'best');
grid on;
xlim([0.2 0.8]);

fprintf('GPP vs NDVI analysis complete.\n');

%% Example 7: Comparison of Methods
fprintf('\n Example 7: Method Comparison \n');

% Generate more challenging data
rng(456);
X_chal = sort(rand(50, 1));
Y_chal = sqrt(X_chal) + 0.15 * randn(50, 1);
data_chal = [X_chal, Y_chal];

% Compare: raw data, linear fit, and copula filter
p = polyfit(X_chal, Y_chal, 1);
Y_linear = polyval(p, X_chal);

[xy_copula, xy_copula_sorted] = monotone_copula_filter(data_chal, 'increasing');

figure('Position', [750, 100, 600, 400]);
plot(X_chal, Y_chal, 'ko', 'MarkerSize', 6, 'MarkerFaceColor', [0.7 0.7 0.7]);
hold on;
plot(X_chal, Y_linear, 'g--', 'LineWidth', 2);
plot(xy_copula_sorted(:,1), xy_copula_sorted(:,2), 'r-', 'LineWidth', 2);
xlabel('X'); ylabel('Y');
title('Method Comparison');
legend('Data', 'Linear Regression', 'Copula Filter', 'Location', 'best');
grid on;

fprintf('Comparison of linear regression vs. copula filter complete.\n');

