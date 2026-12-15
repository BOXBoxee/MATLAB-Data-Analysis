%% Flight Telemetry Statistical Analysis & Noise Filtering
% Author: Teddy Tapiador
% Purpose: Clean noisy airspeed/altitude sensor data, compute descriptive
%          statistics, and evaluate linear trend regression.

clear; clc; close all;

%% 1. Simulate Sample Flight Test Telemetry (60 seconds @ 10 Hz)
fs = 10;                        % Sampling frequency (Hz)
t = (0:1/fs:60)';               % Time vector (seconds)
true_airspeed = 42 + 0.08 * t;  % Nominal climb/acceleration profile (m/s)

% Add realistic pitot-static sensor noise + 2 outlier spikes
rng(42);
noise = 1.4 * randn(size(t));
raw_airspeed = true_airspeed + noise;
raw_airspeed([120, 410]) = [61.5, 22.0]; % Simulated sensor glitches

%% 2. Statistical Summary (Raw Data)
stats_raw.Mean   = mean(raw_airspeed);
stats_raw.Median = median(raw_airspeed);
stats_raw.StdDev = std(raw_airspeed);
stats_raw.IQR    = iqr(raw_airspeed);

fprintf('--- Raw Airspeed Statistics ---\n');
fprintf('Mean: %.2f m/s | Median: %.2f m/s | Std Dev: %.2f m/s | IQR: %.2f m/s\n\n', ...
    stats_raw.Mean, stats_raw.Median, stats_raw.StdDev, stats_raw.IQR);

%% 3. Outlier Removal & Moving-Mean Smoothing
% Replace outliers (> 3 scaled MAD from median) using linear interpolation
clean_airspeed = filloutliers(raw_airspeed, 'linear', 'movmedian', 15);

% Apply 1-second (10-sample) moving average filter
smoothed_airspeed = movmean(clean_airspeed, 10);

%% 4. Linear Regression Fit (Airspeed vs. Time)
p = polyfit(t, smoothed_airspeed, 1);
trend_fit = polyval(p, t);

% Compute R-squared goodness of fit
SS_res = sum((smoothed_airspeed - trend_fit).^2);
SS_tot = sum((smoothed_airspeed - mean(smoothed_airspeed)).^2);
R_sq = 1 - (SS_res / SS_tot);

fprintf('--- Regression Analysis ---\n');
fprintf('Fitted Acceleration Slope: %.4f m/s^2 | R-squared: %.4f\n', p(1), R_sq);

%% 5. Visualization
figure('Name', 'Telemetry Statistical Analysis', 'Color', 'w');

subplot(2,1,1);
plot(t, raw_airspeed, '.', 'Color', [0.7 0.7 0.7], 'DisplayName', 'Raw Sensor Data'); hold on;
plot(t, smoothed_airspeed, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Filtered Signal');
plot(t, trend_fit, 'r--', 'LineWidth', 1.5, 'DisplayName', sprintf('Linear Fit (R^2 = %.3f)', R_sq));
xlabel('Time (s)');
ylabel('Airspeed (m/s)');
title('Pitot-Static Airspeed Telemetry: Outlier Removal & Trend Analysis');
legend('Location', 'northwest');
grid on;

subplot(2,1,2);
residuals = clean_airspeed - trend_fit;
histogram(residuals, 20, 'FaceColor', [0.1 0.5 0.8]);
xlabel('Residual Error (m/s)');
ylabel('Frequency');
title(sprintf('Sensor Noise Distribution (\\sigma = %.2f m/s)', std(residuals)));
grid on;
