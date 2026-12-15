%% Master Aeronautical Telemetry & Statistical Modeling Pipeline
% Orchestrates CSV flight-log ingestion, telemetry conditioning, OLS regression,
% Monte Carlo drag polar analysis, structural FFT diagnostics, and PNG export.

clear; clc; close all;
repoRoot = fileparts(mfilename('fullpath'));
addpath(repoRoot);

fprintf('====================================================================\n');
fprintf('  AERONAUTICAL TELEMETRY & STATISTICAL ANALYSIS PIPELINE\n');
fprintf('====================================================================\n\n');

%% 1. Load & Condition Flight Telemetry (CSV Log or Synthetic Fallback)
csvFile = fullfile(repoRoot, 'data', 'flight_telemetry_log.csv');

if isfile(csvFile)
    tp = aero.TelemetryProcessor.fromCSV(csvFile);
    fprintf('Loaded external flight log: %s\n', csvFile);
else
    rng(42);
    t = (0:0.1:90)';
    raw_V = (38 + 0.14 .* t) + 1.1 .* randn(size(t));
    raw_H = (450 + 3.2 .* t - 0.012 .* (t .^ 2)) + 2.4 .* randn(size(t));
    raw_V([95, 310, 640]) = [64.0, 14.5, 71.2];
    raw_H([180, 520])     = [890.0, 110.0];
    tp = aero.TelemetryProcessor(t, raw_V, raw_H);
    fprintf('CSV log not found; running built-in synthetic telemetry benchmark.\n');
end

tp.conditionSignals(5.0, 3.0);
[qDyn, machNum, climbRate] = tp.deriveAeroStates();

fprintf('Conditioned %d samples @ %.1f Hz | Rejected %d telemetry outliers.\n\n', ...
    numel(tp.Time), tp.SampleRateHz, tp.OutlierCount);

%% 2. Statistical Summary & OLS Regression
aero.StatisticalReporter.describe(tp.CleanAirspeed, "Airspeed (m/s)");
aero.StatisticalReporter.describe(machNum, "Mach Number (-)");
aero.StatisticalReporter.describe(qDyn, "Dyn Pressure (Pa)");
aero.StatisticalReporter.describe(climbRate, "Climb Rate (m/s)");

regV = aero.StatisticalReporter.olsRegression(tp.Time, tp.CleanAirspeed);
fprintf('\nAirspeed OLS Trend -> Slope: %.4f m/s^2 | R^2: %.4f | Adj-R^2: %.4f | F-Stat: %.1f | DW: %.2f\n', ...
    regV.Slope, regV.R2, regV.AdjR2, regV.FStat, regV.DurbinWatson);

%% 3. Run Monte Carlo Drag Polar & Structural FFT Modules
run(fullfile(repoRoot, 'scripts', 'monte_carlo_drag_polar.m'));
run(fullfile(repoRoot, 'scripts', 'structural_fft_modal_analysis.m'));

%% 4. Multi-Panel Diagnostic Dashboard & High-DPI Export
figDashboard = figure('Name', 'Aeronautical Statistical & Spectral Dashboard', ...
    'Color', 'w', 'Position', [80, 80, 1320, 780]);
try
    theme(figDashboard, "light");
catch
end

tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'Aeronautical Telemetry, Uncertainty & Modal Analysis Suite', ...
    'FontWeight', 'bold', 'FontSize', 14);

% Panel 1: Hampel-Conditioned Airspeed & OLS Fit
nexttile;
plot(tp.Time, tp.RawAirspeed, '.', 'Color', [0.75 0.75 0.75], 'DisplayName', 'Raw Telemetry'); hold on;
plot(tp.Time, tp.CleanAirspeed, 'Color', [0 0.45 0.74], 'LineWidth', 1.6, 'DisplayName', 'Hampel + PCHIP Filtered');
plot(tp.Time, regV.Fitted, '--', 'Color', [0.85 0.33 0.1], 'LineWidth', 1.5, ...
    'DisplayName', sprintf('OLS Fit (R^2 = %.3f)', regV.R2));
title('1. Pitot-Static Telemetry Conditioning & OLS Regression');
xlabel('Time (s)');
ylabel('True Airspeed (m/s)');
ylim([floor(min(tp.RawAirspeed) * 0.85), ceil(max(tp.RawAirspeed) * 1.1)]);
grid on;
legend('Location', 'northwest');

% Panel 2: Derived ISA Troposphere Aerodynamic States
nexttile;
yyaxis left;
plot(tp.Time, qDyn, 'Color', [0 0.45 0.74], 'LineWidth', 1.4);
ylabel('Dynamic Pressure q (Pa)');
ylim([floor(min(qDyn) * 0.9), ceil(max(qDyn) * 1.1)]);

yyaxis right;
plot(tp.Time, climbRate, '--', 'Color', [0.85 0.33 0.1], 'LineWidth', 1.2);
ylabel('Climb Rate (m/s)');
ylim([floor(min(climbRate) - 2), ceil(max(climbRate) + 2)]);

title('2. Derived Aerodynamic States (ISA Troposphere Model)');
xlabel('Time (s)');
grid on;

% Panel 3: Monte Carlo L/D Uncertainty Envelope
nexttile;
fill([CL_grid; flipud(CL_grid)], [LD_p05; flipud(LD_p95)], [0 0.45 0.74], ...
    'FaceAlpha', 0.2, 'EdgeColor', 'none', 'DisplayName', '5th-95th Percentile Envelope'); hold on;
plot(CL_grid, LD_p50, 'Color', [0 0.45 0.74], 'LineWidth', 1.8, 'DisplayName', 'Median L/D Polar');
title(sprintf('3. Monte Carlo L/D Envelope (N = %d, Median Max = %.1f)', N_mc, median(LD_max_samples)));
xlabel('Lift Coefficient C_L');
ylabel('Aerodynamic Efficiency (L/D)');
xlim([0 1.4]);
ylim([0 18]);
grid on;
legend('Location', 'southeast');

% Panel 4: Structural Wing Spar Modal FFT
nexttile;
plot(freq_hz, P1, 'Color', [0.18 0.55 0.24], 'LineWidth', 1.2); hold on;
plot([fn_bending, fn_torsion], [amp_bending, amp_torsion], 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
title(sprintf('4. Wing Spar Modal FFT (Bending: %.1f Hz, Torsion: %.1f Hz)', fn_bending, fn_torsion));
xlabel('Frequency (Hz)');
ylabel('Single-Sided Amplitude |P1(f)| (g)');
xlim([0 85]);
ylim([0 0.3]);
grid on;

exportgraphics(figDashboard, fullfile(repoRoot, 'aero_diagnostic_dashboard.png'), 'Resolution', 200);
fprintf('\nSaved diagnostic dashboard figure to: aero_diagnostic_dashboard.png\n');
