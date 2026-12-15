%% Master Aeronautical Telemetry & Statistical Modeling Pipeline
% Orchestrates telemetry conditioning, OLS regression, Monte Carlo drag
% polar uncertainty analysis, structural FFT modal diagnostics, and PNG export.

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));
fprintf('====================================================================\n');
fprintf('  AERONAUTICAL TELEMETRY & STATISTICAL ANALYSIS PIPELINE\n');
fprintf('====================================================================\n\n');

%% 1. Generate & Condition Flight Telemetry
rng(42);
t = (0:0.1:90)';
true_V = 38 + 0.14 .* t;
true_H = 450 + 3.2 .* t - 0.012 .* (t .^ 2);

raw_V = true_V + 1.1 .* randn(size(t));
raw_H = true_H + 2.4 .* randn(size(t));

% Inject pitot-static & barometric telemetry glitches
raw_V([95, 310, 640]) = [64.0, 14.5, 71.2];
raw_H([180, 520])     = [890.0, 110.0];

tp = aero.TelemetryProcessor(t, raw_V, raw_H);
tp.conditionSignals(1.5, 3.0);
[qDyn, machNum, climbRate] = tp.deriveAeroStates();

fprintf('Conditioned %d samples @ %.1f Hz | Rejected %d telemetry outliers.\n\n', ...
    numel(t), tp.SampleRateHz, tp.OutlierCount);

%% 2. Statistical Summary & OLS Regression
aero.StatisticalReporter.describe(tp.CleanAirspeed, "Airspeed (m/s)");
aero.StatisticalReporter.describe(machNum, "Mach Number (-)");
aero.StatisticalReporter.describe(qDyn, "Dyn Pressure (Pa)");
aero.StatisticalReporter.describe(climbRate, "Climb Rate (m/s)");

regV = aero.StatisticalReporter.olsRegression(tp.Time, tp.CleanAirspeed);
fprintf('\nAirspeed OLS Trend -> Slope: %.4f m/s^2 | R^2: %.4f | Adj-R^2: %.4f | F-Stat: %.1f | DW: %.2f\n', ...
    regV.Slope, regV.R2, regV.AdjR2, regV.FStat, regV.DurbinWatson);

%% 3. Run Monte Carlo Drag Polar & Structural FFT Modules
run(fullfile('scripts', 'monte_carlo_drag_polar.m'));
run(fullfile('scripts', 'structural_fft_modal_analysis.m'));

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
xlabel('Time (s)'); ylabel('True Airspeed (m/s)');
title('1. Pitot-Static Telemetry Conditioning & OLS Regression');
legend('Location', 'northwest'); grid on;

% Panel 2: Dynamic Pressure & Climb Rate Dual-Axis
nexttile;
yyaxis left;
plot(tp.Time, qDyn, 'LineWidth', 1.5);
ylabel('Dynamic Pressure q (Pa)');
yyaxis right;
plot(tp.Time, climbRate, '--', 'LineWidth', 1.4);
ylabel('Climb Rate (m/s)');
xlabel('Time (s)');
title('2. Derived Aerodynamic States (ISA Troposphere Model)');
grid on;

% Panel 3: Monte Carlo Drag Polar 90% Confidence Envelope
nexttile;
fill([CL_grid, fliplr(CL_grid)], [LD_p05, fliplr(LD_p95)], [0.2 0.6 0.85], ...
    'FaceAlpha', 0.25, 'EdgeColor', 'none', 'DisplayName', '5th-95th Percentile Envelope'); hold on;
plot(CL_grid, LD_p50, 'Color', [0 0.35 0.65], 'LineWidth', 1.8, 'DisplayName', 'Median L/D Polar');
xlabel('Lift Coefficient C_L'); ylabel('Aerodynamic Efficiency (L/D)');
title(sprintf('3. Monte Carlo L/D Envelope (N = %d, Median Max = %.1f)', N, max(LD_p50)));
legend('Location', 'southeast'); grid on;

% Panel 4: Wing Spar Structural FFT Spectrum
nexttile;
plot(freq_hz, P1, 'Color', [0.15 0.5 0.25], 'LineWidth', 1.3); hold on;
plot([fn_bending, fn_torsion], [amp_bending, amp_torsion], 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlim([0 85]);
xlabel('Frequency (Hz)'); ylabel('Single-Sided Amplitude |P1(f)| (g)');
title(sprintf('4. Wing Spar Modal FFT (Bending: %.1f Hz, Torsion: %.1f Hz)', fn_bending, fn_torsion));
grid on;

% Export publication-grade PNG dashboard
outFile = 'aero_diagnostic_dashboard.png';
try
    exportgraphics(figDashboard, outFile, 'Resolution', 200);
catch
    print(figDashboard, outFile, '-dpng', '-r200');
end
fprintf('\nSaved diagnostic dashboard figure to: %s\n', outFile);
