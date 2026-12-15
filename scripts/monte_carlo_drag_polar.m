%% Monte Carlo Drag Polar & Aerodynamic Efficiency Uncertainty Simulation
% Quantifies how parasitic drag (CD0) and Oswald efficiency (e) scatter
% propagate into maximum lift-to-drag ratio (L/D)_max across 10,000 trials.

N_mc = 10000;
AR = 8.5;

rng(101);
CD0_samples = max(0.012, 0.024 + 0.0022 .* randn(N_mc, 1));
e_samples   = min(0.98, max(0.55, 0.82 + 0.045 .* randn(N_mc, 1)));

k_samples      = 1 ./ (pi .* AR .* e_samples);
LD_max_samples = 1 ./ (2 .* sqrt(k_samples .* CD0_samples));
CL_opt_samples = sqrt(CD0_samples ./ k_samples);

fprintf('\n=== MONTE CARLO DRAG POLAR UNCERTAINTY (N = %d) ===\n', N_mc);
aero.StatisticalReporter.describe(LD_max_samples, "(L/D)_max");
aero.StatisticalReporter.describe(CL_opt_samples, "CL_optimal");

% Standardized linear sensitivity coefficients
X_std = [(CD0_samples - mean(CD0_samples)) ./ std(CD0_samples), ...
         (e_samples - mean(e_samples)) ./ std(e_samples)];
y_std = (LD_max_samples - mean(LD_max_samples)) ./ std(LD_max_samples);
beta_std = X_std \ y_std;
fprintf('Standardized Sensitivity -> C_D0: %+.3f | Oswald e: %+.3f\n', beta_std(1), beta_std(2));

% Compute percentile drag polar envelope across lift coefficient range
CL_grid = linspace(0, 1.4, 200)';
LD_matrix = CL_grid ./ (CD0_samples' + k_samples' .* (CL_grid .^ 2));
LD_sorted = sort(LD_matrix, 2);

LD_p05 = LD_sorted(:, max(1, round(0.05 * N_mc)));
LD_p50 = LD_sorted(:, round(0.50 * N_mc));
LD_p95 = LD_sorted(:, min(N_mc, round(0.95 * N_mc)));
