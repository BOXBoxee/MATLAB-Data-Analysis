%% Monte Carlo Aerodynamic Drag Polar & Efficiency Uncertainty Analysis
% Evaluates sensitivity of (L/D)_max to manufacturing surface roughness
% (C_D0) and induced drag factor (Oswald efficiency e) variations.

clearvars -except figDashboard;
rng(2026);

N = 10000;                          % Monte Carlo sample count
AR = 8.5;                           % Wing Aspect Ratio
CL_grid = linspace(0, 1.4, 200);

% Input random distributions (mean & manufacturing/flow tolerances)
CD0_samples = normrnd_base(0.0245, 0.0022, N, 1);
CD0_samples = max(CD0_samples, 0.015);
e_samples   = min(max(normrnd_base(0.82, 0.045, N, 1), 0.65), 0.96);

% Induced drag factor k and analytical optimal performance metrics
k_samples      = 1 ./ (pi .* e_samples .* AR);
LD_max_samples = 1 ./ (2 .* sqrt(k_samples .* CD0_samples));
CL_opt_samples = sqrt(CD0_samples ./ k_samples);

% Full drag polar matrix [N x numel(CL_grid)]
CD_matrix = CD0_samples + k_samples .* (CL_grid .^ 2);
LD_matrix = CL_grid ./ CD_matrix;

% Compute 5th, 50th, and 95th percentile envelopes across CL
LD_sorted = sort(LD_matrix, 1);
LD_p05 = LD_sorted(round(0.05 * N), :);
LD_p50 = LD_sorted(round(0.50 * N), :);
LD_p95 = LD_sorted(round(0.95 * N), :);

% Standardized sensitivity coefficients (variance contribution)
z_CD0 = (CD0_samples - mean(CD0_samples)) ./ std(CD0_samples);
z_e   = (e_samples - mean(e_samples)) ./ std(e_samples);
z_LD  = (LD_max_samples - mean(LD_max_samples)) ./ std(LD_max_samples);
beta_sensitivity = [z_CD0, z_e] \ z_LD;

fprintf('\n=== MONTE CARLO DRAG POLAR UNCERTAINTY (N = %d) ===\n', N);
aero.StatisticalReporter.describe(LD_max_samples, "(L/D)_max");
aero.StatisticalReporter.describe(CL_opt_samples, "CL_optimal");
fprintf('Standardized Sensitivity -> C_D0: %+.3f | Oswald e: %+.3f\n', ...
    beta_sensitivity(1), beta_sensitivity(2));

function r = normrnd_base(mu, sigma, rows, cols)
    r = mu + sigma .* randn(rows, cols);
end
