classdef StatisticalReporter
    % STATISTICALREPORTER Zero-dependency statistical inference, normality
    % testing, and OLS regression diagnostics utility.

    methods (Static)
        function stats = describe(x, label, nBoot)
            % DESCRIBE Computes parametric/non-parametric metrics, higher-order
            % moments, Jarque-Bera statistic, and 95% bootstrap CIs.
            arguments
                x (:,1) double {mustBeNumeric, mustBeReal}
                label (1,1) string = "Variable"
                nBoot (1,1) double {mustBeInteger, mustBePositive} = 2000
            end

            x = x(isfinite(x));
            n = numel(x);
            mu = mean(x);
            sd = std(x);
            med = median(x);

            sx = sort(x);
            q25 = sx(max(1, round(0.25 * n)));
            q75 = sx(min(n, round(0.75 * n)));
            iqrVal = q75 - q25;

            % Standardized 3rd (Skewness), 4th (Excess Kurtosis), and Jarque-Bera
            z = (x - mu) ./ sd;
            skewVal = mean(z .^ 3);
            kurtExcess = mean(z .^ 4) - 3;
            jbStat = (n / 6) * (skewVal^2 + (kurtExcess^2) / 4);

            % Non-parametric bootstrap 95% CI for sample mean
            rng(101);
            bootIdx = randi(n, n, nBoot);
            bootMeans = sort(mean(x(bootIdx), 1));
            ciLow = bootMeans(max(1, round(0.025 * nBoot)));
            ciHigh = bootMeans(min(nBoot, round(0.975 * nBoot)));

            stats = struct('Label', label, 'N', n, 'Mean', mu, 'SD', sd, ...
                'Median', med, 'IQR', iqrVal, 'Skewness', skewVal, ...
                'ExcessKurtosis', kurtExcess, 'JarqueBera', jbStat, ...
                'CI95', [ciLow, ciHigh]);

            fprintf('[%-18s] Mean: %8.3f (95%% CI: [%7.3f, %7.3f]) | SD: %6.3f | Med: %8.3f | IQR: %6.3f | Skew: %+5.2f | Kurt: %+5.2f | JB: %6.2f\n', ...
                label, mu, ciLow, ciHigh, sd, med, iqrVal, skewVal, kurtExcess, jbStat);
        end

        function reg = olsRegression(x, y)
            % OLSREGRESSION Ordinary Least Squares linear fit with ANOVA
            % and Durbin-Watson residual autocorrelation diagnostics.
            arguments
                x (:,1) double {mustBeNumeric, mustBeReal, mustBeFinite}
                y (:,1) double {mustBeNumeric, mustBeReal, mustBeFinite}
            end

            n = numel(x);
            p = polyfit(x, y, 1);
            yHat = polyval(p, x);
            residuals = y - yHat;

            SS_res = sum(residuals .^ 2);
            SS_tot = sum((y - mean(y)) .^ 2);
            SS_reg = SS_tot - SS_res;

            r2 = 1 - (SS_res / SS_tot);
            adjR2 = 1 - ((1 - r2) * (n - 1) / (n - 2));
            rmse = sqrt(SS_res / (n - 2));
            fStat = (SS_reg / 1) / (SS_res / (n - 2));
            dwStat = sum(diff(residuals) .^ 2) / SS_res;

            reg = struct('Slope', p(1), 'Intercept', p(2), 'R2', r2, ...
                'AdjR2', adjR2, 'RMSE', rmse, 'FStat', fStat, ...
                'DurbinWatson', dwStat, 'Fitted', yHat, 'Residuals', residuals);
        end
    end
end
