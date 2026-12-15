# MATLAB Aeronautical Data Analysis & Statistical Modeling Suite

![MATLAB](https://img.shields.io/badge/MATLAB-R2023b%2B-0076A8?style=for-the-badge&logo=mathworks&logoColor=white)
![Domain](https://img.shields.io/badge/Domain-Aeronautical_Engineering-1F4E78?style=for-the-badge)
![Focus](https://img.shields.io/badge/Focus-Statistical_Analysis_%26_DSP-2E7D32?style=for-the-badge)

A modular, zero-dependency MATLAB codebase applying parametric/non-parametric statistics, signal conditioning, Monte Carlo uncertainty quantification, and spectral analysis to aeronautical engineering datasets.

---

### Repository Structure

* **`main_aero_pipeline.m`** — End-to-end orchestration script executing telemetry conditioning, statistical reporting, Monte Carlo drag polar simulation, and structural vibration FFT analysis.
* **`+aero/TelemetryProcessor.m`** — Object-oriented signal processor implementing Hampel Median Absolute Deviation (MAD) spike rejection, shape-preserving piecewise cubic interpolation (`pchip`), and dynamic pressure derivation.
* **`+aero/StatisticalReporter.m`** — Static statistical engine computing higher-order distribution moments (skewness, excess kurtosis), non-parametric bootstrap 95% confidence intervals, and ordinary least-squares (OLS) regression diagnostics ($R^2$, Adjusted $R^2$, RMSE, F-statistic).
* **`scripts/monte_carlo_drag_polar.m`** — 10,000-iteration Monte Carlo simulation quantifying the effect of parasitic drag ($C_{D0}$) and Oswald span efficiency ($e$) uncertainty on maximum lift-to-drag ratio $(L/D)_{\max}$.
* **`scripts/structural_fft_modal_analysis.m`** — Hann-windowed Fast Fourier Transform (FFT) spectral analyzer identifying wing-spar bending/torsion natural frequencies and estimating modal damping ratios ($\zeta$) via the half-power bandwidth method.

---

### Mathematical Framework

1. **Hampel Outlier Detection:** Flags telemetry spikes exceeding $3\sigma_{\text{MAD}}$ within a sliding window, where $\sigma_{\text{MAD}} = 1.4826 \cdot \text{median}(|x_i - \tilde{x}|)$.
2. **Aerodynamic Drag Polar & Efficiency:**
   $$C_D = C_{D0} + \frac{C_L^2}{\pi e AR}, \qquad \left(\frac{L}{D}\right)_{\max} = \frac{1}{2\sqrt{k C_{D0}}}$$
3. **Half-Power Bandwidth Damping:** Estimates structural damping ratio $\zeta = \frac{f_2 - f_1}{2 f_n}$ across the $-3\text{ dB}$ ($1/\sqrt{2}$ peak amplitude) spectral bounds.

---

### Quick Start

```matlab
% Clone repository and execute the master diagnostic pipeline
run('main_aero_pipeline.m')

---

### 2. `+aero/TelemetryProcessor.m`
*(In GitHub, create a new file named `+aero/TelemetryProcessor.m`—typing the `/` automatically creates the `+aero` package folder.)*

```matlab
classdef TelemetryProcessor < handle
    % TELEMETRYPROCESSOR Object-oriented flight telemetry conditioning engine.
    % Performs Hampel MAD outlier rejection, PCHIP gap reconstruction,
    % moving-average smoothing, and aerodynamic state derivation.

    properties (SetAccess = private)
        Time (:,1) double
        RawAirspeed (:,1) double
        RawAltitude (:,1) double
        CleanAirspeed (:,1) double
        CleanAltitude (:,1) double
        SampleRateHz (1,1) double
        OutlierCount (1,1) double = 0
    end

    methods
        function obj = TelemetryProcessor(time, airspeed, altitude)
            arguments
                time (:,1) double {mustBeNumeric, mustBeReal, mustBeFinite}
                airspeed (:,1) double {mustBeNumeric, mustBeReal}
                altitude (:,1) double {mustBeNumeric, mustBeReal}
            end
            assert(numel(time) == numel(airspeed) && numel(time) == numel(altitude), ...
                'TelemetryProcessor:DimensionMismatch', ...
                'Time, airspeed, and altitude vectors must have equal length.');

            obj.Time = time;
            obj.RawAirspeed = airspeed;
            obj.RawAltitude = altitude;
            obj.SampleRateHz = 1 / median(diff(time));
            obj.CleanAirspeed = airspeed;
            obj.CleanAltitude = altitude;
        end

        function obj = conditionSignals(obj, windowSec, sigmaThresh)
            % CONDITIONSIGNALS Removes sensor spikes via Hampel MAD filter
            % and applies zero-lag moving-mean smoothing.
            arguments
                obj
                windowSec (1,1) double {mustBePositive} = 1.5
                sigmaThresh (1,1) double {mustBePositive} = 3.0
            end

            winSamples = max(3, round(windowSec * obj.SampleRateHz));
            if mod(winSamples, 2) == 0
                winSamples = winSamples + 1;
            end

            [obj.CleanAirspeed, nOutV] = obj.hampelFilter(obj.RawAirspeed, winSamples, sigmaThresh);
            [obj.CleanAltitude, nOutH] = obj.hampelFilter(obj.RawAltitude, winSamples, sigmaThresh);
            obj.OutlierCount = nOutV + nOutH;

            smoothWin = max(3, round(0.8 * obj.SampleRateHz));
            obj.CleanAirspeed = movmean(obj.CleanAirspeed, smoothWin);
            obj.CleanAltitude = movmean(obj.CleanAltitude, smoothWin);
        end

        function [qDynamic, climbRate] = deriveAeroStates(obj)
            % DERIVEAEROSTATES Computes dynamic pressure (Pa) using ISA
            % density lapse model and vertical climb rate (m/s).
            rho0 = 1.225;       % Sea-level standard air density (kg/m^3)
            H_scale = 8500;     % Atmospheric scale height (m)

            rho = rho0 .* exp(-max(obj.CleanAltitude, 0) ./ H_scale);
            qDynamic = 0.5 .* rho .* (obj.CleanAirspeed .^ 2);
            climbRate = gradient(obj.CleanAltitude, obj.Time);
        end
    end

    methods (Static, Access = private)
        function [cleanVec, outlierCount] = hampelFilter(vec, win, kSigma)
            localMed = movmedian(vec, win, 'omitnan');
            localMad = 1.4826 .* movmad(vec, win, 'omitnan');
            localMad(localMad < eps) = median(localMad(localMad > 0));

            isOutlier = abs(vec - localMed) > (kSigma .* localMad) | isnan(vec);
            outlierCount = sum(isOutlier);

            temp = vec;
            temp(isOutlier) = NaN;
            cleanVec = fillmissing(temp, 'pchip');
        end
    end
end
