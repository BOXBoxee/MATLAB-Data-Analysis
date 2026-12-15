classdef TelemetryProcessor < handle
    % TelemetryProcessor Conditions noisy flight-test telemetry via Hampel
    % MAD outlier rejection, PCHIP interpolation, and ISA state derivation.

    properties
        Time            (:,1) double
        RawAirspeed     (:,1) double
        RawAltitude     (:,1) double
        CleanAirspeed   (:,1) double
        CleanAltitude   (:,1) double
        SampleRateHz    (1,1) double
        OutlierCount    (1,1) double = 0
    end

    methods (Static)
        function obj = fromCSV(csvPath)
            % fromCSV Loads external flight-test telemetry from a CSV log.
            tbl = readtable(csvPath);
            obj = aero.TelemetryProcessor( ...
                tbl.timestamp_s, ...
                tbl.pitot_airspeed_mps, ...
                tbl.baro_altitude_m);
        end
    end

    methods
        function obj = TelemetryProcessor(timeVec, rawAirspeed, rawAltitude)
            obj.Time = timeVec(:);
            obj.RawAirspeed = rawAirspeed(:);
            obj.RawAltitude = rawAltitude(:);
            obj.CleanAirspeed = obj.RawAirspeed;
            obj.CleanAltitude = obj.RawAltitude;
            obj.SampleRateHz = 1 ./ median(diff(obj.Time));
        end

        function conditionSignals(obj, windowSec, nSigma)
            if nargin < 2, windowSec = 5.0; end
            if nargin < 3, nSigma = 3.0; end

            halfWin = max(1, round(0.5 * windowSec * obj.SampleRateHz));
            [obj.CleanAirspeed, countV] = obj.hampelPchipSmooth(obj.RawAirspeed, halfWin, nSigma);
            [obj.CleanAltitude, countH] = obj.hampelPchipSmooth(obj.RawAltitude, halfWin, nSigma);
            obj.OutlierCount = countV + countH;
        end

        function [qDyn, machNum, climbRate] = deriveAeroStates(obj)
            % International Standard Atmosphere (ISA) troposphere constants
            T0 = 288.15;        % Sea-level temperature (K)
            P0 = 101325.0;      % Sea-level pressure (Pa)
            L  = 0.0065;        % Lapse rate (K/m)
            R  = 287.058;       % Specific gas constant for air (J/(kg*K))
            gamma = 1.4;        % Adiabatic index (-)
            g0 = 9.80665;       % Standard gravity (m/s^2)

            h = max(obj.CleanAltitude, 0);
            T = T0 - L .* h;
            P = P0 .* ((T ./ T0) .^ (g0 / (R * L)));
            rho = P ./ (R .* T);
            a = sqrt(gamma .* R .* T);

            qDyn = 0.5 .* rho .* (obj.CleanAirspeed .^ 2);
            machNum = obj.CleanAirspeed ./ a;
            climbRate = gradient(obj.CleanAltitude, obj.Time);
        end
    end

    methods (Access = private)
        function [cleanVec, nOutliers] = hampelPchipSmooth(obj, rawVec, halfWin, nSigma)
            n = numel(rawVec);
            isOutlier = false(n, 1);

            for i = 1:n
                i1 = max(1, i - halfWin);
                i2 = min(n, i + halfWin);
                seg = rawVec(i1:i2);
                medVal = median(seg);
                sigmaMad = 1.4826 * median(abs(seg - medVal));
                if sigmaMad > 0 && abs(rawVec(i) - medVal) > nSigma * sigmaMad
                    isOutlier(i) = true;
                end
            end

            nOutliers = sum(isOutlier);
            validIdx = find(~isOutlier);
            deSpiked = interp1(obj.Time(validIdx), rawVec(validIdx), obj.Time, 'pchip', 'extrap');
            cleanVec = movmean(deSpiked, 5);
        end
    end
end
