classdef TelemetryProcessor < handle
    % TELEMETRYPROCESSOR Object-oriented flight telemetry conditioning engine.
    % Performs Hampel MAD outlier rejection, PCHIP gap reconstruction,
    % moving-average smoothing, and ISA troposphere state derivation.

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
            % and applies moving-average smoothing.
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

        function [qDynamic, machNum, climbRate] = deriveAeroStates(obj)
            % DERIVEAEROSTATES Computes dynamic pressure (Pa), Mach number,
            % and vertical climb rate (m/s) using the ISA troposphere model.
            T0 = 288.15;        % Sea-level standard temperature (K)
            L_lapse = 0.0065;   % Tropospheric temperature lapse rate (K/m)
            P0 = 101325;        % Sea-level standard pressure (Pa)
            R_air = 287.05;     % Specific gas constant for dry air (J/(kg*K))
            g0 = 9.80665;       % Standard gravitational acceleration (m/s^2)
            gamma = 1.4;        % Ratio of specific heats

            h = max(obj.CleanAltitude, 0);
            T_amb = T0 - L_lapse .* h;
            P_amb = P0 .* (T_amb ./ T0) .^ (g0 / (R_air * L_lapse));
            rho = P_amb ./ (R_air .* T_amb);
            a_sound = sqrt(gamma .* R_air .* T_amb);

            qDynamic = 0.5 .* rho .* (obj.CleanAirspeed .^ 2);
            machNum = obj.CleanAirspeed ./ a_sound;
            climbRate = gradient(obj.CleanAltitude, obj.Time);
        end
    end

    methods (Static, Access = private)
        function [cleanVec, outlierCount] = hampelFilter(vec, win, kSigma)
            localMed = movmedian(vec, win, 'omitnan');
            localMad = 1.4826 .* movmad(vec, win, 'omitnan');
            posMad = localMad(localMad > 0);
            if isempty(posMad)
                localMad(:) = 1;
            else
                localMad(localMad < eps) = median(posMad);
            end

            isOutlier = abs(vec - localMed) > (kSigma .* localMad) | isnan(vec);
            outlierCount = sum(isOutlier);

            temp = vec;
            temp(isOutlier) = NaN;
            cleanVec = fillmissing(temp, 'pchip');
        end
    end
end
