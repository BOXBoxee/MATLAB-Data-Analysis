%% Wing Spar Structural Vibration FFT & Multi-Mode Damping Estimation
% Extracts natural bending/torsion frequencies from accelerometer data
% and estimates modal damping ratios via the half-power (-3 dB) method.

fs = 500;                           % Sampling rate (Hz)
T = 10;                             % Acquisition window (s)
t_vib = (0:1/fs:T-1/fs)';
N_fft = numel(t_vib);

% Synthetic structural response: 1st Bending (14.5 Hz, zeta ~ 0.015),
% 1st Torsion (38.2 Hz, zeta ~ 0.009), Propulsion Harmonic (62.0 Hz) + noise
rng(77);
accel_g = 0.85 .* sin(2 * pi * 14.5 .* t_vib) .* exp(-0.45 .* t_vib) + ...
    0.42 .* sin(2 * pi * 38.2 .* t_vib + 0.4) .* exp(-0.75 .* t_vib) + ...
    0.25 .* sin(2 * pi * 62.0 .* t_vib) + ...
    0.08 .* randn(size(t_vib));

% Apply Hann window with coherent amplitude correction
n_idx = (0:N_fft-1)';
hann_win = 0.5 .* (1 - cos(2 * pi .* n_idx ./ (N_fft - 1)));
coherent_gain = mean(hann_win);

Y = fft((accel_g - mean(accel_g)) .* hann_win);
P2 = abs(Y ./ (N_fft * coherent_gain));
P1 = P2(1:floor(N_fft/2)+1);
P1(2:end-1) = 2 .* P1(2:end-1);
freq_hz = fs .* (0:floor(N_fft/2))' ./ N_fft;

% Mode 1: Primary Wing Bending (10 - 20 Hz band)
[fn_bending, amp_bending, bw_bending, zeta_bending] = extractModeMetrics(freq_hz, P1, 10, 20);

% Mode 2: Primary Wing Torsion (32 - 45 Hz band)
[fn_torsion, amp_torsion, bw_torsion, zeta_torsion] = extractModeMetrics(freq_hz, P1, 32, 45);

fprintf('\n=== STRUCTURAL MODAL FFT DIAGNOSTICS ===\n');
fprintf('1st Bending Mode : %6.2f Hz | Peak: %.3f g | -3 dB BW: %.3f Hz | Damping (zeta): %.4f\n', ...
    fn_bending, amp_bending, bw_bending, zeta_bending);
fprintf('1st Torsion Mode : %6.2f Hz | Peak: %.3f g | -3 dB BW: %.3f Hz | Damping (zeta): %.4f\n', ...
    fn_torsion, amp_torsion, bw_torsion, zeta_torsion);

function [fn, peakAmp, bwHz, zeta] = extractModeMetrics(freqVec, specVec, fLow, fHigh)
mask = (freqVec >= fLow) & (freqVec <= fHigh);
fSub = freqVec(mask);
pSub = specVec(mask);

[peakAmp, idxPeak] = max(pSub);
fn = fSub(idxPeak);
halfPower = peakAmp / sqrt(2);

% Linearly interpolate left and right -3 dB crossings
iLeft = find(pSub(1:idxPeak) <= halfPower, 1, 'last');
if isempty(iLeft)
    f1 = fSub(1);
else
    f1 = interp1(pSub(iLeft:iLeft+1), fSub(iLeft:iLeft+1), halfPower);
end

iRightRel = find(pSub(idxPeak:end) <= halfPower, 1, 'first');
if isempty(iRightRel)
    f2 = fSub(end);
else
    iRight = idxPeak + iRightRel - 1;
    f2 = interp1(pSub(iRight-1:iRight), fSub(iRight-1:iRight), halfPower);
end

bwHz = f2 - f1;
zeta = bwHz / (2 * fn);
end
