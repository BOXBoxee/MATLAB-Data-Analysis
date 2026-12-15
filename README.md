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
