# MATLAB Aeronautical Data Analysis & Statistical Modeling Suite

![MATLAB](https://img.shields.io/badge/MATLAB-R2023b%2B-0076A8?style=for-the-badge&logo=mathworks&logoColor=white)
![Domain](https://img.shields.io/badge/Domain-Aeronautical_Engineering-1F4E78?style=for-the-badge)
![Focus](https://img.shields.io/badge/Focus-Statistical_Analysis_%26_DSP-2E7D32?style=for-the-badge)

A modular, zero-dependency MATLAB codebase applying parametric and non-parametric statistics, signal conditioning, Monte Carlo uncertainty quantification, and spectral modal analysis to aeronautical engineering datasets.

---

### Repository Structure

- **`main_aero_pipeline.m`** — End-to-end orchestration script executing telemetry conditioning, statistical reporting, Monte Carlo drag polar simulation, structural vibration FFT analysis, and high-DPI figure export.
- **`+aero/TelemetryProcessor.m`** — Object-oriented signal processor implementing Hampel Median Absolute Deviation (MAD) spike rejection, shape-preserving piecewise cubic interpolation (`pchip`), moving-average smoothing, and International Standard Atmosphere (ISA) troposphere state derivation.
- **`+aero/StatisticalReporter.m`** — Static statistical engine computing higher-order distribution moments (skewness, excess kurtosis), Jarque-Bera normality statistics, non-parametric bootstrap 95% confidence intervals, and ordinary least-squares (OLS) regression diagnostics ($R^2$, Adjusted $R^2$, RMSE, F-statistic, Durbin-Watson).
- **`scripts/monte_carlo_drag_polar.m`** — 10,000-iteration Monte Carlo simulation quantifying the effect of parasitic drag ($C_{D0}$) and Oswald span efficiency ($e$) uncertainty on maximum lift-to-drag ratio $(L/D)_{\max}$.
- **`scripts/structural_fft_modal_analysis.m`** — Hann-windowed Fast Fourier Transform (FFT) spectral analyzer identifying primary wing-spar bending and torsion natural frequencies and estimating modal damping ratios ($\zeta$) via the half-power bandwidth method.

---

### Mathematical Framework

1. **Hampel Outlier Detection:** Flags telemetry spikes exceeding $3\sigma_{\text{MAD}}$ within a sliding window, where $\sigma_{\text{MAD}} = 1.4826 \cdot \text{median}(\vert{}x_i - \tilde{x}\vert{})$.
2. **Aerodynamic Drag Polar & Efficiency:** $`C_D = C_{D0} + \frac{C_L^2}{\pi e AR}`$ and $`\left(\frac{L}{D}\right)_{\max} = \frac{1}{2\sqrt{k C_{D0}}}`$
3. **Half-Power Bandwidth Damping:** Estimates structural modal damping ratio $\zeta = \frac{f_2 - f_1}{2 f_n}$ across the $-3\text{ dB}$ ($1/\sqrt{2}$ peak amplitude) spectral bounds.

---

### Quick Start

```matlab
% Execute the master diagnostic pipeline in MATLAB or MATLAB Online
run('main_aero_pipeline.m')
```

---

### Diagnostic Dashboard

![Aeronautical Statistical & Spectral Dashboard](aero_diagnostic_dashboard.png)

---

### Diagnostic Results Summary

| Analysis Module | Key Metric | Output Value | Engineering Interpretation |
| :--- | :--- | :--- | :--- |
| **Telemetry Conditioning** | Outliers Rejected | 5 of 901 samples | Hampel MAD filter removed pitot-static and barometric spikes without distorting climb trends |
| **Airspeed OLS Regression** | Acceleration / Fit | `0.1383 m/s²` ($R^2 = 0.987$) | Strong linear airspeed climb profile across the 90-second flight window |
| **Monte Carlo Drag Polar** | $(L/D)_{\max}$ (Mean ± SD) | `14.99 ± 0.80` ($C_{L,\text{opt}} = 0.73$) | Parasitic drag $C_{D0}$ (`-0.851`) impacts efficiency 1.6x more than Oswald efficiency $e$ (`+0.523`) |
| **Modal FFT (1st Bending)** | Natural Freq / Damping | `14.50 Hz` ($\zeta = 0.0047$) | Isolated primary wing-spar bending peak (`0.124 g`) with `-3 dB` bandwidth of `0.136 Hz` |
| **Modal FFT (1st Torsion)** | Natural Freq / Damping | `38.20 Hz` ($\zeta = 0.0027$) | Separated torsional mode (`0.021 g`) cleanly from the steady `62.0 Hz` propulsion harmonic |

---

### Key Engineering Takeaways

- **Robust Statistics Outperform Mean-Based Filtering on Sensor Glitches:** Standard moving averages smear large pitot-static spikes across neighboring timestamps. Combining a sliding Hampel Median Absolute Deviation (MAD) filter with shape-preserving cubic interpolation (`pchip`) eliminated artificial telemetry jumps while preserving true velocity gradients.
- **Surface Finish Controls Aerodynamic Efficiency More Than Span Efficiency:** Standardized sensitivity regression across 10,000 Monte Carlo trials showed that manufacturing scatter in zero-lift drag ($C_{D0}$) drives substantially more variance in $(L/D)_{\max}$ than variations in Oswald span efficiency ($e$), highlighting why surface smoothness is critical in small-scale airframe fabrication.
- **Spectral Leakage Masks Lightly Damped Structural Modes Without Windowing:** Applying a Hann window with coherent amplitude correction and linear `-3 dB` half-power interpolation allowed accurate damping ratio ($\zeta$) estimation for transient bending and torsion modes even in the presence of a stronger continuous propulsion frequency.
- **Zero-Dependency Modular Design:** Structuring the codebase into object-oriented `+aero` namespace packages and standalone scripts made the pipeline portable across both desktop MATLAB and MATLAB Online without requiring paid add-on toolboxes.

---

### Repository Structure

```text
MATLAB-Data-Analysis/
├── README.md
├── main_aero_pipeline.m
├── aero_diagnostic_dashboard.png
├── +aero/
│   ├── TelemetryProcessor.m
│   └── StatisticalReporter.m
└── scripts/
    ├── monte_carlo_drag_polar.m
    └── structural_fft_modal_analysis.m
