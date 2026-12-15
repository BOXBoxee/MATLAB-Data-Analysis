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

### Sample Console Output

```text
====================================================================
  AERONAUTICAL TELEMETRY & STATISTICAL ANALYSIS PIPELINE
====================================================================

Loaded external flight log: data/flight_telemetry_log.csv
Conditioned 80 samples @ 1.0 Hz | Rejected 5 telemetry outliers.

[Airspeed (m/s)    ] Mean:   28.373 (95% CI: [ 27.558,  29.221]) | SD:  3.698 | Med:   28.380 | IQR:  6.390 | Skew: -0.01 | Kurt: -1.26 | JB:   5.28
[Mach Number (-)   ] Mean:    0.084 (95% CI: [  0.081,   0.086]) | SD:  0.011 | Med:    0.084 | IQR:  0.019 | Skew: -0.00 | Kurt: -1.26 | JB:   5.28
[Dyn Pressure (Pa) ] Mean:  490.421 (95% CI: [463.503, 518.410]) | SD: 123.350 | Med:  483.226 | IQR: 212.545 | Skew: +0.13 | Kurt: -1.25 | JB:   5.42
[Climb Rate (m/s)  ] Mean:    2.323 (95% CI: [  2.253,   2.378]) | SD:  0.282 | Med:    2.400 | IQR:  0.020 | Skew: -3.50 | Kurt: +10.88 | JB: 558.04

Airspeed OLS Trend -> Slope: 0.1591 m/s^2 | R^2: 0.9999 | Adj-R^2: 0.9999 | F-Stat: 1100524.9 | DW: 0.53

=== MONTE CARLO DRAG POLAR UNCERTAINTY (N = 10000) ===
[(L/D)_max         ] Mean:   15.138 (95% CI: [ 15.122,  15.155]) | SD:  0.820 | Med:   15.105 | IQR:  1.085 | Skew: +0.37 | Kurt: +0.50 | JB: 330.87
[CL_optimal        ] Mean:    0.724 (95% CI: [  0.723,   0.725]) | SD:  0.039 | Med:    0.724 | IQR:  0.053 | Skew: -0.03 | Kurt: +0.00 | JB:   1.40
Standardized Sensitivity -> C_D0: -0.856 | Oswald e: +0.507

=== STRUCTURAL MODAL FFT DIAGNOSTICS ===
1st Bending Mode :  14.50 Hz | Peak: 0.124 g | -3 dB BW: 0.136 Hz | Damping (zeta): 0.0047
1st Torsion Mode :  38.20 Hz | Peak: 0.021 g | -3 dB BW: 0.205 Hz | Damping (zeta): 0.0027

```
```markdown
### Diagnostic Results Summary

| Analysis Module | Key Metric | Output Value | Engineering Interpretation |
| :--- | :--- | :--- | :--- |
| **Telemetry Conditioning** | Outliers Rejected | 5 of 80 samples (`1.0 Hz`) | Hampel MAD filter removed pitot-static and barometric spikes from `flight_telemetry_log.csv` without distorting climb trends |
| **Airspeed OLS Regression** | Acceleration / Fit | `0.1591 m/s²` ($R^2 = 0.9999$) | Linear airspeed climb profile across the 80-second fixed-wing UAV flight window |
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

### References

1. **Anderson, J. D.** *Introduction to Flight* (8th ed.). McGraw-Hill Education. — International Standard Atmosphere (ISA) troposphere relations, parabolic drag polar formulation ($C_D = C_{D0} + C_L^2 / \pi e AR$), and maximum lift-to-drag ratio derivation.
2. **Rao, S. S.** *Mechanical Vibrations* (6th ed.). Pearson. — Single-degree-of-freedom structural resonance and half-power ($-3\text{ dB}$) bandwidth damping ratio estimation ($\zeta = \Delta f / 2f_n$).
3. **Hampel, F. R.** (1974). "The Influence Curve and Its Role in Robust Estimation." *Journal of the American Statistical Association*, 69(346), 383–393. — Median Absolute Deviation (MAD) scale estimator ($\sigma_{\text{MAD}} = 1.4826 \cdot \text{MAD}$) for sliding-window outlier rejection.
4. **Jarque, C. M., & Bera, A. K.** (1987). "A Test for Normality of Observations and Regression Residuals." *International Statistical Review*, 55(2), 163–172. — Skewness-kurtosis omnibus test statistic used in `StatisticalReporter.m`.

---

### Repository Structure

```text
MATLAB-Data-Analysis/
├── README.md
├── LICENSE
├── main_aero_pipeline.m
├── aero_diagnostic_dashboard.png
├── data/
│   └── flight_telemetry_log.csv
├── +aero/
│   ├── TelemetryProcessor.m
│   └── StatisticalReporter.m
└── scripts/
    ├── monte_carlo_drag_polar.m
    └── structural_fft_modal_analysis.m
