# MATLAB Aeronautical Data Analysis

![MATLAB](https://img.shields.io/badge/MATLAB-R2023b%2B-0076A8?style=for-the-badge&logo=mathworks&logoColor=white)
![Domain](https://img.shields.io/badge/Domain-Aeronautical_Engineering-1F4E78?style=for-the-badge)
![Focus](https://img.shields.io/badge/Focus-Statistical_Analysis_%26_DSP-2E7D32?style=for-the-badge)

I put this MATLAB project together to practice statistics, signal cleanup, Monte Carlo simulation, and vibration FFT analysis on aeronautical data while learning MATLAB. Everything runs with base MATLAB only, so no extra paid toolboxes are needed.

## What's Inside the Repo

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
```

- **`main_aero_pipeline.m`**: Main script that runs everything from start to finish (cleaning the flight data, printing stats, running the Monte Carlo and FFT scripts, and saving the figure).
- **`+aero/TelemetryProcessor.m`**: Cleans up sensor spikes with a Hampel Median Absolute Deviation (MAD) filter, fills gaps with `pchip`, smooths with a moving average, and calculates ISA troposphere states.
- **`+aero/StatisticalReporter.m`**: Prints skewness, excess kurtosis, Jarque-Bera normality checks, bootstrap 95% confidence intervals, and OLS regression stats ($R^2$, Adjusted $R^2$, RMSE, F-stat, and Durbin-Watson).
- **`scripts/monte_carlo_drag_polar.m`**: Runs 10,000 Monte Carlo trials to see how scatter in parasitic drag ($C_{D0}$) and Oswald efficiency ($e$) shifts $(L/D)_{\max}$.
- **`scripts/structural_fft_modal_analysis.m`**: Uses a Hann-windowed FFT to pick out the first wing-spar bending and torsion natural frequencies and estimate damping ($\zeta$) with the half-power bandwidth method.

## Math Used

1. **Hampel Outlier Check:** Flags spikes past $3\sigma_{\text{MAD}}$ inside a sliding window, where $\sigma_{\text{MAD}} = 1.4826 \cdot \text{median}(\vert{}x_i - \tilde{x}\vert{})$.
2. **Drag Polar & Max Efficiency:** $`C_D = C_{D0} + \frac{C_L^2}{\pi e AR}`$ and $`\left(\frac{L}{D}\right)_{\max} = \frac{1}{2\sqrt{k C_{D0}}}`$
3. **Half-Power Bandwidth Damping:** Estimates damping ratio $\zeta = \frac{f_2 - f_1}{2 f_n}$ across the $-3\text{ dB}$ ($1/\sqrt{2}$ peak amplitude) points.

## How to Run It

```matlab
% Run the full script in MATLAB or MATLAB Online
run('main_aero_pipeline.m')
```

## Diagnostic Dashboard

![Aeronautical Statistical & Spectral Dashboard](aero_diagnostic_dashboard.png)

## Console Output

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

## Results Summary

| Part | Metric | Value | What It Means |
| :--- | :--- | :--- | :--- |
| **Telemetry Cleanup** | Outliers Removed | 5 of 80 samples (`1.0 Hz`) | The Hampel MAD filter caught pitot-static and barometric spikes in `flight_telemetry_log.csv` without flattening the climb trend. |
| **Airspeed Regression** | Acceleration / Fit | `0.1591 m/s²` ($R^2 = 0.9999$) | Pretty steady linear climb across the 80-second fixed-wing UAV log. |
| **Monte Carlo Drag Polar** | $(L/D)_{\max}$ (Mean ± SD) | `15.138 ± 0.820` ($C_{L,\text{opt}} = 0.724$) | Zero-lift drag $C_{D0}$ (`-0.856`) affects efficiency 1.69x more than Oswald efficiency $e$ (`+0.507`). |
| **FFT (1st Bending)** | Natural Freq / Damping | `14.50 Hz` ($\zeta = 0.0047$) | Picks up the main wing-spar bending peak (`0.124 g`) with a `-3 dB` bandwidth of `0.136 Hz`. |
| **FFT (1st Torsion)** | Natural Freq / Damping | `38.20 Hz` ($\zeta = 0.0027$) | Separates the torsional mode (`0.021 g`) cleanly from the steady `62.0 Hz` propulsion harmonic. |

## What Stood Out

- **Hampel filtering beats a plain moving average for glitches:** A normal moving average just smears big sensor spikes into neighboring points. Pairing the sliding Hampel MAD filter with `pchip` interpolation removed those jumps while keeping the real velocity slope intact.
- **Surface drag matters more than span efficiency here:** Across the 10,000 Monte Carlo runs, scatter in zero-lift drag ($C_{D0}$) drove a lot more variation in $(L/D)_{\max}$ than Oswald efficiency ($e$), which is a good reminder of how much surface smoothness matters on small airframes.
- **Windowing helps catch lightly damped peaks:** Using a Hann window with amplitude correction and linear `-3 dB` interpolation made it possible to estimate damping ($\zeta$) on the bending and torsion modes even with a stronger continuous motor frequency nearby.
- **Runs anywhere without toolboxes:** Splitting the code into the `+aero` folder and standalone scripts kept everything working in both desktop MATLAB and MATLAB Online with no paid add-ons.

## References

1. **Anderson, J. D.** *Introduction to Flight* (8th ed.). McGraw-Hill Education. : ISA troposphere equations, parabolic drag polar ($C_D = C_{D0} + C_L^2 / \pi e AR$), and max $L/D$ derivation.
2. **Rao, S. S.** *Mechanical Vibrations* (6th ed.). Pearson. : Single-degree-of-freedom resonance and half-power ($-3\text{ dB}$) bandwidth damping ($\zeta = \Delta f / 2f_n$).
3. **Hampel, F. R.** (1974). "The Influence Curve and Its Role in Robust Estimation." *Journal of the American Statistical Association*, 69(346), 383-393. : MAD scale estimator ($\sigma_{\text{MAD}} = 1.4826 \cdot \text{MAD}$) used for outlier detection.
4. **Jarque, C. M., & Bera, A. K.** (1987). "A Test for Normality of Observations and Regression Residuals." *International Statistical Review*, 55(2), 163-172. : Skewness-kurtosis normality test used in `StatisticalReporter.m`.

## License

[MIT](LICENSE)
