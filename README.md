# MATLAB-Data-Analysis

A collection of MATLAB scripts for statistical analysis, sensor noise filtering, regression modeling, and data visualization applied to aeronautical engineering datasets.

### Scripts Included
* **`flight_telemetry_analysis.m`** — Simulates noisy pitot-static airspeed telemetry, removes sensor spikes via moving-median outlier detection (`filloutliers`), computes descriptive statistics (mean, median, standard deviation, IQR), fits an ordinary least-squares trend line (`polyfit`), and plots residual error distributions.

### Key Functions & Methods Used
* Descriptive statistics (`mean`, `median`, `std`, `iqr`)
* Signal conditioning & outlier rejection (`filloutliers`, `movmean`)
* Linear regression & goodness-of-fit evaluation (`polyfit`, `polyval`, $R^2$)
