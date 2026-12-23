# Week 12 C and D: measured calibration priors and the final joint fit

Pre-registered in PREREG_week12.md (tag prereg-week12). Covariances scaled by the mock kappas of results_week12_A.json and by the Hartlap factor. Numbers in 1e-3.

## C: count-dipole differences on identical sky (kinematic part removed)

| pair | cells | difference along CMB | 3-vector chi2 (3 dof), p |
|---|---|---|---|
| NVSS - RACS-low | 944 | -8.9 +- 4.7 | 18.6, 0.00032 |
| NVSS - RACS-high | 1094 | +3.4 +- 5.2 | 19.2, 0.00025 |
| RACS-low - RACS-high | 1123 | +9.6 +- 6.7 | 17.4, 0.00058 |
| NVSS - LoTSS-DR2 | 310 | +15.3 +- 20.5 | 3.7, 0.3 |
| RACS-high - LoTSS-DR2 | 197 | +7.2 +- 31.1 | 3.1, 0.37 |
| CatWISE S21 - Gaia DR4 clean | 1438 | -1.7 +- 4.0 | 13.5, 0.0036 |

Survey-specific count dipoles s_i ~ N(0, sigma^2) per component, profile likelihood (flat prior on sigma for the percentiles):

| group | pairs | MLE sigma | 84th percentile (used in D) | 95th percentile |
|---|---|---|---|---|
| radio | 5 | 13.9 | 22.2 | 28.0 |
| IR | 1 | 8.1 | 21.2 | 30.4 |

## D: final joint fit

| set | covariance | chi2 none (dof) | r = 0: p (sigma) | dv = 0: p (sigma) | both: p | r, (l, b) | K-scaled speed, vs aberration | chi2(R2b) - chi2(R2a) |
|---|---|---|---|---|---|---|---|---|
| primary | kappa + nuisance (pre-registered) | 3.2 (15) | 0.8 (0.3) | 0.85 (0.2) | 0.98 | 10.9 +- 10.8, (250, 19) | 998 +- 725 km/s, +1.0 sigma | -0.2 |
| primary | kappa only | 32.0 (15) | 0.002 (3.1) | 0.0054 (2.8) | 0.0038 | 10.6 +- 3.0, (244, 19) | 874 +- 152 km/s, +3.0 sigma | -2.1 |
| primary | nuisance only | 3.1 (15) | 0.8 (0.3) | 0.85 (0.2) | 0.98 | 11.0 +- 11.0, (248, 19) | 1006 +- 737 km/s, +0.9 sigma | -0.2 |
| variant 1 (+ RACS-high) | kappa + nuisance (pre-registered) | 3.5 (18) | 0.83 (0.2) | 0.87 (0.2) | 0.99 | 9.8 +- 10.5, (254, 6) | 921 +- 703 km/s, +0.9 sigma | -0.2 |
| variant 1 (+ RACS-high) | kappa only | 62.0 (18) | 1e-06 (4.9) | 3.6e-06 (4.6) | 2.9e-06 | 14.7 +- 2.8, (241, 16) | 1088 +- 146 km/s, +4.3 sigma | -2.7 |
| variant 1 (+ RACS-high) | nuisance only | 3.4 (18) | 0.83 (0.2) | 0.87 (0.2) | 0.99 | 9.9 +- 10.6, (252, 6) | 929 +- 713 km/s, +0.9 sigma | -0.2 |
| variant 2 (no RACS-low) | kappa + nuisance (pre-registered) | 2.8 (12) | 0.84 (0.2) | 0.88 (0.1) | 0.99 | 11.0 +- 11.9, (236, 12) | 943 +- 767 km/s, +0.8 sigma | -0.2 |
| variant 2 (no RACS-low) | kappa only | 27.0 (12) | 0.0022 (3.1) | 0.0041 (2.9) | 0.0059 | 11.2 +- 3.2, (227, 14) | 879 +- 156 km/s, +3.0 sigma | -1.3 |
| variant 2 (no RACS-low) | nuisance only | 2.7 (12) | 0.83 (0.2) | 0.88 (0.2) | 0.99 | 11.2 +- 12.1, (233, 12) | 955 +- 781 km/s, +0.8 sigma | -0.2 |

- **D (pre-registered), primary set: excess level = none** (best p = 0.8); R2a vs R2b: not distinguished.

