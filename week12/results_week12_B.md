# Week 12 B: why RACS-mid disagrees with NVSS

Pre-registered in PREREG_week12.md (tag prereg-week12). Identical-sky count-dipole differences, jackknife errors (not yet kappa-scaled). Numbers in 1e-3.

| A minus NVSS | x | K | cells | sources A / NVSS | excess A | excess NVSS | difference along CMB | 3-vector p |
|---|---|---|---|---|---|---|---|---|
| RACS-mid scaled | 0.91 | 3.60 | 1094 | 180,690 / 177,263 | +14.8 | +0.5 | +14.3 +- 3.7 | 4.5e-06 |
| RACS-mid 25 arcsec | 0.89 | 3.56 | 941 | 153,516 / 151,847 | +3.5 | -0.8 | +4.3 +- 3.1 | 0.57 |
| RACS-mid merged 45 arcsec | 0.92 | 3.60 | 1094 | 181,592 / 177,261 | +14.2 | +0.5 | +13.6 +- 3.7 | 4.7e-06 |

## B3 (diagnostic): per-cell ln(N_RACS-mid / N_NVSS) on identical sky, standardised regressors

| cell property | coefficient (per standard deviation) | t |
|---|---|---|
| PSF major axis | -0.0030 | -1.4 |
| log noise | +0.0143 | +6.4 |
| tile separation | +0.0021 | +1.8 |
| declination | -0.0101 | -3.9 |

- **B (pre-registered): resolution explains it (RACS-mid 25 arcsec)**


## Control (not pre-registered): native against 25-arcsec resolution on identical cells, Dec < 30

- RACS-mid scaled, Dec < 30 minus NVSS: 941 cells, difference along CMB +21.5 +- 4.3 (1e-3), 3-vector p = 7.8e-11
- RACS-mid 25 arcsec minus NVSS: 941 cells, difference along CMB +4.2 +- 3.1 (1e-3), 3-vector p = 0.58
