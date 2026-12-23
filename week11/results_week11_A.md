# Week 11 A: the RACS-mid1 diagnosis on data it was not built from

Pre-registered in PREREG_week11.md (tag prereg-week11). NSIDE 16, |b| > 30, raw cleaning, jackknife over NSIDE-4 regions. Numbers in 1e-3; excess = CMB component - K beta.

## Single-survey dipoles

| sample | sources | cells | x | K | CMB component | excess | R |
|---|---|---|---|---|---|---|---|
| NVSS | 205,420 | 1264 | - | 3.29 | 10.4 +- 4.4 | +6.4 | +2.57 |
| RACS-low | 255,372 | 1127 | - | 3.35 | 17.9 +- 6.0 | +13.7 | +4.32 |
| RACS-mid1 | 217,955 | 1290 | 0.9085430608770347 | 3.59 | 27.1 +- 6.1 | +22.6 | +6.11 |
| RACS-mid scaled | 214,817 | 1289 | 0.9148126287188173 | 3.60 | 20.6 +- 6.1 | +16.1 | +4.63 |
| RACS-high | 180,782 | 1287 | 0.9454295523306849 | 3.65 | 2.0 +- 5.8 | -2.6 | +0.43 |

## A1: flux-ratio dipoles (isolated, geometric-mean flux >= 25 mJy, 10 arcsec)

| ratio | pairs | amp, (l, b) | along CMB | 3-vector chi2 (3 dof), p |
|---|---|---|---|---|
| RACS-mid scaled / NVSS | 206,678 | 11.6, (129, 25) | -1.2 +- 1.3 | 23.9, 2.6e-05 |
| RACS-mid scaled / RACS-low | 236,597 | 25.7, (265, -46) | -2.0 +- 3.9 | 45.7, 6.6e-10 |
| RACS-high / NVSS | 188,162 | 16.9, (69, -47) | -16.6 +- 1.6 | 161.1, 1e-34 |
| RACS-high / RACS-low | 210,911 | 26.3, (5, -84) | -19.8 +- 3.4 | 153.1, 5.5e-33 |
| RACS-high / RACS-mid1 | 246,997 | 49.3, (20, -53) | -37.9 +- 2.8 | 378.7, 9.1e-82 |
| RACS-mid scaled / RACS-mid1 | 280,186 | 38.0, (347, -49) | -19.4 +- 2.7 | 263.4, 8.2e-57 |
| RACS-mid1 / NVSS | 209,499 | 48.8, (156, 44) | +18.3 +- 2.6 | 296.2, 6.5e-64 |

## A2 and A3: count-dipole differences on identical sky

| A minus B | cells | excess A | excess B | difference along CMB | 3-vector p |
|---|---|---|---|---|---|
| RACS-mid scaled minus NVSS | 1094 | +14.8 | +0.5 | +14.3 +- 3.7 | 4.5e-06 |
| RACS-high minus NVSS | 1094 | -5.0 | -1.5 | -3.4 +- 4.5 | 1.7e-05 |
| RACS-mid1 minus NVSS | 1096 | +17.8 | +2.3 | +15.6 +- 3.5 | 4.1e-05 |
| RACS-mid scaled minus RACS-mid1 | 1287 | +15.1 | +19.8 | -4.7 +- 4.2 | 2.1e-06 |

- A3: scaled minus noscale RACS-mid on identical sky changes the count dipole along the CMB direction by -4.7 +- 4.2; x times the scaled/noscale ratio dipole predicts -17.6 +- 2.4 (+2.6 sigma apart). Rule (i): False. Rule (ii): False.
- **A (pre-registered): diagnosis not confirmed**

