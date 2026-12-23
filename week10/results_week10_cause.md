# Week 10 C2-C6: hunting the cause of the excess

Pre-registered in PREREG_week10.md (tag prereg-week10). Joint fits as week 9 (raw cleaning, NSIDE 16, joint jackknife over NSIDE-4 regions, Gaia weight 1/1.70^2).

## C2 and C3: joint fits

### primary |b|>30

- J1 any excess: chi2 = 22.6 (6 dof), p = 0.00096
- J2 r = 0: p = 0.026; dv = 0: p = 0.17
- M2 speed 1081 +- 194 km/s towards (227, 23)
- M3 r = 15.5 +- 3.9e-3 towards (218, 11); r = 0: chi2 = 19.5 (3 dof), p = 0.00022

### primary |b|>40

- J1 any excess: chi2 = 13.6 (6 dof), p = 0.035
- J2 r = 0: p = 0.13; dv = 0: p = 0.3
- M2 speed 973 +- 257 km/s towards (225, 25)
- M3 r = 12.6 +- 5.2e-3 towards (220, 13); r = 0: chi2 = 9.7 (3 dof), p = 0.021

### primary |b|>30 + Haslam

- J1 any excess: chi2 = 26.2 (6 dof), p = 0.0002
- J2 r = 0: p = 0.023; dv = 0: p = 0.13
- M2 speed 1013 +- 171 km/s towards (227, 24)
- M3 r = 15.4 +- 3.7e-3 towards (215, 10); r = 0: chi2 = 21.2 (3 dof), p = 9.5e-05

### variant |b|>30

- J1 any excess: chi2 = 18.2 (6 dof), p = 0.0059
- J2 r = 0: p = 0.11; dv = 0: p = 0.42
- M2 speed 950 +- 178 km/s towards (237, 27)
- M3 r = 11.7 +- 3.6e-3 towards (231, 16); r = 0: chi2 = 14.5 (3 dof), p = 0.0023

### variant |b|>30 + Haslam

- J1 any excess: chi2 = 22.6 (6 dof), p = 0.00094
- J2 r = 0: p = 0.054; dv = 0: p = 0.3
- M2 speed 944 +- 162 km/s towards (233, 26)
- M3 r = 12.9 +- 3.4e-3 towards (223, 13); r = 0: chi2 = 18.2 (3 dof), p = 0.0004

- **C2 (pre-registered):** |r| change |b|>40 minus |b|>30 = -2.8 +- 2.8 e-3; shift chi2 = 1.0 (3 dof), p = 0.8: **no Galactic residual indicated**
- **C3 (pre-registered), primary set:** r moves by 0.9e-3 (sigma of r: 3.9e-3); shift chi2 = 1.5, p = 0.68: **not indicated**
- **C3 (pre-registered), variant set:** r moves by 2.3e-3 (sigma of r: 3.6e-3); shift chi2 = 3.6, p = 0.31: **not indicated**

## C4: one common excess or survey-dependent?

Per-survey dipoles (raw cleaning) with a joint jackknife; GLS with Hartlap factor 0.85 (108 regions, 15 data).

| survey | K | excess (D - K beta n_CMB): amp, (l, b) | on CMB dir |
|---|---|---|---|
| NVSS | 3.29 | 12.7, (183, 33) | +6.4 +- 4.4 |
| RACS-mid1 | 3.59 | 30.5, (231, 16) | +22.6 +- 6.1 |
| LoTSS-DR2 | 3.22 | 50.1, (259, -31) | +9.2 +- 18.8 |
| CatWISE S21 | 5.84 | 11.0, (217, 9) | +6.2 +- 2.7 |
| Gaia DR4 clean | 4.85 | 10.4, (316, 28) | +7.4 +- 7.0 |

| model | chi2 | dof | p |
|---|---|---|---|
| none | 37.2 | 15 | 0.0012 |
| R2a | 25.9 | 12 | 0.011 |
| R2b | 26.0 | 12 | 0.011 |
| both | 22.6 | 9 | 0.0073 |

- R2b common r = 10.9 +- 3.4e-3 towards (215, 6)
- Leave one survey out (R2b): without NVSS: 12.7 +- 3.5 towards (215, 11), p = 0.11; without RACS-mid1: 11.5 +- 3.2 towards (221, 12), p = 0.37; without LoTSS-DR2: 11.7 +- 3.4 towards (212, 6), p = 0.012; without CatWISE S21: 8.6 +- 4.6 towards (200, 33), p = 0.0068; without Gaia DR4 clean: 9.9 +- 3.4 towards (214, 8), p = 0.0079
- **C4 (pre-registered): consistent with one common excess** (best model R2a, p = 0.011)

## C5: flux-cut dependence

| survey | cut (mJy) | sources | x | K | CMB comp | excess e(S) |
|---|---|---|---|---|---|---|
| NVSS | 15 | 205,420 | 0.89 | 3.56 | 10.4 | +6.0 +- 4.4 |
| NVSS | 20 | 160,203 | 0.94 | 3.65 | 15.5 | +11.0 +- 5.2 |
| NVSS | 30 | 109,978 | 1.02 | 3.79 | 13.3 | +8.6 +- 7.0 |
| NVSS | 50 | 65,709 | 1.13 | 3.98 | 19.8 | +14.8 +- 7.9 |
| NVSS | constancy chi2 9.9 (3 dof), p = 0.019; slope +21.4 +- 11.3 e-3 per dex | **not indicated** | | | | |
| RACS-low | 15 | 255,372 | 0.86 | 3.62 | 17.9 | +13.4 +- 6.0 |
| RACS-low | 20 | 200,650 | 0.90 | 3.69 | 20.6 | +16.0 +- 6.3 |
| RACS-low | 30 | 140,402 | 0.97 | 3.82 | 22.1 | +17.3 +- 6.7 |
| RACS-low | 50 | 86,321 | 1.07 | 4.02 | 21.8 | +16.8 +- 7.8 |
| RACS-low | constancy chi2 2.6 (3 dof), p = 0.46; slope +10.9 +- 8.5 e-3 per dex | **not indicated** | | | | |
| RACS-mid1 | 15 | 217,955 | 0.92 | 3.60 | 27.1 | +22.6 +- 6.1 |
| RACS-mid1 | 20 | 169,037 | 0.96 | 3.69 | 32.1 | +27.5 +- 6.6 |
| RACS-mid1 | 30 | 115,434 | 1.03 | 3.81 | 35.0 | +30.3 +- 7.9 |
| RACS-mid1 | 50 | 68,470 | 1.16 | 4.03 | 37.2 | +32.3 +- 8.9 |
| RACS-mid1 | constancy chi2 4.8 (3 dof), p = 0.19; slope +20.0 +- 11.2 e-3 per dex | **not indicated** | | | | |

## C6: convergence of the joint M3 fit

- Base: -lnL 3619.695, |r| = 15.47e-3.
- Restarts: -lnL 3619.695, |r| 15.47e-3 towards (218, 11), ok True; -lnL 3619.695, |r| 15.47e-3 towards (218, 11), ok True; -lnL 3619.695, |r| 15.47e-3 towards (218, 11), ok True; -lnL 3619.695, |r| 15.47e-3 towards (218, 11), ok True; -lnL 3619.695, |r| 15.47e-3 towards (218, 11), ok False
- Spread of -lnL 1.36e-09; spread of |r| 1.34e-05e-3.

