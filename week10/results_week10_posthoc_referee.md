# Week 10 post hoc P8: checks from the referee read (not pre-registered)

## Ratio dipoles: isolated, >= 25 mJy (as P5)

| ratio | pairs | amp (1e-3), (l, b) | 3-vector chi2 (3 dof), p |
|---|---|---|---|
| RACS-mid1/NVSS | 209,499 | 48.8, (156, 44) | 296.2, p = 6.5e-64 |
| RACS-low/NVSS | 181,383 | 14.7, (51, 58) | 66.0, p = 3.1e-14 |
| RACS-mid1/RACS-low | 237,188 | 31.5, (202, 21) | 45.6, p = 6.8e-10 |

- Closure (mid/NVSS) - (mid/low) - (low/NVSS) = 23.9e-3; chi2 = 7.2 (3 dof, errors treated as independent, so conservative), p = 0.066. Each ratio is measured on its own overlap sky.

## Ratio dipoles: all, >= 15 mJy

| ratio | pairs | amp (1e-3), (l, b) | 3-vector chi2 (3 dof), p |
|---|---|---|---|
| RACS-mid1/NVSS | 312,774 | 46.2, (157, 45) | 278.5, p = 4.4e-60 |
| RACS-low/NVSS | 235,868 | 13.3, (12, 53) | 57.2, p = 2.4e-12 |
| RACS-mid1/RACS-low | 316,087 | 31.7, (200, 21) | 43.8, p = 1.7e-09 |

- Closure (mid/NVSS) - (mid/low) - (low/NVSS) = 25.7e-3; chi2 = 8.0 (3 dof, errors treated as independent, so conservative), p = 0.046. Each ratio is measured on its own overlap sky.

## Full-vector test, RACS-mid1 minus NVSS on identical sky

- Measured count-dipole difference 21.6e-3 towards (202, 40); predicted from the ratio dipole 44.3e-3 towards (156, 44); residual chi2 = 3.6 (3 dof), p = 0.31.

## Four-survey joint fits (Poisson, profile likelihood)

| set | J1 chi2/6, p | Hartlap-corrected p (sigma) | r = 0 p | dv = 0 p | M3 r | M2 speed |
|---|---|---|---|---|---|---|
| four raw | 17.4, 0.0081 | 0.013 (2.5) | 0.17 | 0.5 | 13.6 +- 4.1 (214, 10) | 969 +- 191 |
| four corrected (Gaia template) | 20.1, 0.0027 | 0.0046 (2.8) | 0.077 | 0.32 | 14.7 +- 4.1 (204, 8) | 989 +- 197 |
| four raw without NVSS | 13.2, 0.039 | 0.054 (1.9) | 0.27 | 0.43 | 14.3 +- 4.5 (215, 7) | 954 +- 193 |
| four raw without LoTSS-DR2 | 17.8, 0.0068 | 0.011 (2.6) | 0.3 | 0.39 | 9.8 +- 3.1 (219, 16) | 827 +- 151 |
| four raw without CatWISE S21 | 16.7, 0.011 | 0.016 (2.4) | 0.039 | 0.057 | 17.7 +- 6.7 (214, 14) | 1551 +- 476 |
| four raw without Gaia DR4 clean | 18.2, 0.0058 | 0.0094 (2.6) | 0.17 | 0.51 | 14.9 +- 4.3 (211, 8) | 1016 +- 200 |

- Four-survey K-scaled velocity: 969 km/s towards (227, 24); jackknife per-component errors 242, 171, 94 km/s (Galactic x, y, z).

