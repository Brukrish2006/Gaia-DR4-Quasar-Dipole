# Week 10 post hoc diagnostics (not pre-registered)

Written after reading C4 and C5; see the docstring of w10_04_posthoc_surveys.py for why. Raw cleaning, |b| > 30, joint jackknife over 108 NSIDE-4 regions, Hartlap factor applied.

## P1: model fits for subsets of the primary set

| surveys | none: chi2/dof, p | R2a: p | R2b: p | r = 0 rejected (R2b, 3 dof) | R2b r, (l, b) |
|---|---|---|---|---|---|
| primary (all five) | 37.2/15, 0.0012 | 0.011 | 0.011 | p = 0.011 | 10.9 +- 3.4, (215, 6) |
| without NVSS | 28.9/12, 0.004 | 0.032 | 0.11 | p = 0.0021 | 12.7 +- 3.5, (215, 11) |
| without RACS-mid1 | 24.0/12, 0.02 | 0.28 | 0.37 | p = 0.0026 | 11.5 +- 3.2, (221, 12) |
| without LoTSS-DR2 | 34.0/12, 0.00067 | 0.013 | 0.012 | p = 0.005 | 11.7 +- 3.4, (212, 6) |
| without CatWISE S21 | 28.2/12, 0.0051 | 0.0063 | 0.0068 | p = 0.14 | 8.6 +- 4.6, (200, 33) |
| without Gaia DR4 clean | 31.9/12, 0.0014 | 0.0071 | 0.0079 | p = 0.022 | 9.9 +- 3.4, (214, 8) |
| RACS-low in place of RACS-mid1 | 28.3/15, 0.02 | 0.18 | 0.24 | p = 0.0039 | 10.6 +- 3.1, (235, 18) |

## P2: radio surveys compared pairwise (excess = D - K beta n_CMB)

| pair | difference on CMB dir | 3-vector chi2 (3 dof), p |
|---|---|---|
| RACS-low minus NVSS | +7.4 +- 5.3 | 7.7, p = 0.054 |
| RACS-mid1 minus NVSS | +16.3 +- 4.4 | 16.5, p = 0.00088 |
| RACS-mid1 minus RACS-low | +8.9 +- 5.7 | 20.4, p = 0.00014 |

## P3: common slope of the radio excess against log flux cut

- Common slope = +13.1 +- 8.2 e-3 per dex of flux cut (+1.6 sigma); fit chi2 = 12.2 (8 dof), p = 0.14. Intercepts at 15 mJy: NVSS +7.6, RACS-low +14.1, RACS-mid1 +24.9 e-3.

