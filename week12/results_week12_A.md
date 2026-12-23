# Week 12 A: error bars checked against simulated skies

Pre-registered in PREREG_week12.md (tag prereg-week12). 100 lognormal, overdispersed mock skies per survey, each fitted exactly as the data (NSIDE 16, |b| > 30, raw cleaning, jackknife over NSIDE-4 regions).

| survey | overdispersion f_od | clustering C_l law (A, slope) | kappa | mean pull | 68% coverage of kappa x jackknife | kappa along CMB |
|---|---|---|---|---|---|---|
| NVSS | 1.32 | 1.4e-05, -0.38 | 1.11 | -0.11 | 0.66 | 1.12 |
| RACS-low | 1.45 | 8.6e-06, 0.17 | 0.94 | -0.07 | 0.72 | 0.87 |
| LoTSS-DR2 | 2.72 | 4.5e-05, -0.66 | 0.96 | +0.03 | 0.70 | 0.90 |
| CatWISE S21 | 1.46 | 2e-07, 0.45 | 0.98 | -0.01 | 0.70 | 0.95 |
| Gaia DR4 clean | 1.29 | 1.9e-05, -0.60 | 1.11 | -0.00 | 0.70 | 1.13 |
| RACS-high | 1.19 | 5e-05, -0.99 | 1.13 | +0.02 | 0.69 | 1.08 |

kappa is the spread of the pulls (d_fit - d_in)/sigma_jk over the three Galactic components; the joint covariances are scaled C_ij -> kappa_i kappa_j C_ij in D. The week-5 Gaia value (1.70, NSIDE 64, |b| > 40) is replaced by this one.

