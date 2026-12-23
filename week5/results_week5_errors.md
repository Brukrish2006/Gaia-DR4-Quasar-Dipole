# Week 5A: calibrated errors and gate G2

Pre-registered in PREREG_week5.md (tag prereg-week5). Clean sample, |b| > 40, L4 cleaning.

Data: D = 12.1e-3, jackknife 3.8e-3, D_kin 5.98e-3.

## Large-scale power

- Conservative model (data residual): C_l = 9.1e-05 l^-0.91.
- Cosmological model (Limber, Quaia-like quasars): C_2 = 2.17e-07, C_10 = 6.91e-07, C_40 = 1.16e-06.
- Data residual power is on average 23.7 x the clustering prediction over l = 2-40.

## Calibration (100 skies) and independent test (100 skies)

| model | kappa | test mean pull | test width | test 68% coverage |
|---|---|---|---|---|
| conservative | 1.70 | -0.04 | 0.91 | 0.75 |
| cosmological | 0.92 | +0.07 | 1.07 | 0.65 |

**G2: PASS** (conservative model, calibrated jackknife).

Final error = 1.70 x 3.8 = 6.5e-3 (optimistic, cosmological model: 3.5e-3).

Clean-sample D / D_kin = 2.0 +- 1.1 (optimistic +- 0.6).
- H1 consistent with D_kin within 2 sigma: YES (+0.9 sigma)
- H2 2 x D_kin excluded at >= 3 sigma: NO (-0.0 sigma)
