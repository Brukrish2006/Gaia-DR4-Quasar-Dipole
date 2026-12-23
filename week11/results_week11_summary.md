# Week 11 summary

Pre-registration PREREG_week11.md, commit ffee041, tag prereg-week11 (23:25:57 IST). Before it, only the DESI
catalogue's column names and redshift range had been read, and the RACS tables' column lists. Numbers in 1e-3.

| Test | Result | Pre-registered verdict |
|---|---|---|
| A: RACS-mid1 diagnosis on the public brightness-scaled RACS-mid and on RACS-high | Scaling removes the RACS-mid/NVSS ratio dipole along the CMB direction (-1.2 +- 1.3) but the count excess over NVSS on the same sky stays (+14.3 +- 3.7). Ratio-predicted count change between the RACS-mid catalogues -17.6 +- 2.4, measured -4.7 +- 4.2 (2.6 sigma apart). RACS-high: R = 0.4, minus NVSS on same sky -3.4 +- 4.5, while its ratio dipole vs NVSS is -16.6 +- 1.6 | diagnosis **not confirmed**; week-10 flux-scale explanation withdrawn |
| B1: radio ratio pairs | NVSS/LoTSS-DR2 33 (CMB -5.7 +- 7.8, p = 0.47, small footprint); RACS-mid1/LoTSS 58 (+9.1 +- 9.7); RACS-low/LoTSS too little overlap | bounds are weak where LoTSS is involved |
| B2: colours | W1 - G -0.86 +- 2.40 mmag; W2 - G +0.58 +- 2.49; W1 - W2 (all CatWISE) -0.99 +- 0.64 (along CMB) | |
| B3: CatWISE sensitivity | dN/N = +1.08 dW1 - 2.65 dW2 (y = 2.645 per mag at the W1 - W2 cut) | WISE effect on CatWISE along CMB about -1.3 +- 4.1 |
| C: DESI redshift dipole (own estimator) | 0.8-2.1: 2788 +- 1531 km/s (Q = 0.62); 0.8-3.5: 2674 +- 748 km/s towards (129, 52), rejecting both R2a and R2b predictions (p ~ 3e-5); Gaia-clean subset 3676 +- 1520 | **not distinguished**; estimator systematics-dominated |
| C2: Quaia response with DESI | c = 0.905 (z 1.45), 0.846 (z 1.99): same as SDSS | response confirmed |
| D: joint fit with calibration terms | r = 0: p = 0.0039 (no allowance), 0.018 (0.25%), 0.069 (0.5%), 0.28 (1%); R2a vs R2b |delta chi2| <= 2.6 | **does not survive calibration at 3 sigma**; R2a vs R2b not distinguished |

## Reading

No reading can be claimed. The cross-survey excess is 2.5-2.9 sigma with jackknife errors and no calibration
freedom, and 1.8 sigma once each instrument may carry a 0.5% calibration dipole. RACS-mid differs from NVSS on the
same sky for a reason that is not its large-scale flux scale. If the excess is real, R1 stays disfavoured by Planck's
aberration speed and R2a/R2b are not distinguished.
