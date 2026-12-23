# Week 10 summary: what was tested, and what the cause of the excess looks like

Pre-registration: PREREG_week10.md, commit 28c8c00, tag prereg-week10 (committed 22:19:33 IST; its header says "about
22:25", which is wrong by six minutes; the commit time is the record). Every pre-registered run is reported in
results_week10_racsmid.md, results_week10_slices.md and results_week10_cause.md. Checks written after seeing results
are in results_week10_posthoc*.md and results_week10_forecast.json, each script saying why it was written.
Numbers in 10^-3 unless stated.

## Candidate causes

| Candidate cause | Test | Result | Verdict |
|---|---|---|---|
| RACS-mid1 beam, elevation, epoch, tile position | A1-A5 templates (pre-registered) | RACS-mid1 CMB component 27.1 +- 6.1 -> 27.1 to 34.4 | not the cause |
| RACS-mid1 tile edges | A6 (pre-registered; 56 cells, uninformative) and A6b (post hoc) | A6b: 24.6 +- 11.0 | not the cause |
| Low-elevation sky | A7 Dec < +30 | 29.2 +- 6.5 | not the cause |
| Flux-threshold incompleteness | A8, C5 (pre-registered) | excess rises with the cut in NVSS, RACS-low, RACS-mid1; common slope +13.1 +- 8.2 per dex (P3) | not indicated |
| Galactic residual | C2, |b| > 40 | |r| changes by -2.8 +- 2.8 | not indicated |
| Synchrotron foreground | C3, Haslam 408 MHz template | r moves 0.9 (primary), 2.3 (variant), sigma 3.9 / 3.6 | not indicated |
| Survey-dependent excess | C4 GLS (pre-registered) | best fit p = 0.011 (rule line 0.01); without RACS-mid1 p = 0.37 | borderline; RACS-mid1 is the outlier |
| RACS-mid1 flux-scale dipole | P4-P6 (post hoc) | same sky: RACS-mid1 minus NVSS = +15.6 +- 3.5; flux-ratio dipole predicts +16.6 +- 2.4; removing it drops RACS-mid1's excess from +22.6 to +7.9 (NVSS reference) or +3.8 (RACS-low reference) | **cause of RACS-mid1's extra dipole** |
| CatWISE W1 calibration dipole | P7 (post hoc), W1 - G colour of 389,463 matched quasars | -0.86 +- 2.40 mmag along the CMB direction; 4.0 mmag needed | weakly disfavoured (1.3 sigma) |
| Structure at z < 1 | C1, Quaia top redshift bin | +0.6 sigma on the r direction | not decisive |
| Photo-z response at bin edges | B2-B4 | c = 0.85-1.05 at the edges; R2a vs R2b delta chi2 = -1.0 (4 bins), -0.8 (6 bins) | not distinguished; 4-12x more quasars needed (forecast) |
| Joint-fit convergence | C6, 5 restarts | -lnL spread 1e-9 | converged |

## What stands after week 10

- RACS-mid1 (the noscale catalogue) carries a large-scale flux-scale dipole relative to both NVSS and RACS-low
  (48.8e-3 and 31.5e-3 in ln S). It accounts for its count dipole being ~3x NVSS's on identical sky at the same
  frequency. It is excluded from the independent joint fit.
- Four independent surveys without RACS-mid1 (NVSS, LoTSS-DR2, CatWISE S21, Gaia DR4 clean): J1 p = 0.0081 (2.6 sigma);
  M3 r = 13.6 +- 4.1 towards (214, 10); M2 speed 969 +- 191 km/s, 3.0 sigma above Planck's aberration 300 (+111/-93);
  J2: r = 0 p = 0.17, dv = 0 p = 0.50, so R2a and R2b are not distinguished. With RACS-low in place of RACS-mid1
  (week 9 variant): J1 p = 0.0059 (2.7 sigma).
- The week-9 statements "J1 p = 0.00096" and "R2b weakly favoured" depended on RACS-mid1 and are withdrawn.
- RACS-low and NVSS agree in flux scale to 14.7e-3 (ratio dipole; +5.0 +- 3.5 along the CMB direction). A ~1% flux-scale
  dipole in a radio survey makes a ~1e-2 count dipole, so the radio part of the excess is only as good as that agreement.

## After an independent critical read (post hoc P8, w10_10_posthoc_referee.py)

- All three flux-ratio dipoles are significant as 3-vectors, including RACS-low/NVSS (14.7e-3, chi2 = 66 for 3 dof).
  So NVSS and RACS-low differ by a real 1.5% flux-scale dipole, mostly away from the CMB direction. Ratios only see
  differences; a pattern shared by NVSS and RACS-low would be invisible.
- Ratio closure residual 24e-3, p = 0.07 (each ratio on its own overlap). Full-vector check for RACS-mid1 - NVSS on
  identical sky: predicted 44e-3 towards (156, 44), measured 22e-3 towards (202, 40), chi2 = 3.6 (3 dof). The
  CMB-direction agreement is the tighter test. The 15 mJy, no-isolation variant gives the same ratio dipoles.
- Four-survey joint fit: J1 p = 0.0081, Hartlap-corrected 0.013 (2.5 sigma); with the Gaia template 0.0046 (2.8 sigma).
  Leave one out: 1.9 sigma without NVSS, 2.4 without CatWISE, 2.6 without LoTSS or Gaia.
- If every survey needed Gaia's kappa = 1.70, J1 would be chi2 ~ 6 for 6 dof (p ~ 0.4). Errors for radio and CatWISE
  are not mock-calibrated.
- DESI redshift dipole (Wu & Xia 2026) as a vector, covariance approximated from the published amplitude error and
  68% radius: 2.3-2.7 sigma from the four-survey K-scaled velocity (969 km/s towards (227, 24)); 1.8-3.2 sigma from the
  CMB velocity. It does not separate R2a from R2b. (Amplitude alone: 3.1 sigma against R2a, 0.2 sigma against R2b.)
- Revised reading: R1 disfavoured (aberration, 3.0 sigma); R2a and R2b not distinguished; R3 not the main cause;
  calibration dipoles near 1% not excluded for the remaining 2.5 sigma.
