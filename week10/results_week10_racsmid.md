# Week 10 A: RACS-mid1 survey checks

Pre-registered in PREREG_week10.md (tag prereg-week10). NSIDE 16, |b| > 30, raw cleaning dust + log RMS map, jackknife over NSIDE-4 regions. D in 10^-3; R = CMB component / D_kin.

| run | sources | cells | K | CMB component | R | D, (l, b) |
|---|---|---|---|---|---|---|
| A0 baseline | 217,955 | 1290 | 3.59 | 27.1 +- 6.1 | +6.11 +- 1.37 | 33.9 +- 7.8, (234, 20) |
| A1 + PSF_Maj | 217,955 | 1290 | 3.59 | 27.1 +- 6.3 | +6.11 +- 1.41 | 46.9 +- 15.5, (265, -7) |
| A2 + elevation | 217,955 | 1290 | 3.59 | 31.1 +- 6.6 | +7.02 +- 1.50 | 63.1 +- 20.2, (274, -12) |
| A3 + epoch | 217,955 | 1290 | 3.59 | 34.4 +- 6.5 | +7.77 +- 1.46 | 43.3 +- 10.4, (256, 12) |
| A4 + tile-centre separation | 217,955 | 1290 | 3.59 | 27.6 +- 6.5 | +6.22 +- 1.47 | 34.5 +- 8.3, (233, 21) |
| A5 all four | 217,955 | 1290 | 3.59 | 31.7 +- 7.0 | +7.17 +- 1.57 | 53.5 +- 17.8, (269, -5) |
| A6 Tile_centre_sep < 2 deg | 7,467 | 56 | 3.59 | 16.0 +- 74.7 | +3.60 +- 16.87 | 197.5 +- 105.7, (161, 18) |
| A7 Dec < +30 | 191,414 | 1138 | 3.59 | 29.2 +- 6.5 | +6.60 +- 1.46 | 37.2 +- 9.4, (237, 17) |
| A8 S >= 20 mJy (x = 0.95) | 169,037 | 1290 | 3.67 | 32.1 +- 6.6 | +7.08 +- 1.46 | 39.4 +- 8.7, (239, 19) |
| A8 S >= 30 mJy (x = 1.02) | 115,434 | 1290 | 3.78 | 35.0 +- 7.9 | +7.49 +- 1.69 | 41.9 +- 10.3, (242, 20) |
| A8 S >= 50 mJy (x = 1.13) | 68,470 | 1290 | 3.98 | 37.2 +- 8.9 | +7.58 +- 1.81 | 42.2 +- 9.1, (237, 29) |

- Tile centres fitted: 1493; median rms of the fit 0.00 arcsec. Sources within 2 deg of some tile centre but not of their own: 3.04%.
- Rule threshold (A0 - 1.5 sigma): 18.0e-3.
- **Verdict (pre-registered): survey systematic found in A6; RACS-mid1 excess explained by A6**

## JA: joint fit with RACS-mid1 cleaned as A5

### week-9 primary (rerun)

- J1 any excess: chi2 = 22.6 (6 dof), p = 0.00096
- J2 r = 0: p = 0.026; dv = 0: p = 0.17
- M2 speed 1081 +- 194 km/s towards (227, 23)
- M3 r = 15.5 +- 3.9e-3 towards (218, 11); r = 0: chi2 = 19.5 (3 dof), p = 0.00022

### JA: RACS-mid1 as A5

- J1 any excess: chi2 = 21.2 (6 dof), p = 0.0017
- J2 r = 0: p = 0.053; dv = 0: p = 0.27
- M2 speed 1057 +- 192 km/s towards (227, 23)
- M3 r = 15.1 +- 3.9e-3 towards (218, 10); r = 0: chi2 = 18.7 (3 dof), p = 0.00032


## Note added after the run (not pre-registered)

A6 kept only 56 cells (the 80% footprint rule rejects nearly all cells once the sky is cut into 2-deg discs), so its error is 12x that of A0 and its trigger of the rule is noise, not a finding. A6b repeats it keeping cells down to 30% or 50% coverage:

- A6b_cov0.3: 101,516 sources in 1164 cells (mean coverage 0.54); CMB component 24.6 +- 11.0 (R = +5.55 +- 2.48)
- A6b_cov0.5: 69,440 sources in 669 cells (mean coverage 0.64); CMB component 29.7 +- 9.6 (R = +6.71 +- 2.17)
