# Week 11 B: calibration dipoles between surveys

Pre-registered in PREREG_week11.md (tag prereg-week11). Per-cell medians, monopole (+ dust and star templates for colours) + dipole, jackknife over NSIDE-4 regions, Hartlap factor in the chi2. Ratio dipoles in ln S (1e-3 = 0.1%); colour dipoles in mmag.

## B1: flux-ratio dipoles

| ratio | pairs | cells | amp (1e-3), (l, b) | along CMB (1e-3) | 3-vector chi2, p |
|---|---|---|---|---|---|
| RACS-low / NVSS | 181,383 | 944 | 14.7, (51, 58) | +5.0 +- 3.5 | 66.0, 3.1e-14 |
| NVSS / LoTSS-DR2 | 46,683 | 310 | 33.2, (131, 20) | -5.7 +- 7.8 | 2.5, 0.47 |
| RACS-low / LoTSS-DR2 | 11,693 | 45 | too little overlap | | |
| RACS-mid1 / LoTSS-DR2 | 37,724 | 197 | 57.8, (153, 30) | +9.1 +- 9.7 | 9.7, 0.021 |

## B2: colour dipoles

| colour | objects | cells | amp (mmag), (l, b) | along CMB (mmag) | 3-vector chi2, p |
|---|---|---|---|---|---|
| W1 - G | 372,734 | 1438 | 5.07, (281, -50) | -0.86 +- 2.40 | 6.2, 0.1 |
| W2 - G | 372,734 | 1438 | 11.38, (324, -20) | +0.58 +- 2.49 | 12.1, 0.007 |
| W1 - W2 (all CatWISE) | 1,292,117 | 1438 | 3.70, (143, 5) | -0.99 +- 0.64 | 12.5, 0.0059 |

## B3: CatWISE count sensitivity

- Fraction of CatWISE AGN per magnitude of W1 - W2 just above the cut (0.80-0.85): y = 2.645 per mag (minimum W1 - W2 in the sample 0.800).
- dN/N = (+1.079) d1 + (-2.645) d2 for zero-point shifts d1 (W1), d2 (W2) in mag.

