# Week 4: clean sample, honest errors and gates

Pre-registered in PREREG_week4_clean_sample.md (tag prereg-week4). Clean sample: DR4 CRF, G < 20, in Quaia. 734,538 quasars; x = 1.42; D_kin (alpha = 1) = 5.98 x 10^-3. Directions blinded.

## Data (L4 cleaning)

| mask | D x 10^3 | jackknife | Poisson | blinded (l, b) |
|---|---|---|---|---|
| 40 | 12.1 | 3.8 | 2.7 | 349, 58 |
| 30 | 18.1 | 4.8 | 3.3 | 154, 63 |

## Clustered fake skies

Clustering: power law C_l = 9.1e-05 l^-0.91 fitted to 37 positive multipoles in l = 2-40.

150 lognormal skies, D_in = 6e-3 in random directions, same L4 fit and jackknife:

- jackknife errors: mean pull +0.09, width 1.37, 68% coverage 0.54
- Poisson errors: mean pull +0.15, width 1.80, 68% coverage 0.42
- spread of recovered dipoles: 7.8e-3 per component; data jackknife error 3.8e-3

## Gates and amplitude-only hypotheses (|b| > 40)

| item | result |
|---|---|
| G1 reproduce Quaia | PASS (week 2: selection-fn weighted 8.4 +- 2.5, L4 12.8 +- 4.2; Mittal+2024 11 (+6/-5) -> both inside) |
| G2 errors calibrated on clustered fake skies | FAIL |
| G3 purity >= 90% from spectroscopic match | NOT EVALUATED (needs SDSS/DESI cross-match) |
| final D | 12.1 +- 7.8 x 10^-3 = 2.0 +- 1.3 x D_kin |
| H1 consistent with D_kin within 2 sigma | YES (+0.8 sigma) |
| H2 2 x D_kin excluded at >= 3 sigma | NO (-0.0 sigma) |

Unblinding: NOT done. It needs G1-G3 to pass and an explicit go-ahead.
