# Week 2: does the DR4 lopsidedness survive cleaning?

Pre-registered in PREREG_week2_cleaning.md (git tag prereg-week2). D in units of 10^-3; errors are Poisson only (too small: quasars cluster).

## V1: method check on Quaia

| mask | selection-fn weighted | template fit (Quaia's templates) |
|---|---|---|
| 10 |   26.6 +- 2.3 |   52.6 +- 2.6 |
| 20 |   21.1 +- 2.4 |   17.8 +- 2.4 |
| 30 |   14.8 +- 2.9 |   20.2 +- 3.1 |
| 40 |    8.4 +- 2.5 |   19.2 +- 3.7 |

V1 at |b|>40: difference 2.43 sigma (pass if <= 1.5) -> **FAIL**

## V2: injection check (DR4 |b|>40 footprint, templates in the model)

Mean pull -0.07 (pass if within +-0.3), pull width 0.97, 68% coverage 0.69 (pass if 0.60-0.76) -> **PASS**

## DR4 reference-frame quasars, G < 20.0 (DIRECTIONS BLINDED)

892,531 sources. Count slope x = 1.52; expected D_kin = 5.3 / 6.2 / 7.1 (alpha 0.5 / 1.0 / 1.5).

| mask | cells | uncleaned D | blinded (l, b) | cleaned D (primary) | blinded (l, b) |
|---|---|---|---|---|---|
| 10 | 40202 |   64.2 +- 1.8 | 30, 46 |   26.9 +- 2.2 | 195, 52 |
| 20 | 31962 |   53.2 +- 1.9 | 9, 45 |   20.6 +- 1.6 | 315, 56 |
| 30 | 24223 |   40.8 +- 1.9 | 356, 73 |   26.0 +- 2.3 | 250, 59 |
| 40 | 17437 |   38.0 +- 2.2 | 354, 61 |   29.0 +- 2.8 | 255, 52 |

Template coefficients at |b|>40 (change in log count rate per 1 standard deviation): dust -0.092 +- 0.002; stars -0.002 +- 0.002; scan_transits +0.006 +- 0.002

## Robustness (not used for the headline)

| model | D at |b|>30 | D at |b|>40 |
|---|---|---|
| scan from phot_g_n_obs |   26.3 +- 2.3 |   29.0 +- 2.7 |
| primary + m10 (DR3 depth) |   26.6 +- 2.4 |   30.3 +- 3.0 |
| primary + squared terms |   21.0 +- 1.8 |   28.9 +- 2.7 |
| dust + stars only (no scan) |   25.8 +- 2.3 |   28.9 +- 2.9 |

## Reading (pre-registered rule)

Quality flags: D change between 30 and 40 deg masks +0.86 sigma; direction change 8 deg.

D_clean(|b|>40) = 29.0 +- 2.8 x 10^-3; D_kin = 6.2 (band 5.3-7.1). Removed if <= 12.7; persists if >= 12.4 and 20.7.

**EXCESS PERSISTS** (UNRELIABLE: a pre-registered check failed)
