# Week 7A follow-up (EXPLORATORY, not pre-registered)

Written after reading the battery. A11b re-splits on a reddening-corrected colour; A14 adds the unWISE depth templates to the DR4 cleaning. Errors jackknife x 1.70. D in 10^-3.

| sample | mask | variant | N | D | (l, b) | angle to CMB | R | vs baseline |
|---|---|---|---|---|---|---|---|---|
| DR4 | 30 | A11b blue (dereddened) | 247,010 | 61.8 +- 19.3 | 292, 5 | 50 | +7.10 +- 2.71 |  |
| DR4 | 30 | A11b red (dereddened) | 264,044 | 33.7 +- 12.5 | 100, 28 | 103 | -1.17 +- 1.69 |  |
| DR4 | 30 | A14 + unwise, unwisescan | 511,054 | 14.9 +- 7.0 | 312, 59 | 30 | +2.17 +- 1.20 | chi2 1.1, CMB-comp shift -0.7 sigma |
| DR4 | 30 | A14b Quaia's templates + scan_transits | 511,054 | 13.8 +- 6.4 | 303, 63 | 26 | +2.08 +- 1.25 | chi2 1.5, CMB-comp shift -0.8 sigma |
| DR4 | 30 | baseline | 511,054 | 18.1 +- 8.2 | 307, 37 | 33 | +2.54 +- 1.14 |  |
| DR4 | 40 | A11b blue (dereddened) | 185,202 | 46.9 +- 27.7 | 268, 12 | 37 | +6.67 +- 3.94 |  |
| DR4 | 40 | A11b red (dereddened) | 197,919 | 39.9 +- 19.1 | 98, 19 | 112 | -2.33 +- 2.29 |  |
| DR4 | 40 | A14 + unwise, unwisescan | 383,121 | 17.1 +- 10.1 | 149, 51 | 66 | +1.16 +- 1.87 | chi2 1.0, CMB-comp shift -0.7 sigma |
| DR4 | 40 | A14b Quaia's templates + scan_transits | 383,121 | 18.8 +- 11.9 | 147, 42 | 74 | +0.85 +- 1.95 | chi2 1.9, CMB-comp shift -1.0 sigma |
| DR4 | 40 | baseline | 383,121 | 12.1 +- 6.5 | 209, 69 | 34 | +1.68 +- 1.67 |  |
| Quaia | 30 | A11b blue (dereddened) | 252,713 | 58.8 +- 16.5 | 308, 8 | 54 | +6.06 +- 2.22 |  |
| Quaia | 30 | A11b red (dereddened) | 270,896 | 35.7 +- 12.0 | 140, 17 | 98 | -0.81 +- 1.43 |  |
| Quaia | 30 | baseline | 523,609 | 14.7 +- 6.7 | 291, 41 | 20 | +2.32 +- 1.00 |  |
| Quaia | 40 | A11b blue (dereddened) | 188,800 | 50.5 +- 20.7 | 309, 14 | 51 | +5.68 +- 3.26 |  |
| Quaia | 40 | A11b red (dereddened) | 203,706 | 53.7 +- 17.3 | 150, 6 | 101 | -1.72 +- 1.83 |  |
| Quaia | 40 | baseline | 392,506 | 12.8 +- 9.5 | 204, 43 | 41 | +1.62 +- 1.42 |  |

## Dereddened colour halves (a kinematic dipole gives equal R)

- DR4, |b| > 40: R blue +6.67, red -2.33, difference +1.7 sigma
- DR4, |b| > 30: R blue +7.10, red -1.17, difference +2.2 sigma
- Quaia, |b| > 40: R blue +5.68, red -1.72, difference +1.7 sigma
- Quaia, |b| > 30: R blue +6.06, red -0.81, difference +2.2 sigma

Reddening slopes (median BP-RP per unit dust template): DR4 0.562, Quaia 0.552
