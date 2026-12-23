# Week 3: where in the DR4 sample does the excess live?

Pre-registered in PREREG_week3_channels.md (tag prereg-week3). DR4 CRF, G < 20, L4 cleaning. D in 10^-3; sigma_jk from a delete-one jackknife over sky regions; sigma_P quasi-Poisson. Directions blinded.

Matched to Quaia (G<20.5, 0.5"): 1,239,402 of 1,670,946 DR4 CRF sources.

| subset | mask | sources | x | D_kin | D | sigma_jk | sigma_P | D / D_kin | blinded (l, b) |
|---|---|---|---|---|---|---|---|---|---|
| all CRF | 40 | 443,209 | 1.52 | 6.2 | 30.1 | 6.8 | 3.0 | 4.9 | 302, 26 |
| all CRF | 30 | 592,812 | 1.52 | 6.2 | 21.8 | 4.3 | 2.0 | 3.5 | 312, 44 |
| core | 40 | 329,125 | 1.27 | 5.6 | 24.2 | 7.3 | 5.1 | 4.3 | 187, 56 |
| core | 30 | 432,821 | 1.27 | 5.6 | 39.8 | 6.1 | 4.3 | 7.1 | 176, 44 |
| partial | 40 | 76,998 | 2.40 | 8.4 | 78.1 | 18.1 | 11.8 | 9.3 | 26, -34 |
| partial | 30 | 111,401 | 2.40 | 8.4 | 97.6 | 14.3 | 8.4 | 11.6 | 30, -34 |
| crf_only | 40 | 37,086 | 2.26 | 8.0 | 267.9 | 55.3 | 11.9 | 33.3 | 303, 23 |
| crf_only | 30 | 48,590 | 2.26 | 8.0 | 268.6 | 53.2 | 11.2 | 33.4 | 317, 16 |
| in_quaia | 40 | 383,121 | 1.42 | 6.0 | 12.1 | 3.8 | 2.7 | 2.0 | 349, 58 |
| in_quaia | 30 | 511,054 | 1.42 | 6.0 | 18.1 | 4.8 | 3.3 | 3.0 | 154, 63 |
| not_in_quaia | 40 | 60,088 | 2.22 | 7.9 | 156.3 | 37.0 | 10.2 | 19.7 | 291, 13 |
| not_in_quaia | 30 | 81,758 | 2.22 | 7.9 | 151.4 | 36.7 | 9.6 | 19.0 | 321, 4 |

## Do the two halves of each split agree? (chi^2, 3 dof, jackknife of the difference)

| split | mask | |delta d| x 10^3 | chi^2 | p | verdict |
|---|---|---|---|---|---|
| core vs crf_only | 40 | 266.5 | 42.2 | 3.64e-09 | differ |
| core vs crf_only | 30 | 285.2 | 37.5 | 3.56e-08 | differ |
| core vs partial | 40 | 100.5 | 39.6 | 1.29e-08 | differ |
| core vs partial | 30 | 134.0 | 85.2 | 2.32e-18 | differ |
| in_quaia vs not_in_quaia | 40 | 151.0 | 23.9 | 2.56e-05 | differ |
| in_quaia vs not_in_quaia | 30 | 159.2 | 21.0 | 0.000104 | differ |

## Faint-end test: D / D_kin at |b| > 40 (own x at each limit)

| limit | core | in_quaia | not_in_quaia |
|---|---|---|---|
| G < 19.0 | 1.6 +- 1.1 | 2.1 +- 1.1 | 18.5 +- 2.9 |
| G < 19.5 | 2.8 +- 0.8 | 2.8 +- 0.7 | 18.9 +- 2.0 |
| G < 20.0 | 4.3 +- 0.9 | 2.0 +- 0.4 | 19.7 +- 1.3 |

(Faint-end errors are quasi-Poisson only.)

## Decision (pre-registered rule, |b| > 40)

Core: D = 24.2 +- 7.3 (jackknife), D_kin = 5.6, D/D_kin = 4.3. A split differs at p < 0.01: True.

**INCONCLUSIVE**
