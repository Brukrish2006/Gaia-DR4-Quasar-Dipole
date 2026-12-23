# Week 2 tests: is the cleaning too rigid, and does a no-dipole selection function absorb the dipole?

Pre-registered as amendment 2 of PREREG_week2_cleaning.md (tag prereg-week2-amend2). D in 10^-3 at |b| > 40 unless stated; errors are quasi-Poisson (sigma x sqrt(phi)). DR4 directions are blinded.

Quaia G<20: 755,850 quasars, x = 1.41, D_kin = 5.9 (alpha 0.5-1.5: 5.1-6.8). DR4 CRF G<20: 892,531, x = 1.52, D_kin = 6.2 (5.3-7.1).

## 1. Quaia data

| model | D | component along CMB | direction (l, b) | phi |
|---|---|---|---|---|
| no cleaning | 39.8 +- 4.0 | 36.8 +- 3.0 | 248, 29 | 1.21 |
| L1 linear | 19.2 +- 3.8 | 18.4 +- 3.1 | 280, 36 | 1.08 |
| L2 + squares | 13.4 +- 4.0 | 9.6 +- 3.2 | 200, 41 | 1.05 |
| L3 splines | 13.8 +- 4.4 | 9.9 +- 3.2 | 202, 39 | 1.05 |
| L4 splines + products | 12.8 +- 4.2 | 9.6 +- 3.3 | 204, 43 | 1.05 |
| published selection fn (weights) | 8.4 +- 2.6 | 8.1 +- 3.1 | 276, 64 | 1.05 |
| A: our no-dipole flexible selection fn | 7.5 +- 2.5 | 7.3 +- 3.1 | 263, 64 | 1.03 |
| J: joint flexible (GBM) | 12.3 +- 3.3 | 10.7 +- 3.1 | 222, 42 | 0.99 |
| log S as one free template | 8.7 +- 2.7 | 8.4 +- 3.1 | 272, 62 | 1.05 |

Free exponent on the published selection function: 0.99 (1 means used exactly as published).

## 2. DR4 CRF data (directions blinded)

| model | D | blinded direction (l, b) | phi |
|---|---|---|---|
| no cleaning | 38.0 +- 2.5 | 354, 61 | 1.37 |
| L1 linear | 29.0 +- 3.0 | 255, 52 | 1.16 |
| L2 + squares | 28.9 +- 2.9 | 295, 27 | 1.14 |
| L3 splines | 29.6 +- 3.0 | 302, 25 | 1.14 |
| L4 splines + products | 30.1 +- 3.0 | 302, 26 | 1.14 |
| A: no-dipole flexible selection fn | 27.3 +- 2.9 | 290, 26 | 1.11 |
| J: joint flexible (GBM) | 30.5 +- 2.8 | 301, 25 | 1.09 |

## 3-4. Fake skies (known dipole)

### Quaia footprint, truth = published selection function

| pipeline | D_in | mean recovered (along injection) | bias vector size | mean pull | pull width | 68% coverage | transfer T |
|---|---|---|---|---|---|---|---|
| P | 0.0 | -0.3 +- 0.4 | 0.7 +- 0.6 | -0.08 | 1.01 | 0.68 |  |
| P | 6.0 | 6.1 +- 0.3 | 0.7 +- 0.6 | +0.04 | 0.86 | 0.77 | 1.02 |
| P | 12.0 | 12.3 +- 0.3 | 0.5 +- 0.5 | +0.09 | 0.79 | 0.85 | 1.02 |
| P | 18.0 | 18.1 +- 0.4 | 0.6 +- 0.5 | +0.02 | 1.00 | 0.68 | 1.00 |
| A | 0.0 | 0.9 +- 0.4 | 1.1 +- 0.5 | +0.31 | 0.93 | 0.57 |  |
| A | 6.0 | 6.3 +- 0.3 | 1.1 +- 0.4 | +0.08 | 0.79 | 0.83 | 1.04 |
| A | 12.0 | 11.5 +- 0.3 | 1.7 +- 0.4 | -0.17 | 0.75 | 0.85 | 0.96 |
| A | 18.0 | 16.3 +- 0.4 | 2.4 +- 0.3 | -0.55 | 0.92 | 0.60 | 0.91 |
| J | 0.0 | -0.9 +- 0.7 | 1.0 +- 0.9 | -0.30 | 0.96 | 0.65 |  |
| J | 12.0 | 12.1 +- 0.8 | 1.7 +- 1.2 | +0.04 | 1.22 | 0.50 | 1.01 |
| L1 | 0.0 | 9.7 +- 0.4 | 14.4 +- 0.6 | +3.07 | 1.03 | 0.00 |  |
| L1 | 6.0 | 16.1 +- 0.4 | 14.7 +- 0.5 | +3.21 | 0.87 | 0.00 | 2.69 |
| L1 | 12.0 | 22.3 +- 0.3 | 15.4 +- 0.5 | +3.27 | 0.79 | 0.02 | 1.86 |
| L1 | 18.0 | 28.1 +- 0.4 | 15.2 +- 0.6 | +3.20 | 1.03 | 0.00 | 1.56 |
| L2 | 0.0 | 1.7 +- 0.4 | 3.4 +- 0.6 | +0.52 | 1.03 | 0.57 |  |
| L2 | 6.0 | 8.2 +- 0.3 | 3.8 +- 0.6 | +0.69 | 0.85 | 0.63 | 1.36 |
| L2 | 12.0 | 14.3 +- 0.3 | 3.5 +- 0.6 | +0.71 | 0.78 | 0.58 | 1.19 |
| L2 | 18.0 | 20.1 +- 0.4 | 3.7 +- 0.6 | +0.65 | 1.01 | 0.57 | 1.12 |
| L3 | 0.0 | 1.8 +- 0.4 | 3.2 +- 0.7 | +0.55 | 1.03 | 0.58 |  |
| L3 | 6.0 | 8.1 +- 0.3 | 3.1 +- 0.6 | +0.64 | 0.83 | 0.65 | 1.35 |
| L3 | 12.0 | 14.3 +- 0.3 | 3.5 +- 0.6 | +0.71 | 0.77 | 0.57 | 1.19 |
| L3 | 18.0 | 20.1 +- 0.4 | 3.5 +- 0.6 | +0.66 | 0.98 | 0.57 | 1.12 |
| L4 | 0.0 | 1.5 +- 0.4 | 2.2 +- 0.6 | +0.47 | 1.05 | 0.57 |  |
| L4 | 6.0 | 7.8 +- 0.4 | 2.3 +- 0.5 | +0.56 | 0.83 | 0.70 | 1.31 |
| L4 | 12.0 | 14.1 +- 0.3 | 2.7 +- 0.6 | +0.65 | 0.80 | 0.68 | 1.18 |
| L4 | 18.0 | 19.9 +- 0.4 | 2.4 +- 0.6 | +0.57 | 0.96 | 0.58 | 1.10 |

### DR4 footprint, truth = flexible fit to DR4 counts

| pipeline | D_in | mean recovered (along injection) | bias vector size | mean pull | pull width | 68% coverage | transfer T |
|---|---|---|---|---|---|---|---|
| L1 | 0.0 | 9.4 +- 0.4 | 21.2 +- 0.7 | +3.17 | 0.96 | 0.00 |  |
| L1 | 6.0 | 15.9 +- 0.5 | 21.9 +- 0.6 | +3.36 | 1.07 | 0.00 | 2.65 |
| L2 | 0.0 | 0.9 +- 0.5 | 3.5 +- 0.7 | +0.30 | 0.97 | 0.65 |  |
| L2 | 6.0 | 7.4 +- 0.5 | 3.5 +- 0.6 | +0.48 | 1.09 | 0.57 | 1.24 |
| L3 | 0.0 | 1.3 +- 0.5 | 2.1 +- 0.5 | +0.44 | 0.99 | 0.65 |  |
| L3 | 6.0 | 7.8 +- 0.5 | 2.4 +- 0.5 | +0.60 | 1.07 | 0.57 | 1.30 |
| L4 | 0.0 | 0.5 +- 0.5 | 1.3 +- 0.6 | +0.15 | 0.97 | 0.65 |  |
| L4 | 6.0 | 7.0 +- 0.5 | 1.1 +- 0.5 | +0.32 | 1.08 | 0.60 | 1.16 |

## 5. Decisions (pre-registered rules)

- Absorption: pipeline A keeps T_A = 0.97 +- 0.02 of an injected dipole (rule: < 0.80 means absorption) -> **no meaningful absorption**.
- Rigidity: on Quaia null skies L1 has a bias of 14.4 +- 0.6 x 10^-3 and fails the pull/coverage test -> **L1 is too rigid**.
- Headline model: Quaia **L4** (FLAG: no level both passes the fake-sky test and plateaus); DR4 **L4** (FLAG: no level both passes the fake-sky test and plateaus). Rule: lowest level that passes its fake-sky test and changes D by less than 1 sigma at the next level.
  - Quaia: L1 fail (D 19.2), L2 fail (D 13.4), L3 fail (D 13.8), L4 fail (D 12.8)
  - DR4: L1 fail (D 29.0), L2 fail (D 28.9), L3 fail (D 29.6), L4 fail (D 30.1)
- New V1: Quaia L4 gives 12.8 +- 4.2; published selection function corrected for absorption gives 8.7 +- 2.7; difference 0.82 sigma (pass if <= 1.5) -> **PASS**.
- **DR4 reading (L4, |b|>40): D = 30.1 +- 3.0 x 10^-3 vs D_kin = 6.2 (band 5.3-7.1) -> EXCESS PERSISTS**. Provisional until clustered mocks (week 3).

## 6. Supporting tests (not used for the headline)

### Clean-sky subsets (D x 10^3: no cleaning / L1 / headline)

| subset | Quaia | DR4 |
|---|---|---|
| |b|>50 (11496 cells) | 32.8 +- 5.9 / 21.5 +- 5.9 / 18.4 +- 7.6 | 33.3 +- 3.9 / 26.7 +- 3.4 / 33.6 +- 5.5 |
| |b|>60 (6578 cells) | 17.1 +- 9.8 / 29.0 +- 11.4 / 18.5 +- 11.5 | 26.2 +- 6.2 / 42.0 +- 9.8 / 43.1 +- 9.9 |
| |b|>40 and E(B-V)<0.025 (414 cells) | 89.0 +- 61.4 / 104.7 +- 68.4 / 179.0 +- 82.5 | 59.9 +- 29.6 / 63.8 +- 37.8 / 63.6 +- 40.3 |
| |b|>40, Magellanic discs x2 (16975 cells) | 39.6 +- 4.1 / 18.6 +- 3.9 / 12.7 +- 4.2 | 38.1 +- 2.6 / 26.5 +- 2.9 / 26.1 +- 2.9 |

### Magnitude limits (D / D_kin(alpha=1): no cleaning / L1 / headline)

| limit | Quaia x | Quaia | DR4 x | DR4 |
|---|---|---|---|---|
| G < 19.0 | 1.86 | 8.0 / 4.1 / 2.3 | 1.88 | 6.8 / 4.9 / 2.4 |
| G < 19.5 | 1.63 | 7.6 / 3.7 / 3.1 | 1.70 | 6.5 / 4.8 / 3.4 |
| G < 20.0 | 1.41 | 6.7 / 3.2 / 2.2 | 1.52 | 6.1 / 4.7 / 4.9 |

### Extra terms added to the headline model (D x 10^3)

| added term | Quaia | DR4 |
|---|---|---|
| |ecliptic latitude| | 13.0 +- 4.4 | 30.3 +- 3.0 |
| dust slope varying as a dipole (dust x n) | 10.8 +- 4.6 | 25.7 +- 3.5 |
| north/south step (DR4 diagnostic only) | - | 24.7 +- 11.6 |

### Residual diagnostics (binned counts / model; chi^2 for 10 bins)

- Quaia L1: dust 393, stars 17, m10 34, unwise 14, unwisescan 26
- Quaia L4: dust 8, stars 9, m10 4, unwise 5, unwisescan 2
- DR4 L1: dust 349, stars 10, scan_transits 13
- DR4 L4: dust 5, stars 7, scan_transits 3
