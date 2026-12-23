# Week 10 B and C1: bin-edge response, R2a against R2b in redshift slices, depth of the excess

Pre-registered in PREREG_week10.md (tag prereg-week10). The 4-bin dipoles were seen in week 7; the corrected K_b and the fit are new. The 6-bin variant had not been looked at.

## B1-B2: SDSS DR16Q spec-z response

- Matched DR16Q quasars (IS_QSO_FINAL = 1, 1 arcsec): 188,367. Catastrophic |dz|/(1+z) > 0.2: 5.3%; > 0.1: 8.9% (Quaia quotes 6% and 10% for G < 20).

| edge z | response factor c | bootstrap error |
|---|---|---|
| 0.781 | 0.981 | 0.010 |
| 0.970 | 1.000 | 0.010 |
| 1.136 | 1.051 | 0.010 |
| 1.451 | 0.909 | 0.011 |
| 1.783 | 1.017 | 0.012 |
| 1.988 | 0.846 | 0.014 |
| 2.254 | 0.920 | 0.014 |

## primary (4 bins, week 7) | corrected c

| bin | N | mean z | x | E_b | K_b | D_kin | CMB comp | excess on CMB dir | excess on M3 dir |
|---|---|---|---|---|---|---|---|---|---|
| 0.00-0.97 | 127,946 | 0.64 | 1.19 | +4.20 | +8.58 | +10.6 | 13.1 | +2.5 +- 10.7 | -10.6 +- 14.1 |
| 0.97-1.45 | 131,683 | 1.22 | 1.41 | +1.18 | +6.00 | +7.4 | 11.0 | +3.6 +- 11.7 | +5.3 +- 16.9 |
| 1.45-1.99 | 133,567 | 1.70 | 1.45 | -1.46 | +3.44 | +4.2 | 13.0 | +8.8 +- 10.8 | +1.4 +- 13.2 |
| 1.99-4.63 | 137,363 | 2.50 | 1.58 | -3.62 | +1.53 | +1.9 | 17.7 | +15.8 +- 9.8 | +9.3 +- 15.4 |

- chi2 (dof): S0 3.6 (12), Sa 2.8 (9), Sb 1.8 (9), Sab 0.6 (6); Hartlap 0.89
- chi2(Sb) - chi2(Sa) = -1.0: **not distinguished**
- Sa fit: dv = +1.2, -0.3, +0.6 e-3 (Galactic xyz); Sb fit: r = +6.6, -5.4, +4.7 e-3
- Out of sample: Sa with week-9 M2 dv: chi2 = 8.8 (12 dof), p = 0.72; Sb with week-9 M3 r: chi2 = 6.0, p = 0.91
- C1 depth: top bin minus lowest bin on the M3 direction = +19.9 +- 19.3 e-3

## primary (4 bins, week 7) | uncorrected (c = 1)

| bin | N | mean z | x | E_b | K_b | D_kin | CMB comp | excess on CMB dir | excess on M3 dir |
|---|---|---|---|---|---|---|---|---|---|
| 0.00-0.97 | 127,946 | 0.64 | 1.19 | +4.20 | +8.58 | +10.6 | 13.1 | +2.5 +- 10.7 | -10.6 +- 14.1 |
| 0.97-1.45 | 131,683 | 1.22 | 1.41 | +1.70 | +6.53 | +8.1 | 11.0 | +2.9 +- 11.7 | +5.0 +- 16.9 |
| 1.45-1.99 | 133,567 | 1.70 | 1.45 | -1.30 | +3.60 | +4.4 | 13.0 | +8.6 +- 10.8 | +1.2 +- 13.2 |
| 1.99-4.63 | 137,363 | 2.50 | 1.58 | -4.28 | +0.87 | +1.1 | 17.7 | +16.6 +- 9.8 | +9.8 +- 15.4 |

- chi2 (dof): S0 3.8 (12), Sa 3.2 (9), Sb 2.0 (9), Sab 0.6 (6); Hartlap 0.89
- chi2(Sb) - chi2(Sa) = -1.2: **not distinguished**
- Sa fit: dv = +1.0, -0.2, +0.5 e-3 (Galactic xyz); Sb fit: r = +6.6, -5.4, +4.8 e-3
- Out of sample: Sa with week-9 M2 dv: chi2 = 9.6 (12 dof), p = 0.65; Sb with week-9 M3 r: chi2 = 6.2, p = 0.91
- C1 depth: top bin minus lowest bin on the M3 direction = +20.4 +- 19.3 e-3

## secondary (6 bins) | corrected c

| bin | N | mean z | x | E_b | K_b | D_kin | CMB comp | excess on CMB dir | excess on M3 dir |
|---|---|---|---|---|---|---|---|---|---|
| 0.00-0.78 | 85,126 | 0.52 | 1.11 | +4.30 | +8.53 | +10.5 | 12.7 | +2.2 +- 12.3 | -11.8 +- 16.8 |
| 0.78-1.14 | 86,361 | 0.97 | 1.35 | +2.89 | +7.59 | +9.4 | 18.1 | +8.8 +- 13.0 | -0.4 +- 16.4 |
| 1.14-1.45 | 88,142 | 1.30 | 1.44 | +0.87 | +5.75 | +7.1 | 5.3 | -1.8 +- 12.9 | +4.4 +- 18.2 |
| 1.45-1.78 | 88,947 | 1.61 | 1.44 | -0.07 | +4.80 | +5.9 | 13.3 | +7.4 +- 13.9 | -1.4 +- 16.6 |
| 1.78-2.25 | 89,874 | 2.00 | 1.48 | -2.74 | +2.22 | +2.7 | 11.6 | +8.9 +- 13.2 | +10.4 +- 17.9 |
| 2.25-4.63 | 92,109 | 2.69 | 1.62 | -4.78 | +0.46 | +0.6 | 20.9 | +20.3 +- 12.3 | +7.2 +- 19.0 |

- chi2 (dof): S0 5.9 (18), Sa 5.1 (15), Sb 4.3 (15), Sab 2.8 (12); Hartlap 0.84
- chi2(Sb) - chi2(Sa) = -0.8: **not distinguished**
- Sa fit: dv = +1.1, +0.0, +0.4 e-3 (Galactic xyz); Sb fit: r = +7.1, -4.9, +4.1 e-3
- Out of sample: Sa with week-9 M2 dv: chi2 = 12.6 (18 dof), p = 0.81; Sb with week-9 M3 r: chi2 = 8.5, p = 0.97
- C1 depth: top bin minus lowest bin on the M3 direction = +19.0 +- 23.0 e-3

## secondary (6 bins) | uncorrected (c = 1)

| bin | N | mean z | x | E_b | K_b | D_kin | CMB comp | excess on CMB dir | excess on M3 dir |
|---|---|---|---|---|---|---|---|---|---|
| 0.00-0.78 | 85,126 | 0.52 | 1.11 | +4.39 | +8.61 | +10.6 | 12.7 | +2.1 +- 12.3 | -11.9 +- 16.8 |
| 0.78-1.14 | 86,361 | 0.97 | 1.35 | +2.46 | +7.16 | +8.8 | 18.1 | +9.3 +- 13.0 | -0.1 +- 16.4 |
| 1.14-1.45 | 88,142 | 1.30 | 1.44 | +1.99 | +6.88 | +8.5 | 5.3 | -3.2 +- 12.9 | +3.5 +- 18.2 |
| 1.45-1.78 | 88,947 | 1.61 | 1.44 | -0.97 | +3.90 | +4.8 | 13.3 | +8.5 +- 13.9 | -0.8 +- 16.6 |
| 1.78-2.25 | 89,874 | 2.00 | 1.48 | -2.19 | +2.78 | +3.4 | 11.6 | +8.2 +- 13.2 | +10.0 +- 17.9 |
| 2.25-4.63 | 92,109 | 2.69 | 1.62 | -5.20 | +0.05 | +0.1 | 20.9 | +20.8 +- 12.3 | +7.5 +- 19.0 |

- chi2 (dof): S0 6.2 (18), Sa 5.6 (15), Sb 4.6 (15), Sab 3.1 (12); Hartlap 0.84
- chi2(Sb) - chi2(Sa) = -1.0: **not distinguished**
- Sa fit: dv = +1.0, +0.0, +0.3 e-3 (Galactic xyz); Sb fit: r = +7.1, -4.9, +4.1 e-3
- Out of sample: Sa with week-9 M2 dv: chi2 = 12.7 (18 dof), p = 0.81; Sb with week-9 M3 r: chi2 = 8.8, p = 0.96
- C1 depth: top bin minus lowest bin on the M3 direction = +19.4 +- 23.0 e-3

## C1 verdict

- Top bin (z > 1.99) excess on the M3 direction: +0.6 sigma; consistent with the lowest bin: True.
- Matched top-bin sources with z_spec < 1: 0.4% of 55,055.
- **C1 (pre-registered): not shown**

