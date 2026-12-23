# Week 7B: the dipole in redshift slices

Pre-registered in PREREG_week7.md (tag prereg-week7). Quaia G < 20 equal-count bins; DR4 clean uses Quaia's redshift. L4 cleaning; errors jackknife x 1.70, joint over bins. D in 10^-3. R = component along the CMB / D_kin,b. E_b is the bin-edge (redshift Doppler) term.

## Quaia, |b| > 30

| z bin | N | mean z | x | E_b | D_kin | D | angle to CMB | CMB comp | R | LCDM clustering sigma (one component) |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.00-0.97 | 126,228 | 0.64 | 1.19 | +4.20 | 10.6 | 20.0 +- 14.8 | 49 | 13.1 +- 10.7 | +1.24 +- 1.02 | 0.65 |
| 0.97-1.45 | 129,978 | 1.22 | 1.41 | +1.70 | 8.1 | 12.0 +- 13.3 | 24 | 11.0 +- 11.7 | +1.36 +- 1.46 | 0.72 |
| 1.45-1.99 | 131,821 | 1.70 | 1.45 | -1.30 | 4.4 | 14.3 +- 12.1 | 24 | 13.0 +- 10.8 | +2.93 +- 2.43 | 0.72 |
| 1.99-4.63 | 135,582 | 2.50 | 1.58 | -4.28 | 1.1 | 20.2 +- 12.7 | 29 | 17.7 +- 9.8 | +16.54 +- 9.21 | 0.49 |

- B1 motion fingerprint: weighted mean R = +1.39; chi2 for a constant R = 3.1 (3 dof), p = 0.38.
- B2 clustering fingerprint: excess (CMB comp - D_kin) = +7.9 +- 5.8 at the mean z, slope +8.1 +- 7.2 per unit z (clustering predicts < 0).
- Power: smallest error on R_b = 1.02; **not decisive** (error on R above 1 in every bin).
- Sensitivity, alpha from BP-RP colour: R_b = +1.31 (alpha 0.59), +1.53 (alpha 0.51), +3.35 (alpha 0.69), +48.16 (alpha 0.64)

## Quaia, |b| > 40

| z bin | N | mean z | x | E_b | D_kin | D | angle to CMB | CMB comp | R | LCDM clustering sigma (one component) |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.00-0.97 | 94,120 | 0.64 | 1.19 | +4.20 | 10.6 | 19.0 +- 16.4 | 63 | 8.5 +- 14.3 | +0.81 +- 1.35 | 0.65 |
| 0.97-1.45 | 97,058 | 1.22 | 1.41 | +1.70 | 8.1 | 14.0 +- 21.2 | 60 | 6.9 +- 16.4 | +0.86 +- 2.04 | 0.72 |
| 1.45-1.99 | 98,814 | 1.70 | 1.45 | -1.30 | 4.4 | 8.7 +- 8.7 | 54 | 5.1 +- 13.7 | +1.15 +- 3.09 | 0.72 |
| 1.99-4.63 | 102,514 | 2.50 | 1.58 | -4.28 | 1.1 | 22.2 +- 16.9 | 38 | 17.5 +- 11.6 | +16.33 +- 10.80 | 0.49 |

- B1 motion fingerprint: weighted mean R = +0.77; chi2 for a constant R = 2.1 (3 dof), p = 0.54.
- B2 clustering fingerprint: excess (CMB comp - D_kin) = +3.9 +- 7.9 at the mean z, slope +11.0 +- 9.3 per unit z (clustering predicts < 0).
- Power: smallest error on R_b = 1.35; **not decisive** (error on R above 1 in every bin).
- Sensitivity, alpha from BP-RP colour: R_b = +0.86 (alpha 0.59), +0.96 (alpha 0.51), +1.31 (alpha 0.69), +47.56 (alpha 0.64)

## DR4 clean, |b| > 30

| z bin | N | mean z | x | E_b | D_kin | D | angle to CMB | CMB comp | R | LCDM clustering sigma (one component) |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.00-0.97 | 119,228 | 0.64 | 1.16 | +4.20 | 10.5 | 15.7 +- 14.1 | 16 | 15.1 +- 12.7 | +1.44 +- 1.21 | 0.65 |
| 0.97-1.45 | 122,751 | 1.22 | 1.38 | +1.72 | 8.0 | 15.0 +- 14.5 | 29 | 13.1 +- 12.6 | +1.64 +- 1.58 | 0.72 |
| 1.45-1.99 | 124,823 | 1.70 | 1.42 | -1.31 | 4.4 | 14.0 +- 13.4 | 15 | 13.5 +- 12.9 | +3.10 +- 2.96 | 0.72 |
| 1.99-4.63 | 128,311 | 2.50 | 1.55 | -4.28 | 1.0 | 22.2 +- 14.7 | 37 | 17.7 +- 11.0 | +17.74 +- 10.98 | 0.49 |

- B1 motion fingerprint: weighted mean R = +0.99; chi2 for a constant R = 2.5 (3 dof), p = 0.47.
- B2 clustering fingerprint: excess (CMB comp - D_kin) = +8.7 +- 7.7 at the mean z, slope +7.1 +- 6.4 per unit z (clustering predicts < 0).
- Power: smallest error on R_b = 1.21; **not decisive** (error on R above 1 in every bin).
- Sensitivity, alpha from BP-RP colour: R_b = +1.51 (alpha 0.64), +1.80 (alpha 0.58), +3.44 (alpha 0.75), +42.71 (alpha 0.69)

## DR4 clean, |b| > 40

| z bin | N | mean z | x | E_b | D_kin | D | angle to CMB | CMB comp | R | LCDM clustering sigma (one component) |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.00-0.97 | 88,884 | 0.64 | 1.16 | +4.20 | 10.5 | 20.2 +- 18.9 | 65 | 8.5 +- 16.3 | +0.80 +- 1.55 | 0.65 |
| 0.97-1.45 | 91,699 | 1.22 | 1.38 | +1.72 | 8.0 | 11.9 +- 14.4 | 51 | 7.4 +- 17.1 | +0.93 +- 2.14 | 0.72 |
| 1.45-1.99 | 93,623 | 1.70 | 1.42 | -1.31 | 4.4 | 11.8 +- 13.7 | 70 | 4.0 +- 15.4 | +0.92 +- 3.52 | 0.72 |
| 1.99-4.63 | 97,046 | 2.50 | 1.55 | -4.28 | 1.0 | 19.2 +- 17.7 | 30 | 16.7 +- 13.4 | +16.75 +- 13.43 | 0.49 |

- B1 motion fingerprint: weighted mean R = +0.02; chi2 for a constant R = 1.6 (3 dof), p = 0.66.
- B2 clustering fingerprint: excess (CMB comp - D_kin) = +2.9 +- 10.6 at the mean z, slope +10.7 +- 7.9 per unit z (clustering predicts < 0).
- Power: smallest error on R_b = 1.55; **not decisive** (error on R above 1 in every bin).
- Sensitivity, alpha from BP-RP colour: R_b = +0.85 (alpha 0.64), +1.02 (alpha 0.58), +1.02 (alpha 0.75), +40.33 (alpha 0.69)

