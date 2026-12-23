# Week 11 C: DESI DR1 quasar redshift dipole

Pre-registered in PREREG_week11.md (tag prereg-week11). Before the pre-registration we had read the catalogue's column names and redshift range only. Velocities in km/s, Galactic.

| sample | N | Q | speed, direction | per-component errors | v = 0: chi2, p | R2a: chi2, p | R2b: chi2, p | chi2(R2b) - chi2(R2a) | verdict |
|---|---|---|---|---|---|---|---|---|---|
| DESI QSO 0.8-2.1 (primary) | 728,204 | 0.620 | 2788 +- 1531, (117, 34) | 902, 1227, 752 | 4.5, 0.21 | 6.3, 0.097 | 3.8, 0.29 | -2.6 | **not distinguished** |
| DESI QSO 0.8-3.5 | 1,040,557 | 2.003 | 2674 +- 748, (129, 52) | 520, 599, 420 | 35.9, 7.7e-08 | 23.5, 3.2e-05 | 23.8, 2.7e-05 | +0.3 | **not distinguished** |
| Gaia DR4 clean in DESI, 0.8-3.5 | 110,296 | 1.748 | 3676 +- 1520, (288, 11) | 1253, 1438, 891 | 20.5, 0.00013 | 11.4, 0.0099 | 15.1, 0.0018 | +3.7 | **not distinguished** |

R2b prediction: the CMB velocity, 369.8 km/s towards (264.0, 48.3). R2a prediction: the week-10 four-survey K-scaled velocity, 969 km/s towards (227, 24), with its covariance. Errors: jackknife over NSIDE-8 regions with the Hartlap factor.

## C2: Quaia's redshift response measured with DESI redshifts

- Quaia G < 20 matched to DESI DR1 QSOs (1 arcsec): 131,868. DESI's catalogue stops at z = 0.8, so the edge at 0.97 misses objects with spectroscopic z < 0.8 and is biased high.

| edge | c (DESI) | c (SDSS, week 10) | matched objects near the edge |
|---|---|---|---|
| 0.970 | 1.040 | 1.000 | 7,330 |
| 1.451 | 0.905 | 0.909 | 9,210 |
| 1.988 | 0.846 | 0.846 | 5,913 |



## C2: slice fit with the DESI-based response (pre-registered)

| response | K_b | chi2 S0 | chi2 Sa | chi2 Sb | chi2(Sb) - chi2(Sa) |
|---|---|---|---|---|---|
| SDSS response | +8.58, +6.00, +3.44, +1.53 | 3.6 | 2.8 | 1.8 | -1.0 |
| DESI response | +8.75, +5.81, +3.47, +1.53 | 3.6 | 2.8 | 1.8 | -1.0 |
