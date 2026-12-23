# Week 7D: which reading fits the dipoles of all surveys?

Pre-registered in PREREG_week7.md (tag prereg-week7). Inputs: NVSS, RACS-low, CatWISE from Wagenveld et al. (2025, Table 1); clean Gaia DR4 from this work. Gaussian 3-vector approximation; the surveys overlap on the sky, so p-values are indicative.

| model | chi2 | data | params | dof | p | BIC |
|---|---|---|---|---|---|---|
| M0 kinematic, CMB velocity | 68.4 | 12 | 0 | 12 | 6.5e-10 | 68.4 |
| M1 kinematic, free speed (CMB direction) | 42.1 | 12 | 1 | 11 | 1.6e-05 | 44.6 |
| M2 kinematic, free velocity vector | 22.2 | 12 | 3 | 9 | 0.0082 | 29.7 |
| M2+Planck aberration (reading R1) | 37.6 | 13 | 3 | 10 | 4.4e-05 | 45.3 |
| M3 CMB kinematic + common additive dipole (reading R2) | 21.7 | 12 | 3 | 9 | 0.0099 | 29.2 |
| M4 CMB kinematic + LCDM clustering scatter (reading R3, LCDM size) | 50.0 | 12 | 0 | 12 | 1.4e-06 | 50.0 |
| M4b as M4, radio clustering at the largest value of the n(z)/bias grid | 39.0 | 12 | 0 | 12 | 0.00011 | 39.0 |
| M4c as M4b, CatWISE alone | 28.6 | 3 | 0 | 3 | 2.7e-06 | 28.6 |
| M5 free velocity + common additive | 7.2 | 12 | 6 | 6 | 0.31 | 22.1 |
| M2 without Gaia | 21.7 | 9 | 3 | 6 | 0.0014 | 28.2 |
| M3 without Gaia | 21.2 | 9 | 3 | 6 | 0.0017 | 27.8 |
| M0 without Gaia | 66.7 | 9 | 0 | 9 | 6.6e-11 | 66.7 |

- M1 best speed: 724 km/s (1.96 x the CMB value).
- M2 best velocity: 819 km/s towards (l, b) = (242, 36).
- M3 common additive dipole: 8.2e-3 towards (l, b) = (234, 30).
- Planck aberration + Doppler speed: 300 (+111 / -93) km/s; the M2 speed is 4.7 (aberration-only sigma) above it.
- LCDM clustering (one component): NVSS 2.00e-3, RACS-low 2.00e-3, CatWISE 0.73e-3, Gaia DR4 clean (this work) 0.31e-3 (radio values ASSUMED generous).
- For M0 to fit at p = 0.05 the clustering scatter would have to be 3 x these values.
