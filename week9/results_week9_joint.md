# Week 9 C: joint multi-Poisson fit

Pre-registered in PREREG_week9.md (tag prereg-week9). NSIDE 16, |b| > 30. d_i = K_i (beta_CMB n_CMB + dv) + r with dv, r shared. Errors: joint delete-one jackknife over NSIDE-4 regions. Gaia weighted by 1/1.70^2.

## primary|raw

- J1 any excess (dv, r) = 0: chi2 = 22.6 (6 dof), p = 0.00096
- J2 additive part r = 0: chi2 = 9.3 (3 dof), p = 0.026; K-scaled part dv = 0: chi2 = 5.0 (3 dof), p = 0.17
- M5: dv = 1659 km/s towards (38, -19); r = 42.0e-3 towards (219, 17)
- M2 (K-scaled only): speed 1081 +- 194 km/s towards (227, 23); J3 against Planck aberration 300 (+111/-93): +3.5 sigma
- M3 (additive only): r = 15.5 +- 3.9e-3 towards (218, 11); r = 0 rejected at chi2 = 19.5 (3 dof), p = 0.00022
- Poisson -lnL: M5 3611.8, M2 3629.7, M3 3619.7, M0 3662.4

**J1 (pre-registered): excess confirmed jointly**
**J2 (pre-registered): additive part needed (R2b)**

## primary|corrected

- J1 any excess (dv, r) = 0: chi2 = 25.3 (6 dof), p = 0.0003
- J2 additive part r = 0: chi2 = 10.6 (3 dof), p = 0.014; K-scaled part dv = 0: chi2 = 5.5 (3 dof), p = 0.14
- M5: dv = 1836 km/s towards (10, -18); r = 45.0e-3 towards (196, 17)
- M2 (K-scaled only): speed 1103 +- 198 km/s towards (219, 21); J3 against Planck aberration 300 (+111/-93): +3.5 sigma
- M3 (additive only): r = 16.3 +- 3.9e-3 towards (207, 9); r = 0 rejected at chi2 = 21.4 (3 dof), p = 8.7e-05
- Poisson -lnL: M5 3545.8, M2 3562.8, M3 3553.0, M0 3595.8

**J4 (pre-registered): NOT explained by local structure**

## variant (RACS-low for RACS-mid1)|raw

- J1 any excess (dv, r) = 0: chi2 = 18.2 (6 dof), p = 0.0059
- J2 additive part r = 0: chi2 = 6.0 (3 dof), p = 0.11; K-scaled part dv = 0: chi2 = 2.8 (3 dof), p = 0.42
- M5: dv = 954 km/s towards (90, -30); r = 26.0e-3 towards (252, 26)
- M2 (K-scaled only): speed 950 +- 178 km/s towards (237, 27); J3 against Planck aberration 300 (+111/-93): +3.1 sigma
- M3 (additive only): r = 11.7 +- 3.6e-3 towards (231, 16); r = 0 rejected at chi2 = 14.5 (3 dof), p = 0.0023
- Poisson -lnL: M5 3612.3, M2 3621.8, M3 3616.2, M0 3645.9


## variant (RACS-low for RACS-mid1)|corrected

- J1 any excess (dv, r) = 0: chi2 = 16.0 (6 dof), p = 0.014
- J2 additive part r = 0: chi2 = 4.4 (3 dof), p = 0.22; K-scaled part dv = 0: chi2 = 1.5 (3 dof), p = 0.69
- M5: dv = 620 km/s towards (45, -35); r = 21.6e-3 towards (220, 24)
- M2 (K-scaled only): speed 949 +- 185 km/s towards (227, 26); J3 against Planck aberration 300 (+111/-93): +3.0 sigma
- M3 (additive only): r = 12.0 +- 3.6e-3 towards (217, 13); r = 0 rejected at chi2 = 13.9 (3 dof), p = 0.003
- Poisson -lnL: M5 3537.1, M2 3543.0, M3 3538.7, M0 3566.0


