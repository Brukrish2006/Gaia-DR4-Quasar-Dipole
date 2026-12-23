# Week 10 post hoc P6: removing RACS-mid1's flux-scale dipole (not pre-registered)

RACS-mid1 fluxes divided by exp(monopole + dipole . n) of the measured ln-ratio to the reference; 15-1000 mJy, Dec < 49, raw cleaning, full RACS-mid1 footprint, |b| > 30.

| reference | x | K | CMB component | excess over K beta | R |
|---|---|---|---|---|---|
| none (as week 9) | 0.91 | 3.59 | 27.1 +- 6.1 | +22.6 | +6.11 |
| NVSS | 0.91 | 3.60 | 12.3 +- 6.0 | +7.9 | +2.77 |
| RACS-low | 0.85 | 3.50 | 8.1 +- 5.8 | +3.8 | +1.89 |

## Joint Poisson fits

### primary with RACS-mid1 corrected to NVSS (check only; not independent)

- J1 any excess: chi2 = 13.7 (6 dof), p = 0.033
- J2 r = 0: p = 0.31; dv = 0: p = 0.64
- M2 speed 979 +- 192 km/s towards (229, 23)
- M3 r = 13.2 +- 3.9e-3 towards (219, 8); r = 0: chi2 = 13.1 (3 dof), p = 0.0044

### primary with RACS-mid1 corrected to RACS-low (check only; not independent)

- J1 any excess: chi2 = 11.9 (6 dof), p = 0.065
- J2 r = 0: p = 0.65; dv = 0: p = 0.95
- M2 speed 909 +- 186 km/s towards (233, 26)
- M3 r = 11.0 +- 3.8e-3 towards (223, 11); r = 0: chi2 = 10.2 (3 dof), p = 0.017

### primary without RACS-mid1 (independent surveys)

- J1 any excess: chi2 = 17.4 (6 dof), p = 0.0081
- J2 r = 0: p = 0.17; dv = 0: p = 0.5
- M2 speed 969 +- 191 km/s towards (227, 24)
- M3 r = 13.6 +- 4.1e-3 towards (214, 10); r = 0: chi2 = 14.2 (3 dof), p = 0.0027

