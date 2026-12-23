# Week 7 (EXPLORATORY): each dipole with and without the Gaia local-structure map as a template

NSIDE 16, |b| > 30, cells >= 80% unmasked. t = Gaia DR4 galaxy counts / no-dipole cleaning model - 1. Jackknife over NSIDE-4 regions (no kappa). D in 10^-3.

| sample | tracer | D | (l, b) | angle to CMB | CMB comp | R | tracer coefficient g |
|---|---|---|---|---|---|---|---|
| CatWISE S21 | no | 16.2 +- 3.1 | 231, 26 | 34 | 13.4 +- 2.7 | +1.86 | - |
| CatWISE S21 | yes | 16.3 +- 3.2 | 226, 26 | 37 | 13.0 +- 2.8 | +1.81 | +0.0014 +- 0.0013 (+1.1 sigma) |
| NVSS S>=15 mJy | no | 12.9 +- 4.4 | 205, 51 | 37 | 10.2 +- 4.5 | +2.52 | - |
| NVSS S>=15 mJy | yes | 17.0 +- 5.5 | 168, 37 | 67 | 6.7 +- 4.0 | +1.65 | +0.0162 +- 0.0030 (+5.3 sigma) |
| Gaia DR4 clean | no | 15.2 +- 5.0 | 301, 38 | 29 | 13.4 +- 4.1 | +2.23 | - |
| Gaia DR4 clean | yes | 14.5 +- 5.1 | 299, 40 | 26 | 13.0 +- 4.2 | +2.17 | +0.0013 +- 0.0017 (+0.8 sigma) |

Shift of the CMB component when the tracer is allowed (10^-3): CatWISE S21: -0.39, NVSS S>=15 mJy: -3.54, Gaia DR4 clean: -0.37
