# Week 8: RACS-low local-structure test and the radio-corrected cross-survey fit

Pre-registered in PREREG_week8.md (tag prereg-week8). NSIDE 16, |b| > 30, jackknife over NSIDE-4 regions (x 1.70 for Gaia only). D in 10^-3. R = CMB component / D_kin.

## A and B inputs: each sample with and without the Gaia local-structure template

| sample | N | C1 r (sd above null) | positive control r | raw CMB comp | raw R | corrected CMB comp | corrected R | template coefficient |
|---|---|---|---|---|---|---|---|---|
| NVSS | 205,420 | +0.167 (+5.0) | +0.412 | 10.4 +- 4.4 | +2.57 | 6.7 +- 3.9 | +1.66 | +5.6 sigma |
| RACS-low | 255,372 | +0.165 (+5.8) | +0.404 | 17.9 +- 6.0 | +4.32 | 15.2 +- 5.7 | +3.67 | +5.9 sigma |
| RACS-low, Dec < -40 | 41,009 | +0.175 (+nan) | +0.509 | 50.9 +- 42.5 | +12.30 | 49.7 +- 39.0 | +12.01 | +2.4 sigma |
| CatWISE S21 | 1,292,117 | +0.004 (+0.4) | +0.399 | 13.4 +- 2.7 | +1.86 | 13.0 +- 2.8 | +1.81 | +1.1 sigma |
| Gaia DR4 clean | 494,780 | +0.011 (+0.6) | +0.394 | 13.4 +- 7.0 | +2.23 | 13.0 +- 7.2 | +2.17 | +0.8 sigma |
| RACS-low + noise template | 255,372 | +0.160 (+5.4) | +0.404 | 22.4 +- 5.6 | +5.41 | 19.3 +- 5.3 | +4.65 | +5.6 sigma |

Injection (RACS-low): f = 0.01: r +0.177 (+6.3 sd), f = 0.02: r +0.188 (+6.7 sd), f = 0.05: r +0.219 (+7.8 sd), f = 0.1: r +0.264 (+9.5 sd)

**A (pre-registered): radio local-structure link REPLICATED in RACS-low.**

## B cross-survey fit

### primary (NVSS, RACS-low, CatWISE, Gaia)|raw

| model | chi2 / dof | p | best fit |
|---|---|---|---|
| M0 motion at the CMB speed | 29.0 / 12 | 0.0039 |  |
| M2 K-scaled free velocity | 12.4 / 9 | 0.19 | 863 km/s towards (246, 33) |
| M2 + Planck aberration speed | 23.6 / 10 | 0.0088 | 550 km/s towards (246, 42) |
| M3 CMB motion + common additive dipole | 10.5 / 9 | 0.31 | 9.2e-3 towards (241, 24) |
| M4 CMB motion + LCDM clustering scatter | 25.5 / 12 | 0.013 |  |

### primary (NVSS, RACS-low, CatWISE, Gaia)|corrected

| model | chi2 / dof | p | best fit |
|---|---|---|---|
| M0 motion at the CMB speed | 31.3 / 12 | 0.0018 |  |
| M2 K-scaled free velocity | 14.2 / 9 | 0.12 | 867 km/s towards (229, 30) |
| M2 + Planck aberration speed | 25.1 / 10 | 0.0052 | 542 km/s towards (233, 40) |
| M3 CMB motion + common additive dipole | 13.0 / 9 | 0.16 | 9.8e-3 towards (214, 19) |
| M4 CMB motion + LCDM clustering scatter | 27.9 / 12 | 0.0057 |  |

### overlap variant (RACS-low Dec < -40)|raw

| model | chi2 / dof | p | best fit |
|---|---|---|---|
| M0 motion at the CMB speed | 48.4 / 12 | 2.7e-06 |  |
| M2 K-scaled free velocity | 32.1 / 9 | 0.00019 | 879 km/s towards (229, 28) |
| M2 + Planck aberration speed | 42.9 / 10 | 5.3e-06 | 535 km/s towards (234, 38) |
| M3 CMB motion + common additive dipole | 30.2 / 9 | 0.0004 | 11.0e-3 towards (213, 15) |
| M4 CMB motion + LCDM clustering scatter | 46.5 / 12 | 5.6e-06 |  |

### overlap variant (RACS-low Dec < -40)|corrected

| model | chi2 / dof | p | best fit |
|---|---|---|---|
| M0 motion at the CMB speed | 51.7 / 12 | 7e-07 |  |
| M2 K-scaled free velocity | 32.9 / 9 | 0.00014 | 928 km/s towards (216, 25) |
| M2 + Planck aberration speed | 44.6 / 10 | 2.5e-06 | 539 km/s towards (223, 36) |
| M3 CMB motion + common additive dipole | 29.7 / 9 | 0.00049 | 12.9e-3 towards (197, 12) |
| M4 CMB motion + LCDM clustering scatter | 49.1 / 12 | 2e-06 |  |

**B (pre-registered):** R3 (clustering explains the excess) REJECTED for these samples; R2 forms not distinguished (chi2 M2 - M3 = +1.2); aberration penalty on the K-scaled velocity = 10.9 (applies to R1, not to R2a).

## C diagnostic quadrupoles (no decision)

```
{
 "Gaia DR4 clean |b|>40 (rms quadrupole modulation)": 0.021250394986999068,
 "CatWISE S21 (rms quadrupole modulation)": 0.009811624876773917
}
```
