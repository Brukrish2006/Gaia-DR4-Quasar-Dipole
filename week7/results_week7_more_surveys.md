# Week 7C extension (EXPLORATORY): the Gaia galaxy-map test on CatWISE S22 and NVSS

Same method as C1 (NSIDE 16 residual maps, 200 rotations of the tracer about the Galactic pole). Injection: a fraction f of DR4 not-in-Quaia-like sources mixed into the survey's counts. D in 10^-3.

## CatWISE S22 (W1<16.5)

- sources in kept NSIDE-16 cells: 1,556,084
- C1 survey: r = +0.006 (null -0.003 +- 0.021; +0.4 sd)
- positive control (DR4 not in Quaia, same cells): r = +0.387 (+10.5 sd)
- injection: f = 0.01: +0.021 (+1.1 sd), f = 0.02: +0.037 (+1.9 sd), f = 0.05: +0.081 (+4.0 sd), f = 0.1: +0.145 (+7.0 sd)
- dipole for context (|b| > 30, simple cleaning): D = 14.1 +- 2.5, (l, b) = (238, 29), 27 deg from the CMB, R = +1.71 +- 0.31

## NVSS (S>=15 mJy)

- sources in kept NSIDE-16 cells: 205,003
- C1 survey: r = +0.141 (null -0.003 +- 0.028; +5.1 sd)
- positive control (DR4 not in Quaia, same cells): r = +0.412 (+7.0 sd)
- injection: f = 0.01: +0.151 (+5.4 sd), f = 0.02: +0.162 (+5.8 sd), f = 0.05: +0.193 (+6.9 sd), f = 0.1: +0.238 (+8.5 sd)
- dipole for context (|b| > 30, simple cleaning): D = 932.6 +- 985.5, (l, b) = (123, 27), 96 deg from the CMB, R = -25.88 +- 29.83

