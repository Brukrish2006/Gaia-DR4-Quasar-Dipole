# Week 11 D: joint fit with calibration nuisance terms

Pre-registered in PREREG_week11.md (tag prereg-week11). Per-survey Poisson dipoles (raw cleaning, |b| > 30, joint jackknife over 108 regions, Gaia x 1.70, Hartlap). Nuisance flux-scale and zero-point dipoles constrained by the week-11 B ratio and colour dipoles and a prior of width s per component. CatWISE: dN/N = (+1.079) d_W1 + (-2.645) d_W2.

## primary (NVSS, RACS-low, LoTSS-DR2, CatWISE, Gaia)

| s | chi2 none (dof) | R2b: r, (l, b); r = 0 p (sigma) | R2a: dv = 0 p (sigma) | both = 0 p (sigma) | chi2(R2b) - chi2(R2a) |
|---|---|---|---|---|---|
| 0.25% | 41.3 | 10.1 +- 3.8, (245, 39); 0.018 (2.4) | 0.046 (2.0) | 0.052 (1.9) | -2.1 |
| 0.50% | 26.0 | 9.9 +- 4.2, (249, 43); 0.069 (1.8) | 0.13 (1.5) | 0.17 (1.4) | -1.4 |
| 1.00% | 17.6 | 10.2 +- 5.5, (252, 42); 0.28 (1.1) | 0.39 (0.9) | 0.49 (0.7) | -0.8 |
| no calibration freedom | 115.2 | 10.6 +- 3.1, (235, 18); 0.0039 (2.9) | 0.0074 (2.7) | 0.0074 (2.7) | -1.4 |

- **D (pre-registered), primary (NVSS, RACS-low, LoTSS-DR2, CatWISE, Gaia): does not survive calibration at 3 sigma; R2a vs R2b not distinguished** (s = 0.5%: best p = 0.069).

## variant (no RACS-low)

| s | chi2 none (dof) | R2b: r, (l, b); r = 0 p (sigma) | R2a: dv = 0 p (sigma) | both = 0 p (sigma) | chi2(R2b) - chi2(R2a) |
|---|---|---|---|---|---|
| 0.25% | 40.6 | 10.4 +- 3.7, (231, 44); 0.012 (2.5) | 0.038 (2.1) | 0.019 (2.4) | -2.6 |
| 0.50% | 24.9 | 10.3 +- 3.9, (231, 53); 0.042 (2.0) | 0.1 (1.6) | 0.067 (1.8) | -2.0 |
| 1.00% | 15.2 | 10.7 +- 5.2, (227, 56); 0.21 (1.3) | 0.35 (0.9) | 0.33 (1.0) | -1.2 |
| no calibration freedom | 110.8 | 11.5 +- 3.2, (221, 12); 0.0026 (3.0) | 0.0044 (2.8) | 0.006 (2.7) | -1.1 |

- **D (pre-registered), variant (no RACS-low): does not survive calibration at 3 sigma; R2a vs R2b not distinguished** (s = 0.5%: best p = 0.042).

