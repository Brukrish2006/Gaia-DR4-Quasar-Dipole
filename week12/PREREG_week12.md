# Week 12 pre-registration: mock-calibrated errors, the RACS-mid cause, measured calibration priors, final joint fit

Written 23 Dec 2026 (late evening) before any week-12 computation; the RACS-mid 25-arcsec catalogue is downloading.
Tagged `prereg-week12`; the commit time is the record. Common choices as weeks 9-11 (NSIDE 16, |b| > 30, raw
cleaning, jackknife over NSIDE-4 regions, Hartlap factor wherever a covariance is inverted).

## A. Error bars checked against simulated skies, for every survey

Surveys: NVSS, RACS-low, LoTSS-DR2, CatWISE S21, Gaia DR4 clean, RACS-high (public catalogue, week-11 sample).

For each survey:
1. Fit the data (Poisson, with dipole) to get the expected counts lambda. Residual delta = N/lambda - 1 on the kept
   cells; pseudo-C_l = anafast(delta)/f_sky, l <= 47; shot level = (4 pi / Npix) mean(1/lambda).
2. Overdispersion f_od = mean(C_l, l = 30-47) / shot level (floored at 1).
3. Clustering: power law fitted to C_l - f_od x shot over l = 2-20 where positive (week-5 "conservative" model),
   extended to l = 1. With fewer than 5 positive multipoles, no clustering term.
4. Mock: lambda without its fitted dipole, x lognormal field exp(G - var/2) from that C_l, x (1 + K beta n_CMB.n).
   Counts negative-binomial with variance f_od x mean (Poisson if f_od < 1.02).
5. 100 mocks, each fitted exactly as the data (pfit + jackknife).
   - kappa = standard deviation of the 300 pulls (d_fit - d_in)/sigma_jk over the three Galactic components.
   - Also reported: mean pull and 68% coverage of kappa x jackknife.
6. Joint covariances are scaled C_ij -> kappa_i kappa_j C_ij. Gaia's new kappa replaces 1.70; both are reported.

## B. Why RACS-mid disagrees with NVSS

- B1 the fixed-resolution 25-arcsec RACS-mid catalogue (CASDA AS110.racs_mid_25arcsec_sources_v01), week-11 sample
  rules, against NVSS on identical sky.
- B2 the brightness-scaled RACS-mid sources merged by friends-of-friends with a 45-arcsec linking length (NVSS's
  beam; fluxes summed), 15 mJy cut, against NVSS on identical sky.
- B3 (diagnostic) per-cell ln(N_RACS-mid / N_NVSS) on identical sky regressed on cell medians of PSF major axis,
  noise, tile separation and declination (standardised, weighted by counts).
- **Rule:** "resolution explains it" if B1 or B2 brings the excess difference along the CMB direction within 2 sigma
  of zero. Otherwise "cause still unknown".

## C. Calibration priors measured from same-sky count differences

- Count-dipole differences on identical sky, as 3-vectors, minus the kinematic part (K_A - K_B) beta n_CMB, for the
  pairs NVSS-RACS-low, NVSS-RACS-high, RACS-low-RACS-high, NVSS-LoTSS-DR2, RACS-high-LoTSS-DR2 (radio) and
  CatWISE-Gaia DR4 clean (infrared-optical).
  - Each pair's covariance comes from its own joint jackknife, scaled by the survey kappas of A. Any physical dipole
    common to both surveys cancels, up to the small K difference.
- Model: difference_AB = s_A - s_B + noise, with survey-specific count dipoles s_i ~ N(0, sigma^2) per component,
  independent between surveys.
- sigma is estimated by profile likelihood, sigma_R from the radio pairs and sigma_IR from the CatWISE-Gaia pair.
  We report the maximum-likelihood value and the 84th-percentile upper value.
- The prior used in D is the 84th-percentile value for each survey's group. RACS-mid is reported as a check and is
  not used in the estimate.

## D. Final joint fit

- Per-survey Poisson dipoles with a joint jackknife; covariance scaled by kappa_i kappa_j; plus a count-level nuisance
  dipole for each survey with prior N(0, sigma_i^2) from C (no flux-to-count mapping).
- Sets:
  - Primary: NVSS, RACS-low, LoTSS-DR2, CatWISE, Gaia.
  - Variant 1: primary + RACS-high.
  - Variant 2: primary without RACS-low.
- Models: R2b (additive r), R2a (K-scaled dv), both. R1 test: the K-scaled speed against Planck's aberration speed
  300 (+111/-93) km/s.
- Also reported: with kappa only (no nuisance), and with nuisance only (no kappa).
- **Rule for the excess (best of the R2a and R2b zero tests, primary set):**

  | Level | p-value |
  |---|---|
  | established | p < 2.9e-7 (5 sigma) |
  | evidence | p < 0.0027 (3 sigma) |
  | hint | p < 0.05 |
  | none | otherwise |

- R2a against R2b: delta chi2 beyond +-4.

## E. Full DESI survey

DESI DR2 is not public: its data directory asked for a login when checked at 23:53 IST. It is not used.
