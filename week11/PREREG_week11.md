# Week 11 pre-registration: confirming the RACS-mid1 diagnosis, bounding calibration dipoles, DESI redshift dipole

Written 23 Dec 2026 while the RACS catalogues download and before any week-11 computation. Tagged `prereg-week11`;
the commit time is the record. Data: public RACS-mid primary catalogue (brightness-scaled; CASDA
AS110.racs_mid_sources_v01), RACS-high (AS110.racs_high_sources_v01), DESI DR1 QSO clustering catalogues (LSS v1.5,
NGC + SGC, 1,223,391 objects, 0.8 < z < 3.5). Common choices as weeks 9-10 unless stated (NSIDE 16, |b| > 30,
LMC/SMC discs, 80% rule, jackknife over NSIDE-4 regions; Hartlap factor wherever a covariance is inverted).

## A. RACS-mid1 diagnosis on data it was not built from

A new radio sample uses 15-1000 mJy total flux; footprint = NSIDE-256 pixels holding at least one source (all
fluxes) and the survey's declination limit (RACS-mid Dec < 49, RACS-high Dec < 48); cleaning = dust + log median
per-cell noise of the sources; K = 2 + 1.75 x, x from its own counts.

- A1 ratio dipoles (P5 method, isolated sources, geometric-mean flux >= 25 mJy, 10 arcsec): scaled RACS-mid/NVSS,
  scaled RACS-mid/RACS-low, RACS-high/NVSS, RACS-high/RACS-low, RACS-high/noscale RACS-mid1.
- A2 count-dipole difference on identical sky, own cleaning: scaled RACS-mid minus NVSS, RACS-high minus NVSS.
- A3 the mechanism: change of RACS-mid's count difference from NVSS between the noscale and scaled catalogues,
  against x times the change of their ratio dipoles (CMB-direction components, jackknife errors).

**Rule.** The diagnosis is confirmed if (i) A3's measured change agrees with the predicted change within 2 sigma and
(ii) scaled RACS-mid and RACS-high each agree with NVSS on identical sky within 2 sigma along the CMB direction.
Both scaled catalogues are tied tile by tile to NVSS/SUMSS, so (ii) is partly by construction; (i) is the part that
tests our method against the survey team's independent correction.

## B. Calibration dipoles between surveys

- B1 ratio dipoles for every overlapping radio pair not yet done: NVSS/LoTSS-DR2, RACS-low/LoTSS-DR2,
  noscale RACS-mid1/LoTSS-DR2 (P5 method; LoTSS fluxes at 144 MHz).
- B2 colour dipoles of the same quasars: W1 - G and W2 - G (CatWISE S21 AGN matched to Quaia G < 20, 2 arcsec;
  per-cell medians; dust and star templates), and W1 - W2 for the CatWISE sample itself.
- B3 CatWISE's count sensitivity: dN/N = (-0.921 x + y) d1 - y d2 for W1 and W2 zero-point shifts d1, d2 (mag),
  x = 1.7 and y = fraction of sources per magnitude of W1 - W2 just above the 0.8 cut (measured over 0.80-0.85).

Ratios and colours measure only differences between surveys; a dipole common to all calibrations is not seen.

## C. DESI DR1 quasar redshift dipole

- Estimator: weighted least squares of each object's redshift on a constant, an N/S imaging indicator (PHOTSYS),
  NTILE, log dust and its square, and n (unit vector); weights WEIGHT (WEIGHT_COMP x WEIGHT_SYS x WEIGHT_ZFAIL).
- The Doppler prediction for the mean redshift of a sample selected z1 < z < z2: M(n) = M0 - Q beta.n with
  Q = (1 + M) - [(z - M)(1 + z) p(z)] from z1 to z2 / N, computed from the weighted redshift distribution. Velocity
  relative to the sources v = -D c / Q, D the fitted dipole. The flux-limit term (brighter sources ahead entering at
  slightly different z) is neglected; we estimate it below 5% of Q.
- Errors: jackknife over NSIDE-8 regions (the DR1 footprint is too small for NSIDE-4 regions), Hartlap factor.
- Samples: primary 0.8 < z < 2.1 (as Wu & Xia 2026); secondary 0.8 < z < 3.5; tertiary the Gaia DR4 clean quasars
  matched to DESI (1 arcsec), using DESI redshifts.
- Comparison, 3-vectors with full covariances: R2b predicts the CMB velocity (369.8 km/s towards (264.0, 48.3));
  R2a/R1 predict the four-survey K-scaled velocity of week 10 (969 km/s towards (227, 24), with its jackknife
  covariance).
- **Rule:** R2a favoured if chi2(R2b) - chi2(R2a) > 4; R2b favoured if < -4; else not distinguished.
- C2: Quaia's redshift response at the bin edges re-measured with DESI redshifts (week-10 B2 method), and the
  week-10 slice fit B4 repeated with the DESI-based response (reported beside the SDSS-based one).

## D. Joint fit with calibration nuisance terms

- Per-survey dipoles d_i (raw cleaning, joint jackknife as week-10 C4) for NVSS, RACS-low, LoTSS-DR2, CatWISE S21 and
  Gaia DR4 clean (RACS-mid1 left out: its flux scale is diagnosed). Variant: NVSS, LoTSS-DR2, CatWISE, Gaia.
- Model: d_i - K_i beta n_CMB = A theta + X u, with theta = r (R2b), dv (R2a) or both; u = flux-scale dipoles of
  NVSS, RACS-low, LoTSS (fractional), zero-point dipoles of W1, W2 and G (mag). Count effects: radio x_i c_i (x =
  0.74, 0.72, 0.70); CatWISE (-0.921 x + y) d1 - y d2; Gaia -0.921 * 1.44 * dG.
- Measurements of u: the ratio dipoles (RACS-low/NVSS, NVSS/LoTSS, RACS-low/LoTSS) and colour dipoles (W1 - G,
  W2 - G), with jackknife covariances. Prior on each component of u: N(0, s^2), s = 0.25%, 0.5% and 1% in flux
  (s/0.921 in magnitudes). Linear-Gaussian solution; correlations between counts and ratios/colours are neglected.
- **Rule:** the excess survives calibration if, with s = 0.5%, theta = 0 is rejected at p < 0.0027 (3 sigma) for
  the best of R2a, R2b. If it survives only at s = 0.25%, it "depends on calibration assumptions". R2a against R2b:
  delta chi2 > 4 either way, as in C.

## Reporting

Every run is reported. Steps added after seeing results are labelled post hoc.
