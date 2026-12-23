# Week 5 pre-registration: calibrated errors (G2), purity (G3), and a local-structure test

Written 23 December 2026, before any computation in this file. Already seen: all results of
weeks 1-4 (clean sample, |b|>40: D = 12.1e-3, jackknife 3.8, clustered-fake-sky spread 7.8,
G2 failed with pull width 1.37 and coverage 0.54; the not-in-Quaia sources look galaxy-like).
Network notes: VizieR/CDS, IRSA, the Harvard 2MRS site and data.sdss.org did not answer from
Harshaa on 23 Dec; dr16.sdss.org, DESI and the Gaia archive did.

## A. Calibrated errors and gate G2 (clean sample, |b| > 40, L4 cleaning)

Two clustering models for lognormal fake skies (same construction as week 4: fitted L4 rate
without dipole x (1 + lognormal) x (1 + D_in n . u), D_in = 6e-3, random u, L4 fit, NSIDE 4
jackknife):
- conservative: the power law fitted to the clean sample's residual power (week 4 method);
  includes any leftover systematics.
- cosmological: Limber prediction for Quaia-like quasars: Quaia G<20 redshift distribution
  (redshift_quaia), bias b(z) = 0.278((1+z)^2 - 6.565) + 2.393 (Fabbian et al. 2025,
  fitted amplitudes ~1), flat LCDM (Om 0.31, Ob 0.049, h 0.677, ns 0.965, sigma8 0.81),
  Eisenstein-Hu no-wiggle linear spectrum.
For each model: 100 calibration skies (seeds 3000+) give the factor kappa = spread of the
jackknife pulls; 100 independent test skies (seeds 5000+) check the calibrated error
kappa x sigma_jk.
- G2 PASSES if, for the conservative model's test skies, |mean pull| <= 0.3 and 68% coverage
  is 0.60-0.76 with the calibrated error.
- Final error on the data = kappa_conservative x sigma_jk(data). The cosmological model's
  value is reported as the optimistic error.
- Also reported: data residual C_l against the Limber prediction (l = 2-40), as the share
  of large-scale power that is not explained by clustering.
- H1 and H2 (week-4 definitions) are re-evaluated with the final error.

## B. Purity and gate G3

Clean sample (G < 20, in Quaia) at |b| > 30, matched within 1 arcsec to SDSS DR16Q
Superset v3 (dr16.sdss.org). Purity = matched objects whose final SDSS classification is
quasar / matched objects with a definite classification. The code meanings of the
classification column (IS_QSO_FINAL) are read from the file before computing and stated in
the results. G3 PASSES if purity >= 0.90. The same number is reported for the not-in-Quaia
sources. Caveat: SDSS observed quasar targets, so this checks purity among targeted
objects, not over the whole sky.

## C. Local-structure test of the not-in-Quaia sources (no dipole directions)

Tracer: Gaia DR4 galaxy_candidates with classprob_dsc_combmod_galaxy > 0.9, counted in
NSIDE 16 equatorial cells (from source_id), excluding any source that is a CRF candidate.
Caveat: same telescope, so shared scanning effects are possible; the in-Quaia sample is the
control for that.
- C1 redshift: for CRF sources that also appear in galaxy_candidates with a redshift_ugc,
  compare not-in-Quaia and in-Quaia: median redshift and share with z < 0.3.
- C2 cross-correlation: Pearson r between the L4-cleaned residual maps (counts / model - 1,
  NSIDE 16, |b| > 30, Magellanic discs masked) of not-in-Quaia (and of in-Quaia as control)
  and the galaxy-tracer residual map (same cleaning). Null: 200 rotations of the tracer map
  about the Galactic pole by random longitudes.
- C3 clustering strength: shot-noise-subtracted residual C_l (l = 2-40) of not-in-Quaia
  divided by that of in-Quaia.
H_local SUPPORTED if (C2) r(not-in-Quaia) has p < 0.01 under the null AND exceeds
r(in-Quaia) by more than 3 null standard deviations, AND (C1) the not-in-Quaia median
redshift is below 0.3. REJECTED if C2 shows no correlation (p > 0.1). Otherwise INCONCLUSIVE.

## Unblinding

Not done in this step. If G1-G3 pass it needs an explicit go-ahead from Harsha.
