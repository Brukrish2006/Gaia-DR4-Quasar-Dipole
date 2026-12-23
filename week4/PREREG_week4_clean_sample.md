# Week 4 pre-registration: clean sample, contamination study, honest errors, gates

Written 23 December 2026, before any dipole in this file was computed. Already seen: all
results of weeks 1-3, including the week-3 amplitude of the subset chosen below
(in_quaia, |b|>40: D = 12.1 +- 3.8e-3 with a blinded direction). The choice below is made
on data-quality grounds (week-3 splits), and that amplitude is stated here openly.

## 1. Clean DR4 sample (frozen)

DR4 `gaia_crf_source = true`, DR4 G < 20.0, positionally matched within 0.5 arcsec to Quaia
G < 20.5 (Zenodo 10403370). Reason: the 14% of CRF sources not in Quaia carry a dipole
~20x the expectation at every magnitude and differ from the rest at p = 2.6e-5, while
the matched part is flat with magnitude. Cleaning: week-2 L4 model (dust, stars,
scan_transits; B-splines + pairwise products) fitted jointly with the dipole; equatorial
NSIDE 64 cells; masks |b| > 40 (primary) and |b| > 30; Magellanic discs as before.
Limitation stated now: this sample shares its objects with Quaia, so it is not an
independent sample; what DR4 adds is newer photometry, astrometry and its own cleaning.

## 2. Contamination study of the not-in-Quaia sources (descriptive, no dipoles)

Compare in_quaia and not_in_quaia (G < 20, |b| > 30): G, BP-RP, proper-motion and
parallax significance, RUWE, matched transits, Gaia classifier labels, QSOC redshift
availability; the sky map of the not-in-Quaia fraction (this shows where the ALL-CRF
excess comes from; it does not reveal the clean sample's direction); counts against
declination and ecliptic latitude.

## 3. Honest errors: clustered (lognormal) fake skies, gate G2

- Clustering spectrum: from the clean sample's residual map (counts / fitted L4 model - 1,
  |b| > 40), pseudo-C_l divided by the sky fraction, shot noise 1/nbar subtracted,
  power law A l^-gamma fitted over l = 2-40; C_1 by extrapolation; C_0 = 0.
- Fake skies: Poisson(fitted L4 rate without dipole x (1 + lognormal field) x
  (1 + D_in n . u)), D_in = 6e-3, u a random direction per sky, 150 skies, seed 2027.
- Each fake sky gets the same L4 fit and the same jackknife (NSIDE 4 regions).
- G2 passes if the component along u has |mean pull| <= 0.3 and 68% coverage 0.60-0.76,
  both with the jackknife error. Also reported: the same with Poisson errors, and the
  spread of recovered dipoles (mock error) compared with the data's jackknife error.
- The data's final error is the larger of the jackknife and mock errors.

## 4. Gates before unblinding (from the research plan)

- G1 (reproduce Quaia, |b|>40, within 1 sigma of Mittal+2024's 11 +6/-5): from week 2
  (selection-fn weighted 8.4, L4 12.8; both inside).
- G2: section 3.
- G3 (purity >= 90% at G < 20 from a spectroscopic match): requires an SDSS/DESI
  spectroscopic cross-match that is not yet in hand. Reported as NOT EVALUATED until it is.

## 5. Amplitude-only hypotheses (no direction needed), clean sample, |b| > 40

- H1: D consistent with D_kin (alpha = 1, the sample's own x) within 2 sigma.
- H2: D = 2 D_kin excluded at >= 3 sigma.
Sigma = the final error from section 3.

## 6. Unblinding protocol (NOT run in this step)

Unblinding needs all of G1-G3 to pass and an explicit go-ahead from Harsha. It will report,
for the clean sample at |b| > 40 and 30: the true direction (l, b), its angle to the CMB
dipole direction (264.0, 48.3), the component along the CMB direction with its error, and
the same for Quaia L4. Nothing in this step prints a DR4 direction without the rotation.
