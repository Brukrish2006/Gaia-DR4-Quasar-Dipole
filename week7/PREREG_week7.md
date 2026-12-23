# Week 7 pre-registration: error battery, redshift slices, CatWISE leakage, cross-survey readings

Written 23 Dec 2026, before any week-7 computation; tagged `prereg-week7` on Harshaa. The week-6 directions are
already unblinded, so nothing here is blind. The point of writing it down first is that the tests, bins, cuts and
decision rules cannot be chosen after seeing what they give.

Baseline (from weeks 4-6): clean DR4 sample = Gaia-CRF4 sources with G < 20 matched to Quaia (0.5 arcsec);
Quaia = Quaia G < 20.0. Equatorial NSIDE 64 cells, LMC 10 deg and SMC 3 deg discs, L4 cleaning (B-splines +
pairwise products) with SPEC_DR4 = dust, stars, scan_transits and SPEC_Q = dust, stars, m10, unwise, unwisescan.
Errors = delete-one jackknife over NSIDE-4 regions x kappa = 1.70 (week 5). D_kin = (2 + x(1 + alpha)) beta with
beta = 369.82 / c, alpha = 1 unless stated. Masks |b| > 40 (primary) and |b| > 30.

## A. Error battery (clean DR4 and Quaia, both masks)

| id | variant |
|---|---|
| A1 | add ecliptic latitude (B-spline in abs(ecl_lat), 4 knots) as an extra template |
| A2 | fit a free quadrupole (5 terms) together with the dipole |
| A3 | free quadrupole and octupole (5 + 7 terms) |
| A4 | mask sweep: abs(b) > 20, 25, 35, 45, 50 |
| A5 | also drop cells with abs(ecl_lat) > 60 (scan-law poles) |
| A6 | DR4 only: scan template scan_nobs, then scan_vpu, then all three scan templates, in place of scan_transits |
| A7 | GBM pipeline A (week 2) in place of L4 |
| A8 | star veto: DR4 keep abs(parallax / error) < 3 and proper-motion chi2 (2 dof) < 11.8; Quaia proper motion only |
| A9 | DR4 only: RUWE < 1.4 |
| A10 | magnitude halves G < 19.5 and 19.5 to 20, each with its own x |
| A11 | colour halves split at the median BP-RP, each with its own x |
| A12 | DR4 only: drop sources that are also in Gaia DR4 galaxy_candidates |

For each variant: D, (l, b), angle to the CMB, the component along the CMB direction D_par with its error, and
R = D_par / D_kin. A variant is **flagged** if the difference vector (variant minus baseline, jackknifed on the
same regions, x kappa) has chi2 (3 dof) > 11.3 (99%) or its CMB component differs by more than 2 sigma. For A4 the
comparison is each mask against the |b| > 40 baseline using only cells common to both; for A10 and A11 it is the
two halves' R against each other (a kinematic dipole gives equal R).

**Rule:** if no variant is flagged, the result is "no known error shifts the dipole at the present precision".
Any flagged variant is reported, and the largest shift is added to the error budget as a systematic.

A13, diagnostic only, with no decision: the clean-DR4 residual map (counts / model - 1, NSIDE 16) gets its
pseudo-C_l for l = 1 to 10 against the week-5 lognormal mocks, plus its correlation with each template, ecliptic
latitude, the Gaia galaxy tracer and (once available) the CatWISE residual map. This asks where the excess
large-scale power (24x Limber, week 5) lives.

## B. Redshift slices

Quaia G < 20.0 with redshift_quaia: 4 bins with equal numbers of sources. DR4 clean with Quaia's redshift, taken
from the 0.5 arcsec match, is the secondary sample. Masks |b| > 30 (primary, for sky area) and |b| > 40.

Per-bin kinematic expectation, including the shift of sources across the bin edges, which the Doppler effect
causes (z_obs = z - (1 + z) beta cos theta):

    D_kin,b = beta [ 2 + x_b (1 + alpha) + E_b ],   E_b = [ (1 + z2) n(z2) - (1 + z1) n(z1) ] / N_b

Here n(z) is the observed count per unit redshift (histogram, width 0.05) and N_b is the count in the bin. E_b
sums to zero over a set of bins that covers all z.

- B1 (motion fingerprint): chi2 of R_b = D_par,b / D_kin,b against a constant (3 dof).
- B2 (clustering fingerprint): fit the excess D_par,b - D_kin,b linearly in the bin's mean z. Clustering predicts
  a falling excess. The linear-theory LCDM clustering dipole per bin (section D) is shown alongside.
- B3: the angle of each bin's dipole to the CMB direction.
- Power: if the expected error on R_b exceeds 1 in every bin, section B is reported as "not decisive".

## C. CatWISE leakage test (WISE data, independent of Gaia)

Data: the Secrest et al. (2021) CatWISE2020 AGN catalogue and mask (Zenodo record 8303800), with W1 < 16.4
applied. The Secrest et al. (2022) package (Zenodo 6784602) is used as a check if it unpacks cleanly.

- C0 reproduction: Poisson fit with a linear ecliptic-latitude template inside their mask. It must give D within
  1 sigma of 15.5e-3 and a direction within 10 deg of (l, b) = (238.2, 28.8). If it does not, stop and debug
  before running C1-C4.
- C1: the CatWISE residual map (NSIDE 16, cleaned for ecliptic latitude, dust and stellar density) correlated
  with the Gaia DR4 galaxy tracer (classprob_galaxy > 0.9). The null comes from 200 rotations about the Galactic
  pole; the controls are the clean-DR4 value from week 5 (r = -0.003) and the not-in-Quaia value (r = +0.393).
- C2: CatWISE AGN matched (1 arcsec) to the DR4 not-in-Quaia CRF sources and to DR4 CRF sources in
  galaxy_candidates. Report the counts, the dipole of the matched subgroup, and the CatWISE dipole with them
  removed.
- C3: CatWISE AGN matched to the SDSS DR16Q superset (1 arcsec). Report the share whose spectra say GALAXY or
  z < 0.3. This is descriptive, since it covers the SDSS footprint only.
- C4: CatWISE with every source matched (1 arcsec) to a Gaia DR4 galaxy candidate removed (classprob_galaxy >
  0.5; if that fetch is impractical, > 0.9). Remeasure the dipole.

**Rule:** leakage "matters for CatWISE" if C1 exceeds its null by more than 3 null standard deviations **and**
the C2 or C4 removal moves D_par by more than 1 sigma or by more than 10%. Otherwise: "local-galaxy leakage does
not explain the CatWISE excess".

## D. Which reading: cross-survey fit and theory

Inputs: NVSS, RACS-low and CatWISE (D, RA/Dec, x, alpha from Wagenveld et al. 2025, Table 1), plus DR4 clean and
Quaia from this work. Each dipole is treated as a Gaussian 3-vector, with direction errors from the quoted
RA/Dec errors. Models:

- M0: kinematic, CMB velocity.
- M1: kinematic, free speed, CMB direction.
- M2: kinematic, free velocity vector.
- M3: kinematic with the CMB velocity, plus one common additive vector.
- M4: M3 plus random per-survey LCDM clustering dipoles with the predicted variance.

Models are compared by delta chi2 and BIC. Caveat: the surveys share sky and some sources, so this is indicative
only; the joint multi-Poisson fit of Wagenveld et al. (2025) supersedes it for the radio and WISE data, and it is
run here to see what Gaia adds.

Theory and other instruments:

- (i) The LCDM linear-theory clustering dipole for each sample, from its n(z) and a quasar bias b(z) (Laurent et
  al. 2017 form) or the published bias, using exact spherical Bessel integrals, not Limber.
- (ii) Planck aberration plus Doppler: our speed relative to the CMB measured without assuming the CMB dipole is
  kinematic, v = 300 (+111/-93) km/s (da Silveira Ferreira & Quartin 2021).

How the three readings are judged:

- **R1, "we move differently from what the CMB implies"** (an intrinsic CMB dipole): needs a common speed that
  fits all surveys (M1 or M2 preferred) **and** agrees with (ii).
- **R2, "matter itself is lopsided"** (the matter frame tilted from the CMB frame): needs M3 to be preferred,
  B2 to show no fading excess, and C to rule out leakage.
- **R3, "more clumping than LCDM allows"**: needs the excess to fade with z (B2), or to follow local-structure
  tracers (C1), or to exceed (i) by a factor that also shows up at l = 2-3.
