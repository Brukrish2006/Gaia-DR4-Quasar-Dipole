# Week 9 pre-registration: radio positional test, LoTSS-DR2 and RACS-mid1, and a joint multi-Poisson fit

Written 23 Dec 2026 (about 21:40 IST), while the LoTSS-DR2 and RACS-mid1 catalogues were still downloading and before
any week-9 computation. Tagged `prereg-week9` on Harshaa.

Common choices: NSIDE-16 equatorial cells; |b| > 30; LMC (10 deg) and SMC (3 deg) discs removed; a cell is used if at
least 80% of it lies inside the survey footprint (footprints at NSIDE 1024, or NSIDE 256 for LoTSS-DR2, see below).
The Gaia DR4 galaxy map (classifier probability > 0.9, CRF overlaps removed) and its cleaning are as in weeks 5 to 8.
Errors: delete-one jackknife over NSIDE-4 regions (x 1.70 for Gaia only).

## Samples

| Sample | Flux cut | Footprint | Cleaning templates | K = 2 + x(1 + alpha) |
|---|---|---|---|---|
| NVSS | 15 mJy <= S | Dec > -40, artefact discs | dust | x 0.74, alpha 0.75 (Wagenveld+25) |
| RACS-low DR1 | 15-1000 mJy | -77 < Dec < 29 | dust | x 0.72, alpha 0.88 (Wagenveld+25) |
| RACS-mid1 | 15-1000 mJy (total flux) | cells where the published RMS map is defined, Dec < 49 | dust + log RMS map | x from these counts, alpha 0.75 |
| LoTSS-DR2 | 5-1000 mJy (total flux) | NSIDE-256 pixels holding at least one catalogue source (all fluxes) | dust + log median Isl_rms per cell | x from these counts, alpha 0.75 |
| CatWISE S21 | W1 < 16.4 | Secrest+21 masks | dust, stars, abs(ecliptic latitude) | x 1.7, alpha 1.26 |
| Gaia DR4 clean | G < 20, in Quaia | | dust, stars, scan_transits | 4.85 |

x for RACS-mid1 and LoTSS-DR2: slope of log N(>S) against log S over the 0.3 dex above the cut.

## A. Radio positional test (C4 for radio)

Each radio source is matched to Gaia DR4 galaxy candidates (classifier probability > 0.5, |b| > 25; week 7 fetch) within
r = 10 arcsec (NVSS), 5 arcsec (RACS-low, RACS-mid1) or 3 arcsec (LoTSS-DR2). The chance rate comes from the same match
with the radio catalogue shifted by +3 and -3 arcmin in declination (mean of the two).

Reported:
- matches;
- chance matches;
- net matches;
- the dipole of the matched group;
- the survey's dipole (NSIDE 16, its own cleaning, no Gaia template) with all matched sources removed.

**Rule:** positional leakage "matters" for a survey if the removal shifts its CMB component by more than 1 sigma
(jackknife).

## B. Local-structure test on RACS-mid1 and LoTSS-DR2

As week 8 A:
- correlation of the cleaned residual map with the Gaia galaxy map, with the null from 200 rotations about the
  Galactic pole;
- the DR4 galaxy-like group as positive control;
- injection of f = 1, 2, 5, 10%;
- the dipole with and without the Gaia map as a template.

**Rule:** "replicated" if the correlation exceeds 3 null sd **and** the template coefficient is more than 3 sigma from zero.

## C. Joint multi-Poisson fit

All surveys' count maps are fitted together. Each survey keeps its own monopole, cleaning coefficients and (in the
corrected fit) its own Gaia-template coefficient. The dipole of survey i is

    d_i = K_i (beta_CMB n_CMB + dv) + r

with shared dv (an extra K-scaled velocity, units of v/c) and shared r (an additive dipole): 6 shared parameters.

- Primary set: NVSS, RACS-mid1, LoTSS-DR2, CatWISE S21, Gaia DR4 clean.
- Variant: RACS-low in place of RACS-mid1 (the two RACS catalogues share most sources).
- Both sets are fitted raw and corrected (Gaia template included).
- Inference uses the joint delete-one jackknife covariance of (dv, r): the same NSIDE-4 region is removed from every
  map at once. This covers clustering, systematics and shared sources between overlapping radio surveys.

Decisions (primary set; reported for all four fits):

- **J1 (is any excess needed?):** Wald test of (dv, r) = 0, 6 dof. "Excess confirmed jointly" if p < 0.0027 (3 sigma).
- **J2 (R2a against R2b):**
  - Wald test of r = 0 within the full model (3 dof): rejection favours an additive part (R2b).
  - Wald test of dv = 0 (3 dof): rejection favours a K-scaled part (R2a or R1).
  - "Not distinguished" if neither has p < 0.05.
- **J3 (R1):** the speed of the K-scaled-only model (r = 0), |beta_CMB n_CMB + dv| c, with its jackknife error, against
  the Planck aberration-plus-Doppler speed 300 (+111/-93) km/s. The tension is reported in sigma.
- **J4 (does local structure explain it?):** J1 repeated on the corrected fit. "Explained" if the corrected J1 has
  p > 0.05.
