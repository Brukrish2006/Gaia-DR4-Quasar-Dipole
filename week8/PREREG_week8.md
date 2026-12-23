# Week 8 pre-registration: RACS-low local-structure test and the radio-corrected cross-survey fit

Written 23 Dec 2026, before any RACS-low computation; tagged `prereg-week8` on Harshaa. Week 7 found that NVSS counts
follow the Gaia DR4 galaxy map (5.1 sd; exploratory) while CatWISE counts do not. This week asks whether a second,
independent radio survey shows the same link, and what the three readings predict once the radio surveys' local-structure
part is removed.

## A. RACS-low (ASKAP, 887.5 MHz) local-structure test

Data: RACS-low DR1 source catalogue (Hale et al. 2021) as shipped in the Secrest et al. (2022) package (Zenodo 6784602,
RACS_DR1_Sources_GalacticCut_v2021_08.xml).

- Sample: Total_flux_Source >= 15 mJy and <= 1000 mJy; -77 < Dec < +29; |b| > 30. NSIDE-16 cells at least 80% inside this
  footprint (computed at NSIDE 1024); LMC 10 deg and SMC 3 deg discs removed.
- A1 (C1 repeated): residual map after cleaning for dust (B-spline), correlated with the Gaia DR4 galaxy map (classifier
  probability > 0.9, CRF overlaps removed, cleaned as in week 5); null from 200 rotations about the Galactic pole; positive
  control = DR4 not-in-Quaia group in the same cells.
- A2: injection of f = 1, 2, 5, 10% DR4 galaxy-like sources.
- A3: dipole at NSIDE 16 with and without the Gaia map as a template (the map keeps its own dipole); jackknife over
  NSIDE-4 regions. Primary cleaning: dust only (any smooth function of declination contains the dipole's z-component).
  Secondary: dust + a source-based noise map (median catalogue Noise per cell).
- **Rule:** the radio local-structure link is "replicated" if A1 exceeds its null by more than 3 null sd **and** the A3
  template coefficient is more than 3 sigma from zero. Otherwise "not replicated".

## B. Radio-corrected cross-survey fit (what each reading predicts)

All four samples measured with the same NSIDE-16 pipeline, |b| > 30, jackknife covariances (x 1.70 for Gaia only):
NVSS (S >= 15 mJy, Dec > -40), RACS-low (as A), CatWISE S21 (W1 < 16.4, their masks, dust + stars + |ecl lat|) and Gaia
DR4 clean. K = 2 + x(1 + alpha): NVSS 0.74 / 0.75, RACS-low 0.72 / 0.88 (Wagenveld et al. 2025), CatWISE 1.7 / 1.26
(Secrest et al. 2021), Gaia 1.44 / 1.0. Two input sets: **raw** (no tracer) and **corrected** (tracer template in every fit).
Models as in week 7: M0 (motion at the CMB speed), M2 (K-scaled free velocity), M2 + Planck aberration speed, M3 (CMB
motion + one common additive dipole), M4 (CMB motion + LCDM clustering scatter).

Readings and what they predict for the **corrected** set:

- **R1, we move faster relative to the CMB (an intrinsic CMB dipole):** M2 preferred, and the aberration penalty stays
  (delta chi2 > 9 when the aberration speed is added).
- **R2a, the matter rest frame moves relative to the CMB frame:** M2 preferred without conflicting with the aberration
  speed, which measures our motion relative to the CMB, not relative to matter.
- **R2b, matter has an intrinsic (additive) dipole:** M3 preferred.
- **R3, local or excess clustering explains the excess:** M0 becomes acceptable (p > 0.05).

**Decision:** R3 is "supported" if corrected-set M0 has p > 0.05; otherwise "rejected for these samples". Between
the R2 forms, report delta chi2 (M2 - M3); |delta chi2| < 4 is "not distinguished". The radio-infrared agreement is
reported as the p-value of M3 (raw versus corrected).

Variant (overlap): RACS-low restricted to Dec < -40, so it shares no sky with NVSS.

## C. Diagnostic, no decision

The free-quadrupole amplitude in CatWISE S21 and Gaia DR4 clean (week-7 fits), since a superhorizon-isocurvature
explanation predicts a number-count quadrupole (Domènech et al. 2022). Ecliptic systematics also make quadrupoles, so
this is reported only.
