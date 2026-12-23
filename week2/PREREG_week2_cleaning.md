# Week 2 pre-registration: cleaning the DR4 quasar dipole

Written 23 December 2026, morning (IST), BEFORE any cleaned DR4 fit was run.
Already seen at this point: week-1 uncorrected DR4 amplitudes (directions blinded),
and all Quaia (DR3) results. Nothing in this file was chosen by looking at a cleaned
DR4 number.

## Question

After correcting for known observational effects (dust, crowding by stars, how often
Gaia scanned each patch of sky), is the DR4 reference-frame quasar sample still more
lopsided than our motion through the CMB predicts?

## Sample and sky cells

- Gaia DR4 `qso_candidates` with `gaia_crf_source = true`, G < 20.0.
- HEALPix NSIDE 64 (galactic coordinates in the original text; equatorial cells per amendment 1).
- Masks: |b| > 10, 20, 30, 40 deg; LMC disc centred (l, b) = (279.5, -36.5), radius 10 deg;
  SMC disc (302.8, -44.3), radius 3 deg. Cells where any template is undefined are dropped.

## Model

Poisson counts per cell p:  lambda_p = exp(a + sum_k c_k t_k,p) * (1 + d . n_p)
where n_p is the cell's unit vector, d the dipole vector (D = |d|), and each template t_k
is standardised (zero mean, unit spread) over the unmasked cells. Fitted jointly.

## Primary templates (fixed here)

1. dust: log10 SFD E(B-V) (Quaia's `map_dust`, converted to galactic cells)
2. stars: log10 Gaia stellar density (Quaia's `map_stars`)
3. scan: log10 of the mean `astrometric_matched_transits` of all DR4 candidates (G < 20.5)
   in each cell; cells with fewer than 5 candidates take the NSIDE 16 value.

## Primary number

D_clean for the primary model at |b| > 40 deg.

## Expected value

D_kin = [2 + x(1 + alpha)] v/c, v = 369.82 km/s. x measured from the DR4 CRF counts
(|b| > 30, last 0.5 mag below G = 20). alpha = 1.0 reference, band 0.5 to 1.5.

## How the answer will be read

- Excess removed:  D_clean <= D_kin(alpha = 1.5) + 2 sigma.
- Excess persists: D_clean >= 2 D_kin(alpha = 1.0) AND D_clean - 2 D_kin(alpha = 1.0) >= 3 sigma.
- Anything else:   inconclusive.

sigma is the Poisson (Fisher-matrix) error. It is known to be too small because quasars
cluster; mock skies in week 3 will widen it, so a "persists" reading stays provisional
until then.

## Checks that must pass before the DR4 number is read

- V1 (method check on Quaia): the same template fit, using Quaia's own templates
  (dust, stars, m10, unwise, unwisescan), at |b| > 40 agrees with the
  selection-function-weighted Quaia value within 1.5 sigma (errors combined).
- V2 (injection): D = 8e-3 hidden in template-modulated Poisson skies on the DR4
  |b| > 40 footprint is recovered with mean pull of the injected component within
  +-0.3 and 68% coverage between 0.60 and 0.76.

If a check fails, the DR4 number is still reported, flagged as unreliable.

## Robustness (reported, not used for the headline)

Masks 10/20/30; scan template from `phot_g_n_obs` instead of transits; adding Quaia's
DR3 depth map m10; adding squared templates; dust + stars only (no scan template).
Quality flags: change in D_clean and in blinded direction between the 30 and 40 deg masks.

## Blinding

DR4 directions stay rotated by the week-1 secret rotation (`week1/.blind_key.npy`).
They are unblinded only after gates G1-G3 of the plan pass.

## Not in this step

The colour (DSC) and variability (Vari-AGN) channels: week 3. Purity checks: week 4.

## Amendment 1 (23 December 2026, still before any real cleaned DR4 fit)

Cell frame changed from galactic to EQUATORIAL HEALPix cells (NSIDE 64, RING).

Why: a test on fake skies (known dust, star and scan effects plus a hidden dipole of
8e-3) showed that converting Quaia's maps, which are stored in equatorial cells, to
galactic cells shifts each value by about one cell. That blurs the dust map, the fit
under-corrects, and a false dipole of about 0.1 is left (cleaned D 92-133e-3 against a
true 8e-3), while Quaia's own correction recovered the truth. Working in equatorial cells
uses every map exactly as stored. Counts are binned from RA/Dec, the DR4 scan maps are
built in the same cells, masks use each cell's galactic latitude, and every fitted dipole
is rotated to galactic coordinates before it is reported. On the rebuilt fake sky, V1
passes (template fit 7.1, selection-function weighted 7.2, truth 8) and the cleaned DR4
dipole is 12.2 +- 3.6e-3 at |b| > 40 (truth 8).

Nothing else changes: same sample, masks, templates, model, primary number, checks and
reading rule.
