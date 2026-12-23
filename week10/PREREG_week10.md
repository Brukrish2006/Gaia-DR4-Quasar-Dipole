# Week 10 pre-registration: RACS-mid1 survey checks, the bin-edge response, and a hunt for the cause of the excess

Written 23 Dec 2026 (about 22:25 IST), before any week-10 computation. Tagged `prereg-week10` on Harshaa.
Common choices are those of week 9 (PREREG_week9.md) unless stated: NSIDE-16 equatorial cells, |b| > 30, LMC/SMC
discs removed, 80% footprint rule, delete-one jackknife over NSIDE-4 regions (x 1.70 for Gaia only).
"Raw" cleaning = the week-9 templates of each survey (no Gaia galaxy template).

Honesty note: part B uses the week-7 Quaia redshift bins, whose dipoles were already seen. What is new and fixed here
is the correction to the kinematic expectation and the form of the fit. The 6-bin variant has not been looked at.

## A. RACS-mid1: problems in the survey itself

Single-survey fit of RACS-mid1 (15-1000 mJy total flux, Dec < 49, raw = dust + log RMS map, K = 2 + 1.75 x).

| Run | Change |
|---|---|
| A0 | baseline (week 9 B: CMB component 27.1 +- 6.1, R = 6.1) |
| A1 | + per-cell median PSF_Maj (log) |
| A2 | + per-cell median ALT (elevation at observation) |
| A3 | + per-cell median Scan_start_MJD (observing epoch) |
| A4 | + per-cell median Tile_centre_sep |
| A5 | A1 to A4 together |
| A6 | only sources with Tile_centre_sep < 2.0 deg; footprint = NSIDE-1024 pixels within 2.0 deg of a tile centre (tile centres fitted per Tile_ID by least squares from its sources' positions and Tile_centre_sep) |
| A7 | Dec < +30 only |
| A8 | flux cuts 20, 30 and 50 mJy (x and K recomputed for each cut) |

Each added template enters through the same B-spline + pairwise-product design as the others.

**Rules.**
- "Survey systematic found" if any of A1-A7 lowers the CMB component by more than 1.5 sigma of A0 (to below 17.9e-3).
- "RACS-mid1 excess explained" if it then lies within 2 sigma of D_kin (4.4e-3).
- Joint-fit rerun JA: the week-9 primary set and joint fit with RACS-mid1 cleaned as in A5, whatever A1-A7 show.

## B. Bin-edge response of Quaia's redshifts, and R2a against R2b in redshift slices

**B1. Spec-z match.** SDSS DR16Q superset, IS_QSO_FINAL = 1 and Z > 0, matched to Quaia G < 20 within 1 arcsec.

**B2. Response.**
- m(z) = mean Quaia redshift at fixed spectroscopic z.
- m'(z) = local linear regression slope of z_quaia on z_spec within +-0.15 of z (catastrophic errors included).
- Each bin edge z_e gets a factor c_e = < (1 + z_spec) m'(z_spec) > / (1 + z_e), averaged over matched sources with
  |z_quaia - z_e| < 0.05.
- Errors on c_e: 200 bootstrap resamples of the matched sources.

**B3. Corrected edge term.**

    E_b,eff = [c_2 (1+z2) n(z2) - c_1 (1+z1) n(z1)] / N_b
    K_b = 2 + 2 x_b + E_b,eff          (alpha = 1, as week 7)

The uncorrected version (c = 1) is reported beside it.

**B4. Slice fits.**
- Quaia G < 20, |b| > 30, the week-7 pipeline: NSIDE 64, L4 cleaning; jackknife joint across bins, x 1.70.
- Full 3-vector dipoles d_b per bin; GLS with the joint jackknife covariance and the Hartlap factor.
- Models:
  - S0: d_b = K_b beta n_CMB
  - Sa (R2a): d_b = K_b (beta n_CMB + dv)
  - Sb (R2b): d_b = K_b beta n_CMB + r
  - Sab: both
- Primary binning: the four week-7 equal-count bins (edges 0.97, 1.45, 1.99). Secondary: six equal-count bins.
- **Rule:** R2a favoured if chi2(Sb) - chi2(Sa) > 4; R2b favoured if < -4; otherwise not distinguished.
- Out of sample: Sa with dv fixed at the week-9 primary raw M2 value, and Sb with r fixed at its M3 value. Report
  chi2 and p for each.

## C. Hunting the cause

**C1. Depth.**
- Per-bin excess r_b = d_b - K_b beta n_CMB (B4 primary bins), projected on n_CMB and on the week-9 M3 direction
  (l, b) = (218, 11).
- "Not from structure at z < 1" if the top bin (z > 1.99) projection on the M3 direction is above 2 sigma and
  consistent with the lowest bin.
- Also reported: the share of matched top-bin sources with z_spec < 1.

**C2. Galactic latitude.**
- Joint fit (week-9 primary set, raw) with |b| > 40 for every survey.
- The difference in r from |b| > 30 gets a jackknife over the |b| > 30 regions.
- "Galactic residual indicated" if |r| falls by more than 2 sigma of the difference.

**C3. Synchrotron foreground.**
- Add log T_408 (Haslam map, Remazeilles et al. 2015 destriped and desourced; Galactic NSIDE 512 -> equatorial
  NSIDE 16) to the cleaning of all four radio surveys in the joint fit.
- "Indicated" if r moves by more than 1 sigma.

**C4. One common excess or survey-dependent?**
- Per-survey dipoles d_i: single-survey Poisson fits with raw cleaning, joint jackknife with the same region dropped
  everywhere, giving a 15-vector for the primary set.
- GLS fits of R2a (d_i = K_i (beta n_CMB + dv)), R2b (d_i = K_i beta n_CMB + r) and both, with Hartlap-corrected
  goodness of fit, plus leave-one-survey-out r.
- "Survey-dependent excess (points to systematics)" if even the best of these has p < 0.01.

**C5. Flux-cut dependence.**
- NVSS, RACS-low and RACS-mid1 at 15, 20, 30 and 50 mJy.
- Excess e(S) = CMB component - K(S) beta, with jackknife covariance of the differences e(S) - e(15).
- "Threshold systematic indicated" if constancy gives p < 0.01 and e falls with S.

**C6. Convergence.** The week-9 M3 joint fit reported "not converged" from BFGS although its likelihood was sensible.
Refit M3 (primary, raw) from 5 random starts within +-20e-3. Report the spread of -lnL and r.

## Reporting

Every run above is reported, including those that change nothing. A summary table lists each candidate cause, its
test and the verdict.
