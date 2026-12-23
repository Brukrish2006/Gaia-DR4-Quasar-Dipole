# Week 3 pre-registration: where in the DR4 sample does the excess live?

Written 23 December 2026, before any dipole in this file was computed. Already seen: all
week-1 and week-2 results (DR4 CRF, G < 20, |b| > 40, L4 cleaning: D = 30.1 +- 3.0e-3,
about 5x the expectation; D/D_kin rising toward faint magnitudes; Quaia L4 12.8 +- 4.2),
and the channel overlap counts below (counts only, no dipoles).

## Why the plan changes

The research plan wanted disjoint channels (CRF-only / colour-only / variability-only).
In DR4 they overlap almost completely. G < 20, |b| > 40: CRF 444,424; colour-selected
(classlabel_dsc_joint = 'quasar') 331,817; variability-selected (vari_best_class_name =
'AGN') 406,258; all three 329,864; colour-only 232; variability-only 749. Colour-only and
variability-only are too small to measure a dipole.

Gaia-CRF4 (arXiv:2612.06165, Sect. 2) took candidates from Gaia-internal classifiers and
from cross-matches with many external quasar catalogues, followed by astrometric filtering.
Working hypothesis H_sel: the DR4 excess comes from the part of the selection that is not
Gaia-internal or not shared with Quaia (external-catalogue depth varies over the sky).

## Subsets (all: DR4 gaia_crf_source = true, DR4 G < 20.0)

Disjoint split by Gaia-internal confirmation:
- core:     colour = quasar AND variability = AGN
- partial:  exactly one of the two
- crf_only: neither (most likely external-catalogue or other-classifier entries)

Disjoint split by overlap with Quaia (positional match within 0.5 arcsec to Quaia
G < 20.5, Zenodo 10403370, the wider Quaia cut so magnitude scatter does not decide the split):
- in_quaia, not_in_quaia

## Method

- Cleaning: week-2 headline model L4 (B-splines + pairwise products of dust, stars,
  scan_transits), fitted jointly with the dipole, equatorial NSIDE 64 cells.
- Masks: |b| > 40 (primary) and |b| > 30; Magellanic discs as in week 2.
- Errors: delete-one jackknife over HEALPix NSIDE 4 regions (equatorial) that contain kept
  cells; this includes clustering and large-scale systematics. Quasi-Poisson errors are
  reported alongside. Decisions use the jackknife.
- Expected value per subset: D_kin = [2 + x(1 + alpha)] v/c with the subset's own x
  (|b| > 30, last 0.5 mag below the limit); alpha = 1 reference.
- Differences between the two members of a split: delta d = d1 - d2, covariance from the
  jackknife of delta d itself (same deleted region), chi^2 with 3 dof.
- Faint-end test: D / D_kin at G < 19.0, 19.5, 20.0 for core, in_quaia and not_in_quaia.
- A subset with fewer than 5,000 sources at |b| > 40 is not fitted; any split or test that
  needs it is reported as not tested.

## Decision rule (|b| > 40)

- H_sel SUPPORTED if the core's D / D_kin <= 2.5 (Quaia-like) AND at least one split
  (core vs crf_only, or in_quaia vs not_in_quaia) differs with p < 0.01.
- Excess in the Gaia-confirmed core if the core's D >= 4 D_kin AND D - 2.5 D_kin >= 3 sigma_jk.
- Otherwise INCONCLUSIVE.
Consistency of a split (plan hypothesis H3) means p > 0.01.

## Blinding

Directions stay rotated (week-1 key). The chi^2 tests do not depend on the rotation.
No component along the CMB direction is printed for DR4.
