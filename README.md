# The cosmic dipole with Gaia DR4 quasars (an Ellis–Baldwin test)

Our motion through the universe should make distant sources slightly more common in the direction we travel. Several surveys find that this number-count dipole is two to four times larger than our motion predicts, which would be a problem for the standard cosmological model. This repository holds the code, pre-registrations, results and research note of a student project that tested the claim with *Gaia* Data Release 4 (December 2026), alongside CatWISE, NVSS, RACS and LoTSS.

**Report:** [`report/dipole_report.pdf`](report/dipole_report.pdf) (8 pages, with methods, figures, tables and references; not peer reviewed).

## Results in brief

- **Gaia DR4 alone.** 734,538 Gaia-CRF4 quasars with G < 20 that the Quaia catalogue also contains give a dipole of (12.1 ± 6.5) × 10⁻³ towards (l, b) = (209°, 69°) at |b| > 40°. Its component along the CMB direction is 1.7 ± 1.7 times the motion-only value. The direction was blinded and every choice was pre-registered, but Gaia alone cannot tell motion only from a twofold excess.
- **DR4's full quasar-candidate list is contaminated.** 82,191 galaxy-like sources that follow nearby large-scale structure make it far more lopsided. They need removing before the list is used for cosmology.
- **Local-structure test.** Correlating each survey's residual map with Gaia's galaxy map finds no leakage in CatWISE, but a 5–6σ link in NVSS, RACS-low and RACS-mid1. It explains part of the radio excess, not most of it.
- **RACS-mid's outsized dipole is instrumental.** It comes from the varying resolution of the native catalogue. The 25″ common-resolution catalogue agrees with NVSS on the same sky (+4.2 ± 3.1 against +21.5 ± 4.3 × 10⁻³ on identical cells).
- **The excess is the size of the disagreement between surveys.** Pairs of surveys observing identical sky disagree in count dipole by about 1.4 × 10⁻² per component. With that measured scatter allowed for, the pre-registered final joint fit of NVSS, RACS-low, LoTSS-DR2, CatWISE and Gaia DR4 finds no excess over our motion (p = 0.80; speed 998 ± 725 km/s, 1.0σ above Planck's aberration speed).

**Conclusion.** The counts are consistent with an isotropic universe plus our motion. A real matter dipole of about 1 × 10⁻² can be neither claimed nor excluded: the limit is survey calibration, not statistics. The project ends as a careful null result and a set of methods, so it is kept here as an open project rather than sent to a journal.

![Surveys of the same sky disagree (a), and with that scatter included the joint fit finds no excess (b)](report/figs/fig2_calibration.png)

## How it was run

The analysis followed the stages of a 10-week plan, labelled `week1` to `week12`. They ran over a few days in December 2026, with the timestamps below. Before each stage, its tests, cuts and decision rules were written into a `PREREG_*.md` file and committed with a git tag; results were committed afterwards "as run". The Gaia dipole direction was hidden by a secret random rotation until the validity gates passed (tag `unblind`). Steps added after seeing results are labelled post hoc or exploratory in the results files and in the note.

The repository starts on 23 December with week 1 already run. The original plan (hypotheses H1–H5, gates G1–G3) was written on 21 December but never committed, so it carries no timestamp here.

| Folder | What it does | Pre-registration | Tag, commit and time (IST, 23 Dec 2026) |
| --- | --- | --- | --- |
| `week1/` | Downloads Quaia and the DR4 quasar candidates; quick-look dipole, direction blinded | – | – |
| `week2/` | Cleaning templates, Poisson dipole fit, rigidity and absorption tests on fake skies | `PREREG_week2_cleaning.md` (+ 2 amendments) | `prereg-week2` a713300 09:56; `-amend1` 1b92da7 10:01; `-amend2` 3940c0d 10:31 |
| `week3/` | Dipole in subsets by DR4 selection channel | `PREREG_week3_channels.md` | `prereg-week3` 6f2b2e7 10:48 |
| `week4/` | Clean sample, contamination study, clustered mocks, gates | `PREREG_week4_clean_sample.md` | `prereg-week4` db64ed1 11:03 |
| `week5/` | Error calibration (gate G2), purity (G3), local-structure test | `PREREG_week5.md` | `prereg-week5` 34e9d26 11:42 |
| `week6/` | Unblinding | rules fixed in week 4 | `unblind` 7538dda 12:31 |
| `week7/` | Error battery, redshift slices, CatWISE leakage, cross-survey readings | `PREREG_week7.md` | `prereg-week7` e0402fa 12:51 |
| `week8/` | RACS-low replication, one-pipeline cross-survey fit, summary figure | `PREREG_week8.md` | `prereg-week8` fa59c63 13:47 |
| `week9/` | Radio positional test, LoTSS-DR2 and RACS-mid1, joint multi-Poisson fit | `PREREG_week9.md` | `prereg-week9` 171406b 21:35 |
| `week10/` | RACS-mid1 checks, redshift response at bin edges (SDSS), cause hunt, post hoc checks | `PREREG_week10.md` | `prereg-week10` 28c8c00 22:19 |
| `week11/` | RACS-high and scaled RACS-mid, flux-ratio and colour calibration bounds, DESI DR1 redshift dipole, calibration-marginalised fit | `PREREG_week11.md` | `prereg-week11` ffee041 23:25 |
| `week12/` | Mock errors for every survey, RACS-mid resolution test, calibration scatter from identical sky, final joint fit | `PREREG_week12.md` | `prereg-week12` 98ca79e 23:54 |
| `report/` | Report (PDF and LaTeX source), `make_figures.py`, figures | | |

Each stage's results are in `results_week*.md` (readable) and `results_week*.json` (numbers); weeks 10–12 also have a `results_week*_summary.md`.

## Reproducing

Requirements: Python 3 and

```
pip install -r requirements.txt
```

Run each script from inside its own week folder, weeks in order: later stages read the data and templates that earlier ones saved. Downloads go into a `data/` folder in each week, which git ignores, so nothing large is stored here. Several steps take hours; the runs used a multi-core Linux machine.

The blinding key (`week1/.blind_key.npy`) is not published. Week 1 makes a new random key the first time it runs, so the blinded directions of weeks 1–5 will differ from the committed ones. Amplitudes, and every result from the unblinding on, do not depend on it.

All inputs are public:

| Data | Where | Used from |
| --- | --- | --- |
| Gaia DR4 `qso_candidates` and `gaia_source`; galaxy candidates | Gaia ESA archive TAP (anonymous; `week1/gaiatap.py` splits slow queries) | weeks 1 and 5 |
| Quaia (G < 20) and its selection function | [Zenodo 10403370](https://doi.org/10.5281/zenodo.10403370) | week 1 |
| SDSS DR16Q superset | SDSS / VizieR | week 5 |
| CatWISE AGN of Secrest et al. (2021, 2022), NVSS and RACS-low DR1 | [Zenodo 8303800](https://zenodo.org/record/8303800), [Zenodo 6784602](https://zenodo.org/records/6784602) | weeks 7–8 |
| RACS-mid1 without brightness scaling, and its RMS map | data links of [cracking-into-racs-i](https://github.com/o-oayda/cracking-into-racs-i) (Oayda et al. 2026) | week 9 |
| LoTSS-DR2 | [lofar-surveys.org](https://lofar-surveys.org) | week 9 |
| Haslam 408 MHz map (Remazeilles et al. 2015) | NASA LAMBDA | week 10 |
| RACS-mid (scaled), RACS-high, RACS-mid 25″ | CASDA TAP: `AS110.racs_mid_sources_v01`, `AS110.racs_high_sources_v01`, `AS110.racs_mid_25arcsec_sources_v01` | weeks 11–12 |
| DESI DR1 quasar clustering catalogues, LSS v1.5 | [data.desi.lbl.gov](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/) | week 11 |

## Open ends

- Refit with the best-estimate calibration widths (13.9 and 8.1 × 10⁻³) instead of the cautious 84th-percentile ones, and with correlations between survey pairs.
- Find why NVSS, RACS-low and RACS-high still disagree on identical cells.
- A DESI redshift-dipole estimator that DESI's targeting cannot bias, run on the full DESI quasar sample once it is public.

## Licence and citation

Code and text are released under the MIT licence ([`LICENSE`](LICENSE)). To cite this work, see [`CITATION.cff`](CITATION.cff).
