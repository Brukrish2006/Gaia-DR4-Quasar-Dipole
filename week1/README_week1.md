# Week 1: count the old rain, test the counter, collect the new rain

Plain-language goal for the week: before trusting anything Gaia DR4 says, you show that your
code gets the published answer on the old Gaia DR3 quasar catalogue (Quaia), that it finds a
dipole when one is hidden in a fake sky, and you download DR4 without peeking at the direction.

By Friday you should have:
1. a list of the real DR4 column names for the three selection channels,
2. the Quaia catalogue and its selection-function map on disk,
3. the full DR4 quasar-candidate download (G < 20.5) on disk,
4. sky maps and a first "dipole vs mask" plot for Quaia, and blinded amplitudes for DR4,
5. one notebook page saying what you saw.

## Day 0 (15 minutes): freeze the plan

The plan says to freeze the pre-registration before touching data (week 0). Easiest version:
put `research_report_and_plan.md` in a git repository, commit it, and tag it
(`git tag prereg-v1`), or upload it to Zenodo as a draft. The point is a dated record that the
hypotheses H1-H5 and the gates G1-G3 were fixed before you saw DR4 results. The DR4 direction
stays blinded in the code anyway, but the frozen plan is what a referee will ask about.

## Setup (once, on Harshaa)

```
pip install --user numpy pandas scipy matplotlib healpy astropy pyvo
```
Keep `safeio.py` (your helper from the rotation project) in the same folder as the scripts.

## The four steps

| step | command | time | what you get |
|---|---|---|---|
| 0 | `python3 w1_00_schema.py` | ~1 min | `schema_dr4.txt`, `channels_dr4.txt`: real column names |
| 1 | `python3 w1_01_get_quaia.py` | a few min | `data/quaia/` (~100 MB) |
| 2 | `python3 w1_02_fetch_dr4.py --test`, then the background command at the top of that file | 1 min, then ~3 hours | `data/dr4/chunk_000..191.csv.gz` |
| 3 | `python3 w1_03_dipole_quicklook.py` | ~1 min | `results_week1.md`, `fig_*.png` |

Step 3 works on Quaia as soon as step 1 is done. Run it again when the DR4 download finishes.
Every step is safe to re-run: finished files are skipped.

After step 0, read `channels_dr4.txt`. If any channel says NONE FOUND, the DR4 table uses a
different name. Look in `schema_dr4.txt` and fix the pattern before step 2.

## What to look at, and what "good" looks like

- `fig_quaia_counts.png`: a dark band along the Milky Way (dust and crowding hide quasars),
  maybe faint stripes from Gaia's scanning. These are the "smudges on the window".
- `fig_quaia_dipole_vs_mask.png`: the lopsidedness D for masks |b| > 10, 20, 30 and 40 degrees.
  Mittal, Oayda & Lewis (2024) report D = 11 (+6/-5) x 10^-3 for |b| > 40 degrees, against
  about 8 x 10^-3 expected from our motion. Their smaller masks give larger values. If your 40
  degree point lands within their error bar, that is a first look at gate G1. The full G1 test
  needs the dust/star templates (week 2).
- The DR4 download comes in 192 sky pieces because the archive allows anonymous users only
  60 seconds of computing per job; a piece that still runs out of time is split in half.
- The injection line in `results_week1.md` ("fake skies with a hidden dipole"): bias near 0,
  pull width near 1, 68% coverage near 0.68. If not, the fitting code is wrong. Stop and fix it.
- DR4: amplitudes per mask, and directions rotated by a secret random rotation. You can compare
  blinded directions between masks and samples, but not with the CMB. Do not open
  `.blind_key.npy`, and do not smooth the DR4 map on large scales, until the gates pass.
  "All candidates" includes many stars, so expect odd numbers there. Purity is week 4.

## Honest limits of this quick look

- Errors are Poisson only. Quasars cluster, so real errors are bigger. Proper errors come
  from mock skies in week 3 (gate G2).
- The expected D uses a guessed spectral index (alpha = 0.5, 1.0, 1.5). Measuring alpha from
  colours is week 2.
- The Magellanic Cloud cut-outs are approximate circles.
- The script reads the Quaia selection-function map in whichever frame (equatorial or
  galactic) matches the counts better, and prints which one it chose. Check that line.

## Already checked before you got this

The dipole fitter was tested on 300 fake skies with a known dipole: no bias in any of the
three directions (mean pulls within 0.07 sigma, widths 0.97 to 1.02). The download script
was tested against a fake archive, including splitting a piece of sky when a job times out
and resuming after a stop. None of the scripts has talked to the real Gaia archive yet,
because the machine they were written on can't reach it.

## Notebook page for Friday (fill in)

- DR4 channel columns found:
- Number of DR4 candidates with G < 20.0 / 20.5:
- Quaia D at |b| > 10 / 20 / 30 / 40, without and with the selection function:
- Does the 40 degree value sit inside Mittal's error bar?
- Injection test: bias, pull width, coverage:
- What the DR4 count map looks like (stripes? holes? where?):
- Anything surprising:
