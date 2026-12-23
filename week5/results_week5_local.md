# Week 5C: do the not-in-Quaia sources trace nearby structure?

Pre-registered in PREREG_week5.md (tag prereg-week5). G < 20, |b| > 30, equatorial NSIDE 16; all maps cleaned the same way. No dipole directions computed.

## C1 Redshifts from Gaia's galaxy classifier

| sample | sources | with a galaxy redshift | median z | share z < 0.3 |
|---|---|---|---|---|
| in Quaia | 514,682 | 542 (0.1%) | 0.219 | 0.85 |
| not in Quaia | 82,191 | 43,625 (53.1%) | 0.094 | 1.00 |

## C2 Correlation with the galaxy tracer (residual maps)

| sample | r | null mean +- sd (200 rotations) | p |
|---|---|---|---|
| in Quaia | -0.003 | -0.005 +- 0.020 | 0.925 |
| not in Quaia | +0.393 | +0.022 +- 0.040 | 0.005 |

Difference (not in Quaia minus in Quaia) = 9.8 null standard deviations.

## C3 Large-scale clustering

Power at l = 2-40, not in Quaia / in Quaia = 104.9.

## Decision (pre-registered)

**H_local SUPPORTED**

Caveat: the tracer comes from the same telescope; shared scanning effects would correlate with both samples, which is why the in-Quaia sample is the control.
