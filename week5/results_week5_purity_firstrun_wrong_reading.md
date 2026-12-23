# Week 5B: purity from SDSS spectra (gate G3)

IS_QSO_FINAL description in the file header: (none)

Value counts in the whole superset: -2: 3,095, 0: 517,410, 1: 919,374, 2: 736

Reading used: 1 = quasar; 0 = classification not definite (excluded); other values = not a quasar or questionable. Purity = N(1) / N(not 0). A variant counting 2 as quasar is also shown.

| sample (G<20, |b|>30) | sources | matched to SDSS | value counts among matched | purity | purity (2 counted as quasar) |
|---|---|---|---|---|---|
| clean (in Quaia) | 514,682 | 170,413 | -2: 31, 0: 779, 1: 169,595, 2: 8 | 1.000 | 1.000 |
| not in Quaia | 82,191 | 7,029 | -2: 14, 0: 308, 1: 6,707 | 0.998 | 0.998 |

**G3: PASS** (clean-sample purity 1.000; threshold 0.90).

Caveat: SDSS observed objects it targeted as quasars, so this is purity among targeted objects in the SDSS footprint, not a full-sky purity.
