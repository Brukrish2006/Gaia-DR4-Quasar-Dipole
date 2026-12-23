# Week 5B: purity from SDSS spectra (gate G3)

IS_QSO_FINAL description in the file header: (none)

Value counts in the whole superset: -2: 3,095, 0: 517,410, 1: 919,374, 2: 736

Reading used (VizieR VII/289 ReadMe: 'Flag indicating quasars included in final catalog (1=QSO; 2=questionable)'): 1 = quasar in the final DR16Q catalogue; 2 = questionable; any other value = not in the quasar catalogue. Purity = N(1) / N(matched). A variant counting 2 as quasar is also shown. (The first run of this script wrongly excluded value 0 as 'not definite'; corrected the same day.)

| sample (G<20, |b|>30) | sources | matched to SDSS | value counts among matched | purity | purity (2 counted as quasar) |
|---|---|---|---|---|---|
| clean (in Quaia) | 514,682 | 170,413 | -2: 31, 0: 779, 1: 169,595, 2: 8 | 0.995 | 0.995 |
| not in Quaia | 82,191 | 7,029 | -2: 14, 0: 308, 1: 6,707 | 0.954 | 0.954 |

**G3: PASS** (clean-sample purity 0.995; threshold 0.90).

Caveat: SDSS observed objects it targeted as quasars, so this is purity among targeted objects in the SDSS footprint, not a full-sky purity.
