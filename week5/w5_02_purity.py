"""WEEK 5, STEP 2 - purity of the clean sample from SDSS spectra, gate G3 (PREREG part B).

Matches DR4 CRF sources (G < 20, |b| > 30) within 1 arcsec to SDSS DR16Q Superset v3
(every SDSS-IV/eBOSS object targeted as a quasar, with its final classification).
Prints the classification column's own description and value counts first, so the code
meanings are on record, then computes purity for the clean sample (in Quaia) and for
the not-in-Quaia sources.

Run:  ~/venvs/dipole/bin/python w5_02_purity.py
Out:  results_week5_purity.md
"""
import os
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree

SUPERSET = os.path.join("data", "DR16Q_Superset_v3.fits")
MATCH_ARCSEC = 1.0
assert os.path.getsize(SUPERSET) == 2482200000, "superset download not complete"


def unitvec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


with fits.open(SUPERSET, memmap=True) as h:
    hdr = h[1].header
    names = h[1].columns.names
    desc = {}
    for i, nm in enumerate(names, start=1):
        for key in (f"TCOMM{i}", f"TDESC{i}"):
            if key in hdr:
                desc[nm] = str(hdr[key])
    t = h[1].data
    ra, dec = np.asarray(t["RA"], float), np.asarray(t["DEC"], float)
    isq = np.asarray(t["IS_QSO_FINAL"], int)
    cls = np.asarray(t["CLASS_PERSON"], int) if "CLASS_PERSON" in names else None
print("IS_QSO_FINAL description in file:", desc.get("IS_QSO_FINAL", "(none in header)"), flush=True)
vals, cnts = np.unique(isq, return_counts=True)
print("IS_QSO_FINAL values in the whole superset:", dict(zip(vals.tolist(), cnts.tolist())), flush=True)

d = pd.read_csv(os.path.join("..", "week4", "data", "dr4_crf_matched.csv.gz"),
                usecols=["ra", "dec", "b", "phot_g_mean_mag", "in_quaia"])
d = d[(d.phot_g_mean_mag < 20.0) & (d.b.abs() > 30)].reset_index(drop=True)
tree = cKDTree(unitvec(ra, dec))
dist, idx = tree.query(unitvec(d.ra.values, d.dec.values), k=1,
                       distance_upper_bound=np.radians(MATCH_ARCSEC / 3600) * 1.0001)
m = np.isfinite(dist)
d["isq"] = np.where(m, isq[np.minimum(idx, len(isq) - 1)], -99)

L = ["# Week 5B: purity from SDSS spectra (gate G3)", "",
     f"IS_QSO_FINAL description in the file header: {desc.get('IS_QSO_FINAL', '(none)')}", "",
     "Value counts in the whole superset: " + ", ".join(f"{v}: {c:,}" for v, c in zip(vals, cnts)), "",
     "Reading used (VizieR VII/289 ReadMe: 'Flag indicating quasars included in final catalog (1=QSO; "
     "2=questionable)'): 1 = quasar in the final DR16Q catalogue; 2 = questionable; any other value = not in the "
     "quasar catalogue. Purity = N(1) / N(matched). A variant counting 2 as quasar is also shown. "
     "(The first run of this script wrongly excluded value 0 as 'not definite'; corrected the same day.)", "",
     "| sample (G<20, |b|>30) | sources | matched to SDSS | value counts among matched | purity | purity (2 counted as quasar) |",
     "|---|---|---|---|---|---|"]
res = {}
for nm, sel in [("clean (in Quaia)", d.in_quaia.astype(bool)), ("not in Quaia", ~d.in_quaia.astype(bool))]:
    s = d[sel & m]
    v, c = np.unique(s.isq, return_counts=True)
    pur = (s.isq == 1).sum() / max(len(s), 1)
    pur2 = s.isq.isin([1, 2]).sum() / max(len(s), 1)
    res[nm] = (pur, pur2, len(s))
    L.append(f"| {nm} | {int(sel.sum()):,} | {len(s):,} | " + ", ".join(f"{a}: {b:,}" for a, b in zip(v, c))
             + f" | {pur:.3f} | {pur2:.3f} |")
    print(f"{nm}: {int(sel.sum()):,} sources, {len(s):,} matched; purity {pur:.3f} (with 2: {pur2:.3f})", flush=True)
g3 = res["clean (in Quaia)"][0] >= 0.90
L += ["", f"**G3: {'PASS' if g3 else 'FAIL'}** (clean-sample purity {res['clean (in Quaia)'][0]:.3f}; threshold 0.90).", "",
      "Caveat: SDSS observed objects it targeted as quasars, so this is purity among targeted objects in the SDSS "
      "footprint, not a full-sky purity."]
with open("results_week5_purity.md", "w") as f:
    f.write("\n".join(L) + "\n")
print(f"G3: {'PASS' if g3 else 'FAIL'}; wrote results_week5_purity.md", flush=True)
