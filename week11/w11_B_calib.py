"""WEEK 11 B - calibration dipoles between surveys (PREREG_week11.md B1-B3; tag prereg-week11).
Run:  ~/venvs/dipole/bin/python w11_B_calib.py > B_run.log 2>&1
Out:  results_week11_B.md / .json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.stats import chi2 as chi2d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from w11_common import load_samples, pairs, map_dipole, make_X, T_D, T_S, unitvec  # noqa: E402

W7 = os.path.join(HERE, "..", "week7")
SAMP = load_samples(["NVSS", "RACS-low", "RACS-mid1", "LoTSS-DR2", "CatWISE S21"])
OUT = {"ratio": {}, "colour": {}}
L = ["# Week 11 B: calibration dipoles between surveys", "", "Pre-registered in PREREG_week11.md (tag prereg-week11). "
     "Per-cell medians, monopole (+ dust and star templates for colours) + dipole, jackknife over NSIDE-4 regions, Hartlap "
     "factor in the chi2. Ratio dipoles in ln S (1e-3 = 0.1%); colour dipoles in mmag.", "",
     "## B1: flux-ratio dipoles", "", "| ratio | pairs | cells | amp (1e-3), (l, b) | along CMB (1e-3) | 3-vector chi2, p |",
     "|---|---|---|---|---|---|"]
for a, b in [("RACS-low", "NVSS"), ("NVSS", "LoTSS-DR2"), ("RACS-low", "LoTSS-DR2"), ("RACS-mid1", "LoTSS-DR2")]:
    P = pairs(SAMP[a]["src"][["ra", "dec", "S"]], SAMP[b]["src"][["ra", "dec", "S"]])
    keep = SAMP[a]["keep"] & SAMP[b]["keep"]
    if keep.sum() < 50 or len(P) < 1000:
        OUT["ratio"][f"{a}/{b}"] = {"pairs": int(len(P)), "cells": int(keep.sum()), "note": "too little overlap"}
        L.append(f"| {a} / {b} | {len(P):,} | {int(keep.sum())} | too little overlap | | |")
        continue
    rd = map_dipole(P.ra.values, P.dec.values, P.q.values, keep)
    rd["pairs"], rd["p"] = int(len(P)), float(chi2d.sf(rd["chi2"], 3))
    OUT["ratio"][f"{a}/{b}"] = rd
    L.append(f"| {a} / {b} | {len(P):,} | {rd['cells']} | {1e3 * rd['amp']:.1f}, ({rd['l']:.0f}, {rd['b']:.0f}) | "
             f"{1e3 * rd['par']:+.1f} +- {1e3 * rd['s_par']:.1f} | {rd['chi2']:.1f}, {rd['p']:.2g} |")
    print(L[-1], flush=True)

with fits.open(os.path.join(W7, "data", "catwise", "catwise_agns_masked_final_w1lt16p5_alpha.fits"), memmap=True) as h:
    t = h[1].data
    cw = pd.DataFrame({"ra": np.asarray(t["ra"], float), "dec": np.asarray(t["dec"], float), "b": np.asarray(t["b"], float),
                       "w1": np.asarray(t["w1"], float), "w2": np.asarray(t["w2"], float), "w12": np.asarray(t["w12"], float)})
cw = cw[(cw.w1 < 16.4) & (np.abs(cw.b) > 30)].reset_index(drop=True)
keep = SAMP["CatWISE S21"]["keep"]
Xc = make_X([T_D, T_S], keep)
with fits.open(os.path.join(HERE, "..", "week1", "data", "quaia", "quaia_G20.0.fits"), memmap=True) as h:
    t = h[1].data
    Q = pd.DataFrame({"ra": np.asarray(t["ra"], float), "dec": np.asarray(t["dec"], float), "g": np.asarray(t["phot_g_mean_mag"], float)})
tree = cKDTree(unitvec(Q.ra.values, Q.dec.values))
d, i = tree.query(unitvec(cw.ra.values, cw.dec.values), distance_upper_bound=np.radians(2 / 3600))
ok = np.isfinite(d)
M = cw[ok].reset_index(drop=True)
M["g"] = Q.g.values[i[ok]]
L += ["", "## B2: colour dipoles", "", "| colour | objects | cells | amp (mmag), (l, b) | along CMB (mmag) | 3-vector chi2, p |",
      "|---|---|---|---|---|---|"]
for lab, df, val in [("W1 - G", M, M.w1 - M.g), ("W2 - G", M, M.w2 - M.g), ("W1 - W2 (all CatWISE)", cw, cw.w12)]:
    rd = map_dipole(df.ra.values, df.dec.values, np.asarray(val), keep, Xextra=Xc, minn=20)
    rd["p"] = float(chi2d.sf(rd["chi2"], 3))
    OUT["colour"][lab] = rd
    L.append(f"| {lab} | {rd['objects']:,} | {rd['cells']} | {1e3 * rd['amp']:.2f}, ({rd['l']:.0f}, {rd['b']:.0f}) | "
             f"{1e3 * rd['par']:+.2f} +- {1e3 * rd['s_par']:.2f} | {rd['chi2']:.1f}, {rd['p']:.2g} |")
    print(L[-1], flush=True)
y = float(((cw.w12 >= 0.80) & (cw.w12 < 0.85)).mean() / 0.05)
x = 1.7
OUT["B3"] = {"y_per_mag": y, "x": x, "w12_min": float(cw.w12.min()), "coef_d1": -0.921 * x + y, "coef_d2": -y}
L += ["", f"## B3: CatWISE count sensitivity", "",
      f"- Fraction of CatWISE AGN per magnitude of W1 - W2 just above the cut (0.80-0.85): y = {y:.3f} per mag "
      f"(minimum W1 - W2 in the sample {cw.w12.min():.3f}).",
      f"- dN/N = ({-0.921 * x + y:+.3f}) d1 + ({-y:+.3f}) d2 for zero-point shifts d1 (W1), d2 (W2) in mag.", ""]
open(os.path.join(HERE, "results_week11_B.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week11_B.json"), "w"), indent=1, default=float)
print("Wrote results_week11_B.md/.json", flush=True)
