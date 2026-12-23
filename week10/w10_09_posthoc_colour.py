"""WEEK 10 post hoc P7 (NOT pre-registered; written 23 Dec 2026 22:41 IST after P5/P6).

P5 showed a radio survey's count dipole can come from a flux-scale dipole: counts change by x * (fractional flux
change). The same holds for CatWISE: a W1 zero-point dipole of dm magnitudes changes counts by 0.921 * x * dm
(x = 1.7), so CatWISE's excess along the CMB direction (+6.2e-3, C4) would need dm ~ 4 mmag. Gaia and WISE are
calibrated independently and a kinematic boost changes optical-minus-infrared colours of quasars by only
(alpha_opt - alpha_IR) * beta ~ 1e-3 mag at most, so a dipole in the W1 - G colour of the same quasars measures the
relative zero-point dipole of the two.
P7: Secrest+21 CatWISE AGN (W1 < 16.4) matched to Quaia G < 20 within 2 arcsec; per-cell median of W1 - G; fit of
monopole + dust (B-spline) + stars + dipole over |b| > 30 (weights = matches per cell); jackknife over NSIDE-4 regions.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import numpy as np
import healpy as hp
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from w10_lib import NP, NS, REG16, GB16, CMB_VEC, VEC16, R_CG, vec_to_lb, load_samples, unitvec, make_X, T_D, T_S, keep_of  # noqa

S = load_samples(["CatWISE S21"])["CatWISE S21"]
cw = S["src"]
with fits.open(os.path.join(HERE, "..", "week1", "data", "quaia", "quaia_G20.0.fits"), memmap=True) as h:
    t = h[1].data
    Q = pd.DataFrame({"ra": np.asarray(t["ra"], float), "dec": np.asarray(t["dec"], float),
                      "g": np.asarray(t["phot_g_mean_mag"], float)})
tree = cKDTree(unitvec(Q.ra.values, Q.dec.values))
d, i = tree.query(unitvec(cw.ra.values, cw.dec.values), distance_upper_bound=np.radians(2 / 3600))
ok = np.isfinite(d)
M = pd.DataFrame({"ra": cw.ra.values[ok], "dec": cw.dec.values[ok], "c": cw.w1.values[ok] - Q.g.values[i[ok]]})
pix = hp.ang2pix(NS, M.ra.values, M.dec.values, lonlat=True)
g = pd.DataFrame({"pix": pix, "c": M.c.values}).groupby("pix")
med, cnt = g.c.median(), g.c.size()
m = np.full(NP, np.nan)
w = np.zeros(NP)
m[med.index.values], w[cnt.index.values] = med.values, cnt.values
keep = S["keep"] & np.isfinite(m) & (w >= 20)
Xc = make_X([T_D, T_S], keep)


def fit(k):
    A = np.column_stack([np.ones(k.sum()), Xc[k], VEC16[k]])
    W = w[k]
    co = np.linalg.solve(A.T @ (A * W[:, None]), A.T @ (W * m[k]))
    return co[-3:]


dip = fit(keep)
regs = np.unique(REG16[keep])
arr = np.array([fit(keep & (REG16 != r)) for r in regs])
n = len(arr)
C = (n - 1) / n * (arr - arr.mean(0)).T @ (arr - arr.mean(0))
dg, Cg = R_CG @ dip, R_CG @ C @ R_CG.T
par, spar = float(dg @ CMB_VEC), float(np.sqrt(CMB_VEC @ Cg @ CMB_VEC))
l_, b_ = vec_to_lb(dg)
need = 6.2e-3 / (0.921 * 1.7)
OUT = {"note": "post hoc, not pre-registered", "matched": int(ok.sum()), "cells": int(keep.sum()),
       "median_colour": float(np.median(M.c)), "dipole_mag": dg.tolist(), "amp_mag": float(np.linalg.norm(dg)), "l": l_, "b": b_,
       "par_cmb_mag": par, "s_par_cmb_mag": spar, "needed_W1_zero_point_dipole_mag": need,
       "implied_count_dipole_par": float(-0.921 * 1.7 * par), "s_implied": float(0.921 * 1.7 * spar)}
L = ["# Week 10 post hoc P7: W1 - G colour dipole of the same quasars (not pre-registered)", "",
     f"- CatWISE AGN matched to Quaia G < 20 (2 arcsec): {ok.sum():,}; cells used: {keep.sum()}; median W1 - G = {np.median(M.c):.3f} mag.",
     f"- Colour dipole: {1e3 * np.linalg.norm(dg):.2f} mmag towards ({l_:.0f}, {b_:.0f}); along the CMB direction "
     f"{1e3 * par:+.2f} +- {1e3 * spar:.2f} mmag.",
     f"- CatWISE's excess along the CMB direction (+6.2e-3) would need a W1 zero-point dipole of {1e3 * need:.1f} mmag "
     f"(brighter W1 towards the CMB direction = a negative W1 - G dipole there, if Gaia's is flat).",
     f"- The measured colour dipole, read as a W1 zero-point dipole, would change CatWISE's count dipole along the CMB "
     f"direction by {1e3 * OUT['implied_count_dipole_par']:+.1f} +- {1e3 * OUT['s_implied']:.1f} e-3.", ""]
open(os.path.join(HERE, "results_week10_posthoc_colour.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week10_posthoc_colour.json"), "w"), indent=1)
print("\n".join(L))
