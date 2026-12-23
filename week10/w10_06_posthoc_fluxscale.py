"""WEEK 10 post hoc P5 (NOT pre-registered; written 23 Dec 2026 22:35 IST after P4).

P4: on identical sky, at almost the same frequency and with the same 15 mJy cut, RACS-mid1's count dipole exceeds
NVSS's by 15.6 +- 3.5 e-3 along the CMB direction. A cosmological dipole cannot do that. A large-scale flux-scale
pattern in one survey can: if fluxes are high by a fraction eps(n) in direction n, counts rise by x eps(n).
A kinematic boost multiplies a power-law source's flux by the same factor at both frequencies, so flux RATIOS of the
same sources have no kinematic dipole; any dipole in a ratio map is instrumental.

P5: match sources between surveys (10 arcsec, isolated: no second source within 45 arcsec in either catalogue),
take per-cell medians of ln(S_A / S_B) for pairs with geometric-mean flux >= 25 mJy, fit monopole + dipole over the
common |b| > 30 sky (weights = number of pairs), jackknife over NSIDE-4 regions. Prediction for the count-dipole
difference A - B: x * (ratio dipole). Pairs: RACS-mid1/NVSS, RACS-low/NVSS, RACS-mid1/RACS-low.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import numpy as np
import healpy as hp
import pandas as pd
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from w10_lib import NP, NS, REG16, GB16, CMB_VEC, VEC16, R_CG, vec_to_lb, load_samples, unitvec  # noqa: E402

SAMP = load_samples(["NVSS", "RACS-low", "RACS-mid1"])
CAT = {n: SAMP[n]["src"][["ra", "dec", "S"]].reset_index(drop=True) for n in SAMP}
X = {n: SAMP[n].get("x", None) for n in SAMP}
X["NVSS"], X["RACS-low"] = 0.74, 0.72


def isolated(df, rad=45.0):
    t = cKDTree(unitvec(df.ra.values, df.dec.values))
    n = t.query_ball_point(unitvec(df.ra.values, df.dec.values), np.radians(rad / 3600), return_length=True)
    return n == 1


def pairs(a, b):
    A, B = CAT[a][isolated(CAT[a])].reset_index(drop=True), CAT[b][isolated(CAT[b])].reset_index(drop=True)
    t = cKDTree(unitvec(B.ra.values, B.dec.values))
    d, i = t.query(unitvec(A.ra.values, A.dec.values), distance_upper_bound=np.radians(10 / 3600))
    ok = np.isfinite(d)
    P = pd.DataFrame({"ra": A.ra.values[ok], "dec": A.dec.values[ok], "Sa": A.S.values[ok], "Sb": B.S.values[i[ok]]})
    P = P[np.sqrt(P.Sa * P.Sb) >= 25].reset_index(drop=True)
    P["q"] = np.log(P.Sa / P.Sb)
    return P


def ratio_dipole(P, keep):
    pix = hp.ang2pix(NS, P.ra.values, P.dec.values, lonlat=True)
    g = pd.DataFrame({"pix": pix, "q": P.q.values}).groupby("pix")
    med, cnt = g.q.median(), g.q.size()
    m = np.full(NP, np.nan)
    w = np.zeros(NP)
    m[med.index.values], w[cnt.index.values] = med.values, cnt.values
    k = keep & np.isfinite(m) & (w >= 10)

    def fit(kk):
        A = np.column_stack([np.ones(kk.sum()), VEC16[kk]])
        W = w[kk]
        co = np.linalg.solve(A.T @ (A * W[:, None]), A.T @ (W * m[kk]))
        return co
    co = fit(k)
    regs = np.unique(REG16[k])
    arr = np.array([fit(k & (REG16 != r))[1:] for r in regs])
    n = len(arr)
    C = (n - 1) / n * (arr - arr.mean(0)).T @ (arr - arr.mean(0))
    dg = R_CG @ co[1:]
    Cg = R_CG @ C @ R_CG.T
    return co[0], dg, Cg, int(k.sum()), int(w[k].sum())


OUT = {"note": "post hoc, not pre-registered"}
P4 = json.load(open(os.path.join(HERE, "results_week10_posthoc_samesky.json")))
L = ["# Week 10 post hoc P5: flux-scale dipoles between radio surveys (not pre-registered)", "",
     "Ratio of the same sources' fluxes, ln(S_A/S_B), per-cell medians, monopole + dipole fit over the common "
     "|b| > 30 sky, jackknife errors. Prediction for the count-dipole difference A - B on the CMB direction = "
     "x_A * (ratio dipole on the CMB direction).", "",
     "| A / B | pairs | cells | median ratio | ratio dipole: amp, (l, b) | on CMB dir | predicted count difference (CMB dir) | measured (P4, own cleaning) |",
     "|---|---|---|---|---|---|---|---|"]
for a, b in [("RACS-mid1", "NVSS"), ("RACS-low", "NVSS"), ("RACS-mid1", "RACS-low")]:
    P = pairs(a, b)
    keep = SAMP[a]["keep"] & SAMP[b]["keep"]
    mono, dg, Cg, nc, npair = ratio_dipole(P, keep)
    amp = float(np.linalg.norm(dg))
    l_, b_ = vec_to_lb(dg)
    par, spar = float(dg @ CMB_VEC), float(np.sqrt(CMB_VEC @ Cg @ CMB_VEC))
    xa = X[a]
    pred, spred = xa * par, xa * spar
    meas = P4.get(f"{a} - {b} | own") or P4.get(f"{b} - {a} | own")
    sign = 1 if f"{a} - {b} | own" in P4 else -1
    mtxt = f"{1e3 * sign * meas['diff_par']:+.1f} +- {1e3 * meas['s_diff_par']:.1f}" if meas else "n/a"
    OUT[f"{a}/{b}"] = {"pairs": npair, "cells": nc, "median_ln_ratio": float(np.median(P.q)), "mono": float(mono),
                       "dip": dg.tolist(), "amp": amp, "l": l_, "b": b_, "par": par, "s_par": spar,
                       "pred_count_diff_par": pred, "s_pred": spred, "x_a": xa,
                       "measured_count_diff_par": (sign * meas["diff_par"]) if meas else None}
    L.append(f"| {a} / {b} | {npair:,} | {nc} | {np.exp(np.median(P.q)):.3f} | {1e3 * amp:.1f}e-3, ({l_:.0f}, {b_:.0f}) | "
             f"{1e3 * par:+.1f} +- {1e3 * spar:.1f} | {1e3 * pred:+.1f} +- {1e3 * spred:.1f} | {mtxt} |")
open(os.path.join(HERE, "results_week10_posthoc_fluxscale.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week10_posthoc_fluxscale.json"), "w"), indent=1)
print("\n".join(L))
