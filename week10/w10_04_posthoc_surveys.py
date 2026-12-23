"""WEEK 10 post hoc (NOT pre-registered; written 23 Dec 2026 22:32 IST after reading C4 and C5).

Why: C4's best model fitted at p = 0.011, just above the pre-registered 0.01 line, and leaving out RACS-mid1 alone
raised the fit to p = 0.37. NVSS and RACS-mid1 observe at almost the same frequency (1.4 and 1.37 GHz) with the same
flux cut, so any cosmological dipole should be nearly the same in both. In C5 all three radio surveys' excesses rose
with the flux cut. These checks quantify those observations. They are diagnostics, not tests of the pre-registered
rules, and are labelled so in the note.

P1 leave-one-out significance of r and model fit (none / R2a / R2b) for every subset of the primary set;
P2 pairwise differences of excess vectors between radio surveys (NVSS, RACS-low, RACS-mid1), with the joint jackknife;
P3 a common slope of the radio excess against log flux cut (NVSS, RACS-low, RACS-mid1, each with its own intercept).
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import itertools
import numpy as np
import healpy as hp
from scipy.stats import chi2 as chi2d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from w10_lib import (NP, NS, BETA, CMB_VEC, vec_to_lb, load_samples, restrict, single_joint_jk,  # noqa: E402
                     count_slope_flux, jkcov)

NAMES = ["NVSS", "RACS-low", "RACS-mid1", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"]
PRIMARY = ["NVSS", "RACS-mid1", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"]
ALPHA = {"NVSS": 0.75, "RACS-low": 0.88, "RACS-mid1": 0.75}
SAMP = load_samples(NAMES)
B = {n: restrict(SAMP[n], 30) for n in NAMES}
items = [(B[n]["C"], B[n]["X0"], B[n]["keep"], B[n]["off"]) for n in NAMES]
dfull, reps, regs = single_joint_jk(items, nproc=10)
kap = np.array([B[n]["kappa"] for n in NAMES])
dev = (reps - reps.mean(0)) * kap[None, :, None]
nr, ns = len(regs), len(NAMES)
CF = (nr - 1) / nr * np.einsum("rij,rkl->ijkl", dev, dev).reshape(3 * ns, 3 * ns)
Ks = np.array([B[n]["K"] for n in NAMES])
E = dfull - BETA * Ks[:, None] * CMB_VEC[None, :]
OUT = {"note": "post hoc, not pre-registered", "n_regions": nr}


def idx(names):
    return np.r_[[3 * NAMES.index(n) + q for n in names for q in range(3)]]


def gls(y, A, W):
    if A is None:
        return float(y @ W @ y), None, None
    F = A.T @ W @ A
    th = np.linalg.solve(F, A.T @ W @ y)
    r = y - A @ th
    return float(r @ W @ r), th, np.linalg.inv(F)


L = ["# Week 10 post hoc diagnostics (not pre-registered)", "",
     "Written after reading C4 and C5; see the docstring of w10_04_posthoc_surveys.py for why. Raw cleaning, |b| > 30, "
     f"joint jackknife over {nr} NSIDE-4 regions, Hartlap factor applied.", "",
     "## P1: model fits for subsets of the primary set", "",
     "| surveys | none: chi2/dof, p | R2a: p | R2b: p | r = 0 rejected (R2b, 3 dof) | R2b r, (l, b) |", "|---|---|---|---|---|---|"]
P1 = {}
subsets = [PRIMARY] + [[n for n in PRIMARY if n != m] for m in PRIMARY] + [["NVSS", "RACS-low", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"]]
for sub in subsets:
    ii = idx(sub)
    y = E[[NAMES.index(n) for n in sub]].ravel()
    C = CF[np.ix_(ii, ii)]
    h = (nr - len(ii) - 2) / (nr - 1)
    W = h * np.linalg.inv(C)
    k = Ks[[NAMES.index(n) for n in sub]]
    Aa = np.vstack([kk * np.eye(3) for kk in k])
    Ab = np.vstack([np.eye(3) for _ in k])
    c0, _, _ = gls(y, None, W)
    ca, _, _ = gls(y, Aa, W)
    cb, th, cv = gls(y, Ab, W)
    p = len(ii)
    u = th / np.linalg.norm(th)
    l_, b_ = vec_to_lb(th)
    rec = {"none_chi2": c0, "none_p": float(chi2d.sf(c0, p)), "R2a_p": float(chi2d.sf(ca, p - 3)),
           "R2b_p": float(chi2d.sf(cb, p - 3)), "R2a_chi2": ca, "R2b_chi2": cb, "dof": p,
           "r_sig_p": float(chi2d.sf(c0 - cb, 3)), "r_amp": float(np.linalg.norm(th)), "r_err": float(np.sqrt(u @ cv @ u)),
           "r_l": l_, "r_b": b_}
    key = " + ".join(sub) if len(sub) == 5 and sub != PRIMARY else ("primary (all five)" if sub == PRIMARY else "")
    lab = "primary (all five)" if sub == PRIMARY else ("without " + [m for m in PRIMARY if m not in sub][0] if set(sub) <= set(PRIMARY)
                                                      else "RACS-low in place of RACS-mid1")
    P1[lab] = rec
    L.append(f"| {lab} | {c0:.1f}/{p}, {rec['none_p']:.2g} | {rec['R2a_p']:.2g} | {rec['R2b_p']:.2g} | p = {rec['r_sig_p']:.2g} | "
             f"{1e3 * rec['r_amp']:.1f} +- {1e3 * rec['r_err']:.1f}, ({l_:.0f}, {b_:.0f}) |")
OUT["P1"] = P1

L += ["", "## P2: radio surveys compared pairwise (excess = D - K beta n_CMB)", "",
      "| pair | difference on CMB dir | 3-vector chi2 (3 dof), p |", "|---|---|---|"]
P2 = {}
for a, b in itertools.combinations(["NVSS", "RACS-low", "RACS-mid1"], 2):
    ia, ib = idx([a]), idx([b])
    dv = E[NAMES.index(b)] - E[NAMES.index(a)]
    Cd = CF[np.ix_(ib, ib)] + CF[np.ix_(ia, ia)] - CF[np.ix_(ia, ib)] - CF[np.ix_(ib, ia)]
    c2 = float(dv @ np.linalg.solve(Cd, dv)) * (nr - 3 - 2) / (nr - 1)
    par, spar = float(dv @ CMB_VEC), float(np.sqrt(CMB_VEC @ Cd @ CMB_VEC))
    P2[f"{b} - {a}"] = {"par": par, "s_par": spar, "chi2": c2, "p": float(chi2d.sf(c2, 3))}
    L.append(f"| {b} minus {a} | {1e3 * par:+.1f} +- {1e3 * spar:.1f} | {c2:.1f}, p = {chi2d.sf(c2, 3):.2g} |")
OUT["P2"] = P2

CUTS = [15.0, 20.0, 30.0, 50.0]
items5, meta = [], []
for n in ["NVSS", "RACS-low", "RACS-mid1"]:
    S = B[n]
    for c in CUTS:
        src = S["src"][S["src"].S >= c]
        Cc = np.bincount(hp.ang2pix(NS, src.ra.values, src.dec.values, lonlat=True), minlength=NP).astype(float)
        x = count_slope_flux(S["src"].S.values, c)
        items5.append((Cc, S["X0"], S["keep"], S["off"]))
        meta.append((n, c, 2 + x * (1 + ALPHA[n])))
d5, r5, _ = single_joint_jk(items5, nproc=10)
Kc = np.array([m[2] for m in meta])
e = d5 @ CMB_VEC - BETA * Kc
er = r5 @ CMB_VEC - BETA * Kc[None, :]
Ce = jkcov(er)
W = np.linalg.inv(Ce) * (nr - 12 - 2) / (nr - 1)
lx = np.tile(np.log10(np.array(CUTS) / 15.0), 3)
A = np.zeros((12, 4))
for s in range(3):
    A[4 * s:4 * s + 4, s] = 1
A[:, 3] = lx
F = A.T @ W @ A
co = np.linalg.solve(F, A.T @ W @ e)
sco = np.sqrt(np.diag(np.linalg.inv(F)))
res = e - A @ co
c2 = float(res @ W @ res)
OUT["P3"] = {"common_slope_per_dex": float(co[3]), "err": float(sco[3]), "sigma": float(co[3] / sco[3]),
             "fit_chi2": c2, "dof": 8, "p": float(chi2d.sf(c2, 8)), "intercepts": co[:3].tolist()}
L += ["", "## P3: common slope of the radio excess against log flux cut", "",
      f"- Common slope = {1e3 * co[3]:+.1f} +- {1e3 * sco[3]:.1f} e-3 per dex of flux cut ({co[3] / sco[3]:+.1f} sigma); "
      f"fit chi2 = {c2:.1f} (8 dof), p = {chi2d.sf(c2, 8):.2g}. Intercepts at 15 mJy: "
      + ", ".join(f"{n} {1e3 * v:+.1f}" for n, v in zip(["NVSS", "RACS-low", "RACS-mid1"], co[:3])) + " e-3.", ""]
open(os.path.join(HERE, "results_week10_posthoc.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week10_posthoc.json"), "w"), indent=1)
print("\n".join(L))
