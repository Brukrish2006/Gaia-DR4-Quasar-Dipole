"""WEEK 12 B - why RACS-mid disagrees with NVSS (PREREG_week12.md B1-B3; tag prereg-week12).
Run:  ~/venvs/dipole/bin/python w12_B_racsmid.py > B_run.log 2>&1
Out:  results_week12_B.md / .json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import time
import numpy as np
import healpy as hp
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import chi2 as chi2d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "week11"))
from w11_common import (NP, NS, BETA, CMB_VEC, load_samples, keep_of, make_X, hires_mask, single_joint_jk,  # noqa: E402
                        load_racs_csv, new_radio_sample, S22, unitvec, vec_to_lb)

T0 = time.time()
D11 = os.path.join(HERE, "..", "week11", "data", "racs")


def say(s=""):
    print(f"[{time.time() - T0:6.0f}s] {s}", flush=True)


SAMP = load_samples(["NVSS"])
art = fits.open(os.path.join(S22, "nvss", "reference", "nvss_artifacts.fits"))[1].data
HI = {"NVSS": hires_mask(30, list(zip(art["ra"], art["dec"], art["radius"])), dec_min=-40)}
mid = load_racs_csv("racs_mid_sources_scaled")
SAMP["RACS-mid scaled"] = new_radio_sample(mid, 49.0)
m25 = pd.read_csv(os.path.join(D11, "racs_mid_25arcsec_sources.csv"), usecols=["ra", "dec", "total_flux", "noise"]).rename(columns={"total_flux": "S"})
say(f"25-arcsec catalogue: {len(m25):,} sources, Dec from {m25.dec.min():.1f} to {m25.dec.max():.1f}")
dmax25 = float(np.floor(m25.dec.max()))
SAMP["RACS-mid 25 arcsec"] = new_radio_sample(m25, dmax25)

# B2: friends-of-friends merge at 45 arcsec
v = unitvec(mid.ra.values, mid.dec.values)
pairs = cKDTree(v).query_pairs(2 * np.sin(np.radians(45 / 3600) / 2), output_type="ndarray")
G = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(mid), len(mid)))
ncomp, lab = connected_components(G, directed=False)
w = np.clip(mid.S.values, 1e-6, None)
Ssum = np.bincount(lab, weights=w, minlength=ncomp)
vs = np.column_stack([np.bincount(lab, weights=w * v[:, i], minlength=ncomp) for i in range(3)])
vs /= np.linalg.norm(vs, axis=1)[:, None]
order = np.argsort(-w)
brightest = np.full(ncomp, -1)
brightest[lab[order[::-1]]] = order[::-1]
merged = pd.DataFrame({"ra": np.degrees(np.arctan2(vs[:, 1], vs[:, 0])) % 360, "dec": np.degrees(np.arcsin(np.clip(vs[:, 2], -1, 1))),
                       "S": Ssum, "noise": mid.noise.values[brightest]})
say(f"merge at 45 arcsec: {len(mid):,} sources -> {ncomp:,} groups ({len(pairs):,} links)")
SAMP["RACS-mid merged 45 arcsec"] = new_radio_sample(merged, 49.0)
for nm in ["RACS-mid scaled", "RACS-mid 25 arcsec", "RACS-mid merged 45 arcsec"]:
    HI[nm] = hp.ud_grade(SAMP[nm]["hires256"], 1024)


def same_sky(a, b):
    Mc = HI[a] * HI[b]
    cov = hp.ud_grade(Mc, NS)
    off = np.log(np.where(cov > 0, cov, 1.0))
    keep = keep_of(cov, list(SAMP[a]["tl"]) + list(SAMP[b]["tl"]))
    items, cnts = [], []
    for nm in (a, b):
        src = SAMP[nm]["src"]
        s = src[Mc[hp.ang2pix(1024, src.ra.values, src.dec.values, lonlat=True)] > 0]
        C = np.bincount(hp.ang2pix(NS, s.ra.values, s.dec.values, lonlat=True), minlength=NP).astype(float)
        items.append((C, make_X(SAMP[nm]["tl"], keep), keep, off))
        cnts.append(C)
    d, reps, regs = single_joint_jk(items, nproc=10)
    nr = len(regs)
    ea = d[0] - BETA * SAMP[a]["K"] * CMB_VEC
    eb = d[1] - BETA * SAMP[b]["K"] * CMB_VEC
    diff = ea - eb
    m = reps[:, 0] - reps[:, 1]
    m = m - m.mean(0)
    Cd = (nr - 1) / nr * m.T @ m
    c2 = float(diff @ np.linalg.solve(Cd, diff)) * (nr - 5) / (nr - 1)
    return {"cells": int(keep.sum()), "n": [int(c[keep].sum()) for c in cnts], "excess_a": float(ea @ CMB_VEC),
            "excess_b": float(eb @ CMB_VEC), "diff_par": float(diff @ CMB_VEC), "s_diff_par": float(np.sqrt(CMB_VEC @ Cd @ CMB_VEC)),
            "diff": diff.tolist(), "cov": Cd.tolist(), "chi2": c2, "p": float(chi2d.sf(c2, 3)), "K": [SAMP[a]["K"], SAMP[b]["K"]]}, keep, cnts


OUT = {}
L = ["# Week 12 B: why RACS-mid disagrees with NVSS", "", "Pre-registered in PREREG_week12.md (tag prereg-week12). Identical-sky "
     "count-dipole differences, jackknife errors (not yet kappa-scaled). Numbers in 1e-3.", "",
     "| A minus NVSS | x | K | cells | sources A / NVSS | excess A | excess NVSS | difference along CMB | 3-vector p |",
     "|---|---|---|---|---|---|---|---|---|"]
for a in ["RACS-mid scaled", "RACS-mid 25 arcsec", "RACS-mid merged 45 arcsec"]:
    r, keep, cnts = same_sky(a, "NVSS")
    r["x"] = SAMP[a]["x"]
    OUT[a] = r
    L.append(f"| {a} | {SAMP[a]['x']:.2f} | {SAMP[a]['K']:.2f} | {r['cells']} | {r['n'][0]:,} / {r['n'][1]:,} | {1e3 * r['excess_a']:+.1f} | "
             f"{1e3 * r['excess_b']:+.1f} | {1e3 * r['diff_par']:+.1f} +- {1e3 * r['s_diff_par']:.1f} | {r['p']:.2g} |")
    say(L[-1])
    if a == "RACS-mid scaled":
        KEEP_S, CNT_S = keep, cnts
expl = [a for a in ["RACS-mid 25 arcsec", "RACS-mid merged 45 arcsec"] if abs(OUT[a]["diff_par"]) < 2 * OUT[a]["s_diff_par"]]
OUT["verdict"] = "resolution explains it (" + ", ".join(expl) + ")" if expl else "cause still unknown"

# B3 diagnostic regression
full = pd.read_csv(os.path.join(D11, "racs_mid_sources_scaled.csv"), usecols=["ra", "dec", "total_flux", "noise", "psf_maj", "tile_sep"])
full = full[(full.total_flux >= 15) & (full.total_flux <= 1000)]
pix = hp.ang2pix(NS, full.ra.values, full.dec.values, lonlat=True)
med = full.groupby(pix)[["psf_maj", "noise", "tile_sep"]].median()
k = KEEP_S & (CNT_S[0] > 0) & (CNT_S[1] > 0)
idx = np.where(k)[0]
idx = idx[np.isin(idx, med.index.values)]
y = np.log(CNT_S[0][idx] / CNT_S[1][idx])
wts = 1 / (1 / CNT_S[0][idx] + 1 / CNT_S[1][idx])
th, ph = hp.pix2ang(NS, idx)
decc = 90 - np.degrees(th)
Xr = np.column_stack([med.loc[idx, "psf_maj"].values, np.log(med.loc[idx, "noise"].values), med.loc[idx, "tile_sep"].values, decc])
Xr = (Xr - Xr.mean(0)) / Xr.std(0)
A = np.column_stack([np.ones(len(idx)), Xr])
F = A.T @ (A * wts[:, None])
co = np.linalg.solve(F, A.T @ (wts * y))
res = y - A @ co
s2 = float(np.sum(wts * res ** 2) / (len(y) - A.shape[1]))
se = np.sqrt(np.diag(np.linalg.inv(F)) * s2)
names = ["PSF major axis", "log noise", "tile separation", "declination"]
OUT["B3"] = {nm: {"coef": float(c), "t": float(c / s)} for nm, c, s in zip(names, co[1:], se[1:])}
L += ["", "## B3 (diagnostic): per-cell ln(N_RACS-mid / N_NVSS) on identical sky, standardised regressors", "",
      "| cell property | coefficient (per standard deviation) | t |", "|---|---|---|"]
for nm in names:
    L.append(f"| {nm} | {OUT['B3'][nm]['coef']:+.4f} | {OUT['B3'][nm]['t']:+.1f} |")
L += ["", f"- **B (pre-registered): {OUT['verdict']}**", ""]
open(os.path.join(HERE, "results_week12_B.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week12_B.json"), "w"), indent=1, default=float)
say("Wrote results_week12_B.md/.json")
