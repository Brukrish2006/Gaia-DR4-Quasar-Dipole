"""WEEK 10 post hoc P4 (NOT pre-registered; written 23 Dec 2026 22:33 IST after P2).

P2 found RACS-mid1's excess 16.3 +- 4.4 e-3 above NVSS's along the CMB direction, though the two observe at almost
the same frequency with the same 15 mJy cut. Their footprints differ (NVSS Dec > -40, RACS-mid1 Dec < 49). P4 repeats
the comparison on exactly the same sky (the intersection of the two footprints, |b| > 30), with each survey's own raw
cleaning and, as a variant, dust only for both. The same is done for RACS-low against RACS-mid1 (same telescope,
887.5 against 1367.5 MHz). A difference that survives on identical sky cannot be a cosmological dipole.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import numpy as np
import healpy as hp
from astropy.io import fits
from scipy.stats import chi2 as chi2d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from w10_lib import (NP, NS, BETA, CMB_VEC, load_samples, keep_of, make_X, hires_mask, single_joint_jk, T_D)  # noqa: E402
sys.path.insert(0, os.path.join(HERE, "..", "week9"))
from w9_common import S22  # noqa: E402

SAMP = load_samples(["NVSS", "RACS-low", "RACS-mid1"])
art = fits.open(os.path.join(S22, "nvss", "reference", "nvss_artifacts.fits"))[1].data
M_N = hires_mask(30, list(zip(art["ra"], art["dec"], art["radius"])), dec_min=-40)
M_L = hires_mask(30, dec_min=-77, dec_max=29)
rms = hp.read_map(os.path.join(HERE, "..", "week9", "data", "racsmid", "RACS-mid1.iqr.hpx"))
good = (np.isfinite(rms) & (rms > 0) & (rms != hp.UNSEEN)).astype(np.float32)
M_M = hires_mask(30, dec_max=49) * good
OUT = {"note": "post hoc, not pre-registered"}
L = ["# Week 10 post hoc P4: the same sky (not pre-registered)", "",
     "Intersection of the two footprints at NSIDE 1024, |b| > 30, 80% rule at NSIDE 16; joint jackknife; excess = "
     "CMB component - K beta.", "",
     "| pair | cleaning | cells | sources | excess A | excess B | B minus A | 3-vector p |", "|---|---|---|---|---|---|---|---|"]
for a, b, Ma, Mb in [("NVSS", "RACS-mid1", M_N, M_M), ("RACS-low", "RACS-mid1", M_L, M_M)]:
    Mc = Ma * Mb
    cov = hp.ud_grade(Mc, NS)
    off = np.log(np.where(cov > 0, cov, 1.0))
    for clean in ["own", "dust only"]:
        items, ns_ = [], []
        tla = SAMP[a]["tl"] if clean == "own" else [T_D]
        tlb = SAMP[b]["tl"] if clean == "own" else [T_D]
        keep = keep_of(cov, list(tla) + list(tlb))
        for nm, tl in [(a, tla), (b, tlb)]:
            src = SAMP[nm]["src"]
            hpix = hp.ang2pix(1024, src.ra.values, src.dec.values, lonlat=True)
            s = src[Mc[hpix] > 0]
            C = np.bincount(hp.ang2pix(NS, s.ra.values, s.dec.values, lonlat=True), minlength=NP).astype(float)
            items.append((C, make_X(tl, keep), keep, off))
            ns_.append(int(C[keep].sum()))
        d, reps, regs = single_joint_jk(items, nproc=10)
        nr = len(regs)
        Ka, Kb = SAMP[a]["K"], SAMP[b]["K"]
        ea, eb = d[0] - BETA * Ka * CMB_VEC, d[1] - BETA * Kb * CMB_VEC
        ra_ = reps[:, 0] - BETA * Ka * CMB_VEC
        rb_ = reps[:, 1] - BETA * Kb * CMB_VEC
        m = (rb_ - ra_) - (rb_ - ra_).mean(0)
        Cd = (nr - 1) / nr * m.T @ m
        ma, mb = ra_ @ CMB_VEC, rb_ @ CMB_VEC
        sa = np.sqrt((nr - 1) / nr * np.sum((ma - ma.mean()) ** 2))
        sb = np.sqrt((nr - 1) / nr * np.sum((mb - mb.mean()) ** 2))
        dv = eb - ea
        c2 = float(dv @ np.linalg.solve(Cd, dv)) * (nr - 5) / (nr - 1)
        par, spar = float(dv @ CMB_VEC), float(np.sqrt(CMB_VEC @ Cd @ CMB_VEC))
        rec = {"cells": int(keep.sum()), "n": ns_, "excess_a": float(ea @ CMB_VEC), "s_a": float(sa),
               "excess_b": float(eb @ CMB_VEC), "s_b": float(sb), "diff_par": par, "s_diff_par": spar,
               "chi2": c2, "p": float(chi2d.sf(c2, 3))}
        OUT[f"{b} - {a} | {clean}"] = rec
        L.append(f"| {b} minus {a} | {clean} | {rec['cells']} | {ns_[0]:,} / {ns_[1]:,} | {1e3 * rec['excess_a']:+.1f} +- {1e3 * sa:.1f} | "
                 f"{1e3 * rec['excess_b']:+.1f} +- {1e3 * sb:.1f} | {1e3 * par:+.1f} +- {1e3 * spar:.1f} | {rec['p']:.2g} |")
open(os.path.join(HERE, "results_week10_posthoc_samesky.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week10_posthoc_samesky.json"), "w"), indent=1)
print("\n".join(L))
