"""WEEK 11 A - RACS-mid1 diagnosis on data it was not built from (PREREG_week11.md A1-A3; tag prereg-week11).
Run:  ~/venvs/dipole/bin/python w11_A_racs.py > A_run.log 2>&1
Out:  results_week11_A.md / .json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import time
import numpy as np
import healpy as hp
from astropy.io import fits
from scipy.stats import chi2 as chi2d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from w11_common import (NP, NS, BETA, CMB_VEC, vec_to_lb, load_samples, keep_of, make_X, hires_mask, single_joint_jk,  # noqa
                        jk_dipole, load_racs_csv, new_radio_sample, pairs, map_dipole, S22, T_D)

T0 = time.time()


def say(s=""):
    print(f"[{time.time() - T0:6.0f}s] {s}", flush=True)


SAMP = load_samples(["NVSS", "RACS-low", "RACS-mid1"])
SAMP["RACS-mid scaled"] = new_radio_sample(load_racs_csv("racs_mid_sources_scaled"), 49.0)
SAMP["RACS-high"] = new_radio_sample(load_racs_csv("racs_high_sources"), 48.0)
art = fits.open(os.path.join(S22, "nvss", "reference", "nvss_artifacts.fits"))[1].data
rms = hp.read_map(os.path.join(HERE, "..", "week9", "data", "racsmid", "RACS-mid1.iqr.hpx"))
good = (np.isfinite(rms) & (rms > 0) & (rms != hp.UNSEEN)).astype(np.float32)
HI = {"NVSS": hires_mask(30, list(zip(art["ra"], art["dec"], art["radius"])), dec_min=-40),
      "RACS-low": hires_mask(30, dec_min=-77, dec_max=29), "RACS-mid1": hires_mask(30, dec_max=49) * good,
      "RACS-mid scaled": hp.ud_grade(SAMP["RACS-mid scaled"]["hires256"], 1024),
      "RACS-high": hp.ud_grade(SAMP["RACS-high"]["hires256"], 1024)}
OUT = {"single": {}, "ratio": {}, "samesky": {}}
L = ["# Week 11 A: the RACS-mid1 diagnosis on data it was not built from", "",
     "Pre-registered in PREREG_week11.md (tag prereg-week11). NSIDE 16, |b| > 30, raw cleaning, jackknife over NSIDE-4 regions. "
     "Numbers in 1e-3; excess = CMB component - K beta.", "", "## Single-survey dipoles", "",
     "| sample | sources | cells | x | K | CMB component | excess | R |", "|---|---|---|---|---|---|---|---|"]
for nm in ["NVSS", "RACS-low", "RACS-mid1", "RACS-mid scaled", "RACS-high"]:
    S = SAMP[nm]
    r = jk_dipole(S["C"], S["X0"], S["keep"], S["off"])
    dk = S["K"] * BETA
    OUT["single"][nm] = {"n": int(S["C"][S["keep"]].sum()), "cells": int(S["keep"].sum()), "K": S["K"], "x": S.get("x"),
                         "D_par": r["D_par"], "sD_par": r["sD_par"], "excess": r["D_par"] - dk, "R": r["D_par"] / dk,
                         "D": r["D"], "l": r["l"], "b": r["b"]}
    s = OUT["single"][nm]
    L.append(f"| {nm} | {s['n']:,} | {s['cells']} | {s['x'] if s['x'] is not None else '-'} | {s['K']:.2f} | "
             f"{1e3 * s['D_par']:.1f} +- {1e3 * s['sD_par']:.1f} | {1e3 * s['excess']:+.1f} | {s['R']:+.2f} |")
    say(f"{nm}: CMB comp {1e3 * r['D_par']:.1f} +- {1e3 * r['sD_par']:.1f}, R = {r['D_par'] / dk:+.2f}")

L += ["", "## A1: flux-ratio dipoles (isolated, geometric-mean flux >= 25 mJy, 10 arcsec)", "",
      "| ratio | pairs | amp, (l, b) | along CMB | 3-vector chi2 (3 dof), p |", "|---|---|---|---|---|"]
RATIOS = [("RACS-mid scaled", "NVSS"), ("RACS-mid scaled", "RACS-low"), ("RACS-high", "NVSS"), ("RACS-high", "RACS-low"),
          ("RACS-high", "RACS-mid1"), ("RACS-mid scaled", "RACS-mid1"), ("RACS-mid1", "NVSS")]
for a, b in RATIOS:
    P = pairs(SAMP[a]["src"], SAMP[b]["src"])
    rd = map_dipole(P.ra.values, P.dec.values, P.q.values, SAMP[a]["keep"] & SAMP[b]["keep"])
    rd["pairs"] = int(len(P))
    rd["p"] = float(chi2d.sf(rd["chi2"], 3))
    OUT["ratio"][f"{a}/{b}"] = rd
    L.append(f"| {a} / {b} | {len(P):,} | {1e3 * rd['amp']:.1f}, ({rd['l']:.0f}, {rd['b']:.0f}) | {1e3 * rd['par']:+.1f} +- "
             f"{1e3 * rd['s_par']:.1f} | {rd['chi2']:.1f}, {rd['p']:.2g} |")
    say(f"ratio {a}/{b}: {1e3 * rd['amp']:.1f} ({rd['l']:.0f},{rd['b']:.0f}); CMB {1e3 * rd['par']:+.1f} +- {1e3 * rd['s_par']:.1f}")


def same_sky(a, b):
    Mc = HI[a] * HI[b]
    cov = hp.ud_grade(Mc, NS)
    off = np.log(np.where(cov > 0, cov, 1.0))
    keep = keep_of(cov, list(SAMP[a]["tl"]) + list(SAMP[b]["tl"]))
    items = []
    for nm in (a, b):
        src = SAMP[nm]["src"]
        s = src[Mc[hp.ang2pix(1024, src.ra.values, src.dec.values, lonlat=True)] > 0]
        C = np.bincount(hp.ang2pix(NS, s.ra.values, s.dec.values, lonlat=True), minlength=NP).astype(float)
        items.append((C, make_X(SAMP[nm]["tl"], keep), keep, off))
    d, reps, regs = single_joint_jk(items, nproc=10)
    nr = len(regs)
    ea = d[0] - BETA * SAMP[a]["K"] * CMB_VEC
    eb = d[1] - BETA * SAMP[b]["K"] * CMB_VEC
    diff = ea - eb
    m = (reps[:, 0] - reps[:, 1])
    m = m - m.mean(0)
    Cd = (nr - 1) / nr * m.T @ m
    c2 = float(diff @ np.linalg.solve(Cd, diff)) * (nr - 5) / (nr - 1)
    return {"cells": int(keep.sum()), "excess_a": float(ea @ CMB_VEC), "excess_b": float(eb @ CMB_VEC),
            "diff_par": float(diff @ CMB_VEC), "s_diff_par": float(np.sqrt(CMB_VEC @ Cd @ CMB_VEC)), "diff": diff.tolist(),
            "chi2": c2, "p": float(chi2d.sf(c2, 3))}


L += ["", "## A2 and A3: count-dipole differences on identical sky", "",
      "| A minus B | cells | excess A | excess B | difference along CMB | 3-vector p |", "|---|---|---|---|---|---|"]
for a, b in [("RACS-mid scaled", "NVSS"), ("RACS-high", "NVSS"), ("RACS-mid1", "NVSS"), ("RACS-mid scaled", "RACS-mid1")]:
    r = same_sky(a, b)
    OUT["samesky"][f"{a} - {b}"] = r
    L.append(f"| {a} minus {b} | {r['cells']} | {1e3 * r['excess_a']:+.1f} | {1e3 * r['excess_b']:+.1f} | "
             f"{1e3 * r['diff_par']:+.1f} +- {1e3 * r['s_diff_par']:.1f} | {r['p']:.2g} |")
    say(f"same sky {a} - {b}: {1e3 * r['diff_par']:+.1f} +- {1e3 * r['s_diff_par']:.1f}")

meas = OUT["samesky"]["RACS-mid scaled - RACS-mid1"]
rat = OUT["ratio"]["RACS-mid scaled/RACS-mid1"]
x = SAMP["RACS-mid1"]["x"]
pred, spred = x * rat["par"], x * rat["s_par"]
z = (meas["diff_par"] - pred) / np.hypot(meas["s_diff_par"], spred)
ok_i = abs(z) < 2
ok_ii = all(abs(OUT["samesky"][k]["diff_par"]) < 2 * OUT["samesky"][k]["s_diff_par"] for k in ["RACS-mid scaled - NVSS", "RACS-high - NVSS"])
OUT["A3"] = {"measured": meas["diff_par"], "s_measured": meas["s_diff_par"], "predicted": pred, "s_predicted": spred, "z": z,
             "rule_i": bool(ok_i), "rule_ii": bool(ok_ii), "verdict": "confirmed" if (ok_i and ok_ii) else "not confirmed"}
L += ["", f"- A3: scaled minus noscale RACS-mid on identical sky changes the count dipole along the CMB direction by "
      f"{1e3 * meas['diff_par']:+.1f} +- {1e3 * meas['s_diff_par']:.1f}; x times the scaled/noscale ratio dipole predicts "
      f"{1e3 * pred:+.1f} +- {1e3 * spred:.1f} ({z:+.1f} sigma apart). Rule (i): {ok_i}. Rule (ii): {ok_ii}.",
      f"- **A (pre-registered): diagnosis {OUT['A3']['verdict']}**", ""]
open(os.path.join(HERE, "results_week11_A.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week11_A.json"), "w"), indent=1, default=float)
say("Wrote results_week11_A.md/.json")
