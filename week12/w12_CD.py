"""WEEK 12 C and D - calibration priors measured from same-sky count differences, and the final joint fit
(PREREG_week12.md C, D; tag prereg-week12). Uses the survey kappas of results_week12_A.json.
Run:  ~/venvs/dipole/bin/python w12_CD.py > CD_run.log 2>&1
Out:  results_week12_CD.md / .json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import time
import numpy as np
import healpy as hp
from astropy.io import fits
from scipy.stats import chi2 as chi2d, norm

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "week11"))
from w11_common import (NP, NS, BETA, C_KMS, CMB_VEC, load_samples, restrict, keep_of, make_X, hires_mask,  # noqa: E402
                        single_joint_jk, load_racs_csv, new_radio_sample, S22, vec_to_lb)

T0 = time.time()
W7 = os.path.join(ROOT, "week7")


def say(s=""):
    print(f"[{time.time() - T0:6.0f}s] {s}", flush=True)


KAP = {n: v["kappa"] for n, v in json.load(open(os.path.join(HERE, "results_week12_A.json"))).items()}
NAMES = ["NVSS", "RACS-low", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean", "RACS-high"]
SAMP = load_samples(NAMES[:5])
SAMP = {n: restrict(SAMP[n]) for n in NAMES[:5]}
SAMP["RACS-high"] = new_radio_sample(load_racs_csv("racs_high_sources"), 48.0)
art = fits.open(os.path.join(S22, "nvss", "reference", "nvss_artifacts.fits"))[1].data
mk = fits.open(os.path.join(W7, "data", "catwise", "MASKS_exclude_master_final.fits"))[1].data
with fits.open(os.path.join(ROOT, "week9", "data", "lotss", "LoTSS_DR2_v110_masked.srl.fits"), memmap=True) as h:
    t = h[1].data
    occ = np.zeros(hp.nside2npix(256), np.float32)
    occ[np.unique(hp.ang2pix(256, np.asarray(t["RA"], float), np.asarray(t["DEC"], float), lonlat=True))] = 1
HI = {"NVSS": hires_mask(30, list(zip(art["ra"], art["dec"], art["radius"])), dec_min=-40),
      "RACS-low": hires_mask(30, dec_min=-77, dec_max=29),
      "LoTSS-DR2": hp.ud_grade(hires_mask(30, nside=256) * occ, 1024),
      "CatWISE S21": hires_mask(30, list(zip(mk["ra"], mk["dec"], mk["radius"]))),
      "Gaia DR4 clean": hires_mask(30), "RACS-high": hp.ud_grade(SAMP["RACS-high"]["hires256"], 1024)}
say("samples and masks ready; kappas: " + ", ".join(f"{n} {KAP[n]:.2f}" for n in NAMES))


def same_sky(a, b):
    Mc = HI[a] * HI[b]
    cov = hp.ud_grade(Mc, NS)
    off = np.log(np.where(cov > 0, cov, 1.0))
    keep = keep_of(cov, list(SAMP[a]["tl"]) + list(SAMP[b]["tl"]))
    if keep.sum() < 40:
        return None
    items = []
    for nm in (a, b):
        src = SAMP[nm]["src"]
        s = src[Mc[hp.ang2pix(1024, src.ra.values, src.dec.values, lonlat=True)] > 0]
        C = np.bincount(hp.ang2pix(NS, s.ra.values, s.dec.values, lonlat=True), minlength=NP).astype(float)
        items.append((C, make_X(SAMP[nm]["tl"], keep), keep, off))
    d, reps, regs = single_joint_jk(items, nproc=10)
    nr = len(regs)
    diff = (d[0] - BETA * SAMP[a]["K"] * CMB_VEC) - (d[1] - BETA * SAMP[b]["K"] * CMB_VEC)
    dev = reps - reps.mean(0)
    m = KAP[a] * dev[:, 0] - KAP[b] * dev[:, 1]
    Cd = (nr - 1) / nr * m.T @ m / ((nr - 5) / (nr - 1))
    return {"cells": int(keep.sum()), "diff": diff.tolist(), "cov": Cd.tolist(), "diff_par": float(diff @ CMB_VEC),
            "s_diff_par": float(np.sqrt(CMB_VEC @ Cd @ CMB_VEC)), "chi2": float(diff @ np.linalg.solve(Cd, diff))}


RADIO_PAIRS = [("NVSS", "RACS-low"), ("NVSS", "RACS-high"), ("RACS-low", "RACS-high"), ("NVSS", "LoTSS-DR2"), ("RACS-high", "LoTSS-DR2")]
IR_PAIRS = [("CatWISE S21", "Gaia DR4 clean")]
PAIRS = {}
L = ["# Week 12 C and D: measured calibration priors and the final joint fit", "",
     "Pre-registered in PREREG_week12.md (tag prereg-week12). Covariances scaled by the mock kappas of results_week12_A.json "
     "and by the Hartlap factor. Numbers in 1e-3.", "", "## C: count-dipole differences on identical sky (kinematic part removed)", "",
     "| pair | cells | difference along CMB | 3-vector chi2 (3 dof), p |", "|---|---|---|---|"]
for a, b in RADIO_PAIRS + IR_PAIRS:
    r = same_sky(a, b)
    if r is None:
        L.append(f"| {a} - {b} | too little overlap | | |")
        continue
    PAIRS[(a, b)] = r
    L.append(f"| {a} - {b} | {r['cells']} | {1e3 * r['diff_par']:+.1f} +- {1e3 * r['s_diff_par']:.1f} | {r['chi2']:.1f}, {chi2d.sf(r['chi2'], 3):.2g} |")
    say(L[-1])


def sigma_profile(pairs):
    surveys = sorted(set(sum([list(p) for p in pairs], [])))
    P = len(pairs)
    M = np.zeros((P, len(surveys)))
    for i, (a, b) in enumerate(pairs):
        M[i, surveys.index(a)], M[i, surveys.index(b)] = 1, -1
    D = np.concatenate([PAIRS[p]["diff"] for p in pairs])
    Cs = np.zeros((3 * P, 3 * P))
    for i, p in enumerate(pairs):
        Cs[3 * i:3 * i + 3, 3 * i:3 * i + 3] = PAIRS[p]["cov"]
    MM = np.kron(M @ M.T, np.eye(3))
    grid = np.linspace(0, 0.04, 801)
    ll = []
    for s in grid:
        S = Cs + s ** 2 * MM
        sign, ld = np.linalg.slogdet(S)
        ll.append(-0.5 * (D @ np.linalg.solve(S, D) + ld))
    ll = np.array(ll)
    post = np.exp(ll - ll.max())
    cdf = np.cumsum(post) / post.sum()
    return {"mle": float(grid[np.argmax(ll)]), "p84": float(np.interp(0.84, cdf, grid)), "p95": float(np.interp(0.95, cdf, grid)),
            "pairs": [f"{a}-{b}" for a, b in pairs]}


rp = [p for p in RADIO_PAIRS if p in PAIRS]
ip = [p for p in IR_PAIRS if p in PAIRS]
SIG = {"radio": sigma_profile(rp), "IR": sigma_profile(ip)}
L += ["", "Survey-specific count dipoles s_i ~ N(0, sigma^2) per component, profile likelihood (flat prior on sigma for the percentiles):", "",
      "| group | pairs | MLE sigma | 84th percentile (used in D) | 95th percentile |", "|---|---|---|---|---|"]
for g, s in SIG.items():
    L.append(f"| {g} | {len(s['pairs'])} | {1e3 * s['mle']:.1f} | {1e3 * s['p84']:.1f} | {1e3 * s['p95']:.1f} |")
say(f"sigma radio {SIG['radio']}, IR {SIG['IR']}")

# ---------------- D ----------------
items = [(SAMP[n]["C"], SAMP[n]["X0"], SAMP[n]["keep"], SAMP[n]["off"]) for n in NAMES]
dfull, reps, regs = single_joint_jk(items, nproc=10)
nr = len(regs)
dev = reps - reps.mean(0)
K = {n: SAMP[n]["K"] for n in NAMES}
E = {n: dfull[i] - BETA * K[n] * CMB_VEC for i, n in enumerate(NAMES)}
GROUP = {"NVSS": "radio", "RACS-low": "radio", "LoTSS-DR2": "radio", "RACS-high": "radio", "CatWISE S21": "IR", "Gaia DR4 clean": "IR"}


def covariance(names, use_kappa, use_nuis):
    kap = np.array([KAP[n] if use_kappa else (1.0 if n != "Gaia DR4 clean" else 1.70) for n in NAMES])
    dd = dev * kap[None, :, None]
    CF = (nr - 1) / nr * np.einsum("rij,rkl->ijkl", dd, dd).reshape(3 * len(NAMES), 3 * len(NAMES))
    idx = np.r_[[3 * NAMES.index(n) + q for n in names for q in range(3)]]
    C = CF[np.ix_(idx, idx)] / ((nr - len(idx) - 2) / (nr - 1))
    if use_nuis:
        C = C + np.diag(np.concatenate([[SIG[GROUP[n]]["p84"] ** 2] * 3 for n in names]))
    return C


def gls(y, A, W):
    if A is None:
        return float(y @ W @ y), None, None
    F = A.T @ W @ A
    th = np.linalg.solve(F, A.T @ W @ y)
    r = y - A @ th
    return float(r @ W @ r), th, np.linalg.inv(F)


SETS = {"primary": ["NVSS", "RACS-low", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"],
        "variant 1 (+ RACS-high)": ["NVSS", "RACS-low", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean", "RACS-high"],
        "variant 2 (no RACS-low)": ["NVSS", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"]}
OUT = {"kappa": KAP, "pairs": {f"{a}-{b}": v for (a, b), v in PAIRS.items()}, "sigma": SIG, "fits": {}}
L += ["", "## D: final joint fit", "",
      "| set | covariance | chi2 none (dof) | r = 0: p (sigma) | dv = 0: p (sigma) | both: p | r, (l, b) | K-scaled speed, vs aberration | chi2(R2b) - chi2(R2a) |",
      "|---|---|---|---|---|---|---|---|---|"]
for sl, names in SETS.items():
    y = np.concatenate([E[n] for n in names])
    Aa = np.vstack([K[n] * np.eye(3) for n in names])
    Ab = np.vstack([np.eye(3) for _ in names])
    for lab, uk, un in [("kappa + nuisance (pre-registered)", True, True), ("kappa only", True, False), ("nuisance only", False, True)]:
        W = np.linalg.inv(covariance(names, uk, un))
        c0, _, _ = gls(y, None, W)
        ca, tha, Ca = gls(y, Aa, W)
        cb, thb, Cb = gls(y, Ab, W)
        c2, _, _ = gls(y, np.hstack([Aa, Ab]), W)
        pa, pb, p2 = chi2d.sf(c0 - ca, 3), chi2d.sf(c0 - cb, 3), chi2d.sf(c0 - c2, 6)
        v = (BETA * CMB_VEC + tha) * C_KMS
        u = v / np.linalg.norm(v)
        sv = float(np.sqrt(u @ Ca @ u) * C_KMS)
        sp = float(np.linalg.norm(v))
        j3 = (sp - 300) / np.hypot(sv, 111 if sp > 300 else 93)
        l_, b_ = vec_to_lb(thb)
        ub = thb / np.linalg.norm(thb)
        rec = {"chi2_none": c0, "dof": len(y), "p_R2b": float(pb), "p_R2a": float(pa), "p_both": float(p2), "r": thb.tolist(),
               "r_amp": float(np.linalg.norm(thb)), "r_err": float(np.sqrt(ub @ Cb @ ub)), "r_l": l_, "r_b": b_, "speed": sp,
               "speed_err": sv, "J3_sigma": float(j3), "delta_b_minus_a": cb - ca}
        OUT["fits"][f"{sl}|{lab}"] = rec
        sg = lambda p: norm.isf(p / 2)
        L.append(f"| {sl} | {lab} | {c0:.1f} ({len(y)}) | {pb:.2g} ({sg(pb):.1f}) | {pa:.2g} ({sg(pa):.1f}) | {p2:.2g} | "
                 f"{1e3 * rec['r_amp']:.1f} +- {1e3 * rec['r_err']:.1f}, ({l_:.0f}, {b_:.0f}) | {sp:.0f} +- {sv:.0f} km/s, {j3:+.1f} sigma | {cb - ca:+.1f} |")
        say(L[-1])
pr = OUT["fits"]["primary|kappa + nuisance (pre-registered)"]
best = min(pr["p_R2a"], pr["p_R2b"])
level = "established" if best < 2.9e-7 else ("evidence" if best < 0.0027 else ("hint" if best < 0.05 else "none"))
dd = pr["delta_b_minus_a"]
OUT["verdict"] = {"excess": level, "best_p": best, "R2a_vs_R2b": "R2a favoured" if dd > 4 else ("R2b favoured" if dd < -4 else "not distinguished")}
L += ["", f"- **D (pre-registered), primary set: excess level = {level}** (best p = {best:.2g}); R2a vs R2b: {OUT['verdict']['R2a_vs_R2b']}.", ""]
open(os.path.join(HERE, "results_week12_CD.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week12_CD.json"), "w"), indent=1, default=float)
say("Wrote results_week12_CD.md/.json")
