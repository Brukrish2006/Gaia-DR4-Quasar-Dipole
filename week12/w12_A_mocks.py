"""WEEK 12 A - error bars checked against simulated skies for every survey (PREREG_week12.md A; tag prereg-week12).
Run:  nohup ~/venvs/dipole/bin/python w12_A_mocks.py > A_run.log 2>&1 &
Out:  results_week12_A.md / .json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import time
import multiprocessing as mp
import numpy as np
import healpy as hp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "week11"))
from w11_common import (NP, NS, BETA, CMB_VEC, CMB_EQ, VEC16, load_samples, restrict, pfit, jk_dipole,  # noqa: E402
                        load_racs_csv, new_radio_sample)

T0 = time.time()
NMOCK = 100
NAMES = ["NVSS", "RACS-low", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean", "RACS-high"]


def say(s=""):
    print(f"[{time.time() - T0:6.0f}s] {s}", flush=True)


SAMP = load_samples(NAMES[:5])
SAMP = {n: restrict(SAMP[n]) for n in NAMES[:5]}
SAMP["RACS-high"] = new_radio_sample(load_racs_csv("racs_high_sources"), 48.0)
MODEL = {}
for n in NAMES:
    S = SAMP[n]
    k = S["keep"]
    r = pfit(S["C"], S["X0"], k, S["off"])
    lam = r["lam"]
    p_dip = r["p"][-3:]
    lam0 = np.zeros(NP)
    lam0[k] = lam[k] / (1 + VEC16[k] @ p_dip)
    delta = np.zeros(NP)
    delta[k] = S["C"][k] / lam[k] - 1
    fsky = k.mean()
    cl = hp.anafast(delta, lmax=3 * NS - 1) / fsky
    shot = (4 * np.pi / NP) * np.mean(1 / lam[k])
    f_od = max(1.0, float(np.mean(cl[30:48]) / shot))
    res = cl - f_od * shot
    ells = np.arange(len(cl))
    sel = (ells >= 2) & (ells <= 20) & (res > 0)
    clm = np.zeros(len(cl))
    if sel.sum() >= 5:
        slope, icpt = np.polyfit(np.log(ells[sel]), np.log(res[sel]), 1)
        clm[1:] = np.exp(icpt) * ells[1:].astype(float) ** slope
        law = (float(np.exp(icpt)), float(slope))
    else:
        law = None
    var = float(np.sum((2 * ells + 1) / (4 * np.pi) * clm))
    MODEL[n] = dict(lam0=lam0, clm=clm, var=var, f_od=f_od, law=law, d_in=S["K"] * BETA * CMB_EQ, npos=int(sel.sum()),
                    shot=float(shot))
    say(f"{n}: f_od = {f_od:.2f}; clustering law {law}; positive multipoles {int(sel.sum())}")


def one(args):
    n, seed = args
    S, M = SAMP[n], MODEL[n]
    rng = np.random.default_rng(seed)
    np.random.seed(seed % (2 ** 32 - 1))
    k = S["keep"]
    g = hp.synfast(M["clm"], NS, lmax=3 * NS - 1) if M["var"] > 0 else np.zeros(NP)
    mu = M["lam0"] * np.exp(g - M["var"] / 2) * (1 + VEC16 @ M["d_in"])
    C = np.zeros(NP)
    if M["f_od"] > 1.02:
        shape = mu[k] / (M["f_od"] - 1)
        C[k] = rng.poisson(rng.gamma(shape, (M["f_od"] - 1)))
    else:
        C[k] = rng.poisson(mu[k])
    r = jk_dipole(C, S["X0"], k, S["off"])
    d = np.array(r["d"])
    sig = np.sqrt(np.diag(np.array(r["cov"])))
    d_in_gal = S["K"] * BETA * CMB_VEC
    return n, ((d - d_in_gal) / sig).tolist(), float((d - d_in_gal) @ CMB_VEC), float(np.sqrt(CMB_VEC @ np.array(r["cov"]) @ CMB_VEC))


jobs = [(n, 12000 + 1000 * i + j) for i, n in enumerate(NAMES) for j in range(NMOCK)]
with mp.get_context("fork").Pool(12) as pool:
    out = pool.map(one, jobs, chunksize=4)
OUT, L = {}, ["# Week 12 A: error bars checked against simulated skies", "",
              "Pre-registered in PREREG_week12.md (tag prereg-week12). 100 lognormal, overdispersed mock skies per survey, "
              "each fitted exactly as the data (NSIDE 16, |b| > 30, raw cleaning, jackknife over NSIDE-4 regions).", "",
              "| survey | overdispersion f_od | clustering C_l law (A, slope) | kappa | mean pull | 68% coverage of kappa x jackknife | kappa along CMB |",
              "|---|---|---|---|---|---|---|"]
for n in NAMES:
    pulls = np.array([o[1] for o in out if o[0] == n])
    par = np.array([o[2] for o in out if o[0] == n])
    spar = np.array([o[3] for o in out if o[0] == n])
    kap = float(np.std(pulls.ravel(), ddof=1))
    cov68 = float(np.mean(np.abs(pulls.ravel() / kap) < 1))
    kap_par = float(np.std(par, ddof=1) / np.mean(spar))
    M = MODEL[n]
    OUT[n] = {"kappa": kap, "mean_pull": float(pulls.mean()), "coverage68": cov68, "kappa_cmb": kap_par, "f_od": M["f_od"],
              "law": M["law"], "n_mocks": int(len(pulls))}
    law = f"{M['law'][0]:.2g}, {M['law'][1]:.2f}" if M["law"] else "none (too few positive multipoles)"
    L.append(f"| {n} | {M['f_od']:.2f} | {law} | {kap:.2f} | {pulls.mean():+.2f} | {cov68:.2f} | {kap_par:.2f} |")
    say(L[-1])
L += ["", "kappa is the spread of the pulls (d_fit - d_in)/sigma_jk over the three Galactic components; the joint covariances "
      "are scaled C_ij -> kappa_i kappa_j C_ij in D. The week-5 Gaia value (1.70, NSIDE 64, |b| > 40) is replaced by this one.", ""]
open(os.path.join(HERE, "results_week12_A.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week12_A.json"), "w"), indent=1)
say("Wrote results_week12_A.md/.json")
