"""WEEK 10 post hoc P6 (NOT pre-registered; written 23 Dec 2026 22:37 IST after P5).

P5 found a flux-ratio dipole between RACS-mid1 (noscale catalogue) and NVSS of 48.8e-3, whose CMB-direction part
predicts RACS-mid1's extra count dipole over NVSS (16.6 +- 2.4 against 15.6 +- 3.5 measured). The noscale catalogue
lacks the per-SBID flux-scale correction of Duchesne et al. (2023), who reported a time-variable flux scale in
RACS-mid; Oayda et al. (2026) model it as a dependence on antenna temperature.
P6 removes the measured smooth flux pattern (monopole + dipole of ln S ratio) from RACS-mid1's fluxes, once with NVSS
as the reference and once with RACS-low, recounts at 15 mJy and refits RACS-mid1 on its full footprint. A corrected
RACS-mid1 is tied to its reference's flux scale, so it is NOT an independent survey afterwards: the joint fit with it
is shown only as a check; the independent joint results are those without RACS-mid1 (P1).
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import numpy as np
import healpy as hp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from w10_lib import (NP, NS, BETA, CMB_VEC, R_CG, VEC16, load_samples, restrict, joint_run, joint_summary,  # noqa: E402
                     fmt_joint, count_slope_flux, unitvec)
sys.path.insert(0, os.path.join(HERE, "..", "week9"))
from w9_common import jk_dipole  # noqa: E402
from astropy.io import fits  # noqa: E402

P5 = json.load(open(os.path.join(HERE, "results_week10_posthoc_fluxscale.json")))
SAMP = load_samples(["NVSS", "RACS-mid1", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"])
with fits.open(os.path.join(HERE, "..", "week9", "data", "racsmid", "RACS-mid1_noscale_srl.fits"), memmap=True) as h:
    t = h[1].data
    ra, dec, S = np.asarray(t["RA"], float), np.asarray(t["DEC"], float), 1e3 * np.asarray(t["Total_flux"], float)
n_eq = unitvec(ra, dec)
OUT = {"note": "post hoc, not pre-registered"}
L = ["# Week 10 post hoc P6: removing RACS-mid1's flux-scale dipole (not pre-registered)", "",
     "RACS-mid1 fluxes divided by exp(monopole + dipole . n) of the measured ln-ratio to the reference; 15-1000 mJy, Dec < 49, "
     "raw cleaning, full RACS-mid1 footprint, |b| > 30.", "",
     "| reference | x | K | CMB component | excess over K beta | R |", "|---|---|---|---|---|---|"]
base = SAMP["RACS-mid1"]
r0 = jk_dipole(base["C"], base["X0"], base["keep"], base["off"])
L.append(f"| none (as week 9) | {base['x']:.2f} | {base['K']:.2f} | {1e3 * r0['D_par']:.1f} +- {1e3 * r0['sD_par']:.1f} | "
         f"{1e3 * (r0['D_par'] - BETA * base['K']):+.1f} | {r0['D_par'] / (BETA * base['K']):+.2f} |")
CORR = {}
for ref in ["NVSS", "RACS-low"]:
    rec = P5[f"RACS-mid1/{ref}"]
    dip_eq = R_CG.T @ np.array(rec["dip"])
    Sc = S / np.exp(rec["mono"] + n_eq @ dip_eq)
    sel = (Sc >= 15) & (Sc <= 1000) & (dec < 49)
    x = count_slope_flux(Sc[dec < 49], 15.0)
    K = 2 + x * 1.75
    C = np.bincount(hp.ang2pix(NS, ra[sel], dec[sel], lonlat=True), minlength=NP).astype(float)
    r = jk_dipole(C, base["X0"], base["keep"], base["off"])
    OUT[ref] = {"x": x, "K": K, "D_par": r["D_par"], "sD_par": r["sD_par"], "excess": r["D_par"] - BETA * K,
                "R": r["D_par"] / (BETA * K), "l": r["l"], "b": r["b"], "D": r["D"]}
    CORR[ref] = (C, K)
    L.append(f"| {ref} | {x:.2f} | {K:.2f} | {1e3 * r['D_par']:.1f} +- {1e3 * r['sD_par']:.1f} | "
             f"{1e3 * (r['D_par'] - BETA * K):+.1f} | {r['D_par'] / (BETA * K):+.2f} |")
L.append("")
S5 = {n: restrict(SAMP[n]) for n in SAMP}
cfg = {}
for ref in ["NVSS", "RACS-low"]:
    T = dict(S5["RACS-mid1"])
    T["C"], T["K"] = CORR[ref]
    cfg[f"primary with RACS-mid1 corrected to {ref} (check only; not independent)"] = \
        [S5["NVSS"], T, S5["LoTSS-DR2"], S5["CatWISE S21"], S5["Gaia DR4 clean"]]
cfg["primary without RACS-mid1 (independent surveys)"] = [S5[n] for n in ["NVSS", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"]]
RUN = joint_run(cfg, nproc=10)
OUT["joint"] = {k: joint_summary(*v) for k, v in RUN.items()}
L += ["## Joint Poisson fits", ""]
for k, v in OUT["joint"].items():
    L += fmt_joint(k, v)
open(os.path.join(HERE, "results_week10_posthoc_correct.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week10_posthoc_correct.json"), "w"), indent=1)
print("\n".join(L))
