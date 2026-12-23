"""UNBLINDING - the true dipole directions (PREREG_week4_clean_sample.md section 6).

Gates G1-G3 passed (weeks 2 and 5); go-ahead from Harsha on 23 Dec 2026, 12:27 IST.
Reports, for the clean DR4 sample (CRF, G < 20, in Quaia) and for Quaia (L4 with Quaia's
templates), at |b| > 40 (primary) and |b| > 30:
  true direction (l, b); angle to the CMB dipole (264.021, 48.253); the component along the
  CMB direction with its error; the chance that a random direction lies that close to the
  CMB direction. Errors: jackknife (NSIDE 4) x kappa = 1.70 from week 5 (calibrated on the
  clean sample; applied to Quaia as an approximation).
Exploratory, not pre-registered: the same for all DR4 CRF and for the not-in-Quaia group.

Run:  ~/venvs/dipole/bin/python w6_unblind.py
Out:  results_week6_unblinded.md, results_week6_unblinded.json, fig_week6_directions.png
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import multiprocessing as mp
import numpy as np
import healpy as hp
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join("..", "week2"))
from dipolefit import NPIX, GAL_B, CMB_VEC, BETA, geo_mask, vec_to_lb, design, fit, count_slope_x  # noqa: E402

TPL = dict(np.load(os.path.join("..", "week2", "data", "templates_eq_nside64.npz")))
SPEC_DR4 = [("dust", "log"), ("stars", "log"), ("scan_transits", "log")]
SPEC_Q = [("dust", "log"), ("stars", "log"), ("m10", "lin"), ("unwise", "log"), ("unwisescan", "log")]
KAPPA = json.load(open(os.path.join("..", "week5", "results_week5_errors.json")))["models"]["conservative"]["kappa"]
REG = hp.ang2pix(4, *hp.pix2ang(64, np.arange(NPIX)))
BCUTS = [40, 30]
NPROC = min(20, os.cpu_count() or 1)
rng = np.random.default_rng(31)


def say(s=""):
    print(s, flush=True)


d = pd.read_csv(os.path.join("..", "week4", "data", "dr4_crf_matched.csv.gz"),
                usecols=["ra", "dec", "phot_g_mean_mag", "in_quaia"])
d = d[d.phot_g_mean_mag < 20.0]
inq = d.in_quaia.astype(bool).values
pix = hp.ang2pix(64, d.ra.values, d.dec.values, lonlat=True)
gmag = d.phot_g_mean_mag.values

from astropy.io import fits
with fits.open(os.path.join("..", "week1", "data", "quaia", "quaia_G20.0.fits"), memmap=True) as h:
    t = h[1].data
    qg = np.asarray(t["phot_g_mean_mag"], float)
    qpix = hp.ang2pix(64, np.asarray(t["ra"], float), np.asarray(t["dec"], float), lonlat=True)

SAMPLES = {
    "DR4 clean (CRF, in Quaia)": (pix[inq], gmag[inq], SPEC_DR4, True),
    "Quaia (DR3)": (qpix[qg < 20.0], qg[qg < 20.0], SPEC_Q, True),
    "DR4 all CRF [exploratory]": (pix, gmag, SPEC_DR4, False),
    "DR4 not in Quaia [exploratory]": (pix[~inq], gmag[~inq], SPEC_DR4, False),
}


def analyse(args):
    name, bc = args
    p, g, spec, _ = SAMPLES[name]
    C = np.bincount(p, minlength=NPIX).astype(float)
    X, k = design(TPL, spec, geo_mask(bc), "L4")
    r = fit(C, k, X)
    arr = np.array([fit(C, k & (REG != rr), X)["d"] for rr in np.unique(REG[k])])
    n = len(arr)
    cov = KAPPA ** 2 * (n - 1) / n * (arr - arr.mean(0)).T @ (arr - arr.mean(0))
    x = count_slope_x(g[np.abs(GAL_B[p]) > 30], 20.0)
    return name, bc, r["d"], cov, (2 + 2 * x) * BETA


jobs = [(nm, bc) for nm in SAMPLES for bc in BCUTS]
with mp.get_context("fork").Pool(min(NPROC, len(jobs))) as pool:
    OUT = pool.map(analyse, jobs)

L = ["# Unblinded dipole directions", "",
     "Gates G1-G3 passed; go-ahead from Harsha on 23 Dec 2026, 12:27 IST. L4 cleaning; errors = jackknife x "
     f"{KAPPA:.2f} (week-5 calibration). CMB dipole direction (l, b) = (264.0, 48.3). D in 10^-3.", "",
     "| sample | mask | D | direction (l, b) | error circle 68% / 95% | angle to CMB | component along CMB | D_kin | "
     "chance a random direction is this close |", "|---|---|---|---|---|---|---|---|---|"]
RES = {}
for name, bc, dv, cov, dk in OUT:
    D = float(np.linalg.norm(dv))
    u = dv / D
    sD = float(np.sqrt(u @ cov @ u))
    l, b = vec_to_lb(dv)
    ang = float(np.degrees(np.arccos(np.clip(u @ CMB_VEC, -1, 1))))
    draws = rng.multivariate_normal(dv, cov, 20000)
    angs = np.degrees(np.arccos(np.clip(draws @ u / np.linalg.norm(draws, axis=1), -1, 1)))
    lo, hi = np.percentile(angs, [68, 95])                 # error-circle radii around the measured direction
    par = float(dv @ CMB_VEC)
    spar = float(np.sqrt(CMB_VEC @ cov @ CMB_VEC))
    chance = (1 - np.cos(np.radians(ang))) / 2
    RES[f"{name}|{bc}"] = {"D": D, "sD": sD, "l": l, "b": b, "angle_cmb": ang, "circle_68_95": [float(lo), float(hi)],
                           "D_par": par, "sD_par": spar, "dkin": dk, "chance": float(chance),
                           "draws_lb": [vec_to_lb(v) for v in draws[:400]]}
    say(f"{name:32s} |b|>{bc}: D {1e3 * D:6.1f} +- {1e3 * sD:4.1f}  (l,b) = ({l:5.1f},{b:5.1f})  "
        f"circle {lo:.0f}/{hi:.0f} deg  angle to CMB {ang:5.1f} deg  along CMB {1e3 * par:6.1f} +- {1e3 * spar:4.1f}  "
        f"D_kin {1e3 * dk:.1f}  chance {chance:.3f}")
    L.append(f"| {name} | {bc} | {1e3 * D:.1f} +- {1e3 * sD:.1f} | {l:.0f}, {b:.0f} | {lo:.0f} / {hi:.0f} deg | {ang:.0f} deg | "
             f"{1e3 * par:.1f} +- {1e3 * spar:.1f} | {1e3 * dk:.1f} | {chance:.3f} |")

c = RES["DR4 clean (CRF, in Quaia)|40"]
L += ["", "## Primary result (clean DR4 sample, |b| > 40)", "",
      f"Direction (l, b) = ({c['l']:.0f}, {c['b']:.0f}), error circle {c['circle_68_95'][0]:.0f} deg (68%) / "
      f"{c['circle_68_95'][1]:.0f} deg (95%); {c['angle_cmb']:.0f} deg from the CMB dipole, so the CMB direction is "
      f"{'inside the 68%' if c['angle_cmb'] <= c['circle_68_95'][0] else ('inside the 95%' if c['angle_cmb'] <= c['circle_68_95'][1] else 'outside the 95%')} "
      f"error circle. Component along the CMB direction "
      f"{1e3 * c['D_par']:.1f} +- {1e3 * c['sD_par']:.1f} x 10^-3, against {1e3 * c['dkin']:.1f} expected from our motion "
      f"({(c['D_par'] - c['dkin']) / c['sD_par']:+.1f} sigma). A random direction would land this close to the CMB "
      f"direction with probability {c['chance']:.3f}.", "",
      "Rows marked [exploratory] were not pre-registered."]
with open("results_week6_unblinded.md", "w") as f:
    f.write("\n".join(L) + "\n")
json.dump(RES, open("results_week6_unblinded.json", "w"), indent=1)

fig = plt.figure(figsize=(10, 6))
hp.mollview(np.full(12, hp.UNSEEN), fig=fig.number, title="Dipole directions (galactic), |b| > 40", cbar=False)
hp.graticule(dpar=30, dmer=60, alpha=0.4)
hp.projscatter(264.021, 48.253, lonlat=True, marker="*", s=300, color="k", label="CMB dipole (our motion)")
for name, col, mk in [("DR4 clean (CRF, in Quaia)", "C0", "o"), ("Quaia (DR3)", "C1", "s"),
                      ("DR4 all CRF [exploratory]", "C2", "^"), ("DR4 not in Quaia [exploratory]", "C3", "v")]:
    rr = RES[f"{name}|40"]
    lb = np.array(rr["draws_lb"])
    hp.projscatter(lb[:, 0], lb[:, 1], lonlat=True, s=2, color=col, alpha=0.15)
    hp.projscatter(rr["l"], rr["b"], lonlat=True, marker=mk, s=120, color=col, edgecolor="k", label=name)
plt.legend(loc="lower left", fontsize=8, bbox_to_anchor=(0.0, -0.18), ncol=2)
plt.savefig("fig_week6_directions.png", dpi=120, bbox_inches="tight")
say("Wrote results_week6_unblinded.md, results_week6_unblinded.json, fig_week6_directions.png")
