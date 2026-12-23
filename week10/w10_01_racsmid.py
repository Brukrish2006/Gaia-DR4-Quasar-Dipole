"""WEEK 10 A - RACS-mid1: problems in the survey itself (PREREG_week10.md A0-A8) and the joint-fit rerun JA.

Run:  nohup ~/venvs/dipole/bin/python w10_01_racsmid.py > racsmid_run.log 2>&1 &
Out:  results_week10_racsmid.md / .json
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
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from w10_lib import (NP, NS, BETA, C_KMS, CMB_VEC, GB16, keep_of, make_X, hires_mask, count_slope_flux, T_D, unitvec,  # noqa
                     load_samples, restrict, joint_run, joint_summary, fmt_joint, jkcov)
sys.path.insert(0, os.path.join(HERE, "..", "week9"))
from w9_common import jk_dipole  # noqa: E402

T0 = time.time()


def say(s=""):
    print(f"[{time.time() - T0:6.0f}s] {s}", flush=True)


D9 = os.path.join(HERE, "..", "week9", "data", "racsmid")
with fits.open(os.path.join(D9, "RACS-mid1_noscale_srl.fits"), memmap=True) as h:
    t = h[1].data
    R = pd.DataFrame({"ra": np.asarray(t["RA"], float), "dec": np.asarray(t["DEC"], float),
                      "S": 1e3 * np.asarray(t["Total_flux"], float), "psf": np.asarray(t["PSF_Maj"], float),
                      "alt": np.asarray(t["ALT"], float), "mjd": np.asarray(t["Scan_start_MJD"], float),
                      "tcs": np.asarray(t["Tile_centre_sep"], float), "tile": np.asarray(t["Tile_ID"]).astype(str)})
say(f"RACS-mid1 rows: {len(R):,}")
rms = hp.read_map(os.path.join(D9, "RACS-mid1.iqr.hpx"))
good = np.isfinite(rms) & (rms > 0) & (rms != hp.UNSEEN)
rms16 = hp.ud_grade(np.where(good, rms, hp.UNSEEN), NS)
T_rms = np.where(rms16 > 0, np.log10(np.where(rms16 > 0, rms16, 1.0)), np.nan)
X0_SLOPE = count_slope_flux(R.S.values[R.dec.values < 49], 15.0)
M_BASE = hires_mask(30, dec_max=49) * good.astype(np.float32)


def sel(smin=15.0, dec_max=49.0, tcs_max=None):
    s = (R.S >= smin) & (R.S <= 1000) & (R.dec < dec_max)
    if tcs_max is not None:
        s &= R.tcs < tcs_max
    return R[s].reset_index(drop=True)


def cell_median(df, col, log=False):
    pix = hp.ang2pix(NS, df.ra.values, df.dec.values, lonlat=True)
    v = np.log10(df[col].values) if log else df[col].values
    med = pd.Series(v).groupby(pix).median()
    out = np.full(NP, np.nan)
    out[med.index.values] = med.values
    return out


def run(df, cov_hi, extra, K, label):
    cov = hp.ud_grade(cov_hi, NS)
    tl = [T_D, T_rms] + list(extra)
    keep = keep_of(cov, tl)
    off = np.log(np.where(cov > 0, cov, 1.0))
    C = np.bincount(hp.ang2pix(NS, df.ra.values, df.dec.values, lonlat=True), minlength=NP).astype(float)
    X = make_X(tl, keep)
    r = jk_dipole(C, X, keep, off)
    dk = K * BETA
    rec = {"label": label, "n_src": int(C[keep].sum()), "n_cells": int(keep.sum()), "K": K, "dkin": dk,
           "D": r["D"], "sD": r["sD"], "l": r["l"], "b": r["b"], "angle_cmb": r["angle_cmb"],
           "D_par": r["D_par"], "sD_par": r["sD_par"], "R": r["D_par"] / dk, "sR": r["sD_par"] / dk}
    say(f"{label}: {rec['n_src']:,} in {rec['n_cells']} cells; CMB comp {1e3 * rec['D_par']:.1f} +- {1e3 * rec['sD_par']:.1f} "
        f"(R = {rec['R']:+.2f}); D = {1e3 * rec['D']:.1f} towards ({rec['l']:.0f}, {rec['b']:.0f})")
    return rec


OUT = {"A": {}}
K0 = 2 + X0_SLOPE * 1.75
base = sel()
T_psf, T_alt = cell_median(base, "psf", log=True), cell_median(base, "alt")
T_mjd, T_tcs = cell_median(base, "mjd"), cell_median(base, "tcs")
OUT["A"]["A0"] = run(base, M_BASE, [], K0, "A0 baseline")
OUT["A"]["A1"] = run(base, M_BASE, [T_psf], K0, "A1 + PSF_Maj")
OUT["A"]["A2"] = run(base, M_BASE, [T_alt], K0, "A2 + elevation")
OUT["A"]["A3"] = run(base, M_BASE, [T_mjd], K0, "A3 + epoch")
OUT["A"]["A4"] = run(base, M_BASE, [T_tcs], K0, "A4 + tile-centre separation")
OUT["A"]["A5"] = run(base, M_BASE, [T_psf, T_alt, T_mjd, T_tcs], K0, "A5 all four")

# A6: tile centres from each tile's sources (all fluxes), footprint within 2 deg of a centre
cent = {}
for tid, g in R.groupby("tile"):
    v = unitvec(g.ra.values, g.dec.values)
    s = np.radians(g.tcs.values)
    i0 = int(np.argmin(s))

    def res(p, v=v, s=s):
        c = unitvec(np.array([p[0]]), np.array([p[1]]))[0]
        return np.arccos(np.clip(v @ c, -1, 1)) - s
    sol = least_squares(res, [g.ra.values[i0], g.dec.values[i0]], x_scale=[0.1, 0.1])
    cent[tid] = (sol.x[0] % 360, sol.x[1], float(np.degrees(np.sqrt(np.mean(sol.fun ** 2)))) * 3600)
cra = np.array([c[0] for c in cent.values()])
cde = np.array([c[1] for c in cent.values()])
crms = np.array([c[2] for c in cent.values()])
say(f"tile centres: {len(cent)}; median fit rms {np.median(crms):.2f} arcsec, 99th pct {np.percentile(crms, 99):.1f}")
tree = cKDTree(unitvec(cra, cde))
dmin, _ = tree.query(unitvec(base.ra.values, base.dec.values))
dmin = np.degrees(2 * np.arcsin(dmin / 2))
inconsist = float(np.mean((dmin < 2.0) & (base.tcs.values >= 2.0)))
say(f"sources within 2 deg of some tile centre but >= 2 deg from their own tile's: {100 * inconsist:.2f}%")
foot = np.zeros(hp.nside2npix(1024), np.float32)
for a, d in zip(cra, cde):
    foot[hp.query_disc(1024, hp.ang2vec(a, d, lonlat=True), np.radians(2.0))] = 1
OUT["A"]["A6"] = run(sel(tcs_max=2.0), M_BASE * foot, [], K0, "A6 Tile_centre_sep < 2 deg")
OUT["A"]["A6"]["inconsistent_share"] = inconsist
OUT["A"]["A6"]["centre_fit_rms_arcsec_median"] = float(np.median(crms))
if inconsist > 0.05:
    sub = base[dmin < 2.0].reset_index(drop=True)
    OUT["A"]["A6g"] = run(sub, M_BASE * foot, [], K0, "A6g (deviation: nearest-centre distance < 2 deg)")
OUT["A"]["A7"] = run(sel(dec_max=30.0), hires_mask(30, dec_max=30) * good.astype(np.float32), [], K0, "A7 Dec < +30")
for sc in [20.0, 30.0, 50.0]:
    xs = count_slope_flux(R.S.values[R.dec.values < 49], sc)
    OUT["A"][f"A8_{int(sc)}"] = run(sel(smin=sc), M_BASE, [], 2 + xs * 1.75, f"A8 S >= {int(sc)} mJy (x = {xs:.2f})")
    OUT["A"][f"A8_{int(sc)}"]["x"] = xs
OUT["A"]["A0"]["x"] = X0_SLOPE

a0 = OUT["A"]["A0"]
thr = a0["D_par"] - 1.5 * a0["sD_par"]
found = [k for k in ["A1", "A2", "A3", "A4", "A5", "A6", "A7"] if OUT["A"][k]["D_par"] < thr]
expl = [k for k in found if OUT["A"][k]["D_par"] - OUT["A"][k]["dkin"] < 2 * OUT["A"][k]["sD_par"]]
OUT["A_verdict"] = {"threshold": thr, "found": found, "explained": expl,
                    "text": ("survey systematic found in " + ", ".join(found) if found else "no survey systematic found")
                    + ("; RACS-mid1 excess explained by " + ", ".join(expl) if expl else "; excess not explained")}
say(OUT["A_verdict"]["text"])

# JA: joint fit, week-9 primary set with RACS-mid1 cleaned as A5
SAMP = load_samples(["NVSS", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean", "RACS-mid1"])
rm = SAMP["RACS-mid1"]
for k_, v_ in zip(["psf", "alt", "mjd", "tcs"], [T_psf, T_alt, T_mjd, T_tcs]):
    pass
SA = {nm: restrict(SAMP[nm]) for nm in ["NVSS", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"]}
SA["RACS-mid1 (A5)"] = restrict(rm, extra=[T_psf, T_alt, T_mjd, T_tcs])
SB = {nm: restrict(SAMP[nm]) for nm in ["NVSS", "RACS-mid1", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"]}
res = joint_run({"week-9 primary (rerun)": list(SB.values()), "JA: RACS-mid1 as A5": list(SA.values())})
OUT["JA"] = {k: joint_summary(*v) for k, v in res.items()}
for k, v in OUT["JA"].items():
    say(" | ".join(fmt_joint(k, v)))

L = ["# Week 10 A: RACS-mid1 survey checks", "",
     "Pre-registered in PREREG_week10.md (tag prereg-week10). NSIDE 16, |b| > 30, raw cleaning dust + log RMS map, "
     "jackknife over NSIDE-4 regions. D in 10^-3; R = CMB component / D_kin.", "",
     "| run | sources | cells | K | CMB component | R | D, (l, b) |", "|---|---|---|---|---|---|---|"]
for k, s in OUT["A"].items():
    L.append(f"| {s['label']} | {s['n_src']:,} | {s['n_cells']} | {s['K']:.2f} | {1e3 * s['D_par']:.1f} +- {1e3 * s['sD_par']:.1f} | "
             f"{s['R']:+.2f} +- {s['sR']:.2f} | {1e3 * s['D']:.1f} +- {1e3 * s['sD']:.1f}, ({s['l']:.0f}, {s['b']:.0f}) |")
L += ["", f"- Tile centres fitted: {len(cent)}; median rms of the fit {np.median(crms):.2f} arcsec. Sources within 2 deg of "
      f"some tile centre but not of their own: {100 * inconsist:.2f}%.",
      f"- Rule threshold (A0 - 1.5 sigma): {1e3 * thr:.1f}e-3.", f"- **Verdict (pre-registered): {OUT['A_verdict']['text']}**", "",
      "## JA: joint fit with RACS-mid1 cleaned as A5", ""]
for k, v in OUT["JA"].items():
    L += fmt_joint(k, v)
open(os.path.join(HERE, "results_week10_racsmid.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week10_racsmid.json"), "w"), indent=1)
say("Wrote results_week10_racsmid.md/.json")
