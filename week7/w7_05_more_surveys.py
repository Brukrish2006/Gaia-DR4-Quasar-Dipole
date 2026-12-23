"""WEEK 7, PART C extension - EXPLORATORY (not pre-registered, except the S22 CatWISE check named in C).

The C1 tracer test (correlation of a survey's cleaned residual map with the Gaia DR4 galaxy map) and the
injection test, repeated on two more samples from the Secrest et al. (2022) package (Zenodo 6784602):
  - CatWISE S22: catwise_agns.fits, W1 < 16.5, |b| > 30, exclude_master_revised masks (the deeper sample
    used by Secrest et al. 2022 and Wagenveld et al. 2025).
  - NVSS: S_1.4 >= 15 mJy, Dec > -40, |b| > 30, nvss_artifacts masks; cleaned in declination (B-spline),
    dust and |ecliptic latitude|.
A Poisson dipole fit (NSIDE 64) is given for context only.
Run:  ~/venvs/dipole/bin/python w7_05_more_surveys.py > more_surveys_run.log 2>&1
Out:  results_week7_more_surveys.md / .json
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
from scipy.interpolate import BSpline
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "week2"))
sys.path.insert(0, HERE)
from dipolefit import NPIX, PIXVEC, ECL_LAT, R_CG, CMB_VEC, BETA, template_values  # noqa: E402
from w7_lib import fit_multi, jk_cov, summarise  # noqa: E402

S22 = os.path.join(HERE, "data", "catwise", "secrest+22_accepted")
TPL = dict(np.load(os.path.join(HERE, "..", "week2", "data", "templates_eq_nside64.npz")))
REG = hp.ang2pix(4, *hp.pix2ang(64, np.arange(NPIX)))
NS, NS_HI = 16, 1024
NP = hp.nside2npix(NS)
VEC16 = np.array(hp.pix2vec(NS, np.arange(NP))).T
GB16 = np.degrees(np.arcsin(np.clip(VEC16 @ R_CG[2], -1, 1)))
DEC16 = np.degrees(np.arcsin(np.clip(VEC16[:, 2], -1, 1)))
_th, _ph = hp.pix2ang(NS, np.arange(NP))
_te, _ = hp.Rotator(coord=["C", "E"])(_th, _ph)
ELAT16 = 90.0 - np.degrees(_te)
DEC64 = np.degrees(np.arcsin(np.clip(PIXVEC[:, 2], -1, 1)))
T0 = time.time()


def say(s=""):
    print(f"[{time.time() - T0:6.0f}s] {s}", flush=True)


def hires_mask(bcut, discs, dec_min=None):
    v = np.array(hp.pix2vec(NS_HI, np.arange(hp.nside2npix(NS_HI)))).T
    m = (np.abs(np.degrees(np.arcsin(np.clip(v @ R_CG[2], -1, 1)))) > bcut).astype(np.float32)
    if dec_min is not None:
        m[np.degrees(np.arcsin(np.clip(v[:, 2], -1, 1))) < dec_min] = 0
    del v
    for ra0, de0, rr in discs:
        m[hp.query_disc(NS_HI, hp.ang2vec(float(ra0), float(de0), lonlat=True), np.radians(float(rr)))] = 0
    return m


def tpl16(name, kind):
    v = template_values(TPL, name, kind)
    v16 = hp.ud_grade(np.where(np.isfinite(v), v, hp.UNSEEN), NS, order_in="RING")
    return np.where(v16 == hp.UNSEEN, np.nan, v16)


def make_X(tlist, keep):
    Z = [(v - v[keep].mean()) / v[keep].std() for v in tlist]
    cols = []
    for z in Z:
        lo, hi = z[keep].min(), z[keep].max()
        inner = np.quantile(z[keep], [0.2, 0.4, 0.6, 0.8])
        tt = np.r_[[lo] * 4, inner, [hi] * 4]
        zc = np.clip(np.where(np.isfinite(z), z, lo), lo, hi - 1e-9 * (hi - lo))
        B = BSpline.design_matrix(zc, tt, 3).toarray()
        cols += [B[:, j] for j in range(1, B.shape[1])]
    for i in range(len(Z)):
        for j in range(i + 1, len(Z)):
            cols.append(Z[i] * Z[j])
    return np.column_stack([(c - c[keep].mean()) / c[keep].std() for c in cols])


def residual16(counts, X, keep, offset):
    N, Xk, n, off = counts[keep], X[keep], VEC16[keep], offset[keep]
    K = Xk.shape[1]

    def parts(p):
        return np.exp(p[0] + Xk @ p[1:1 + K] + off), 1 + n @ p[1 + K:]

    def nll(p):
        g, f = parts(p)
        if np.any(f <= 0):
            return 1e30
        lam = g * f
        return np.sum(lam - N * np.log(lam))

    def grad(p):
        g, f = parts(p)
        lam = g * f
        r = 1 - N / lam
        return np.concatenate([[np.sum(r * lam)], Xk.T @ (r * lam), n.T @ (r * g)])

    p0 = np.concatenate([[np.log(max(N.mean(), 1e-3))], np.zeros(K + 3)])
    p = minimize(nll, p0, jac=grad, method="BFGS", options={"gtol": 1e-7, "maxiter": 20000}).x
    g, f = parts(p)
    r = np.zeros(NP)
    r[keep] = counts[keep] / (g * f) - 1
    return r


# Gaia tracer (as in week 5 and C1) and the DR4 groups
gal_nest = np.load(os.path.join(HERE, "..", "week5", "data", "galaxy_counts_nside16_nest.npy"))
galc = pd.read_csv(os.path.join(HERE, "..", "week5", "data", "crf_in_galaxy_candidates.csv.gz")).drop_duplicates("source_id")
ov_hi = galc[pd.to_numeric(galc.classprob_dsc_combmod_galaxy, errors="coerce") > 0.9]
gal_nest = gal_nest - np.bincount((ov_hi.source_id.astype(np.int64).values // (2 ** 35 * 4 ** 8)).astype(int), minlength=NP)
C16_gal = np.zeros(NP)
C16_gal[hp.nest2ring(NS, np.arange(NP))] = gal_nest
d = pd.read_csv(os.path.join(HERE, "..", "week4", "data", "dr4_crf_matched.csv.gz"),
                usecols=["ra", "dec", "b", "phot_g_mean_mag", "in_quaia"])
d = d[(d.phot_g_mean_mag < 20.0) & (np.abs(d.b) > 30)]
notq = ~d.in_quaia.astype(bool).values
C16_out = np.bincount(hp.ang2pix(NS, d.ra.values[notq], d.dec.values[notq], lonlat=True), minlength=NP).astype(float)
T_d, T_s, T_sc = tpl16("dust", "log"), tpl16("stars", "log"), tpl16("scan_transits", "log")
Rg, Rc = hp.Rotator(coord=["C", "G"]), hp.Rotator(coord=["G", "C"])
phis = np.random.default_rng(78).uniform(20, 340, 200)

SURVEYS = {}
# CatWISE S22
with fits.open(os.path.join(S22, "wise", "reference", "catwise_agns.fits"), memmap=True) as h:
    t = h[1].data
    cw = pd.DataFrame({"ra": np.asarray(t["ra"], float), "dec": np.asarray(t["dec"], float),
                       "b": np.asarray(t["b"], float), "w1": np.asarray(t["w1"], float)})
cw = cw[(cw.w1 < 16.5) & (np.abs(cw.b) > 30)]
mk = fits.open(os.path.join(S22, "wise", "reference", "exclude_master_revised.fits"))[1].data
say(f"CatWISE S22: {len(cw):,} with W1 < 16.5, |b| > 30; {len(mk)} mask discs")
SURVEYS["CatWISE S22 (W1<16.5)"] = {"src": cw, "mask": hires_mask(30, zip(mk["ra"], mk["dec"], mk["radius"])),
                                     "tpl16": [T_d, T_s, np.abs(ELAT16)], "tpl64": [("dust", "log"), ("stars", "log")],
                                     "extra64": "ecl", "dkin": (2 + 1.90 * (1 + 1.07)) * BETA}
# NVSS
with fits.open(os.path.join(S22, "nvss", "reference", "NVSS_CatWISE2020_40arcsec_best_symmetric.fits"), memmap=True) as h:
    t = h[1].data
    nv = pd.DataFrame({"ra": np.asarray(t["RAJ2000"], float), "dec": np.asarray(t["DEJ2000"], float),
                       "S": np.asarray(t["S1_4"], float)})
nv = nv.drop_duplicates(["ra", "dec"])
gb_nv = hp.Rotator(coord=["C", "G"])(np.radians(90 - nv.dec.values), np.radians(nv.ra.values))[0]
nv = nv[(nv.S >= 15) & (nv.dec > -40) & (np.abs(90 - np.degrees(gb_nv)) > 30)]
art = fits.open(os.path.join(S22, "nvss", "reference", "nvss_artifacts.fits"))[1].data
say(f"NVSS: {len(nv):,} with S >= 15 mJy, Dec > -40, |b| > 30; {len(art)} artifact discs")
SURVEYS["NVSS (S>=15 mJy)"] = {"src": nv, "mask": hires_mask(30, zip(art["ra"], art["dec"], art["radius"]), dec_min=-40),
                               "tpl16": [T_d, DEC16, np.abs(ELAT16)], "tpl64": [("dust", "log")], "extra64": "dec",
                               "dkin": (2 + 0.74 * (1 + 0.75)) * BETA}

OUT = {}
for nm, S in SURVEYS.items():
    cov16 = hp.ud_grade(S["mask"], NS)
    cov64 = hp.ud_grade(S["mask"], 64)
    keep16 = (cov16 > 0.8) & np.isfinite(T_d) & np.isfinite(T_s) & np.isfinite(T_sc) & np.all([np.isfinite(v) for v in S["tpl16"]], axis=0)
    off = np.log(np.where(cov16 > 0, cov16, 1.0))
    C16 = np.bincount(hp.ang2pix(NS, S["src"].ra.values, S["src"].dec.values, lonlat=True), minlength=NP).astype(float)
    r_s = residual16(C16, make_X(S["tpl16"], keep16), keep16, off)
    Xg = make_X([T_d, T_s, T_sc], keep16)
    r_gal = residual16(C16_gal, Xg, keep16, np.zeros(NP))
    r_out = residual16(C16_out, Xg, keep16, np.zeros(NP))
    gf = Rg.rotate_map_pixel(r_gal)
    rots = [Rc.rotate_map_pixel(hp.Rotator(rot=[p, 0, 0]).rotate_map_pixel(gf)) for p in phis]
    base = Rc.rotate_map_pixel(gf)

    def corr(a, b):
        return float(np.corrcoef(a[keep16], b[keep16])[0, 1])

    res = {"n": int(C16[keep16].sum()), "cells16": int(keep16.sum())}
    for lab, r in [("survey", r_s), ("DR4 not in Quaia (positive control)", r_out)]:
        nl = np.array([corr(r, tr) for tr in rots])
        res[lab] = {"r": corr(r, base), "null_mean": float(nl.mean()), "null_sd": float(nl.std()),
                    "sig": float((corr(r, base) - nl.mean()) / nl.std())}
        say(f"{nm} C1 {lab:36s}: r = {res[lab]['r']:+.3f}; null {nl.mean():+.3f} +- {nl.std():.3f}; {res[lab]['sig']:+.1f} sd")
    inj = {}
    for f in [0.01, 0.02, 0.05, 0.10]:
        s16 = f * C16[keep16].sum() / C16_out[keep16].sum()
        rm = residual16(C16 + s16 * C16_out * cov16, make_X(S["tpl16"], keep16), keep16, off)
        inj[str(f)] = {"r": corr(rm, base), "sd": float((corr(rm, base) - res["survey"]["null_mean"]) / res["survey"]["null_sd"])}
        say(f"{nm} injection f = {f:.2f}: r = {inj[str(f)]['r']:+.3f} ({inj[str(f)]['sd']:+.1f} sd)")
    res["injection"] = inj
    # context dipole at NSIDE 64 (cells fully inside the mask)
    from dipolefit import design
    keep64 = cov64 >= 0.9999
    if S["extra64"] == "ecl":
        ex = [np.abs(ECL_LAT)]
    else:
        from dipolefit import _bspline_cols, _z
        ex = _bspline_cols(_z(DEC64, keep64), keep64)
    X, k = design(TPL, S["tpl64"], keep64, "L1", extra=ex)
    C64 = np.bincount(hp.ang2pix(64, S["src"].ra.values, S["src"].dec.values, lonlat=True), minlength=NPIX).astype(float)
    r64 = fit_multi(C64, k, X)
    arr = np.array([fit_multi(C64, k & (REG != rr), X)["d"] for rr in np.unique(REG[k])])
    sm = summarise(r64["d"], jk_cov(arr), S["dkin"])
    res["dipole_context"] = {**sm, "n64": r64["nsrc"]}
    say(f"{nm} dipole (context, |b|>30): D {1e3 * sm['D']:.1f} +- {1e3 * sm['sD']:.1f} (l,b)=({sm['l']:.0f},{sm['b']:.0f}) "
        f"angle {sm['angle_cmb']:.0f}  R {sm['R']:+.2f} +- {sm['sR']:.2f}")
    OUT[nm] = res

L = ["# Week 7C extension (EXPLORATORY): the Gaia galaxy-map test on CatWISE S22 and NVSS", "",
     "Same method as C1 (NSIDE 16 residual maps, 200 rotations of the tracer about the Galactic pole). "
     "Injection: a fraction f of DR4 not-in-Quaia-like sources mixed into the survey's counts. D in 10^-3.", ""]
for nm, r in OUT.items():
    dc = r["dipole_context"]
    L += [f"## {nm}", "", f"- sources in kept NSIDE-16 cells: {r['n']:,}",
          f"- C1 survey: r = {r['survey']['r']:+.3f} (null {r['survey']['null_mean']:+.3f} +- {r['survey']['null_sd']:.3f}; "
          f"{r['survey']['sig']:+.1f} sd)",
          f"- positive control (DR4 not in Quaia, same cells): r = {r['DR4 not in Quaia (positive control)']['r']:+.3f} "
          f"({r['DR4 not in Quaia (positive control)']['sig']:+.1f} sd)",
          "- injection: " + ", ".join(f"f = {f}: {v['r']:+.3f} ({v['sd']:+.1f} sd)" for f, v in r["injection"].items()),
          f"- dipole for context (|b| > 30, simple cleaning): D = {1e3 * dc['D']:.1f} +- {1e3 * dc['sD']:.1f}, "
          f"(l, b) = ({dc['l']:.0f}, {dc['b']:.0f}), {dc['angle_cmb']:.0f} deg from the CMB, R = {dc['R']:+.2f} +- {dc['sR']:.2f}", ""]
with open(os.path.join(HERE, "results_week7_more_surveys.md"), "w") as f:
    f.write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week7_more_surveys.json"), "w"), indent=1)
say("Wrote results_week7_more_surveys.md/.json")
