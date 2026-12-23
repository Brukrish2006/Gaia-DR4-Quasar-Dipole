"""WEEK 8 - RACS-low local-structure test and the radio-corrected cross-survey fit
(PREREG_week8.md, tag prereg-week8).

A: RACS-low residual map vs the Gaia DR4 galaxy map (null: 200 rotations), injection, and the dipole with and
   without the Gaia map as a template.
B: NVSS, RACS-low, CatWISE S21 and Gaia DR4 clean, all at NSIDE 16 with the same pipeline, |b| > 30, each with and
   without the Gaia map as a template; cross-survey models M0, M2, M2 + aberration, M3, M4 on both sets.
C: diagnostic quadrupole amplitudes (NSIDE 64).
Run:  nohup ~/venvs/dipole/bin/python w8_01_racs_and_fit.py > racs_run.log 2>&1 &
Out:  results_week8.md / .json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import time
import multiprocessing as mp
import numpy as np
import healpy as hp
import pandas as pd
from astropy.io import fits
from scipy.interpolate import BSpline
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2d

HERE = os.path.dirname(os.path.abspath(__file__))
W7 = os.path.join(HERE, "..", "week7")
sys.path.insert(0, os.path.join(HERE, "..", "week2"))
sys.path.insert(0, W7)
from dipolefit import R_CG, CMB_VEC, BETA, template_values, vec_to_lb  # noqa: E402

C_KMS = 299792.458
TPL = dict(np.load(os.path.join(HERE, "..", "week2", "data", "templates_eq_nside64.npz")))
KAPPA = json.load(open(os.path.join(HERE, "..", "week5", "results_week5_errors.json")))["models"]["conservative"]["kappa"]
S22 = os.path.join(W7, "data", "catwise", "secrest+22_accepted")
NS, NS_HI = 16, 1024
NP = hp.nside2npix(NS)
VEC16 = np.array(hp.pix2vec(NS, np.arange(NP))).T
GB16 = np.degrees(np.arcsin(np.clip(VEC16 @ R_CG[2], -1, 1)))
_th, _ph = hp.pix2ang(NS, np.arange(NP))
_te, _ = hp.Rotator(coord=["C", "E"])(_th, _ph)
ELAT16 = 90.0 - np.degrees(_te)
REG16 = hp.ang2pix(4, *hp.pix2ang(NS, np.arange(NP)))
T0 = time.time()


def say(s=""):
    print(f"[{time.time() - T0:6.0f}s] {s}", flush=True)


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


def pfit(counts, X, keep, offset, dipole=True):
    N, Xk, n, off = counts[keep], X[keep], VEC16[keep], offset[keep]
    K = Xk.shape[1]

    def parts(p):
        return np.exp(p[0] + Xk @ p[1:1 + K] + off), (1 + n @ p[1 + K:]) if dipole else np.ones(N.size)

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
        out = [[np.sum(r * lam)], Xk.T @ (r * lam)]
        if dipole:
            out.append(n.T @ (r * g))
        return np.concatenate(out)

    p0 = np.concatenate([[np.log(max(N.mean(), 1e-3))], np.zeros(K + (3 if dipole else 0))])
    p = minimize(nll, p0, jac=grad, method="BFGS", options={"gtol": 1e-8, "maxiter": 40000}).x
    g, f = parts(p)
    lam = np.zeros(NP)
    lam[keep] = g * f
    return {"d": R_CG @ p[1 + K:] if dipole else None, "coef": p[1:1 + K], "lam": lam}


def hires_mask(bcut, discs=(), dec_min=None, dec_max=None):
    v = np.array(hp.pix2vec(NS_HI, np.arange(hp.nside2npix(NS_HI)))).T
    m = (np.abs(np.degrees(np.arcsin(np.clip(v @ R_CG[2], -1, 1)))) > bcut).astype(np.float32)
    dec = np.degrees(np.arcsin(np.clip(v[:, 2], -1, 1)))
    if dec_min is not None:
        m[dec <= dec_min] = 0
    if dec_max is not None:
        m[dec >= dec_max] = 0
    del v, dec
    for ra0, de0, rr in discs:
        m[hp.query_disc(NS_HI, hp.ang2vec(float(ra0), float(de0), lonlat=True), np.radians(float(rr)))] = 0
    return m


def keep_of(cov, tlist):
    k = (cov > 0.8) & (np.abs(GB16) > 30) & np.all([np.isfinite(t) for t in tlist + [T_d, T_s, T_sc]], axis=0)
    for l0, b0, rr in [(279.5, -36.5, 10.0), (302.80, -44.30, 3.0)]:
        k[hp.query_disc(NS, R_CG.T @ np.array(hp.ang2vec(l0, b0, lonlat=True)), np.radians(rr))] = False
    return k


def residual(counts, X, keep, off):
    lam = pfit(counts, X, keep, off)["lam"]
    r = np.zeros(NP)
    r[keep] = counts[keep] / lam[keep] - 1
    return r


# ------------------------------------ inputs --------------------------------------------
T_d, T_s, T_sc = tpl16("dust", "log"), tpl16("stars", "log"), tpl16("scan_transits", "log")
gal_nest = np.load(os.path.join(HERE, "..", "week5", "data", "galaxy_counts_nside16_nest.npy"))
galc = pd.read_csv(os.path.join(HERE, "..", "week5", "data", "crf_in_galaxy_candidates.csv.gz")).drop_duplicates("source_id")
ov_hi = galc[pd.to_numeric(galc.classprob_dsc_combmod_galaxy, errors="coerce") > 0.9]
gal_nest = gal_nest - np.bincount((ov_hi.source_id.astype(np.int64).values // (2 ** 35 * 4 ** 8)).astype(int), minlength=NP)
C_gal = np.zeros(NP)
C_gal[hp.nest2ring(NS, np.arange(NP))] = gal_nest
d4 = pd.read_csv(os.path.join(HERE, "..", "week4", "data", "dr4_crf_matched.csv.gz"),
                 usecols=["ra", "dec", "b", "phot_g_mean_mag", "in_quaia"])
d4 = d4[d4.phot_g_mean_mag < 20.0]
inq = d4.in_quaia.astype(bool).values
C_out = np.bincount(hp.ang2pix(NS, d4.ra.values[~inq & (np.abs(d4.b.values) > 30)],
                               d4.dec.values[~inq & (np.abs(d4.b.values) > 30)], lonlat=True), minlength=NP).astype(float)

rk = np.load(os.path.join(HERE, "data", "racs_low_dr1.npz"))
racs_all = pd.DataFrame({k: rk[k] for k in rk.files})
noise_cell = pd.Series(racs_all.noise.values).groupby(hp.ang2pix(NS, racs_all.ra.values, racs_all.dec.values, lonlat=True)).median()
T_noise = np.full(NP, np.nan)
T_noise[noise_cell.index.values] = np.log10(noise_cell.values)
racs = racs_all[(racs_all.total_flux >= 15) & (racs_all.total_flux <= 1000) & (racs_all.dec > -77) & (racs_all.dec < 29)]
say(f"RACS-low DR1: {len(racs_all):,} sources; with 15-1000 mJy and -77 < Dec < 29: {len(racs):,}")

with fits.open(os.path.join(S22, "nvss", "reference", "NVSS_CatWISE2020_40arcsec_best_symmetric.fits"), memmap=True) as h:
    t = h[1].data
    nv = pd.DataFrame({"ra": np.asarray(t["RAJ2000"], float), "dec": np.asarray(t["DEJ2000"], float), "S": np.asarray(t["S1_4"], float)})
nv = nv.drop_duplicates(["ra", "dec"])
nv = nv[(nv.S >= 15) & (nv.dec > -40)]
art = fits.open(os.path.join(S22, "nvss", "reference", "nvss_artifacts.fits"))[1].data
with fits.open(os.path.join(W7, "data", "catwise", "catwise_agns_masked_final_w1lt16p5_alpha.fits"), memmap=True) as h:
    t = h[1].data
    cw = pd.DataFrame({"ra": np.asarray(t["ra"], float), "dec": np.asarray(t["dec"], float), "b": np.asarray(t["b"], float),
                       "w1": np.asarray(t["w1"], float)})
cw = cw[(cw.w1 < 16.4) & (np.abs(cw.b) > 30)]
mk = fits.open(os.path.join(W7, "data", "catwise", "MASKS_exclude_master_final.fits"))[1].data

SAMPLES = {
    "NVSS": dict(src=nv, mask=hires_mask(30, list(zip(art["ra"], art["dec"], art["radius"])), dec_min=-40), tl=[T_d],
                 K=2 + 0.74 * 1.75, kappa=1.0, radio=True),
    "RACS-low": dict(src=racs, mask=hires_mask(30, dec_min=-77, dec_max=29), tl=[T_d], K=2 + 0.72 * 1.88, kappa=1.0, radio=True),
    "RACS-low, Dec < -40": dict(src=racs, mask=hires_mask(30, dec_min=-77, dec_max=-40), tl=[T_d], K=2 + 0.72 * 1.88,
                                kappa=1.0, radio=True),
    "CatWISE S21": dict(src=cw, mask=hires_mask(30, list(zip(mk["ra"], mk["dec"], mk["radius"]))), tl=[T_d, T_s, np.abs(ELAT16)],
                        K=2 + 1.7 * 2.26, kappa=1.0, radio=False),
    "Gaia DR4 clean": dict(src=d4[inq], mask=hires_mask(30), tl=[T_d, T_s, T_sc], K=4.85, kappa=KAPPA, radio=False),
}
say("masks built")

# Gaia tracer residual (dipole removed, for C1) and template (dipole kept), per keep
Rg, Rc = hp.Rotator(coord=["C", "G"]), hp.Rotator(coord=["G", "C"])
phis = np.random.default_rng(81).uniform(20, 340, 200)


def analyse(name, tl_override=None):
    S = SAMPLES[name]
    tl = S["tl"] if tl_override is None else tl_override
    cov = hp.ud_grade(S["mask"], NS)
    keep = keep_of(cov, tl)
    off = np.log(np.where(cov > 0, cov, 1.0))
    C = np.bincount(hp.ang2pix(NS, S["src"].ra.values, S["src"].dec.values, lonlat=True), minlength=NP).astype(float)
    X0 = make_X(tl, keep)
    Xg = make_X([T_d, T_s, T_sc], keep)
    out = {"n": int(C[keep].sum()), "cells": int(keep.sum())}
    # C1
    r_s = residual(C, X0, keep, off)
    r_gal = residual(C_gal, Xg, keep, np.zeros(NP))
    r_out = residual(C_out, Xg, keep, np.zeros(NP))
    gf = Rg.rotate_map_pixel(r_gal)
    base = Rc.rotate_map_pixel(gf)
    rots = [Rc.rotate_map_pixel(hp.Rotator(rot=[p, 0, 0]).rotate_map_pixel(gf)) for p in phis]

    def corr(a, b):
        return float(np.corrcoef(a[keep], b[keep])[0, 1])

    for lab, r in [("survey", r_s), ("positive control", r_out)]:
        nl = np.array([corr(r, tr) for tr in rots])
        out[f"C1 {lab}"] = {"r": corr(r, base), "null_mean": float(nl.mean()), "null_sd": float(nl.std()),
                            "sig": float((corr(r, base) - nl.mean()) / nl.std())}
    out["injection"] = {}
    for f in [0.01, 0.02, 0.05, 0.10]:
        s16 = f * C[keep].sum() / C_out[keep].sum()
        rm = residual(C + s16 * C_out * cov, X0, keep, off)
        out["injection"][str(f)] = {"r": corr(rm, base),
                                    "sd": float((corr(rm, base) - out["C1 survey"]["null_mean"]) / out["C1 survey"]["null_sd"])}
    # template dipoles
    lam_g = pfit(C_gal, Xg, keep, np.zeros(NP), dipole=False)["lam"]
    tr = np.zeros(NP)
    tr[keep] = C_gal[keep] / lam_g[keep] - 1
    tr = (tr - tr[keep].mean()) / tr[keep].std()
    regs = np.unique(REG16[keep])
    for lab, X in [("raw", X0), ("corrected", np.column_stack([X0, tr]))]:
        r = pfit(C, X, keep, off)
        jk = [pfit(C, X, keep & (REG16 != g), off) for g in regs]
        arr = np.array([j["d"] for j in jk])
        n = len(arr)
        cv = S["kappa"] ** 2 * (n - 1) / n * (arr - arr.mean(0)).T @ (arr - arr.mean(0))
        dv = r["d"]
        D = float(np.linalg.norm(dv))
        l, b = vec_to_lb(dv)
        rec = {"d": dv.tolist(), "cov": cv.tolist(), "D": D, "sD": float(np.sqrt((dv / D) @ cv @ (dv / D))), "l": l, "b": b,
               "angle_cmb": float(np.degrees(np.arccos(np.clip(dv @ CMB_VEC / D, -1, 1)))),
               "D_par": float(dv @ CMB_VEC), "sD_par": float(np.sqrt(CMB_VEC @ cv @ CMB_VEC)),
               "R": float(dv @ CMB_VEC / (S["K"] * BETA))}
        if lab == "corrected":
            gj = np.array([j["coef"][-1] for j in jk])
            rec["g"] = float(r["coef"][-1])
            rec["sg"] = float(np.sqrt((n - 1) / n * np.sum((gj - gj.mean()) ** 2)))
        out[lab] = rec
    return name, out


JOBS = [(nm, None) for nm in SAMPLES] + [("RACS-low", "noise")]


def job(a):
    nm, var = a
    if var == "noise":
        name, o = analyse(nm, tl_override=[T_d, T_noise])
        return "RACS-low + noise template", o
    return analyse(nm)


with mp.get_context("fork").Pool(len(JOBS)) as pool:
    RES = dict(pool.map(job, JOBS))
for nm, o in RES.items():
    say(f"{nm:28s} N {o['n']:>9,}  C1 r {o['C1 survey']['r']:+.3f} ({o['C1 survey']['sig']:+.1f} sd)  control "
        f"{o['C1 positive control']['r']:+.3f}  | raw R {o['raw']['R']:+.2f} (CMB comp {1e3 * o['raw']['D_par']:.1f}+-"
        f"{1e3 * o['raw']['sD_par']:.1f})  corrected R {o['corrected']['R']:+.2f} ({1e3 * o['corrected']['D_par']:.1f}+-"
        f"{1e3 * o['corrected']['sD_par']:.1f})  g {o['corrected']['g'] / o['corrected']['sg']:+.1f} sigma")

# ------------------------------------ A decision ----------------------------------------
ra_ = RES["RACS-low"]
replicated = bool(ra_["C1 survey"]["sig"] > 3 and abs(ra_["corrected"]["g"] / ra_["corrected"]["sg"]) > 3)

# ------------------------------------ B cross-survey fit --------------------------------
SIG_CLUS = {"NVSS": 2.0e-3, "RACS-low": 2.0e-3, "RACS-low, Dec < -40": 2.0e-3, "CatWISE S21": 0.73e-3, "Gaia DR4 clean": 0.31e-3}
V_AB, SV_UP, SV_LO = 300.0, 111.0, 93.0


def fitset(which, names):
    vec = {nm: (np.array(RES[nm][which]["d"]), np.array(RES[nm][which]["cov"]), SAMPLES[nm]["K"]) for nm in names}

    def chi2_of(pred, clus=False):
        t = 0.0
        for nm, (dv, cv, K) in vec.items():
            Cm = cv + (SIG_CLUS[nm] ** 2 * np.eye(3) if clus else 0)
            dd = dv - pred(nm, K)
            t += dd @ np.linalg.solve(Cm, dd)
        return float(t)

    def run(f, p0, ab=False, clus=False):
        def obj(p):
            v = chi2_of(lambda nm, K: f(p, K), clus)
            if ab:
                s = np.linalg.norm(p[:3]) * C_KMS
                v += ((s - V_AB) / (SV_UP if s > V_AB else SV_LO)) ** 2
            return v
        if len(p0) == 0:
            return obj(np.array([])), np.array([])
        best = None
        for tr in range(10):
            st = np.array(p0) * (1 + 0.3 * np.random.default_rng(tr).standard_normal(len(p0))) if tr else np.array(p0)
            res = minimize(obj, st, method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-10, "maxiter": 40000})
            if best is None or res.fun < best.fun:
                best = res
        return float(best.fun), best.x

    nd = 3 * len(names)
    M = {}
    for lab, f, p0, ab, clus in [
            ("M0 motion at the CMB speed", lambda p, K: K * BETA * CMB_VEC, [], False, False),
            ("M2 K-scaled free velocity", lambda p, K: K * p[:3], list(2 * BETA * CMB_VEC), False, False),
            ("M2 + Planck aberration speed", lambda p, K: K * p[:3], list(2 * BETA * CMB_VEC), True, False),
            ("M3 CMB motion + common additive dipole", lambda p, K: K * BETA * CMB_VEC + p[:3], list(8e-3 * CMB_VEC), False, False),
            ("M4 CMB motion + LCDM clustering scatter", lambda p, K: K * BETA * CMB_VEC, [], False, True)]:
        c2, p = run(f, p0, ab, clus)
        npar = len(p0)
        dof = nd + (1 if ab else 0) - npar
        rec = {"chi2": c2, "dof": dof, "p": float(chi2d.sf(c2, dof)), "params": [float(x) for x in p]}
        if npar == 3:
            l, b = vec_to_lb(p[:3])
            rec["amp"] = float(np.linalg.norm(p[:3]))
            rec["l"], rec["b"] = l, b
            if lab.startswith("M2"):
                rec["speed_kms"] = float(np.linalg.norm(p[:3]) * C_KMS)
        M[lab] = rec
    return M


SETS = {"primary (NVSS, RACS-low, CatWISE, Gaia)": ["NVSS", "RACS-low", "CatWISE S21", "Gaia DR4 clean"],
        "overlap variant (RACS-low Dec < -40)": ["NVSS", "RACS-low, Dec < -40", "CatWISE S21", "Gaia DR4 clean"]}
FITS = {}
for sl, names in SETS.items():
    for which in ["raw", "corrected"]:
        FITS[f"{sl}|{which}"] = fitset(which, names)
        for m, r in FITS[f"{sl}|{which}"].items():
            say(f"{sl} {which:9s} {m:42s} chi2 {r['chi2']:6.1f}/{r['dof']}  p {r['p']:.2g}"
                + (f"  amp {1e3 * r['amp']:.1f}e-3 ({r['l']:.0f},{r['b']:.0f})" if "amp" in r else "")
                + (f"  speed {r['speed_kms']:.0f}" if "speed_kms" in r else ""))

prim = FITS["primary (NVSS, RACS-low, CatWISE, Gaia)|corrected"]
r3 = "SUPPORTED" if prim["M0 motion at the CMB speed"]["p"] > 0.05 else "REJECTED for these samples"
dm = prim["M2 K-scaled free velocity"]["chi2"] - prim["M3 CMB motion + common additive dipole"]["chi2"]
r2form = "not distinguished" if abs(dm) < 4 else ("M3 (additive) preferred" if dm > 0 else "M2 (K-scaled) preferred")
ab_pen = prim["M2 + Planck aberration speed"]["chi2"] - prim["M2 K-scaled free velocity"]["chi2"]
say(f"DECISIONS: A radio link {'REPLICATED' if replicated else 'NOT replicated'}; R3 {r3}; R2 forms: {r2form} "
    f"(chi2 M2 - M3 = {dm:+.1f}); aberration penalty on M2 = {ab_pen:.1f}")

# ------------------------------------ C diagnostic --------------------------------------
from w7_lib import fit_multi, harm_basis  # noqa: E402
from dipolefit import NPIX, ECL_LAT, geo_mask, design  # noqa: E402
Q = {}
H2 = harm_basis(2)
d64 = d4[inq]
C64 = np.bincount(hp.ang2pix(64, d64.ra.values, d64.dec.values, lonlat=True), minlength=NPIX).astype(float)
X, k = design(TPL, [("dust", "log"), ("stars", "log"), ("scan_transits", "log")], geo_mask(40), "L4")
q = fit_multi(C64, k, X, None, H2)["q"]
Q["Gaia DR4 clean |b|>40 (rms quadrupole modulation)"] = float(np.sqrt(np.mean((H2 @ q) ** 2)))
cov64 = hp.ud_grade(SAMPLES["CatWISE S21"]["mask"], 64)
k64 = cov64 >= 0.9999
Ccw = np.bincount(hp.ang2pix(64, cw.ra.values, cw.dec.values, lonlat=True), minlength=NPIX).astype(float)
e = np.abs(ECL_LAT)
q = fit_multi(Ccw, k64, ((e - e[k64].mean()) / e[k64].std())[:, None], None, H2)["q"]
Q["CatWISE S21 (rms quadrupole modulation)"] = float(np.sqrt(np.mean((H2 @ q) ** 2)))
say("C quadrupoles: " + json.dumps(Q))

# ------------------------------------ write-up ------------------------------------------
L = ["# Week 8: RACS-low local-structure test and the radio-corrected cross-survey fit", "",
     "Pre-registered in PREREG_week8.md (tag prereg-week8). NSIDE 16, |b| > 30, jackknife over NSIDE-4 regions (x 1.70 for "
     "Gaia only). D in 10^-3. R = CMB component / D_kin.", "",
     "## A and B inputs: each sample with and without the Gaia local-structure template", "",
     "| sample | N | C1 r (sd above null) | positive control r | raw CMB comp | raw R | corrected CMB comp | corrected R | template coefficient |",
     "|---|---|---|---|---|---|---|---|---|"]
for nm, o in RES.items():
    L.append(f"| {nm} | {o['n']:,} | {o['C1 survey']['r']:+.3f} ({o['C1 survey']['sig']:+.1f}) | {o['C1 positive control']['r']:+.3f} | "
             f"{1e3 * o['raw']['D_par']:.1f} +- {1e3 * o['raw']['sD_par']:.1f} | {o['raw']['R']:+.2f} | "
             f"{1e3 * o['corrected']['D_par']:.1f} +- {1e3 * o['corrected']['sD_par']:.1f} | {o['corrected']['R']:+.2f} | "
             f"{o['corrected']['g'] / o['corrected']['sg']:+.1f} sigma |")
L += ["", "Injection (RACS-low): " + ", ".join(f"f = {f}: r {v['r']:+.3f} ({v['sd']:+.1f} sd)" for f, v in RES["RACS-low"]["injection"].items()),
      "", f"**A (pre-registered): radio local-structure link {'REPLICATED' if replicated else 'NOT replicated'} in RACS-low.**", "",
      "## B cross-survey fit", ""]
for key, M in FITS.items():
    L += [f"### {key}", "", "| model | chi2 / dof | p | best fit |", "|---|---|---|---|"]
    for m, r in M.items():
        bf = ""
        if "amp" in r:
            bf = f"{1e3 * r['amp']:.1f}e-3 towards ({r['l']:.0f}, {r['b']:.0f})" if m.startswith("M3") else \
                 f"{r['speed_kms']:.0f} km/s towards ({r['l']:.0f}, {r['b']:.0f})"
        L.append(f"| {m} | {r['chi2']:.1f} / {r['dof']} | {r['p']:.2g} | {bf} |")
    L.append("")
L += [f"**B (pre-registered):** R3 (clustering explains the excess) {r3}; R2 forms {r2form} (chi2 M2 - M3 = {dm:+.1f}); "
      f"aberration penalty on the K-scaled velocity = {ab_pen:.1f} (applies to R1, not to R2a).", "",
      "## C diagnostic quadrupoles (no decision)", "", "```", json.dumps(Q, indent=1), "```"]
with open(os.path.join(HERE, "results_week8.md"), "w") as f:
    f.write("\n".join(L) + "\n")
json.dump({"samples": RES, "fits": FITS, "replicated": replicated, "R3": r3, "R2_forms": r2form, "aberration_penalty": ab_pen,
           "quadrupoles": Q}, open(os.path.join(HERE, "results_week8.json"), "w"), indent=1)
say("Wrote results_week8.md/.json")
