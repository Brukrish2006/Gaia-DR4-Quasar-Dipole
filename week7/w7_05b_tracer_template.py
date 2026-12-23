"""WEEK 7 - EXPLORATORY: does each survey's dipole change when it is allowed to follow the Gaia DR4
local-structure map? (Written after the C1 results showed NVSS correlates with the Gaia galaxy map and
CatWISE does not.)

For each sample, at NSIDE 16: lambda = exp(a + X c + g t + offset) (1 + d . n), with and without the
tracer term g t. t = Gaia DR4 galaxy counts / (cleaning model WITHOUT a dipole) - 1, so t keeps the
local-structure dipole. Errors: jackknife over NSIDE-4 regions (no kappa). The change of the CMB component
says how much of each dipole is "local-structure-like".
NVSS is cleaned for dust only: any smooth function of declination contains the dipole's z-component.
Run:  ~/venvs/dipole/bin/python w7_05b_tracer_template.py > tracer_template_run.log 2>&1
Out:  results_week7_tracer_template.md / .json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import numpy as np
import healpy as hp
import pandas as pd
from astropy.io import fits
from scipy.interpolate import BSpline
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "week2"))
sys.path.insert(0, HERE)
from dipolefit import R_CG, CMB_VEC, BETA, template_values, vec_to_lb  # noqa: E402

TPL = dict(np.load(os.path.join(HERE, "..", "week2", "data", "templates_eq_nside64.npz")))
S22 = os.path.join(HERE, "data", "catwise", "secrest+22_accepted")
NS, NS_HI = 16, 1024
NP = hp.nside2npix(NS)
VEC16 = np.array(hp.pix2vec(NS, np.arange(NP))).T
GB16 = np.degrees(np.arcsin(np.clip(VEC16 @ R_CG[2], -1, 1)))
_th, _ph = hp.pix2ang(NS, np.arange(NP))
_te, _ = hp.Rotator(coord=["C", "E"])(_th, _ph)
ELAT16 = 90.0 - np.degrees(_te)
REG16 = hp.ang2pix(4, *hp.pix2ang(NS, np.arange(NP)))


def tpl16(name, kind):
    v = template_values(TPL, name, kind)
    v16 = hp.ud_grade(np.where(np.isfinite(v), v, hp.UNSEEN), NS, order_in="RING")
    return np.where(v16 == hp.UNSEEN, np.nan, v16)


def make_X(tlist, keep, splines=True):
    Z = [(v - v[keep].mean()) / v[keep].std() for v in tlist]
    if not splines:
        return np.column_stack(Z) if Z else np.zeros((NP, 0))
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
    nd = 3 if dipole else 0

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

    p0 = np.concatenate([[np.log(max(N.mean(), 1e-3))], np.zeros(K + nd)])
    p = minimize(nll, p0, jac=grad, method="BFGS", options={"gtol": 1e-8, "maxiter": 40000}).x
    g, f = parts(p)
    lam = np.zeros(NP)
    lam[keep] = g * f
    return {"d": R_CG @ p[1 + K:] if dipole else None, "coef": p[1:1 + K], "lam": lam}


def hires_mask(bcut, discs, dec_min=None):
    v = np.array(hp.pix2vec(NS_HI, np.arange(hp.nside2npix(NS_HI)))).T
    m = (np.abs(np.degrees(np.arcsin(np.clip(v @ R_CG[2], -1, 1)))) > bcut).astype(np.float32)
    if dec_min is not None:
        m[np.degrees(np.arcsin(np.clip(v[:, 2], -1, 1))) < dec_min] = 0
    del v
    for ra0, de0, rr in discs:
        m[hp.query_disc(NS_HI, hp.ang2vec(float(ra0), float(de0), lonlat=True), np.radians(float(rr)))] = 0
    return m


T_d, T_s, T_sc = tpl16("dust", "log"), tpl16("stars", "log"), tpl16("scan_transits", "log")
gal_nest = np.load(os.path.join(HERE, "..", "week5", "data", "galaxy_counts_nside16_nest.npy"))
galc = pd.read_csv(os.path.join(HERE, "..", "week5", "data", "crf_in_galaxy_candidates.csv.gz")).drop_duplicates("source_id")
ov_hi = galc[pd.to_numeric(galc.classprob_dsc_combmod_galaxy, errors="coerce") > 0.9]
gal_nest = gal_nest - np.bincount((ov_hi.source_id.astype(np.int64).values // (2 ** 35 * 4 ** 8)).astype(int), minlength=NP)
C_gal = np.zeros(NP)
C_gal[hp.nest2ring(NS, np.arange(NP))] = gal_nest

SAMPLES = {}
with fits.open(os.path.join(HERE, "data", "catwise", "catwise_agns_masked_final_w1lt16p5_alpha.fits"), memmap=True) as h:
    t = h[1].data
    cw = pd.DataFrame({"ra": np.asarray(t["ra"], float), "dec": np.asarray(t["dec"], float), "b": np.asarray(t["b"], float),
                       "w1": np.asarray(t["w1"], float)})
cw = cw[(cw.w1 < 16.4) & (np.abs(cw.b) > 30)]
mk = fits.open(os.path.join(HERE, "data", "catwise", "MASKS_exclude_master_final.fits"))[1].data
SAMPLES["CatWISE S21"] = (cw, hires_mask(30, zip(mk["ra"], mk["dec"], mk["radius"])), [T_d, T_s, np.abs(ELAT16)], True,
                          (2 + 1.7 * 2.26) * BETA)
with fits.open(os.path.join(S22, "nvss", "reference", "NVSS_CatWISE2020_40arcsec_best_symmetric.fits"), memmap=True) as h:
    t = h[1].data
    nv = pd.DataFrame({"ra": np.asarray(t["RAJ2000"], float), "dec": np.asarray(t["DEJ2000"], float), "S": np.asarray(t["S1_4"], float)})
nv = nv.drop_duplicates(["ra", "dec"])
nv = nv[(nv.S >= 15) & (nv.dec > -40)]
art = fits.open(os.path.join(S22, "nvss", "reference", "nvss_artifacts.fits"))[1].data
SAMPLES["NVSS S>=15 mJy"] = (nv, hires_mask(30, zip(art["ra"], art["dec"], art["radius"]), dec_min=-40), [T_d], False,
                             (2 + 0.74 * 1.75) * BETA)
d = pd.read_csv(os.path.join(HERE, "..", "week4", "data", "dr4_crf_matched.csv.gz"),
                usecols=["ra", "dec", "b", "phot_g_mean_mag", "in_quaia"])
d = d[(d.phot_g_mean_mag < 20.0) & d.in_quaia.astype(bool)]
SAMPLES["Gaia DR4 clean"] = (d, hires_mask(30, []), [T_d, T_s, T_sc], True, 5.98e-3)

OUT = {}
L = ["# Week 7 (EXPLORATORY): each dipole with and without the Gaia local-structure map as a template", "",
     "NSIDE 16, |b| > 30, cells >= 80% unmasked. t = Gaia DR4 galaxy counts / no-dipole cleaning model - 1. "
     "Jackknife over NSIDE-4 regions (no kappa). D in 10^-3.", "",
     "| sample | tracer | D | (l, b) | angle to CMB | CMB comp | R | tracer coefficient g |", "|---|---|---|---|---|---|---|---|"]
for nm, (src, mask, tl, spl, dkin) in SAMPLES.items():
    cov = hp.ud_grade(mask, NS)
    keep = (cov > 0.8) & (np.abs(GB16) > 30) & np.isfinite(T_d) & np.isfinite(T_s) & np.isfinite(T_sc)
    for l0, b0, rr in [(279.5, -36.5, 10.0), (302.80, -44.30, 3.0)]:
        keep[hp.query_disc(NS, R_CG.T @ np.array(hp.ang2vec(l0, b0, lonlat=True)), np.radians(rr))] = False
    off = np.log(np.where(cov > 0, cov, 1.0))
    C = np.bincount(hp.ang2pix(NS, src.ra.values, src.dec.values, lonlat=True), minlength=NP).astype(float)
    Xg = make_X([T_d, T_s, T_sc], keep)
    lam_g = pfit(C_gal, Xg, keep, np.zeros(NP), dipole=False)["lam"]
    tr = np.zeros(NP)
    tr[keep] = C_gal[keep] / lam_g[keep] - 1
    tr = (tr - tr[keep].mean()) / tr[keep].std()
    X0 = make_X(tl, keep, splines=spl)
    for lab, X in [("no", X0), ("yes", np.column_stack([X0, tr]))]:
        r = pfit(C, X, keep, off)
        arr = np.array([pfit(C, X, keep & (REG16 != g), off)["d"] for g in np.unique(REG16[keep])])
        n = len(arr)
        cv = (n - 1) / n * (arr - arr.mean(0)).T @ (arr - arr.mean(0))
        dv = r["d"]
        D = float(np.linalg.norm(dv))
        u = dv / D
        l, b = vec_to_lb(dv)
        par, spar = float(dv @ CMB_VEC), float(np.sqrt(CMB_VEC @ cv @ CMB_VEC))
        gcoef = float(r["coef"][-1]) if lab == "yes" else None
        if lab == "yes":
            gj = np.array([pfit(C, X, keep & (REG16 != g), off)["coef"][-1] for g in np.unique(REG16[keep])])
            sg = float(np.sqrt((n - 1) / n * np.sum((gj - gj.mean()) ** 2)))
        OUT[f"{nm}|{lab}"] = {"D": D, "sD": float(np.sqrt(u @ cv @ u)), "l": l, "b": b,
                              "angle_cmb": float(np.degrees(np.arccos(np.clip(u @ CMB_VEC, -1, 1)))),
                              "D_par": par, "sD_par": spar, "R": par / dkin, "g": gcoef,
                              "sg": sg if lab == "yes" else None, "n": int(C[keep].sum())}
        o = OUT[f"{nm}|{lab}"]
        L.append(f"| {nm} | {lab} | {1e3 * D:.1f} +- {1e3 * o['sD']:.1f} | {l:.0f}, {b:.0f} | {o['angle_cmb']:.0f} | "
                 f"{1e3 * par:.1f} +- {1e3 * spar:.1f} | {o['R']:+.2f} | "
                 + (f"{gcoef:+.4f} +- {sg:.4f} ({gcoef / sg:+.1f} sigma)" if lab == "yes" else "-") + " |")
        print(L[-1], flush=True)
    OUT[f"{nm}|shift_par"] = OUT[f"{nm}|yes"]["D_par"] - OUT[f"{nm}|no"]["D_par"]
L += ["", "Shift of the CMB component when the tracer is allowed (10^-3): "
      + ", ".join(f"{nm}: {1e3 * OUT[nm + '|shift_par']:+.2f}" for nm in SAMPLES)]
with open(os.path.join(HERE, "results_week7_tracer_template.md"), "w") as f:
    f.write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week7_tracer_template.json"), "w"), indent=1)
print(L[-1], flush=True)
