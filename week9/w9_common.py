"""Week 9 shared tools: NSIDE-16 maps, cleaning designs, Poisson fits, footprints and the six samples
(PREREG_week9.md). Functions follow week 8 (w8_01_racs_and_fit.py) unchanged in substance."""
import os
import sys
import json
import numpy as np
import healpy as hp
import pandas as pd
from astropy.io import fits
from scipy.interpolate import BSpline
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
W7 = os.path.join(ROOT, "week7")
sys.path.insert(0, os.path.join(ROOT, "week2"))
from dipolefit import R_CG, CMB_VEC, BETA, template_values, vec_to_lb  # noqa: E402,F401

C_KMS = 299792.458
TPL = dict(np.load(os.path.join(ROOT, "week2", "data", "templates_eq_nside64.npz")))
KAPPA_GAIA = json.load(open(os.path.join(ROOT, "week5", "results_week5_errors.json")))["models"]["conservative"]["kappa"]
S22 = os.path.join(W7, "data", "catwise", "secrest+22_accepted")
NS, NS_HI = 16, 1024
NP = hp.nside2npix(NS)
VEC16 = np.array(hp.pix2vec(NS, np.arange(NP))).T
GB16 = np.degrees(np.arcsin(np.clip(VEC16 @ R_CG[2], -1, 1)))
_th, _ph = hp.pix2ang(NS, np.arange(NP))
_te, _ = hp.Rotator(coord=["C", "E"])(_th, _ph)
ELAT16 = 90.0 - np.degrees(_te)
REG16 = hp.ang2pix(4, *hp.pix2ang(NS, np.arange(NP)))
CMB_EQ = R_CG.T @ CMB_VEC


def tpl16(name, kind):
    v = template_values(TPL, name, kind)
    v16 = hp.ud_grade(np.where(np.isfinite(v), v, hp.UNSEEN), NS, order_in="RING")
    return np.where(v16 == hp.UNSEEN, np.nan, v16)


T_D, T_S, T_SC = tpl16("dust", "log"), tpl16("stars", "log"), tpl16("scan_transits", "log")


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
    return {"d": R_CG @ p[1 + K:] if dipole else None, "coef": p[1:1 + K], "lam": lam, "p": p}


def hires_mask(bcut, discs=(), dec_min=None, dec_max=None, nside=NS_HI):
    v = np.array(hp.pix2vec(nside, np.arange(hp.nside2npix(nside)))).T
    m = (np.abs(np.degrees(np.arcsin(np.clip(v @ R_CG[2], -1, 1)))) > bcut).astype(np.float32)
    dec = np.degrees(np.arcsin(np.clip(v[:, 2], -1, 1)))
    if dec_min is not None:
        m[dec <= dec_min] = 0
    if dec_max is not None:
        m[dec >= dec_max] = 0
    del v, dec
    for ra0, de0, rr in discs:
        m[hp.query_disc(nside, hp.ang2vec(float(ra0), float(de0), lonlat=True), np.radians(float(rr)))] = 0
    return m


def keep_of(cov, tlist):
    k = (cov > 0.8) & (np.abs(GB16) > 30) & np.all([np.isfinite(t) for t in list(tlist) + [T_D, T_S, T_SC]], axis=0)
    for l0, b0, rr in [(279.5, -36.5, 10.0), (302.80, -44.30, 3.0)]:
        k[hp.query_disc(NS, R_CG.T @ np.array(hp.ang2vec(l0, b0, lonlat=True)), np.radians(rr))] = False
    return k


def count_slope_flux(S, scut, width_dex=0.3):
    s = S[S >= scut]
    grid = np.linspace(np.log10(scut), np.log10(scut) + width_dex, 13)
    N = np.array([(s >= 10 ** gg).sum() for gg in grid])
    return float(-np.polyfit(grid, np.log10(N), 1)[0])


def gaia_tracer():
    gal_nest = np.load(os.path.join(ROOT, "week5", "data", "galaxy_counts_nside16_nest.npy"))
    galc = pd.read_csv(os.path.join(ROOT, "week5", "data", "crf_in_galaxy_candidates.csv.gz")).drop_duplicates("source_id")
    ov = galc[pd.to_numeric(galc.classprob_dsc_combmod_galaxy, errors="coerce") > 0.9]
    gal_nest = gal_nest - np.bincount((ov.source_id.astype(np.int64).values // (2 ** 35 * 4 ** 8)).astype(int), minlength=NP)
    C = np.zeros(NP)
    C[hp.nest2ring(NS, np.arange(NP))] = gal_nest
    return C


def tracer_template(C_gal, keep):
    """Gaia galaxy counts / no-dipole cleaning model - 1, standardised over keep (keeps the tracer's dipole)."""
    Xg = make_X([T_D, T_S, T_SC], keep)
    lam = pfit(C_gal, Xg, keep, np.zeros(NP), dipole=False)["lam"]
    t = np.zeros(NP)
    t[keep] = C_gal[keep] / lam[keep] - 1
    return (t - t[keep].mean()) / t[keep].std()


def load_samples(names):
    """Returns {name: dict(src=DataFrame[ra, dec, flux?], cov=NSIDE-16 coverage, tl=templates, K=..., kappa=..., radius=...)}"""
    out = {}
    if "NVSS" in names:
        with fits.open(os.path.join(S22, "nvss", "reference", "NVSS_CatWISE2020_40arcsec_best_symmetric.fits"), memmap=True) as h:
            t = h[1].data
            nv = pd.DataFrame({"ra": np.asarray(t["RAJ2000"], float), "dec": np.asarray(t["DEJ2000"], float),
                               "S": np.asarray(t["S1_4"], float)})
        nv = nv.drop_duplicates(["ra", "dec"])
        nv = nv[(nv.S >= 15) & (nv.dec > -40)].reset_index(drop=True)
        art = fits.open(os.path.join(S22, "nvss", "reference", "nvss_artifacts.fits"))[1].data
        m = hires_mask(30, list(zip(art["ra"], art["dec"], art["radius"])), dec_min=-40)
        out["NVSS"] = dict(src=nv, cov=hp.ud_grade(m, NS), tl=[T_D], K=2 + 0.74 * 1.75, kappa=1.0, radius=10.0)
    if "RACS-low" in names:
        rk = np.load(os.path.join(ROOT, "week8", "data", "racs_low_dr1.npz"))
        r = pd.DataFrame({"ra": rk["ra"], "dec": rk["dec"], "S": rk["total_flux"]})
        r = r[(r.S >= 15) & (r.S <= 1000) & (r.dec > -77) & (r.dec < 29)].reset_index(drop=True)
        m = hires_mask(30, dec_min=-77, dec_max=29)
        out["RACS-low"] = dict(src=r, cov=hp.ud_grade(m, NS), tl=[T_D], K=2 + 0.72 * 1.88, kappa=1.0, radius=5.0)
    if "RACS-mid1" in names:
        with fits.open(os.path.join(HERE, "data", "racsmid", "RACS-mid1_noscale_srl.fits"), memmap=True) as h:
            t = h[1].data
            r = pd.DataFrame({"ra": np.asarray(t["RA"], float), "dec": np.asarray(t["DEC"], float),
                              "S": 1e3 * np.asarray(t["Total_flux"], float)})          # Jy -> mJy
        rms = hp.read_map(os.path.join(HERE, "data", "racsmid", "RACS-mid1.iqr.hpx"))
        good = np.isfinite(rms) & (rms > 0) & (rms != hp.UNSEEN)
        m = hires_mask(30, dec_max=49) * good.astype(np.float32)
        rms16 = hp.ud_grade(np.where(good, rms, hp.UNSEEN), NS)
        T_rms = np.where(rms16 > 0, np.log10(np.where(rms16 > 0, rms16, 1.0)), np.nan)
        x = count_slope_flux(r.S.values[(r.dec < 49)], 15.0)
        r = r[(r.S >= 15) & (r.S <= 1000) & (r.dec < 49)].reset_index(drop=True)
        out["RACS-mid1"] = dict(src=r, cov=hp.ud_grade(m, NS), tl=[T_D, T_rms], K=2 + x * 1.75, kappa=1.0, radius=5.0, x=x)
    if "LoTSS-DR2" in names:
        with fits.open(os.path.join(HERE, "data", "lotss", "LoTSS_DR2_v110_masked.srl.fits"), memmap=True) as h:
            t = h[1].data
            unit = (h[1].columns["Total_flux"].unit or "").lower()
            fac = 1e3 if unit.strip() == "jy" else 1.0
            lo = pd.DataFrame({"ra": np.asarray(t["RA"], float), "dec": np.asarray(t["DEC"], float),
                               "S": fac * np.asarray(t["Total_flux"], float), "rms": fac * np.asarray(t["Isl_rms"], float)})
        occ = np.zeros(hp.nside2npix(256), np.float32)
        occ[np.unique(hp.ang2pix(256, lo.ra.values, lo.dec.values, lonlat=True))] = 1
        m = hires_mask(30, nside=256) * occ
        pix16 = hp.ang2pix(NS, lo.ra.values, lo.dec.values, lonlat=True)
        med = pd.Series(lo.rms.values).groupby(pix16).median()
        T_rms = np.full(NP, np.nan)
        T_rms[med.index.values] = np.log10(med.values)
        x = count_slope_flux(lo.S.values, 5.0)
        lo = lo[(lo.S >= 5) & (lo.S <= 1000)].reset_index(drop=True)
        out["LoTSS-DR2"] = dict(src=lo, cov=hp.ud_grade(m, NS), tl=[T_D, T_rms], K=2 + x * 1.75, kappa=1.0, radius=3.0, x=x)
    if "CatWISE S21" in names:
        with fits.open(os.path.join(W7, "data", "catwise", "catwise_agns_masked_final_w1lt16p5_alpha.fits"), memmap=True) as h:
            t = h[1].data
            cw = pd.DataFrame({"ra": np.asarray(t["ra"], float), "dec": np.asarray(t["dec"], float),
                               "b": np.asarray(t["b"], float), "w1": np.asarray(t["w1"], float)})
        cw = cw[(cw.w1 < 16.4) & (np.abs(cw.b) > 30)].reset_index(drop=True)
        mk = fits.open(os.path.join(W7, "data", "catwise", "MASKS_exclude_master_final.fits"))[1].data
        m = hires_mask(30, list(zip(mk["ra"], mk["dec"], mk["radius"])))
        out["CatWISE S21"] = dict(src=cw, cov=hp.ud_grade(m, NS), tl=[T_D, T_S, np.abs(ELAT16)], K=2 + 1.7 * 2.26, kappa=1.0,
                                  radius=None)
    if "Gaia DR4 clean" in names:
        d4 = pd.read_csv(os.path.join(ROOT, "week4", "data", "dr4_crf_matched.csv.gz"),
                         usecols=["ra", "dec", "phot_g_mean_mag", "in_quaia"])
        d4 = d4[(d4.phot_g_mean_mag < 20.0) & d4.in_quaia.astype(bool)].reset_index(drop=True)
        out["Gaia DR4 clean"] = dict(src=d4, cov=hp.ud_grade(hires_mask(30), NS), tl=[T_D, T_S, T_SC], K=4.85,
                                     kappa=KAPPA_GAIA, radius=None)
    for nm, S in out.items():
        S["keep"] = keep_of(S["cov"], S["tl"])
        S["off"] = np.log(np.where(S["cov"] > 0, S["cov"], 1.0))
        S["C"] = np.bincount(hp.ang2pix(NS, S["src"].ra.values, S["src"].dec.values, lonlat=True), minlength=NP).astype(float)
        S["X0"] = make_X(S["tl"], S["keep"])
    return out


def unitvec(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def jk_dipole(C, X, keep, off, kappa=1.0):
    r = pfit(C, X, keep, off)
    regs = np.unique(REG16[keep])
    arr = np.array([pfit(C, X, keep & (REG16 != g), off)["d"] for g in regs])
    n = len(arr)
    cv = kappa ** 2 * (n - 1) / n * (arr - arr.mean(0)).T @ (arr - arr.mean(0))
    dv = r["d"]
    D = float(np.linalg.norm(dv))
    l, b = vec_to_lb(dv)
    return {"d": dv.tolist(), "cov": cv.tolist(), "D": D, "sD": float(np.sqrt((dv / D) @ cv @ (dv / D))), "l": l, "b": b,
            "angle_cmb": float(np.degrees(np.arccos(np.clip(dv @ CMB_VEC / D, -1, 1)))),
            "D_par": float(dv @ CMB_VEC), "sD_par": float(np.sqrt(CMB_VEC @ cv @ CMB_VEC)), "coef": r["coef"].tolist()}
