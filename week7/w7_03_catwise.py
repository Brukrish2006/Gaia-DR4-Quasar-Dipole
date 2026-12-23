"""WEEK 7, PART C - CatWISE leakage test (PREREG_week7.md section C; tag prereg-week7).

CatWISE2020 AGN of Secrest et al. (2021), Zenodo 8303800: W1 < 16.4, |b| > 30, their point-source
masks (the catalogue file already has sources inside the masks removed, so the masked area must be
excluded from the fit). Equatorial NSIDE 64 cells; a cell is used only if the high-resolution
(NSIDE 1024) mask covers it fully, as in Secrest et al.

C0 reproduction; C1 correlation with the Gaia DR4 galaxy tracer (NSIDE 16); C2 overlap with the
DR4 galaxy-like CRF group; C3 SDSS spectra; C4 removal of Gaia DR4 galaxy candidates.

Run:  nohup ~/venvs/dipole/bin/python w7_03_catwise.py > catwise_run.log 2>&1 &
Out:  results_week7_catwise.md / .json, fig_week7_catwise.png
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
from scipy.spatial import cKDTree
from scipy.interpolate import BSpline
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "week2"))
sys.path.insert(0, HERE)
from dipolefit import (NPIX, PIXVEC, GAL_B, ECL_LAT, R_CG, CMB_VEC, BETA, design, template_values,  # noqa: E402
                       vec_to_lb)
from w7_lib import fit_multi, jk_cov, summarise  # noqa: E402

DATA = os.path.join(HERE, "data", "catwise")
TPL = dict(np.load(os.path.join(HERE, "..", "week2", "data", "templates_eq_nside64.npz")))
REG = hp.ang2pix(4, *hp.pix2ang(64, np.arange(NPIX)))
NPROC = min(22, os.cpu_count() or 1)
RAD1 = np.radians(1.0 / 3600)
T0 = time.time()
RES = {}


def say(s=""):
    print(f"[{time.time() - T0:6.0f}s] {s}", flush=True)


def unitvec(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def match(ra1, dec1, ra2, dec2, rad=RAD1):
    """For each source of set 1, whether it has a set-2 source within rad."""
    tree = cKDTree(unitvec(ra2, dec2))
    dist, _ = tree.query(unitvec(ra1, dec1), distance_upper_bound=2 * np.sin(rad / 2))
    return np.isfinite(dist)


# ------------------------------------ catalogue + mask --------------------------------
with fits.open(os.path.join(DATA, "catwise_agns_masked_final_w1lt16p5_alpha.fits"), memmap=True) as h:
    t = h[1].data
    cw = pd.DataFrame({"ra": np.asarray(t["ra"], float), "dec": np.asarray(t["dec"], float),
                       "b": np.asarray(t["b"], float), "w1": np.asarray(t["w1"], float),
                       "alpha": np.asarray(t["alpha_W1"], float)})
cw = cw[(cw.w1 < 16.4) & (np.abs(cw.b) > 30)].reset_index(drop=True)
say(f"CatWISE AGN with W1 < 16.4 and |b| > 30: {len(cw):,}")

NS_HI = 1024
mask_fn = os.path.join(DATA, "mask_eq_nside1024.npy")
if os.path.exists(mask_fn):
    hires = np.load(mask_fn)
else:
    vec_hi = np.array(hp.pix2vec(NS_HI, np.arange(hp.nside2npix(NS_HI)))).T
    gb_hi = np.degrees(np.arcsin(np.clip(vec_hi @ R_CG[2], -1, 1)))
    hires = (np.abs(gb_hi) > 30).astype(np.float32)
    del vec_hi, gb_hi
    m = fits.open(os.path.join(DATA, "MASKS_exclude_master_final.fits"))[1].data
    for ra0, de0, rr in zip(m["ra"], m["dec"], m["radius"]):
        hires[hp.query_disc(NS_HI, hp.ang2vec(float(ra0), float(de0), lonlat=True), np.radians(float(rr)))] = 0
    np.save(mask_fn, hires)
cov64 = hp.ud_grade(hires, 64)
cov16 = hp.ud_grade(hires, 16)
keep64 = cov64 >= 0.9999
say(f"NSIDE-64 cells fully unmasked: {int(keep64.sum()):,}")
pix_cw = hp.ang2pix(64, cw.ra.values, cw.dec.values, lonlat=True)
C_cw = np.bincount(pix_cw, minlength=NPIX).astype(float)
from dipolefit import count_slope_x  # noqa: E402
x_data = count_slope_x(cw.w1.values, 16.4)   # integral-count slope over the last 0.5 mag, from the data
x_cw = 1.7                                    # Secrest et al. (2021), measured at the flux limit
a_cw = -float(np.nanmean(cw.alpha))           # catalogue alpha_W1 is the index of S ~ nu^alpha_W1; ours is S ~ nu^-alpha
say(f"x: Secrest et al. 1.7 (used); this data's last-0.5-mag slope {x_data:.2f}")
dkin_cw = (2 + x_cw * (1 + a_cw)) * BETA
say(f"CatWISE: mean alpha {a_cw:.2f}; D_kin = {1e3 * dkin_cw:.2f}e-3 (x = {x_cw})")


def ecl_lin():
    v = np.abs(ECL_LAT)
    return [(v - v[keep64].mean()) / v[keep64].std()]


def cw_fit(C, spec=None, level="L1", jk=True, keep=None):
    keep = keep64 if keep is None else keep
    if spec:
        X, k = design(TPL, spec, keep, level, extra=ecl_lin())
    else:
        X, k = np.column_stack(ecl_lin()), keep.copy()
    r = fit_multi(C, k, X)
    out = {"d": r["d"], "cov_fisher": r["cov_d"], "lam": r["lam"], "k": k, "n": r["nsrc"]}
    if jk:
        regs = np.unique(REG[k])
        out["jk"] = {int(rr): fit_multi(C, k & (REG != rr), X)["d"] for rr in regs}
    return out


def describe(name, o, dkin=dkin_cw):
    cov = jk_cov(np.array(list(o["jk"].values()))) if "jk" in o else o["cov_fisher"]
    s = summarise(o["d"], cov, dkin)
    s["n"] = o["n"]
    s["sD_fisher"] = float(np.sqrt((o["d"] / np.linalg.norm(o["d"])) @ o["cov_fisher"] @ (o["d"] / np.linalg.norm(o["d"]))))
    RES[name] = s
    say(f"{name:52s} N {o['n']:>9,}  D {1e3 * s['D']:6.2f} +- {1e3 * s['sD']:.2f} (Fisher {1e3 * s['sD_fisher']:.2f})  "
        f"(l,b) = ({s['l']:5.1f},{s['b']:5.1f})  angle to CMB {s['angle_cmb']:5.1f}  R {s['R']:+.2f}")
    return s


# ------------------------------------ C0 reproduction ---------------------------------
c0 = cw_fit(C_cw)
s0 = describe("C0 CatWISE, linear ecliptic (Secrest-like)", c0)
ang_ref = float(np.degrees(np.arccos(np.clip(np.array(hp.ang2vec(238.2, 28.8, lonlat=True)) @ (c0["d"] / np.linalg.norm(c0["d"])), -1, 1))))
c0_pass = bool(abs(s0["D"] - 15.5e-3) < s0["sD"] and ang_ref < 10)
RES["C0"] = {"angle_to_S21_direction": ang_ref, "pass": c0_pass}
say(f"C0: angle to Secrest+21 direction {ang_ref:.1f} deg; D diff {1e3 * (s0['D'] - 15.5e-3):+.2f}e-3 -> "
    f"{'PASS' if c0_pass else 'FAIL'}")
c0b = cw_fit(C_cw, spec=[("dust", "log"), ("stars", "log")], level="L4")
describe("C0b CatWISE, L4 dust+stars + linear ecliptic", c0b)

# ------------------------------------ DR4 and galaxy data -----------------------------
d = pd.read_csv(os.path.join(HERE, "..", "week4", "data", "dr4_crf_matched.csv.gz"),
                usecols=["source_id", "ra", "dec", "b", "phot_g_mean_mag", "in_quaia"])
d = d[(d.phot_g_mean_mag < 20.0) & (np.abs(d.b) > 30)].reset_index(drop=True)
galc = pd.read_csv(os.path.join(HERE, "..", "week5", "data", "crf_in_galaxy_candidates.csv.gz")).drop_duplicates("source_id")
d["in_galcand"] = d.source_id.isin(galc.source_id)
inq = d.in_quaia.astype(bool).values
notq = ~inq

# ------------------------------------ C2 overlap --------------------------------------
m_notq = match(cw.ra.values, cw.dec.values, d.ra.values[notq], d.dec.values[notq])
m_inq = match(cw.ra.values, cw.dec.values, d.ra.values[inq], d.dec.values[inq])
m_galcrf = match(cw.ra.values, cw.dec.values, d.ra.values[d.in_galcand.values], d.dec.values[d.in_galcand.values])
back_notq = match(d.ra.values[notq], d.dec.values[notq], cw.ra.values, cw.dec.values)
c2 = {"catwise_n": len(cw), "matched_to_DR4_notQuaia": int(m_notq.sum()), "matched_to_DR4_inQuaia": int(m_inq.sum()),
      "matched_to_DR4_CRF_galaxy_candidates": int(m_galcrf.sum()),
      "DR4_notQuaia_n": int(notq.sum()), "DR4_notQuaia_in_CatWISE": int(back_notq.sum()),
      "DR4_notQuaia_in_CatWISE_share": float(back_notq.mean())}
say("C2 overlap: " + json.dumps(c2))
for lab, rm in [("C2 CatWISE minus DR4 not-in-Quaia matches", m_notq),
                ("C2 CatWISE minus DR4 CRF galaxy-candidate matches", m_galcrf)]:
    C = np.bincount(pix_cw[~rm], minlength=NPIX).astype(float)
    describe(lab, cw_fit(C))
Cm = np.bincount(pix_cw[m_notq], minlength=NPIX).astype(float)
describe("C2 matched subgroup only (CatWISE & DR4 not-in-Quaia)", cw_fit(Cm, jk=True))

# ------------------------------------ C3 SDSS spectra ---------------------------------
with fits.open(os.path.join(HERE, "..", "week5", "data", "DR16Q_Superset_v3.fits"), memmap=True) as h:
    t = h[1].data
    sq = pd.DataFrame({"ra": np.asarray(t["RA"], float), "dec": np.asarray(t["DEC"], float),
                       "cls": np.char.strip(np.asarray(t["AUTOCLASS_PQN"]).astype(str)),
                       "z": np.asarray(t["Z"], float), "isq": np.asarray(t["IS_QSO_FINAL"], int)})
tree = cKDTree(unitvec(sq.ra.values, sq.dec.values))
dist, idx = tree.query(unitvec(cw.ra.values, cw.dec.values), distance_upper_bound=2 * np.sin(RAD1 / 2))
ok = np.isfinite(dist)
mm = sq.iloc[idx[ok]]
c3 = {"catwise_with_sdss_spectrum": int(ok.sum()),
      "autoclass_counts": {k: int(v) for k, v in mm.cls.value_counts().items()},
      "is_qso_final_counts": {str(k): int(v) for k, v in mm.isq.value_counts().items()},
      "share_GALAXY_or_STAR": float(mm.cls.isin(["GALAXY", "STAR"]).mean()),
      "share_z_lt_0p3_among_isq1": float((mm.z[mm.isq == 1] < 0.3).mean()),
      "share_not_quasar_isq_le0": float((mm.isq <= 0).mean())}
for lab, sel in [("not-in-Quaia matched", m_notq[ok]), ("in-Quaia matched", m_inq[ok])]:
    sub = mm[sel]
    c3[f"{lab}: n"] = int(len(sub))
    c3[f"{lab}: share z<0.3 or non-quasar"] = float(((sub.z < 0.3) | (sub.isq <= 0)).mean()) if len(sub) else float("nan")
say("C3 SDSS: " + json.dumps(c3))

# ------------------------------------ C4 Gaia galaxy candidates ------------------------
c4 = {}
gp_fn = os.path.join(HERE, "data", "galaxy_candidates_pos.csv.gz")
if os.path.exists(gp_fn):
    gp = pd.read_csv(gp_fn)
    for thr in [0.5, 0.9]:
        g = gp[gp.p_gal > thr]
        mg = match(cw.ra.values, cw.dec.values, g.ra.values, g.dec.values)
        c4[f"p>{thr}: matched"] = int(mg.sum())
        c4[f"p>{thr}: share"] = float(mg.mean())
        zz = pd.to_numeric(g.z_ugc, errors="coerce")
        c4[f"p>{thr}: median z_ugc of galaxy candidates"] = float(np.nanmedian(zz))
        C = np.bincount(pix_cw[~mg], minlength=NPIX).astype(float)
        describe(f"C4 CatWISE minus Gaia galaxy candidates p>{thr}", cw_fit(C))
        Cg = np.bincount(pix_cw[mg], minlength=NPIX).astype(float)
        if mg.sum() > 2000:
            describe(f"C4 matched subgroup only (p>{thr})", cw_fit(Cg))
    say("C4: " + json.dumps(c4))
else:
    say("C4: galaxy candidate positions not yet available; skipped")

# ------------------------------------ C1 tracer correlation (NSIDE 16) ----------------
NS = 16
NP = hp.nside2npix(NS)
VEC16 = np.array(hp.pix2vec(NS, np.arange(NP))).T
GB16 = np.degrees(np.arcsin(np.clip(VEC16 @ R_CG[2], -1, 1)))
_th, _ph = hp.pix2ang(NS, np.arange(NP))
_te, _ = hp.Rotator(coord=["C", "E"])(_th, _ph)
ELAT16 = 90.0 - np.degrees(_te)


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


T_d, T_s, T_sc = tpl16("dust", "log"), tpl16("stars", "log"), tpl16("scan_transits", "log")
keep16 = (np.abs(GB16) > 30) & (cov16 > 0.8) & np.isfinite(T_d) & np.isfinite(T_s) & np.isfinite(T_sc)
for l0, b0, rr in [(279.5, -36.5, 10.0), (302.80, -44.30, 3.0)]:
    keep16[hp.query_disc(NS, R_CG.T @ np.array(hp.ang2vec(l0, b0, lonlat=True)), np.radians(rr))] = False
X_cw = make_X([T_d, T_s, np.abs(ELAT16)], keep16)
X_g = make_X([T_d, T_s, T_sc], keep16)
off_cw = np.log(np.where(cov16 > 0, cov16, 1.0))
zero = np.zeros(NP)
C16_cw = np.bincount(hp.ang2pix(NS, cw.ra.values, cw.dec.values, lonlat=True), minlength=NP).astype(float)
gal_nest = np.load(os.path.join(HERE, "..", "week5", "data", "galaxy_counts_nside16_nest.npy"))
ov_hi = galc[pd.to_numeric(galc.classprob_dsc_combmod_galaxy, errors="coerce") > 0.9]      # as in week 5
gal_nest = gal_nest - np.bincount((ov_hi.source_id.astype(np.int64).values // (2 ** 35 * 4 ** 8)).astype(int), minlength=NP)
C16_gal = np.zeros(NP)
C16_gal[hp.nest2ring(NS, np.arange(NP))] = gal_nest
r_cw = residual16(C16_cw, X_cw, keep16, off_cw)
r_gal = residual16(C16_gal, X_g, keep16, zero)
C16_in = np.bincount(hp.ang2pix(NS, d.ra.values[inq], d.dec.values[inq], lonlat=True), minlength=NP).astype(float)
C16_out = np.bincount(hp.ang2pix(NS, d.ra.values[notq], d.dec.values[notq], lonlat=True), minlength=NP).astype(float)
r_in = residual16(C16_in, X_g, keep16, zero)
r_out = residual16(C16_out, X_g, keep16, zero)
Rg, Rc = hp.Rotator(coord=["C", "G"]), hp.Rotator(coord=["G", "C"])
gal_frame = Rg.rotate_map_pixel(r_gal)


def rot(phi):
    return Rc.rotate_map_pixel(hp.Rotator(rot=[phi, 0, 0]).rotate_map_pixel(gal_frame) if phi else gal_frame)


def corr(a, b):
    return float(np.corrcoef(a[keep16], b[keep16])[0, 1])


base = rot(0.0)
rng = np.random.default_rng(77)
phis = rng.uniform(20, 340, 200)
with mp.get_context("fork").Pool(NPROC) as pool:
    rots = pool.map(rot, list(phis))
c1 = {}
for lab, r in [("CatWISE", r_cw), ("DR4 in Quaia (control)", r_in), ("DR4 not in Quaia (positive control)", r_out)]:
    nl = np.array([corr(r, tr) for tr in rots])
    obs = corr(r, base)
    c1[lab] = {"r": obs, "null_mean": float(nl.mean()), "null_sd": float(nl.std()),
               "sig": float((obs - nl.mean()) / nl.std()), "p": float((np.sum(np.abs(nl - nl.mean()) >= abs(obs - nl.mean())) + 1) / (len(nl) + 1))}
    say(f"C1 {lab:36s}: r = {obs:+.3f}; null {nl.mean():+.3f} +- {nl.std():.3f}; {c1[lab]['sig']:+.1f} sd")
nl = np.array([corr(r_cw, Rc.rotate_map_pixel(hp.Rotator(rot=[p, 0, 0]).rotate_map_pixel(Rg.rotate_map_pixel(r_out)))) for p in phis[:100]])
c1["CatWISE vs DR4 not-in-Quaia residual (exploratory)"] = {"r": corr(r_cw, r_out), "null_mean": float(nl.mean()),
                                                           "null_sd": float(nl.std()),
                                                           "sig": float((corr(r_cw, r_out) - nl.mean()) / nl.std())}
np.save(os.path.join(HERE, "data", "catwise_residual_nside16.npy"), np.where(keep16, r_cw, hp.UNSEEN))

# ------------- sensitivity (exploratory, added after the first run): injection test --------------
# Mix a fraction f of DR4 not-in-Quaia-like sources (the galaxy-like group) into the CatWISE counts and
# ask (a) how strongly C1 would then respond and (b) how much the CatWISE dipole would move.
INJ = {}
C64_out = np.bincount(hp.ang2pix(64, d.ra.values[notq], d.dec.values[notq], lonlat=True), minlength=NPIX).astype(float)
null_sd = c1["CatWISE"]["null_sd"]
for f in [0.005, 0.01, 0.02, 0.05, 0.10]:
    s16 = f * C16_cw[keep16].sum() / C16_out[keep16].sum()
    r_mix = residual16(C16_cw + s16 * C16_out * cov16, X_cw, keep16, off_cw)
    s64 = f * C_cw[keep64].sum() / C64_out[keep64].sum()
    o = cw_fit(C_cw + s64 * C64_out, jk=False)
    INJ[f] = {"r": corr(r_mix, base), "sd_units": float((corr(r_mix, base) - c1["CatWISE"]["null_mean"]) / null_sd),
              "D": float(np.linalg.norm(o["d"])), "D_par": float(o["d"] @ CMB_VEC)}
    say(f"injection f = {f:.3f}: C1 r = {INJ[f]['r']:+.3f} ({INJ[f]['sd_units']:+.1f} sd); "
        f"CatWISE D {1e3 * INJ[f]['D']:.2f}e-3, CMB comp {1e3 * INJ[f]['D_par']:.2f}e-3")

# ------------------------------------ decision ----------------------------------------
base_par = RES["C0 CatWISE, linear ecliptic (Secrest-like)"]["D_par"]
base_spar = RES["C0 CatWISE, linear ecliptic (Secrest-like)"]["sD_par"]
shifts = {k: v["D_par"] - base_par for k, v in RES.items() if k.startswith(("C2 CatWISE minus", "C4 CatWISE minus"))}
big_shift = any(abs(s) > base_spar or abs(s) > 0.1 * abs(base_par) for s in shifts.values())
c1_hit = c1["CatWISE"]["sig"] > 3
verdict = "LEAKAGE MATTERS for CatWISE" if (c1_hit and big_shift) else "local-galaxy leakage does NOT explain the CatWISE excess"
say(f"DECISION: {verdict} (C1 {c1['CatWISE']['sig']:+.1f} sd; largest D_par shift "
    f"{1e3 * max(shifts.values(), key=abs) if shifts else float('nan'):+.2f}e-3 vs sigma {1e3 * base_spar:.2f}e-3)")

L = ["# Week 7C: CatWISE leakage test", "",
     "Pre-registered in PREREG_week7.md (tag prereg-week7). Secrest et al. (2021) CatWISE2020 AGN, W1 < 16.4, "
     "|b| > 30, their point-source masks; equatorial NSIDE 64 cells fully inside the mask. Poisson fit with a linear "
     f"ecliptic-latitude term. Errors: jackknife over NSIDE-4 regions (no kappa). D_kin = {1e3 * dkin_cw:.2f}e-3 "
     f"(x = {x_cw}, mean alpha = {a_cw:.2f}). D in 10^-3.", "",
     "| fit | N | D | (l, b) | angle to CMB | CMB comp | R |", "|---|---|---|---|---|---|---|"]
for k, s in RES.items():
    if "D" in s:
        L.append(f"| {k} | {s['n']:,} | {1e3 * s['D']:.2f} +- {1e3 * s['sD']:.2f} | {s['l']:.0f}, {s['b']:.0f} | "
                 f"{s['angle_cmb']:.0f} | {1e3 * s['D_par']:.2f} +- {1e3 * s['sD_par']:.2f} | {s['R']:+.2f} |")
L += ["", f"C0: angle to the Secrest et al. (2021) direction {ang_ref:.1f} deg; reproduction **{'PASS' if c0_pass else 'FAIL'}**.", "",
      "## C1 correlation with the Gaia DR4 galaxy tracer (NSIDE 16 residual maps)", "",
      "| sample | r | null mean +- sd (200 rotations about the Galactic pole) | sd above null |", "|---|---|---|---|"]
for k, v in c1.items():
    L.append(f"| {k} | {v['r']:+.3f} | {v['null_mean']:+.3f} +- {v['null_sd']:.3f} | {v['sig']:+.1f} |")
L += ["", "## C2 overlap with the DR4 galaxy-like group", "", "```", json.dumps(c2, indent=1), "```", "",
      "## C3 SDSS DR16Q superset spectra of CatWISE AGN (SDSS footprint only; descriptive)", "", "```",
      json.dumps(c3, indent=1), "```", "", "## C4 Gaia DR4 galaxy candidates", "", "```", json.dumps(c4, indent=1), "```", "",
      "## Sensitivity (exploratory): inject a fraction f of the DR4 galaxy-like group into CatWISE", "",
      "| f | C1 r | sd above null | CatWISE D | CMB comp |", "|---|---|---|---|---|"]
L += [f"| {f:.3f} | {v['r']:+.3f} | {v['sd_units']:+.1f} | {1e3 * v['D']:.2f} | {1e3 * v['D_par']:.2f} |" for f, v in INJ.items()]
L += ["", f"## Decision (pre-registered)", "", f"**{verdict}**", "",
      "Shifts of the CMB component after removals (10^-3): " + ", ".join(f"{k}: {1e3 * v:+.2f}" for k, v in shifts.items())]
with open(os.path.join(HERE, "results_week7_catwise.md"), "w") as f:
    f.write("\n".join(L) + "\n")
json.dump({"fits": RES, "C1": c1, "C2": c2, "C3": c3, "C4": c4, "verdict": verdict, "dkin": dkin_cw,
           "x_used": x_cw, "x_data": x_data, "alpha": a_cw, "injection": {str(k): v for k, v in INJ.items()}},
          open(os.path.join(HERE, "results_week7_catwise.json"), "w"), indent=1)

fig = plt.figure(figsize=(10, 6))
hp.mollview(np.full(12, hp.UNSEEN), fig=fig.number, title="CatWISE dipole directions (galactic)", cbar=False)
hp.graticule(dpar=30, dmer=60, alpha=0.4)
hp.projscatter(264.021, 48.253, lonlat=True, marker="*", s=300, color="k", label="CMB dipole")
for i, (k, s) in enumerate([(k, s) for k, s in RES.items() if "D" in s]):
    hp.projscatter(s["l"], s["b"], lonlat=True, marker="os^vD<>p"[i % 8], s=80, label=k[:48])
plt.legend(loc="lower left", fontsize=6, bbox_to_anchor=(0.0, -0.3), ncol=2)
plt.savefig(os.path.join(HERE, "fig_week7_catwise.png"), dpi=120, bbox_inches="tight")
say("Wrote results_week7_catwise.md/.json, fig_week7_catwise.png")
