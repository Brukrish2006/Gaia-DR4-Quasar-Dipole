"""WEEK 10 B and C1 - bin-edge response of Quaia redshifts (SDSS DR16Q), R2a against R2b in redshift slices, and the
depth of the additive excess (PREREG_week10.md B1-B4, C1; tag prereg-week10).

Slice fits follow week 7 (w7_02_zslices.py): Quaia G < 20, |b| > 30, NSIDE 64, L4 cleaning, jackknife over NSIDE-4
regions joint across bins, x 1.70.
Run:  nohup ~/venvs/dipole/bin/python w10_02_slices.py > slices_run.log 2>&1 &
Out:  results_week10_slices.md / .json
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
from scipy.stats import chi2 as chi2d

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "week2"))
sys.path.insert(0, os.path.join(ROOT, "week7"))
from dipolefit import NPIX, GAL_B, BETA, CMB_VEC, geo_mask, design, count_slope_x  # noqa: E402
from w7_lib import fit_multi, jk_cov  # noqa: E402

TPL = dict(np.load(os.path.join(ROOT, "week2", "data", "templates_eq_nside64.npz")))
KAPPA = json.load(open(os.path.join(ROOT, "week5", "results_week5_errors.json")))["models"]["conservative"]["kappa"]
REG = hp.ang2pix(4, *hp.pix2ang(64, np.arange(NPIX)))
SPEC_Q = [("dust", "log"), ("stars", "log"), ("m10", "lin"), ("unwise", "log"), ("unwisescan", "log")]
NPROC = 10
T0 = time.time()
RNG = np.random.default_rng(20261223)


def say(s=""):
    print(f"[{time.time() - T0:6.0f}s] {s}", flush=True)


def unitvec(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def lbvec(l, b):
    return np.array(hp.ang2vec(l, b, lonlat=True))


with fits.open(os.path.join(ROOT, "week1", "data", "quaia", "quaia_G20.0.fits"), memmap=True) as h:
    t = h[1].data
    Q = pd.DataFrame({"ra": np.asarray(t["ra"], float), "dec": np.asarray(t["dec"], float),
                      "g": np.asarray(t["phot_g_mean_mag"], float), "z": np.asarray(t["redshift_quaia"], float)})
Q = Q[(Q.g < 20.0) & np.isfinite(Q.z) & (Q.z > 0)].reset_index(drop=True)
say(f"Quaia G<20 with z: {len(Q):,}")

# ---------------- B1: spec-z match ----------------
with fits.open(os.path.join(ROOT, "week5", "data", "DR16Q_Superset_v3.fits"), memmap=True) as h:
    t = h[1].data
    sp = pd.DataFrame({"ra": np.asarray(t["RA"], float), "dec": np.asarray(t["DEC"], float),
                       "z": np.asarray(t["Z"], float), "q": np.asarray(t["IS_QSO_FINAL"], int)})
sp = sp[(sp.q == 1) & (sp.z > 0) & np.isfinite(sp.z)].reset_index(drop=True)
tree = cKDTree(unitvec(Q.ra.values, Q.dec.values))
dist, idx = tree.query(unitvec(sp.ra.values, sp.dec.values), distance_upper_bound=np.radians(1.0 / 3600))
ok = np.isfinite(dist)
M = pd.DataFrame({"iq": idx[ok], "dist": dist[ok], "zs": sp.z.values[ok]}).sort_values("dist").drop_duplicates("iq")
M["zq"] = Q.z.values[M.iq.values]
zs_all, zq_all = M.zs.values, M.zq.values
cat02 = float(np.mean(np.abs(zq_all - zs_all) / (1 + zs_all) > 0.2))
cat01 = float(np.mean(np.abs(zq_all - zs_all) / (1 + zs_all) > 0.1))
say(f"DR16Q quasars (IS_QSO_FINAL=1) matched to Quaia G<20: {len(M):,}; catastrophic |dz|/(1+z) > 0.2: {100 * cat02:.1f}%, "
    f"> 0.1: {100 * cat01:.1f}%")

GRID = np.arange(0.05, 4.6, 0.01)


def slope_grid(zs, zq):
    o = np.argsort(zs)
    x, y = zs[o], zq[o]
    c = [np.r_[0, np.cumsum(v)] for v in (np.ones_like(x), x, y, x * x, x * y)]
    i0 = np.searchsorted(x, GRID - 0.15)
    i1 = np.searchsorted(x, GRID + 0.15)
    n, sx, sy, sxx, sxy = [cc[i1] - cc[i0] for cc in c]
    with np.errstate(invalid="ignore", divide="ignore"):
        m = (n * sxy - sx * sy) / (n * sxx - sx ** 2)
    m[n < 50] = np.nan
    return m


def edge_factors(zs, zq, edges):
    m = slope_grid(zs, zq)
    good = np.isfinite(m)
    mp_ = np.interp(zs, GRID[good], m[good])
    out = []
    for ze in edges:
        s = np.abs(zq - ze) < 0.05
        out.append(float(np.mean((1 + zs[s]) * mp_[s]) / (1 + ze)) if s.sum() > 20 else np.nan)
    return np.array(out), m


# ---------------- bins ----------------
pixq = hp.ang2pix(64, Q.ra.values, Q.dec.values, lonlat=True)
HI = np.abs(GAL_B[pixq]) > 30


def make_edges(nb):
    e = np.quantile(Q.z.values, np.linspace(0, 1, nb + 1))
    e[0], e[-1] = 0.0, e[-1] + 1e-6
    return e


BINNINGS = {"primary (4 bins, week 7)": make_edges(4), "secondary (6 bins)": make_edges(6)}
for k, e in BINNINGS.items():
    say(f"{k}: edges " + ", ".join(f"{x:.3f}" for x in e))
INNER = sorted(set(np.round(np.concatenate([e[1:-1] for e in BINNINGS.values()]), 6)))
c_edge, m_grid = edge_factors(zs_all, zq_all, INNER)
boots = []
for _ in range(200):
    ii = RNG.integers(0, len(zs_all), len(zs_all))
    boots.append(edge_factors(zs_all[ii], zq_all[ii], INNER)[0])
boots = np.array(boots)
c_err = np.nanstd(boots, axis=0)
CF = dict(zip(INNER, c_edge))
for ze, c, ce in zip(INNER, c_edge, c_err):
    say(f"edge z = {ze:.3f}: response factor c = {c:.3f} +- {ce:.3f}")


def n_at(z0, zall, w=0.05):
    if z0 <= 0 or z0 >= zall.max():
        return 0.0
    return ((zall >= z0 - w / 2) & (zall < z0 + w / 2)).sum() / w


def kin_terms(edges, corrected):
    zall = Q.z.values[HI]
    out = []
    for b in range(len(edges) - 1):
        z1, z2 = edges[b], edges[b + 1]
        nb = (zall >= z1) & (zall < z2)
        Nb = nb.sum()
        c1 = CF.get(round(z1, 6), 1.0) if corrected else 1.0
        c2 = CF.get(round(z2, 6), 1.0) if corrected else 1.0
        E = (c2 * (1 + z2) * n_at(z2, zall) - c1 * (1 + z1) * n_at(z1, zall)) / Nb
        x = count_slope_x(Q.g.values[HI][nb], 20.0)
        out.append({"z1": float(z1), "z2": float(z2), "x": x, "E": float(E), "K": float(2 + 2 * x + E),
                    "zmean": float(np.mean(zall[nb])), "n": int(Nb)})
    return out


# ---------------- slice fits ----------------
X_, KEEP = design(TPL, SPEC_Q, geo_mask(30), "L4")
REGS = [int(r) for r in np.unique(REG[geo_mask(30)])]
JOBS = [(k, b) for k, e in BINNINGS.items() for b in range(len(e) - 1)]


def job(a):
    k, b = a
    e = BINNINGS[k]
    s = (Q.z.values >= e[b]) & (Q.z.values < e[b + 1])
    C = np.bincount(pixq[s], minlength=NPIX).astype(float)
    r = fit_multi(C, KEEP, X_)
    jk = {rr: (fit_multi(C, KEEP & (REG != rr), X_)["d"] if (KEEP & (REG == rr)).any() else r["d"]) for rr in REGS}
    return a, r["d"], jk


with mp.get_context("fork").Pool(NPROC) as pool:
    RES = {a: (d, jk) for a, d, jk in pool.map(job, JOBS)}
say("slice fits done")

J9 = json.load(open(os.path.join(ROOT, "week9", "results_week9_joint.json")))["primary|raw"]
V_M2 = J9["M2_dir"][0] * lbvec(J9["M2_dir"][1], J9["M2_dir"][2])
DV_M2 = V_M2 - BETA * CMB_VEC
R_M3 = J9["M3_r"][0] * lbvec(J9["M3_r"][1], J9["M3_r"][2])
N_M3 = R_M3 / np.linalg.norm(R_M3)


def gls(y, A, W):
    if A is None:
        return float(y @ W @ y), None, None
    F = A.T @ W @ A
    th = np.linalg.solve(F, A.T @ W @ y)
    res = y - A @ th
    return float(res @ W @ res), th, np.linalg.inv(F)


OUT = {"specz": {"n_matched": int(len(M)), "cat_0.2": cat02, "cat_0.1": cat01,
                 "edges": [float(x) for x in INNER], "c": c_edge.tolist(), "c_err": c_err.tolist(),
                 "slope_grid": {f"{z:.2f}": (None if not np.isfinite(v) else float(v)) for z, v in zip(GRID[::10], m_grid[::10])}},
       "fits": {}}
L = ["# Week 10 B and C1: bin-edge response, R2a against R2b in redshift slices, depth of the excess", "",
     "Pre-registered in PREREG_week10.md (tag prereg-week10). The 4-bin dipoles were seen in week 7; the corrected K_b "
     "and the fit are new. The 6-bin variant had not been looked at.", "",
     f"## B1-B2: SDSS DR16Q spec-z response", "",
     f"- Matched DR16Q quasars (IS_QSO_FINAL = 1, 1 arcsec): {len(M):,}. Catastrophic |dz|/(1+z) > 0.2: {100 * cat02:.1f}%; "
     f"> 0.1: {100 * cat01:.1f}% (Quaia quotes 6% and 10% for G < 20).", "",
     "| edge z | response factor c | bootstrap error |", "|---|---|---|"]
for ze, c, ce in zip(INNER, c_edge, c_err):
    L.append(f"| {ze:.3f} | {c:.3f} | {ce:.3f} |")
L.append("")
for k, e in BINNINGS.items():
    nb = len(e) - 1
    d = np.array([RES[(k, b)][0] for b in range(nb)])
    arr = np.array([np.concatenate([RES[(k, b)][1][rr] for b in range(nb)]) for rr in REGS])
    C = jk_cov(arr, KAPPA)
    p = 3 * nb
    hart = (len(REGS) - p - 2) / (len(REGS) - 1)
    W = hart * np.linalg.inv(C)
    for corrected in [True, False]:
        kt = kin_terms(e, corrected)
        Kb = np.array([q["K"] for q in kt])
        y = (d - BETA * Kb[:, None] * CMB_VEC[None, :]).ravel()
        Aa = np.vstack([Kb_ * np.eye(3) for Kb_ in Kb])
        Ab = np.vstack([np.eye(3) for _ in Kb])
        fits_ = {"S0": gls(y, None, W), "Sa": gls(y, Aa, W), "Sb": gls(y, Ab, W), "Sab": gls(y, np.hstack([Aa, Ab]), W)}
        npar = {"S0": 0, "Sa": 3, "Sb": 3, "Sab": 6}
        rec = {"bins": kt, "hartlap": hart, "n_regions": len(REGS)}
        for m, (c2, th, cv) in fits_.items():
            rec[m] = {"chi2": c2, "dof": p - npar[m], "p": float(chi2d.sf(c2, p - npar[m]))}
            if th is not None:
                rec[m]["theta"] = th.tolist()
                rec[m]["theta_err"] = np.sqrt(np.diag(cv)).tolist()
        delta = rec["Sb"]["chi2"] - rec["Sa"]["chi2"]
        rec["delta_b_minus_a"] = delta
        rec["verdict"] = "R2a favoured" if delta > 4 else ("R2b favoured" if delta < -4 else "not distinguished")
        ya = y - Aa @ DV_M2
        yb = y - Ab @ R_M3
        rec["oos_Sa_M2"] = {"chi2": float(ya @ W @ ya), "p": float(chi2d.sf(float(ya @ W @ ya), p))}
        rec["oos_Sb_M3"] = {"chi2": float(yb @ W @ yb), "p": float(chi2d.sf(float(yb @ W @ yb), p))}
        # C1 depth (per-bin excess)
        Cb = [C[3 * b:3 * b + 3, 3 * b:3 * b + 3] for b in range(nb)]
        rb = y.reshape(nb, 3)
        depth = []
        for b in range(nb):
            depth.append({"r_par_cmb": float(rb[b] @ CMB_VEC), "s_par_cmb": float(np.sqrt(CMB_VEC @ Cb[b] @ CMB_VEC)),
                          "r_par_m3": float(rb[b] @ N_M3), "s_par_m3": float(np.sqrt(N_M3 @ Cb[b] @ N_M3)),
                          "cmb_comp": float(d[b] @ CMB_VEC), "dkin": float(BETA * Kb[b])})
        rec["depth"] = depth
        u = np.zeros(p)
        u[0:3], u[-3:] = -N_M3, N_M3
        rec["depth_top_minus_low"] = {"diff": float(u @ y), "err": float(np.sqrt(u @ C @ u))}
        tag = f"{k} | {'corrected c' if corrected else 'uncorrected (c = 1)'}"
        OUT["fits"][tag] = rec
        L += [f"## {tag}", "", "| bin | N | mean z | x | E_b | K_b | D_kin | CMB comp | excess on CMB dir | excess on M3 dir |",
              "|---|---|---|---|---|---|---|---|---|---|"]
        for q, dd in zip(kt, depth):
            L.append(f"| {q['z1']:.2f}-{q['z2']:.2f} | {q['n']:,} | {q['zmean']:.2f} | {q['x']:.2f} | {q['E']:+.2f} | {q['K']:+.2f} | "
                     f"{1e3 * dd['dkin']:+.1f} | {1e3 * dd['cmb_comp']:.1f} | {1e3 * dd['r_par_cmb']:+.1f} +- {1e3 * dd['s_par_cmb']:.1f} | "
                     f"{1e3 * dd['r_par_m3']:+.1f} +- {1e3 * dd['s_par_m3']:.1f} |")
        L += ["", f"- chi2 (dof): S0 {rec['S0']['chi2']:.1f} ({rec['S0']['dof']}), Sa {rec['Sa']['chi2']:.1f} ({rec['Sa']['dof']}), "
              f"Sb {rec['Sb']['chi2']:.1f} ({rec['Sb']['dof']}), Sab {rec['Sab']['chi2']:.1f} ({rec['Sab']['dof']}); Hartlap {hart:.2f}",
              f"- chi2(Sb) - chi2(Sa) = {delta:+.1f}: **{rec['verdict']}**",
              f"- Sa fit: dv = " + ", ".join(f"{1e3 * v:+.1f}" for v in rec["Sa"]["theta"]) + " e-3 (Galactic xyz); "
              f"Sb fit: r = " + ", ".join(f"{1e3 * v:+.1f}" for v in rec["Sb"]["theta"]) + " e-3",
              f"- Out of sample: Sa with week-9 M2 dv: chi2 = {rec['oos_Sa_M2']['chi2']:.1f} ({p} dof), p = {rec['oos_Sa_M2']['p']:.2g}; "
              f"Sb with week-9 M3 r: chi2 = {rec['oos_Sb_M3']['chi2']:.1f}, p = {rec['oos_Sb_M3']['p']:.2g}",
              f"- C1 depth: top bin minus lowest bin on the M3 direction = {1e3 * rec['depth_top_minus_low']['diff']:+.1f} +- "
              f"{1e3 * rec['depth_top_minus_low']['err']:.1f} e-3", ""]
        say(f"{tag}: K_b = " + ", ".join(f"{x:+.2f}" for x in Kb) + f"; Sa {rec['Sa']['chi2']:.1f}, Sb {rec['Sb']['chi2']:.1f}, "
            f"S0 {rec['S0']['chi2']:.1f}; {rec['verdict']}")

prim = OUT["fits"]["primary (4 bins, week 7) | corrected c"]
top = prim["depth"][-1]
low = prim["depth"][0]
e4 = BINNINGS["primary (4 bins, week 7)"]
s_top = zq_all > e4[3]
OUT["C1"] = {"top_sigma_m3": top["r_par_m3"] / top["s_par_m3"],
             "consistent_with_low": abs(prim["depth_top_minus_low"]["diff"]) < 2 * prim["depth_top_minus_low"]["err"],
             "top_bin_lowz_share": float(np.mean(zs_all[s_top] < 1.0)), "n_top_matched": int(s_top.sum())}
OUT["C1"]["verdict"] = ("not from structure at z < 1" if (OUT["C1"]["top_sigma_m3"] > 2 and OUT["C1"]["consistent_with_low"])
                        else "not shown")
L += ["## C1 verdict", "",
      f"- Top bin (z > {e4[3]:.2f}) excess on the M3 direction: {OUT['C1']['top_sigma_m3']:+.1f} sigma; consistent with the "
      f"lowest bin: {OUT['C1']['consistent_with_low']}.",
      f"- Matched top-bin sources with z_spec < 1: {100 * OUT['C1']['top_bin_lowz_share']:.1f}% of {OUT['C1']['n_top_matched']:,}.",
      f"- **C1 (pre-registered): {OUT['C1']['verdict']}**", ""]
open(os.path.join(HERE, "results_week10_slices.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week10_slices.json"), "w"), indent=1)
say("Wrote results_week10_slices.md/.json")
