"""WEEK 11 C - DESI DR1 quasar redshift dipole and Quaia's redshift response with DESI redshifts
(PREREG_week11.md C, C2; tag prereg-week11).
Run:  ~/venvs/dipole/bin/python w11_C_desi.py > C_run.log 2>&1
Out:  results_week11_C.md / .json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import numpy as np
import healpy as hp
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.stats import chi2 as chi2d

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
from w11_common import BETA, C_KMS, CMB_VEC, R_CG, vec_to_lb, unitvec  # noqa: E402
sys.path.insert(0, os.path.join(ROOT, "week2"))
from dipolefit import template_values  # noqa: E402

TPL = dict(np.load(os.path.join(ROOT, "week2", "data", "templates_eq_nside64.npz")))
DUST64 = template_values(TPL, "dust", "log")
OUT = {}
L = ["# Week 11 C: DESI DR1 quasar redshift dipole", "",
     "Pre-registered in PREREG_week11.md (tag prereg-week11). Before the pre-registration we had read the catalogue's "
     "column names and redshift range only. Velocities in km/s, Galactic.", ""]

parts = []
for f in ["QSO_NGC_clustering.dat.fits", "QSO_SGC_clustering.dat.fits"]:
    with fits.open(os.path.join(HERE, "data", "desi", f), memmap=True) as h:
        t = h[1].data
        parts.append(pd.DataFrame({"ra": np.asarray(t["RA"], float), "dec": np.asarray(t["DEC"], float),
                                   "z": np.asarray(t["Z"], float), "w": np.asarray(t["WEIGHT"], float),
                                   "N": (np.char.strip(np.asarray(t["PHOTSYS"]).astype(str)) == "N").astype(float),
                                   "ntile": np.asarray(t["NTILE"], float)}))
D = pd.concat(parts, ignore_index=True)
n_eq = unitvec(D.ra.values, D.dec.values)
gb = np.degrees(np.arcsin(np.clip(n_eq @ R_CG[2], -1, 1)))
D = D[np.abs(gb) > 30].reset_index(drop=True)
n_eq = unitvec(D.ra.values, D.dec.values)
ld = DUST64[hp.ang2pix(64, D.ra.values, D.dec.values, lonlat=True)]
D["ld"] = np.where(np.isfinite(ld), ld, np.nanmedian(ld))
D["reg"] = hp.ang2pix(8, D.ra.values, D.dec.values, lonlat=True)
print(f"DESI QSO at |b| > 30: {len(D):,}; N-imaging share {D.N.mean():.2f}", flush=True)

J10 = json.load(open(os.path.join(ROOT, "week10", "results_week10_posthoc_referee.json")))
V_R2A = np.array(J10["M2_velocity_gal_kms"])
C_R2A = np.array(J10["M2_velocity_cov_gal_kms2"])
V_R2B = 369.82 * CMB_VEC


def Qfactor(z, w, z1, z2):
    N = w.sum()
    M = float((w * z).sum() / N)
    dz = 0.05
    p1 = w[(z >= z1) & (z < z1 + dz)].sum() / dz
    p2 = w[(z > z2 - dz) & (z <= z2)].sum() / dz
    edge = ((z2 - M) * (1 + z2) * p2 - (z1 - M) * (1 + z1) * p1) / N
    return (1 + M) - edge, M


def fit(df, nv):
    X = np.column_stack([np.ones(len(df)), df.N.values, df.ntile.values, df.ld.values, df.ld.values ** 2, nv])
    W = df.w.values
    A = X.T @ (X * W[:, None])
    b = np.linalg.solve(A + 1e-12 * np.eye(X.shape[1]), X.T @ (W * df.z.values))
    return b[-3:]


def redshift_dipole(df, z1, z2, tag):
    s = (df.z.values > z1) & (df.z.values < z2)
    d, nv = df[s].reset_index(drop=True), n_eq_all[s]
    Q, M = Qfactor(d.z.values, d.w.values, z1, z2)
    Deq = fit(d, nv)
    regs = np.unique(d.reg.values)
    arr = np.array([fit(d[d.reg.values != r], nv[d.reg.values != r]) for r in regs])
    n = len(arr)
    C = (n - 1) / n * (arr - arr.mean(0)).T @ (arr - arr.mean(0))
    vg = -(R_CG @ Deq) * C_KMS / Q
    Cv = (R_CG @ C @ R_CG.T) * (C_KMS / Q) ** 2
    h = (n - 3 - 2) / (n - 1)
    Cvh = Cv / h

    def chi(vpred, Cpred):
        dd = vg - vpred
        return float(dd @ np.linalg.solve(Cvh + Cpred, dd))
    c0 = chi(np.zeros(3), np.zeros((3, 3)))
    ca = chi(V_R2A, C_R2A)
    cb = chi(V_R2B, np.zeros((3, 3)))
    l_, b_ = vec_to_lb(vg)
    u = vg / np.linalg.norm(vg)
    rec = {"n": int(s.sum()), "z1": z1, "z2": z2, "mean_z": M, "Q": float(Q), "v": vg.tolist(), "cov": Cvh.tolist(),
           "speed": float(np.linalg.norm(vg)), "s_speed": float(np.sqrt(u @ Cvh @ u)), "l": l_, "b": b_,
           "errors_xyz": np.sqrt(np.diag(Cvh)).tolist(), "n_regions": n, "chi2_zero": c0, "p_zero": float(chi2d.sf(c0, 3)),
           "chi2_R2a": ca, "p_R2a": float(chi2d.sf(ca, 3)), "chi2_R2b": cb, "p_R2b": float(chi2d.sf(cb, 3)),
           "delta_b_minus_a": cb - ca,
           "angle_cmb": float(np.degrees(np.arccos(np.clip(u @ CMB_VEC, -1, 1))))}
    rec["verdict"] = "R2a favoured" if cb - ca > 4 else ("R2b favoured" if cb - ca < -4 else "not distinguished")
    OUT[tag] = rec
    print(f"{tag}: N = {rec['n']:,}, Q = {Q:.3f}, v = {rec['speed']:.0f} +- {rec['s_speed']:.0f} towards ({l_:.0f}, {b_:.0f}); "
          f"chi2 zero {c0:.1f}, R2a {ca:.1f}, R2b {cb:.1f}: {rec['verdict']}", flush=True)
    return rec


n_eq_all = n_eq
redshift_dipole(D, 0.8, 2.1, "DESI QSO 0.8-2.1 (primary)")
redshift_dipole(D, 0.8, 3.5, "DESI QSO 0.8-3.5")
d4 = pd.read_csv(os.path.join(ROOT, "week4", "data", "dr4_crf_matched.csv.gz"), usecols=["ra", "dec", "phot_g_mean_mag", "in_quaia"])
d4 = d4[(d4.phot_g_mean_mag < 20.0) & d4.in_quaia.astype(bool)].reset_index(drop=True)
tree = cKDTree(n_eq)
dd, ii = tree.query(unitvec(d4.ra.values, d4.dec.values), distance_upper_bound=np.radians(1 / 3600))
ok = np.isfinite(dd)
idx = np.unique(ii[ok])
G = D.iloc[idx].reset_index(drop=True)
n_eq_all = n_eq[idx]
print(f"Gaia DR4 clean quasars in the DESI QSO catalogue: {len(G):,}", flush=True)
redshift_dipole(G, 0.8, 3.5, "Gaia DR4 clean in DESI, 0.8-3.5")
n_eq_all = n_eq

L += ["| sample | N | Q | speed, direction | per-component errors | v = 0: chi2, p | R2a: chi2, p | R2b: chi2, p | chi2(R2b) - chi2(R2a) | verdict |",
      "|---|---|---|---|---|---|---|---|---|---|"]
for tag, r in OUT.items():
    L.append(f"| {tag} | {r['n']:,} | {r['Q']:.3f} | {r['speed']:.0f} +- {r['s_speed']:.0f}, ({r['l']:.0f}, {r['b']:.0f}) | "
             + ", ".join(f"{e:.0f}" for e in r["errors_xyz"]) + f" | {r['chi2_zero']:.1f}, {r['p_zero']:.2g} | "
             f"{r['chi2_R2a']:.1f}, {r['p_R2a']:.2g} | {r['chi2_R2b']:.1f}, {r['p_R2b']:.2g} | {r['delta_b_minus_a']:+.1f} | **{r['verdict']}** |")
L += ["", "R2b prediction: the CMB velocity, 369.8 km/s towards (264.0, 48.3). R2a prediction: the week-10 four-survey K-scaled "
      f"velocity, {np.linalg.norm(V_R2A):.0f} km/s towards ({vec_to_lb(V_R2A)[0]:.0f}, {vec_to_lb(V_R2A)[1]:.0f}), with its covariance. "
      "Errors: jackknife over NSIDE-8 regions with the Hartlap factor.", ""]

# ---------------- C2: Quaia's response with DESI redshifts ----------------
with fits.open(os.path.join(ROOT, "week1", "data", "quaia", "quaia_G20.0.fits"), memmap=True) as h:
    t = h[1].data
    Qa = pd.DataFrame({"ra": np.asarray(t["ra"], float), "dec": np.asarray(t["dec"], float), "g": np.asarray(t["phot_g_mean_mag"], float),
                       "zq": np.asarray(t["redshift_quaia"], float)})
Qa = Qa[(Qa.g < 20) & np.isfinite(Qa.zq) & (Qa.zq > 0)].reset_index(drop=True)
allD = pd.concat(parts, ignore_index=True)
tq = cKDTree(unitvec(allD.ra.values, allD.dec.values))
dq, iq = tq.query(unitvec(Qa.ra.values, Qa.dec.values), distance_upper_bound=np.radians(1 / 3600))
okq = np.isfinite(dq)
zs, zq = allD.z.values[iq[okq]], Qa.zq.values[okq]
GRID = np.arange(0.95, 3.4, 0.01)
o = np.argsort(zs)
xs, ys = zs[o], zq[o]
cs = [np.r_[0, np.cumsum(v)] for v in (np.ones_like(xs), xs, ys, xs * xs, xs * ys)]
i0, i1 = np.searchsorted(xs, GRID - 0.15), np.searchsorted(xs, GRID + 0.15)
n_, sx, sy, sxx, sxy = [c[i1] - c[i0] for c in cs]
slope = (n_ * sxy - sx * sy) / (n_ * sxx - sx ** 2)
mpz = np.interp(zs, GRID, slope)
C2 = {"n_matched": int(okq.sum()), "edges": {}}
for ze, c_sdss in [(0.970, 1.000), (1.451, 0.909), (1.988, 0.846)]:
    s = np.abs(zq - ze) < 0.05
    c = float(np.mean((1 + zs[s]) * mpz[s]) / (1 + ze))
    C2["edges"][f"{ze:.3f}"] = {"c_desi": c, "c_sdss": c_sdss, "n": int(s.sum())}
OUT["C2"] = C2
L += ["## C2: Quaia's redshift response measured with DESI redshifts", "",
      f"- Quaia G < 20 matched to DESI DR1 QSOs (1 arcsec): {okq.sum():,}. DESI's catalogue stops at z = 0.8, so the "
      "edge at 0.97 misses objects with spectroscopic z < 0.8 and is biased high.", "",
      "| edge | c (DESI) | c (SDSS, week 10) | matched objects near the edge |", "|---|---|---|---|"]
for ze, r in C2["edges"].items():
    L.append(f"| {ze} | {r['c_desi']:.3f} | {r['c_sdss']:.3f} | {r['n']:,} |")
L.append("")
open(os.path.join(HERE, "results_week11_C.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week11_C.json"), "w"), indent=1, default=float)
print("Wrote results_week11_C.md/.json", flush=True)
