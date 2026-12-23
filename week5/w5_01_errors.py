"""WEEK 5, STEP 1 - calibrated errors for the clean sample and gate G2 (PREREG part A).

Two clustering models for lognormal fake skies: conservative (power law fitted to the data's
residual power) and cosmological (Limber prediction for Quaia-like quasars). For each,
100 calibration skies give kappa (the spread of jackknife pulls) and 100 independent test
skies check kappa x jackknife. Directions stay blinded.

Run (background, ~20 min on 20 cores):
    nohup ~/venvs/dipole/bin/python w5_01_errors.py > errors_run.log 2>&1 &
Out: results_week5_errors.md, results_week5_errors.json, fig_week5_clustering.png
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
from scipy.integrate import quad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join("..", "week2"))
from dipolefit import NPIX, PIXVEC, GAL_B, R_CG, BETA, geo_mask, design, fit, count_slope_x  # noqa: E402

FAST = os.environ.get("W5_FAST") == "1"
TPL = dict(np.load(os.path.join("..", "week2", "data", "templates_eq_nside64.npz")))
SPEC = [("dust", "log"), ("stars", "log"), ("scan_transits", "log")]
JK_NSIDE = int(os.environ.get("W5_JK_NSIDE", 4))
N_CAL, N_TEST = (6, 6) if FAST else (100, 100)
D_IN = 6e-3
NPROC = min(20, os.cpu_count() or 1)
LMAX = 3 * 64 - 1
QUAIA = os.path.join("..", "week1", "data", "quaia", "quaia_G20.0.fits")


def say(s=""):
    print(s, flush=True)


# ================================ clean sample ========================================
d = pd.read_csv(os.path.join("..", "week4", "data", "dr4_crf_matched.csv.gz"),
                usecols=["ra", "dec", "phot_g_mean_mag", "in_quaia"])
clean = d.in_quaia.astype(bool).values & (d.phot_g_mean_mag.values < 20.0)
pix = hp.ang2pix(64, d.ra.values[clean], d.dec.values[clean], lonlat=True)
N = np.bincount(pix, minlength=NPIX).astype(float)
x = count_slope_x(d.phot_g_mean_mag.values[clean][np.abs(GAL_B[pix]) > 30], 20.0)
DKIN = (2 + 2 * x) * BETA
X40, k40 = design(TPL, SPEC, geo_mask(40), "L4")
REG = hp.ang2pix(JK_NSIDE, *hp.pix2ang(64, np.arange(NPIX)))
REGS = np.unique(REG[k40])


def jk_cov(counts):
    arr = np.array([fit(counts, k40 & (REG != r), X40)["d"] for r in REGS])
    n = len(arr)
    return (n - 1) / n * (arr - arr.mean(0)).T @ (arr - arr.mean(0))


r40 = fit(N, k40, X40)
C40 = jk_cov(N)
u = r40["d"] / r40["D"]
s_jk_data = float(np.sqrt(u @ C40 @ u))
say(f"clean sample |b|>40: D = {1e3 * r40['D']:.1f}e-3, jackknife {1e3 * s_jk_data:.1f}e-3, D_kin {1e3 * DKIN:.2f}e-3")

# ======================== conservative model: data residual power ======================
delta = np.zeros(NPIX)
delta[k40] = N[k40] / r40["lam"][k40] - 1.0
fsky = k40.mean()
cl_data = hp.anafast(delta, lmax=LMAX) / fsky
shot = (4 * np.pi / NPIX) * np.mean(1.0 / r40["lam"][k40])
cl_res = cl_data - shot
ells = np.arange(LMAX + 1)
sel = (ells >= 2) & (ells <= 40) & (cl_res > 0)
slope, icpt = np.polyfit(np.log(ells[sel]), np.log(cl_res[sel]), 1)
cl_cons = np.zeros(LMAX + 1)
cl_cons[1:] = np.exp(icpt) * ells[1:].astype(float) ** slope
say(f"conservative: C_l = {np.exp(icpt):.3g} l^{slope:.2f} ({int(sel.sum())} positive multipoles, l=2-40)")

# ============================ cosmological model: Limber ===============================
from astropy.io import fits
with fits.open(QUAIA, memmap=True) as h:
    zq = np.asarray(h[1].data["redshift_quaia"], float)
zq = zq[np.isfinite(zq) & (zq > 0) & (zq < 5)]
zedges = np.linspace(0, 5, 101)
nz, _ = np.histogram(zq, zedges, density=True)
zc = 0.5 * (zedges[1:] + zedges[:-1])
Om, Ob, hh, ns, s8 = 0.31, 0.049, 0.677, 0.965, 0.81
c_kms = 299792.458


def Hz(z):                                   # h km/s/Mpc -> in units of h/Mpc via /c
    return 100.0 * np.sqrt(Om * (1 + z) ** 3 + 1 - Om)


def chi(z):
    return quad(lambda t: c_kms / Hz(t), 0, z)[0]                   # Mpc/h


def growth(z):
    a = 1 / (1 + z)
    om = Om / (Om + (1 - Om) * a ** 3)
    ol = 1 - om
    g = 2.5 * om / (om ** (4 / 7) - ol + (1 + om / 2) * (1 + ol / 70))
    om0, ol0 = Om, 1 - Om
    g0 = 2.5 * om0 / (om0 ** (4 / 7) - ol0 + (1 + om0 / 2) * (1 + ol0 / 70))
    return g * a / g0


def T_eh(k):                                 # Eisenstein & Hu 1998 no-wiggle, k in h/Mpc
    wm, wb, fb = Om * hh ** 2, Ob * hh ** 2, Ob / Om
    s = 44.5 * np.log(9.83 / wm) / np.sqrt(1 + 10 * wb ** 0.75)
    ag = 1 - 0.328 * np.log(431 * wm) * fb + 0.38 * np.log(22.3 * wm) * fb ** 2
    gam = Om * hh * (ag + (1 - ag) / (1 + (0.43 * k * hh * s) ** 4))
    q = k * (2.7255 / 2.7) ** 2 / gam
    L0 = np.log(2 * np.e + 1.8 * q)
    C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q ** 2)


kk = np.logspace(-5, 2, 4000)
P0 = kk ** ns * T_eh(kk) ** 2
W = lambda y: 3 * (np.sin(y) - y * np.cos(y)) / y ** 3              # noqa: E731
sig2 = np.trapezoid(P0 * W(kk * 8.0) ** 2 * kk ** 2, kk) / (2 * np.pi ** 2)
P0 *= s8 ** 2 / sig2


def bias(z):
    return 0.278 * ((1 + z) ** 2 - 6.565) + 2.393


use = nz > 0
chis = np.array([chi(z) for z in zc[use]])
Hs = Hz(zc[use]) / c_kms
kern = (bias(zc[use]) * nz[use]) ** 2 * Hs / chis ** 2 * growth(zc[use]) ** 2
dz = zedges[1] - zedges[0]
cl_lim = np.zeros(LMAX + 1)
for ell in range(1, LMAX + 1):
    kv = (ell + 0.5) / chis
    cl_lim[ell] = np.sum(kern * np.interp(kv, kk, P0)) * dz
ratio_res = float(np.mean(cl_res[2:41] / cl_lim[2:41]))
say(f"cosmological (Limber): C_l at l=2,10,40 = {cl_lim[2]:.2e}, {cl_lim[10]:.2e}, {cl_lim[40]:.2e}; "
    f"data residual / Limber (mean over l=2-40) = {ratio_res:.1f}")

# ================================ fake skies ==========================================
G_BASE = r40["g"]
CL_MODEL, VAR_G = None, 0.0                 # set before each pool is forked


def worker(seed):
    rng = np.random.default_rng(seed)
    np.random.seed(seed)
    Gf = hp.synfast(CL_MODEL, 64, lmax=LMAX)
    dln = np.exp(Gf - VAR_G / 2) - 1.0
    ue = rng.normal(size=3)
    ue /= np.linalg.norm(ue)
    lam = G_BASE * (1 + dln) * (1 + D_IN * PIXVEC @ ue)
    Nm = np.zeros(NPIX)
    Nm[k40] = rng.poisson(np.clip(lam[k40], 0, None))
    r = fit(Nm, k40, X40)
    C = jk_cov(Nm)
    ug = R_CG @ ue
    return float((r["d"] @ ug - D_IN) / np.sqrt(ug @ C @ ug))


RES = {}
for name, clm, s0 in [("conservative", cl_cons, 3000), ("cosmological", cl_lim, 4000)]:
    t0 = time.time()
    CL_MODEL = clm
    VAR_G = float(np.sum((2 * np.arange(len(clm)) + 1) / (4 * np.pi) * clm))
    with mp.get_context("fork").Pool(NPROC) as pool:
        cal = np.array(pool.map(worker, range(s0, s0 + N_CAL), chunksize=1))
        test = np.array(pool.map(worker, range(s0 + 2000, s0 + 2000 + N_TEST), chunksize=1))
    kappa = float(np.std(cal, ddof=1))
    tp = test / kappa
    RES[name] = {"kappa": kappa, "cal_mean_pull": float(cal.mean()), "test_mean_pull": float(tp.mean()),
                 "test_width": float(tp.std(ddof=1)), "test_coverage": float(np.mean(np.abs(tp) < 1))}
    say(f"{name}: kappa {kappa:.2f} (calibration mean pull {cal.mean():+.2f}); test with kappa x jackknife: "
        f"mean pull {tp.mean():+.2f}, width {tp.std(ddof=1):.2f}, coverage {np.mean(np.abs(tp) < 1):.2f}  "
        f"({time.time() - t0:.0f} s)")

c = RES["conservative"]
g2 = abs(c["test_mean_pull"]) <= 0.3 and 0.60 <= c["test_coverage"] <= 0.76
s_final = c["kappa"] * s_jk_data
s_opt = RES["cosmological"]["kappa"] * s_jk_data
D = r40["D"]
h1 = abs(D - DKIN) <= 2 * s_final
h2 = (2 * DKIN - D) >= 3 * s_final
say(f"G2: {'PASS' if g2 else 'FAIL'}; final error {1e3 * s_final:.1f}e-3 (optimistic {1e3 * s_opt:.1f}); "
    f"D/D_kin = {D / DKIN:.1f} +- {s_final / DKIN:.1f}; H1 {'YES' if h1 else 'NO'} ({(D - DKIN) / s_final:+.1f} sigma); "
    f"H2 {'YES' if h2 else 'NO'} ({(2 * DKIN - D) / s_final:+.1f} sigma)")

L = ["# Week 5A: calibrated errors and gate G2", "",
     "Pre-registered in PREREG_week5.md (tag prereg-week5). Clean sample, |b| > 40, L4 cleaning.", "",
     f"Data: D = {1e3 * D:.1f}e-3, jackknife {1e3 * s_jk_data:.1f}e-3, D_kin {1e3 * DKIN:.2f}e-3.", "",
     "## Large-scale power", "",
     f"- Conservative model (data residual): C_l = {np.exp(icpt):.3g} l^{slope:.2f}.",
     f"- Cosmological model (Limber, Quaia-like quasars): C_2 = {cl_lim[2]:.2e}, C_10 = {cl_lim[10]:.2e}, C_40 = {cl_lim[40]:.2e}.",
     f"- Data residual power is on average {ratio_res:.1f} x the clustering prediction over l = 2-40.", "",
     "## Calibration (100 skies) and independent test (100 skies)", "",
     "| model | kappa | test mean pull | test width | test 68% coverage |", "|---|---|---|---|---|"]
for name, v in RES.items():
    L.append(f"| {name} | {v['kappa']:.2f} | {v['test_mean_pull']:+.2f} | {v['test_width']:.2f} | {v['test_coverage']:.2f} |")
L += ["", f"**G2: {'PASS' if g2 else 'FAIL'}** (conservative model, calibrated jackknife).", "",
      f"Final error = {c['kappa']:.2f} x {1e3 * s_jk_data:.1f} = {1e3 * s_final:.1f}e-3 (optimistic, cosmological model: {1e3 * s_opt:.1f}e-3).", "",
      f"Clean-sample D / D_kin = {D / DKIN:.1f} +- {s_final / DKIN:.1f} (optimistic +- {s_opt / DKIN:.1f}).",
      f"- H1 consistent with D_kin within 2 sigma: {'YES' if h1 else 'NO'} ({(D - DKIN) / s_final:+.1f} sigma)",
      f"- H2 2 x D_kin excluded at >= 3 sigma: {'YES' if h2 else 'NO'} ({(2 * DKIN - D) / s_final:+.1f} sigma)"]
with open("results_week5_errors.md", "w") as f:
    f.write("\n".join(L) + "\n")
json.dump({"D": D, "s_jk": s_jk_data, "dkin": DKIN, "x": x, "models": RES, "G2": bool(g2), "s_final": s_final,
           "s_optimistic": s_opt, "H1": bool(h1), "H2": bool(h2), "cl_cons": [float(np.exp(icpt)), float(slope)],
           "ratio_res_limber": ratio_res}, open("results_week5_errors.json", "w"), indent=1)

fig, ax = plt.subplots(figsize=(6, 4.2))
ax.loglog(ells[2:80], np.clip(cl_res[2:80], 1e-9, None), "o", ms=3, label="clean-sample residual (shot noise removed)")
ax.loglog(ells[1:80], cl_cons[1:80], "-", label="conservative model (fit)")
ax.loglog(ells[1:80], cl_lim[1:80], "--", label="clustering prediction (Limber)")
ax.set_xlabel("multipole l")
ax.set_ylabel("C_l")
ax.legend(fontsize=8)
ax.set_title("Large-scale power of the clean DR4 sample")
fig.tight_layout()
fig.savefig("fig_week5_clustering.png", dpi=120)
say("Wrote results_week5_errors.md, results_week5_errors.json, fig_week5_clustering.png")
