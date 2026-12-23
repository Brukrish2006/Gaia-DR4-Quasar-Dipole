"""WEEK 4, STEP 2 - honest errors from clustered fake skies, and the gates before unblinding.

Follows PREREG_week4_clean_sample.md (git tag prereg-week4). Clean sample: DR4 CRF,
G < 20, matched to Quaia. Steps:
  1  data: L4 fit + jackknife at |b| > 40 and 30 (amplitude and BLINDED direction only)
  2  clustering spectrum of the residual map -> lognormal fake skies with a known dipole
  3  gate G2 (pull and coverage with the jackknife error), mock error vs jackknife error
  4  amplitude-only hypotheses H1, H2 with the final error; gate table (G3 not evaluated)
Unblinding is NOT done here.

Run (background, ~10-15 min on 20 cores):
    nohup ~/venvs/dipole/bin/python w4_02_mocks_gates.py > gates_run.log 2>&1 &
Out: results_week4_gates.md, results_week4_gates.json, fig_week4_mocks.png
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
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join("..", "week2"))
from dipolefit import NPIX, PIXVEC, GAL_B, R_CG, BETA, geo_mask, vec_to_lb, design, fit, count_slope_x  # noqa: E402

# ----------------------------- CONFIG (as pre-registered) ---------------------------
FAST = os.environ.get("W4_FAST") == "1"
TPL = dict(np.load(os.path.join("..", "week2", "data", "templates_eq_nside64.npz")))
assert str(TPL.get("frame")) == "C"
BLIND = np.load(os.path.join("..", "week1", ".blind_key.npy"))
SPEC = [("dust", "log"), ("stars", "log"), ("scan_transits", "log")]
LEVEL = "L4"
BCUTS = [40, 30]
JK_NSIDE = int(os.environ.get("W4_JK_NSIDE", 4))      # 4 as pre-registered; smaller only for code tests
N_MOCK = 8 if FAST else 150
D_IN = 6e-3
SEED = 2027
ELL_FIT = (2, 40)
NPROC = min(20, os.cpu_count() or 1)
G1_NOTE = "week 2: selection-fn weighted 8.4 +- 2.5, L4 12.8 +- 4.2; Mittal+2024 11 (+6/-5) -> both inside"
# -------------------------------------------------------------------------------------


def say(s=""):
    print(s, flush=True)


d = pd.read_csv(os.path.join("data", "dr4_crf_matched.csv.gz"), usecols=["ra", "dec", "phot_g_mean_mag", "in_quaia"])
clean = d.in_quaia.astype(bool).values & (d.phot_g_mean_mag.values < 20.0)
pix = hp.ang2pix(64, d.ra.values[clean], d.dec.values[clean], lonlat=True)
g = d.phot_g_mean_mag.values[clean]
N = np.bincount(pix, minlength=NPIX).astype(float)
x = count_slope_x(g[np.abs(GAL_B[pix]) > 30], 20.0)
DKIN = (2 + x * 2.0) * BETA
REG = hp.ang2pix(JK_NSIDE, *hp.pix2ang(64, np.arange(NPIX)))
DES = {bc: design(TPL, SPEC, geo_mask(bc), LEVEL) for bc in BCUTS}
say(f"clean sample: {int(N.sum()):,} quasars (G<20, in Quaia), x = {x:.2f}, D_kin = {1e3 * DKIN:.2f}e-3")


def jk_dipoles(counts, X, k):
    out = []
    for r in np.unique(REG[k]):
        out.append(fit(counts, k & (REG != r), X)["d"])
    arr = np.array(out)
    n = len(arr)
    return (n - 1) / n * (arr - arr.mean(0)).T @ (arr - arr.mean(0))


def data_worker(bc):
    X, k = DES[bc]
    r = fit(N, k, X)
    return bc, r, jk_dipoles(N, X, k)


with mp.get_context("fork").Pool(min(NPROC, len(BCUTS))) as pool:
    DATA = {bc: (r, C) for bc, r, C in pool.map(data_worker, BCUTS)}
for bc in BCUTS:
    r, C = DATA[bc]
    u = r["d"] / r["D"]
    lb = vec_to_lb(BLIND @ r["d"])
    say(f"  data |b|>{bc}: D = {1e3 * r['D']:.1f}, jackknife {1e3 * np.sqrt(u @ C @ u):.1f}, "
        f"Poisson {1e3 * r['sD_phi']:.1f}; blinded direction ({lb[0]:.1f}, {lb[1]:.1f})")

# ======================= clustering spectrum from the residual map ======================
r40, _ = DATA[40]
X40, k40 = DES[40]
delta = np.zeros(NPIX)
delta[k40] = N[k40] / r40["lam"][k40] - 1.0
fsky = k40.mean()
cl = hp.anafast(delta, lmax=3 * 64 - 1) / fsky
shot = (4 * np.pi / NPIX) * np.mean(1.0 / r40["lam"][k40])
cl_cl = cl - shot
ells = np.arange(len(cl))
sel = (ells >= ELL_FIT[0]) & (ells <= ELL_FIT[1]) & (cl_cl > 0)
if sel.sum() >= 5:
    slope, icpt = np.polyfit(np.log(ells[sel]), np.log(cl_cl[sel]), 1)
    A_cl, gam = float(np.exp(icpt)), float(-slope)
    cl_note = f"power law C_l = {A_cl:.3g} l^-{gam:.2f} fitted to {int(sel.sum())} positive multipoles in l = 2-40"
else:
    A_cl, gam = 0.0, 0.0
    cl_note = "FLAG: too few positive multipoles above shot noise; fake skies have no clustering"
say("clustering: " + cl_note)
cl_model = np.zeros(3 * 64)
cl_model[1:] = A_cl * np.arange(1, 3 * 64, dtype=float) ** (-gam)
var_G = float(np.sum((2 * np.arange(len(cl_model)) + 1) / (4 * np.pi) * cl_model))
G_BASE = r40["g"]                     # fitted rate without the dipole, |b|>40 cells

# ================================ fake skies ==========================================


def mock_worker(i):
    rng = np.random.default_rng(SEED + i)
    np.random.seed(SEED + i)                                  # healpy synfast uses numpy's global RNG
    Gf = hp.synfast(cl_model, 64, lmax=3 * 64 - 1) if A_cl > 0 else np.zeros(NPIX)
    dln = np.exp(Gf - var_G / 2) - 1.0
    u_eq = rng.normal(size=3)
    u_eq /= np.linalg.norm(u_eq)
    lam = G_BASE * (1 + dln) * (1 + D_IN * PIXVEC @ u_eq)
    Nm = np.zeros(NPIX)
    Nm[k40] = rng.poisson(np.clip(lam[k40], 0, None))
    r = fit(Nm, k40, X40)
    C = jk_dipoles(Nm, X40, k40)
    u = R_CG @ u_eq
    comp = float(r["d"] @ u)
    return {"comp": comp, "s_jk": float(np.sqrt(u @ C @ u)), "s_P": float(np.sqrt(u @ r["cov_d"] @ u) * np.sqrt(max(r["phi"], 1))),
            "resid": (r["d"] - D_IN * u).tolist(), "phi": r["phi"]}


t0 = time.time()
say(f"running {N_MOCK} clustered fake skies with jackknife ...")
with mp.get_context("fork").Pool(NPROC) as pool:
    M = pool.map(mock_worker, range(N_MOCK), chunksize=1)
say(f"  done in {time.time() - t0:.0f} s")
comp = np.array([m["comp"] for m in M])
s_jk = np.array([m["s_jk"] for m in M])
s_P = np.array([m["s_P"] for m in M])
resid = np.array([m["resid"] for m in M])
pull_jk = (comp - D_IN) / s_jk
pull_P = (comp - D_IN) / s_P
sig_mock = float(np.sqrt(np.mean(np.sum(resid ** 2, axis=1)) / 3))       # per-component spread
g2 = abs(pull_jk.mean()) <= 0.3 and 0.60 <= np.mean(np.abs(pull_jk) < 1) <= 0.76
say(f"G2: jackknife pulls mean {pull_jk.mean():+.2f} width {pull_jk.std():.2f} coverage {np.mean(np.abs(pull_jk) < 1):.2f} -> "
    f"{'PASS' if g2 else 'FAIL'}; Poisson pulls mean {pull_P.mean():+.2f} width {pull_P.std():.2f} coverage "
    f"{np.mean(np.abs(pull_P) < 1):.2f}; mock error per component {1e3 * sig_mock:.1f}e-3")

# ============================ final error, H1, H2 =====================================
r, C = DATA[40]
u = r["d"] / r["D"]
s_jk_data = float(np.sqrt(u @ C @ u))
s_final = max(s_jk_data, sig_mock)
D = r["D"]
h1 = abs(D - DKIN) <= 2 * s_final
h2 = (2 * DKIN - D) >= 3 * s_final
say(f"clean sample |b|>40: D = {1e3 * D:.1f} +- {1e3 * s_final:.1f} (final), D_kin = {1e3 * DKIN:.1f}, "
    f"D/D_kin = {D / DKIN:.1f} +- {s_final / DKIN:.1f}")
say(f"H1 (consistent with D_kin within 2 sigma): {'YES' if h1 else 'NO'}  ({(D - DKIN) / s_final:.1f} sigma)")
say(f"H2 (2 x D_kin excluded at >= 3 sigma): {'YES' if h2 else 'NO'}  ({(2 * DKIN - D) / s_final:.1f} sigma)")

L = ["# Week 4: clean sample, honest errors and gates", "",
     "Pre-registered in PREREG_week4_clean_sample.md (tag prereg-week4). Clean sample: DR4 CRF, G < 20, "
     f"in Quaia. {int(N.sum()):,} quasars; x = {x:.2f}; D_kin (alpha = 1) = {1e3 * DKIN:.2f} x 10^-3. Directions blinded.", "",
     "## Data (L4 cleaning)", "", "| mask | D x 10^3 | jackknife | Poisson | blinded (l, b) |", "|---|---|---|---|---|"]
for bc in BCUTS:
    rr, CC = DATA[bc]
    uu = rr["d"] / rr["D"]
    lb = vec_to_lb(BLIND @ rr["d"])
    L.append(f"| {bc} | {1e3 * rr['D']:.1f} | {1e3 * np.sqrt(uu @ CC @ uu):.1f} | {1e3 * rr['sD_phi']:.1f} | {lb[0]:.0f}, {lb[1]:.0f} |")
L += ["", "## Clustered fake skies", "", f"Clustering: {cl_note}.", "",
      f"{N_MOCK} lognormal skies, D_in = {1e3 * D_IN:.0f}e-3 in random directions, same L4 fit and jackknife:", "",
      f"- jackknife errors: mean pull {pull_jk.mean():+.2f}, width {pull_jk.std():.2f}, 68% coverage {np.mean(np.abs(pull_jk) < 1):.2f}",
      f"- Poisson errors: mean pull {pull_P.mean():+.2f}, width {pull_P.std():.2f}, 68% coverage {np.mean(np.abs(pull_P) < 1):.2f}",
      f"- spread of recovered dipoles: {1e3 * sig_mock:.1f}e-3 per component; data jackknife error {1e3 * s_jk_data:.1f}e-3",
      "", "## Gates and amplitude-only hypotheses (|b| > 40)", "",
      "| item | result |", "|---|---|",
      f"| G1 reproduce Quaia | PASS ({G1_NOTE}) |",
      f"| G2 errors calibrated on clustered fake skies | {'PASS' if g2 else 'FAIL'} |",
      "| G3 purity >= 90% from spectroscopic match | NOT EVALUATED (needs SDSS/DESI cross-match) |",
      f"| final D | {1e3 * D:.1f} +- {1e3 * s_final:.1f} x 10^-3 = {D / DKIN:.1f} +- {s_final / DKIN:.1f} x D_kin |",
      f"| H1 consistent with D_kin within 2 sigma | {'YES' if h1 else 'NO'} ({(D - DKIN) / s_final:+.1f} sigma) |",
      f"| H2 2 x D_kin excluded at >= 3 sigma | {'YES' if h2 else 'NO'} ({(2 * DKIN - D) / s_final:+.1f} sigma) |",
      "", "Unblinding: NOT done. It needs G1-G3 to pass and an explicit go-ahead."]
with open("results_week4_gates.md", "w") as f:
    f.write("\n".join(L) + "\n")
json.dump({"n": int(N.sum()), "x": x, "dkin": DKIN, "D": D, "s_jk": s_jk_data, "s_mock": sig_mock, "s_final": s_final,
           "G2": bool(g2), "H1": bool(h1), "H2": bool(h2), "cl_A": A_cl, "cl_gamma": gam,
           "pull_jk_mean": float(pull_jk.mean()), "pull_jk_width": float(pull_jk.std()),
           "coverage_jk": float(np.mean(np.abs(pull_jk) < 1)), "pull_P_mean": float(pull_P.mean()),
           "coverage_P": float(np.mean(np.abs(pull_P) < 1))}, open("results_week4_gates.json", "w"), indent=1)

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].loglog(ells[1:60], np.clip(cl_cl[1:60], 1e-9, None), "o", ms=3, label="data residual (shot noise removed)")
ax[0].loglog(ells[1:60], np.clip(cl_model[1:60], 1e-9, None), "-", label="power-law model")
ax[0].set_xlabel("multipole l")
ax[0].set_ylabel("C_l")
ax[0].legend(fontsize=8)
ax[0].set_title("Clustering of the clean sample")
bins = np.linspace(-4, 4, 33)
ax[1].hist(pull_jk, bins, histtype="step", lw=1.5, density=True, label="jackknife errors")
ax[1].hist(pull_P, bins, histtype="step", lw=1.5, density=True, label="Poisson errors")
xx = np.linspace(-4, 4, 200)
ax[1].plot(xx, np.exp(-xx ** 2 / 2) / np.sqrt(2 * np.pi), color="0.4", lw=1, label="ideal")
ax[1].set_xlabel("pull of the injected component")
ax[1].legend(fontsize=8)
ax[1].set_title(f"{N_MOCK} clustered fake skies")
fig.tight_layout()
fig.savefig("fig_week4_mocks.png", dpi=120)
say("Wrote results_week4_gates.md, results_week4_gates.json, fig_week4_mocks.png")
