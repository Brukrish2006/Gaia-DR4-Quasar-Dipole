"""WEEK 7, PART D - which reading fits: cross-survey fit with published dipoles + ours, the LCDM
clustering dipole, and Planck's aberration/Doppler speed (PREREG_week7.md section D).

Published inputs (Wagenveld, von Hausegger, Kloeckner & Schwarz 2025, arXiv:2503.02470, Table 1 and text):
  NVSS      D = 1.39 +- 0.29 e-2, (RA, Dec) = (151 +- 12, -9 +- 14), x = 0.74, alpha = 0.75
  RACS-low  D = 1.43 +- 0.24 e-2, (190 +- 10, 3 +- 13),             x = 0.72, alpha = 0.88
  CatWISE   D = 1.51 +- 0.16 e-2, (141 +- 5, -6 +- 6),              x = 1.90, alpha = 1.07
Ours: clean DR4, |b| > 40 (jackknife x kappa covariance), x from the counts, alpha = 1.
Aberration + Doppler (da Silveira Ferreira & Quartin 2021, Planck 2018, SMICA): v = 300 (+111 / -93) km/s.
Each dipole is a Gaussian 3-vector; the direction errors set the transverse widths. The surveys share
sky and some sources, so this is indicative only.

Run:  ~/venvs/dipole/bin/python w7_04_readings.py > readings_run.log 2>&1
Out:  results_week7_readings.md / .json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import numpy as np
import healpy as hp
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "week2"))
sys.path.insert(0, HERE)
from dipolefit import NPIX, GAL_B, BETA, CMB_VEC, R_CG, geo_mask, design, count_slope_x  # noqa: E402
from w7_lib import fit_multi, jk_cov  # noqa: E402

C_KMS = 299792.458
KAPPA = json.load(open(os.path.join(HERE, "..", "week5", "results_week5_errors.json")))["models"]["conservative"]["kappa"]
TPL = dict(np.load(os.path.join(HERE, "..", "week2", "data", "templates_eq_nside64.npz")))
REG = hp.ang2pix(4, *hp.pix2ang(64, np.arange(NPIX)))


def eq_vec_cov(D, sD, ra, sra, dec, sdec):
    """Galactic 3-vector and covariance from an amplitude and an equatorial direction with errors."""
    r, d = np.radians(ra), np.radians(dec)
    er = np.array([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])
    era = np.array([-np.sin(r), np.cos(r), 0.0])
    ede = np.array([-np.sin(d) * np.cos(r), -np.sin(d) * np.sin(r), np.cos(d)])
    cov = (sD ** 2 * np.outer(er, er) + (D * np.cos(d) * np.radians(sra)) ** 2 * np.outer(era, era)
           + (D * np.radians(sdec)) ** 2 * np.outer(ede, ede))
    return R_CG @ (D * er), R_CG @ cov @ R_CG.T


SURV = {}
for nm, D, sD, ra, sra, de, sde, x, a in [("NVSS", 1.39e-2, 0.29e-2, 151, 12, -9, 14, 0.74, 0.75),
                                          ("RACS-low", 1.43e-2, 0.24e-2, 190, 10, 3, 13, 0.72, 0.88),
                                          ("CatWISE", 1.51e-2, 0.16e-2, 141, 5, -6, 6, 1.90, 1.07)]:
    v, c = eq_vec_cov(D, sD, ra, sra, de, sde)
    SURV[nm] = {"d": v, "C": c, "K": 2 + x * (1 + a), "src": "Wagenveld et al. 2025, Table 1"}

d = pd.read_csv(os.path.join(HERE, "..", "week4", "data", "dr4_crf_matched.csv.gz"),
                usecols=["ra", "dec", "phot_g_mean_mag", "in_quaia"])
d = d[(d.phot_g_mean_mag < 20.0) & d.in_quaia.astype(bool)]
pix = hp.ang2pix(64, d.ra.values, d.dec.values, lonlat=True)
C = np.bincount(pix, minlength=NPIX).astype(float)
X, k = design(TPL, [("dust", "log"), ("stars", "log"), ("scan_transits", "log")], geo_mask(40), "L4")
r = fit_multi(C, k, X)
arr = np.array([fit_multi(C, k & (REG != rr), X)["d"] for rr in np.unique(REG[k])])
x4 = count_slope_x(d.phot_g_mean_mag.values[np.abs(GAL_B[pix]) > 30], 20.0)
SURV["Gaia DR4 clean (this work)"] = {"d": r["d"], "C": jk_cov(arr, KAPPA), "K": 2 + 2 * x4, "src": "week 6"}
for nm, s in SURV.items():
    print(f"{nm:28s} D = {1e3 * np.linalg.norm(s['d']):.1f}e-3, K = {s['K']:.2f}, D_kin(CMB) = {1e3 * s['K'] * BETA:.2f}e-3", flush=True)

# LCDM clustering dipole, one Cartesian component (sigma), per survey
SIG_CLUS = {"NVSS": 2.0e-3, "RACS-low": 2.0e-3,          # ASSUMED generous value for radio (low-z tail); see text
            "CatWISE": np.sqrt(3 * 2.21e-6 / (4 * np.pi)),  # von Hausegger et al. 2026: C1_clus = 2.21e-6
            "Gaia DR4 clean (this work)": 3.1e-4}           # this work, w7_theory with b = 2.27 (Laurent bias: 2.1e-4)
V_AB, SV_AB_UP, SV_AB_LO = 300.0, 111.0, 93.0


def chi2_of(pred, add_clus=False, names=None):
    names = names or list(SURV)
    t = 0.0
    for nm in names:
        s = SURV[nm]
        Cm = s["C"] + (SIG_CLUS[nm] ** 2 * np.eye(3) if add_clus else 0)
        dd = s["d"] - pred(nm)
        t += dd @ np.linalg.solve(Cm, dd)
    return float(t)


def ab_term(beta):
    v = beta * C_KMS
    return ((v - V_AB) / (SV_AB_UP if v > V_AB else SV_AB_LO)) ** 2


MODELS = {}


def run(name, npar, f, p0, add_clus=False, aberration=False, names=None):
    def obj(p):
        val = chi2_of(f(p), add_clus, names)
        if aberration:
            val += ab_term(np.linalg.norm(p[:3]) if len(p) >= 3 else abs(p[0]))
        return val
    if npar:
        best = None
        for trial in range(12):
            start = np.array(p0) * (1 + 0.3 * np.random.default_rng(trial).standard_normal(len(p0))) if trial else np.array(p0)
            res = minimize(obj, start, method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-9, "maxiter": 40000})
            if best is None or res.fun < best.fun:
                best = res
        p, val = best.x, float(best.fun)
    else:
        p, val = np.array([]), obj(np.array([]))
    nd = 3 * len(names or SURV) + (1 if aberration else 0)
    dof = nd - npar
    MODELS[name] = {"chi2": val, "npar": npar, "ndata": nd, "dof": dof, "p": float(chi2d.sf(val, dof)),
                    "BIC": val + npar * np.log(nd), "params": [float(v) for v in p]}
    return p


CMB = CMB_VEC
run("M0 kinematic, CMB velocity", 0, lambda p: (lambda nm: SURV[nm]["K"] * BETA * CMB), [])
p1 = run("M1 kinematic, free speed (CMB direction)", 1, lambda p: (lambda nm: SURV[nm]["K"] * p[0] * CMB), [2 * BETA])
p2 = run("M2 kinematic, free velocity vector", 3, lambda p: (lambda nm: SURV[nm]["K"] * p[:3]), list(2 * BETA * CMB))
run("M2+Planck aberration (reading R1)", 3, lambda p: (lambda nm: SURV[nm]["K"] * p[:3]), list(2 * BETA * CMB), aberration=True)
p3 = run("M3 CMB kinematic + common additive dipole (reading R2)", 3,
         lambda p: (lambda nm: SURV[nm]["K"] * BETA * CMB + p[:3]), list(8e-3 * CMB))
run("M4 CMB kinematic + LCDM clustering scatter (reading R3, LCDM size)", 0,
    lambda p: (lambda nm: SURV[nm]["K"] * BETA * CMB), [], add_clus=True)
_rc = os.path.join(HERE, "results_week7_radio_clustering.json")
if os.path.exists(_rc):
    _s = dict(SIG_CLUS)
    SIG_CLUS["NVSS"] = SIG_CLUS["RACS-low"] = json.load(open(_rc))["max_sigma_component"]
    run("M4b as M4, radio clustering at the largest value of the n(z)/bias grid", 0,
        lambda p: (lambda nm: SURV[nm]["K"] * BETA * CMB), [], add_clus=True)
    run("M4c as M4b, CatWISE alone", 0, lambda p: (lambda nm: SURV[nm]["K"] * BETA * CMB), [], add_clus=True, names=["CatWISE"])
    SIG_CLUS.update(_s)
run("M5 free velocity + common additive", 6, lambda p: (lambda nm: SURV[nm]["K"] * p[:3] + p[3:]),
    list(BETA * CMB) + list(6e-3 * CMB))
run("M2 without Gaia", 3, lambda p: (lambda nm: SURV[nm]["K"] * p[:3]), list(2 * BETA * CMB), names=["NVSS", "RACS-low", "CatWISE"])
run("M3 without Gaia", 3, lambda p: (lambda nm: SURV[nm]["K"] * BETA * CMB + p[:3]), list(8e-3 * CMB), names=["NVSS", "RACS-low", "CatWISE"])
run("M0 without Gaia", 0, lambda p: (lambda nm: SURV[nm]["K"] * BETA * CMB), [], names=["NVSS", "RACS-low", "CatWISE"])

# how large would the clustering scatter have to be for M0 to be acceptable (p = 0.05)?
need = None
for fac in np.linspace(1, 60, 600):
    s_old = dict(SIG_CLUS)
    for nm in SIG_CLUS:
        SIG_CLUS[nm] = s_old[nm] * fac
    val = chi2_of(lambda nm: SURV[nm]["K"] * BETA * CMB, add_clus=True)
    SIG_CLUS.update(s_old)
    if chi2d.sf(val, 3 * len(SURV)) > 0.05:
        need = float(fac)
        break


def vel_summary(p):
    v = np.array(p[:3])
    l, b = hp.vec2ang(v / np.linalg.norm(v), lonlat=True)
    return float(np.linalg.norm(v) * C_KMS), float(l[0]), float(b[0])


v2 = vel_summary(MODELS["M2 kinematic, free velocity vector"]["params"])
v3 = vel_summary(MODELS["M3 CMB kinematic + common additive dipole (reading R2)"]["params"])
res_amp = np.linalg.norm(MODELS["M3 CMB kinematic + common additive dipole (reading R2)"]["params"][:3])
L = ["# Week 7D: which reading fits the dipoles of all surveys?", "",
     "Pre-registered in PREREG_week7.md (tag prereg-week7). Inputs: NVSS, RACS-low, CatWISE from Wagenveld et al. "
     "(2025, Table 1); clean Gaia DR4 from this work. Gaussian 3-vector approximation; the surveys overlap on the sky, "
     "so p-values are indicative.", "",
     "| model | chi2 | data | params | dof | p | BIC |", "|---|---|---|---|---|---|---|"]
for nm, m in MODELS.items():
    L.append(f"| {nm} | {m['chi2']:.1f} | {m['ndata']} | {m['npar']} | {m['dof']} | {m['p']:.2g} | {m['BIC']:.1f} |")
L += ["", f"- M1 best speed: {MODELS['M1 kinematic, free speed (CMB direction)']['params'][0] * C_KMS:.0f} km/s "
      f"({MODELS['M1 kinematic, free speed (CMB direction)']['params'][0] / BETA:.2f} x the CMB value).",
      f"- M2 best velocity: {v2[0]:.0f} km/s towards (l, b) = ({v2[1]:.0f}, {v2[2]:.0f}).",
      f"- M3 common additive dipole: {1e3 * res_amp:.1f}e-3 towards (l, b) = ({v3[1]:.0f}, {v3[2]:.0f}).",
      f"- Planck aberration + Doppler speed: {V_AB:.0f} (+{SV_AB_UP:.0f} / -{SV_AB_LO:.0f}) km/s; the M2 speed is "
      f"{(v2[0] - V_AB) / SV_AB_UP:.1f} (aberration-only sigma) above it.",
      f"- LCDM clustering (one component): " + ", ".join(f"{nm} {1e3 * s:.2f}e-3" for nm, s in SIG_CLUS.items())
      + " (radio values ASSUMED generous).",
      f"- For M0 to fit at p = 0.05 the clustering scatter would have to be {need:.0f} x these values." if need else
      "- No scaling up to 60x makes M0 acceptable."]
with open(os.path.join(HERE, "results_week7_readings.md"), "w") as f:
    f.write("\n".join(L) + "\n")
json.dump({"models": MODELS, "sig_clus": SIG_CLUS, "clus_factor_needed": need, "M2_velocity": v2, "M3_residual": [float(res_amp), v3[1], v3[2]],
           "surveys": {nm: {"D": float(np.linalg.norm(s["d"])), "K": s["K"], "src": s["src"]} for nm, s in SURV.items()}},
          open(os.path.join(HERE, "results_week7_readings.json"), "w"), indent=1)
print("\n".join(L), flush=True)
