"""WEEK 10 post hoc P8 (NOT pre-registered; written 23 Dec 2026 23:10 IST after an independent referee-style read of
the note). Checks the referee asked for that can be run from existing inputs:

a) 3-vector significance of each flux-ratio dipole; b) closure of the three ratio vectors;
c) the full predicted count-difference vector RACS-mid1 - NVSS on identical sky against the measured one;
d) the ratio dipoles again with no isolation cut and geometric-mean flux >= 15 mJy;
e) the four-survey joint fit with the Gaia local-structure template ("corrected");
f) Hartlap-corrected Wald tests; g) leave-one-out within the four-survey set;
h) the four-survey K-scaled velocity vector and its jackknife covariance, for comparison with an external redshift dipole.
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
from scipy.stats import chi2 as chi2d, norm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from w10_lib import (NP, NS, REG16, CMB_VEC, CMB_EQ, BETA, C_KMS, VEC16, R_CG, vec_to_lb, load_samples, restrict, unitvec,  # noqa
                     joint_run, joint_summary, jkcov, keep_of, make_X, hires_mask, single_joint_jk, T_D)
sys.path.insert(0, os.path.join(HERE, "..", "week9"))
from w9_common import gaia_tracer, tracer_template, S22  # noqa: E402

OUT = {"note": "post hoc, not pre-registered"}
SAMP = load_samples(["NVSS", "RACS-low", "RACS-mid1", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"])
CAT = {n: SAMP[n]["src"][["ra", "dec", "S"]].reset_index(drop=True) for n in ["NVSS", "RACS-low", "RACS-mid1"]}
XS = {"NVSS": 0.74, "RACS-low": 0.72, "RACS-mid1": SAMP["RACS-mid1"]["x"]}


def isolated(df, rad=45.0):
    t = cKDTree(unitvec(df.ra.values, df.dec.values))
    return t.query_ball_point(unitvec(df.ra.values, df.dec.values), np.radians(rad / 3600), return_length=True) == 1


def pairs(a, b, iso=True, smin=25.0):
    A, B = CAT[a], CAT[b]
    if iso:
        A, B = A[isolated(A)].reset_index(drop=True), B[isolated(B)].reset_index(drop=True)
    t = cKDTree(unitvec(B.ra.values, B.dec.values))
    d, i = t.query(unitvec(A.ra.values, A.dec.values), distance_upper_bound=np.radians(10 / 3600))
    ok = np.isfinite(d)
    P = pd.DataFrame({"ra": A.ra.values[ok], "dec": A.dec.values[ok], "Sa": A.S.values[ok], "Sb": B.S.values[i[ok]]})
    P = P[np.sqrt(P.Sa * P.Sb) >= smin].reset_index(drop=True)
    P["q"] = np.log(P.Sa / P.Sb)
    return P


def ratio_dipole(P, keep):
    pix = hp.ang2pix(NS, P.ra.values, P.dec.values, lonlat=True)
    g = pd.DataFrame({"pix": pix, "q": P.q.values}).groupby("pix")
    med, cnt = g.q.median(), g.q.size()
    m = np.full(NP, np.nan)
    w = np.zeros(NP)
    m[med.index.values], w[cnt.index.values] = med.values, cnt.values
    k = keep & np.isfinite(m) & (w >= 10)

    def fit(kk):
        A = np.column_stack([np.ones(kk.sum()), VEC16[kk]])
        return np.linalg.solve(A.T @ (A * w[kk][:, None]), A.T @ (w[kk] * m[kk]))
    co = fit(k)
    regs = np.unique(REG16[k])
    arr = np.array([fit(k & (REG16 != r))[1:] for r in regs])
    n = len(arr)
    C = (n - 1) / n * (arr - arr.mean(0)).T @ (arr - arr.mean(0))
    return co[0], R_CG @ co[1:], R_CG @ C @ R_CG.T, n


L = ["# Week 10 post hoc P8: checks from the referee read (not pre-registered)", ""]
RAT = {}
for iso, smin, lab in [(True, 25.0, "isolated, >= 25 mJy (as P5)"), (False, 15.0, "all, >= 15 mJy")]:
    L += [f"## Ratio dipoles: {lab}", "", "| ratio | pairs | amp (1e-3), (l, b) | 3-vector chi2 (3 dof), p |", "|---|---|---|---|"]
    for a, b in [("RACS-mid1", "NVSS"), ("RACS-low", "NVSS"), ("RACS-mid1", "RACS-low")]:
        P = pairs(a, b, iso, smin)
        keep = SAMP[a]["keep"] & SAMP[b]["keep"]
        mono, dg, Cg, n = ratio_dipole(P, keep)
        c2 = float(dg @ np.linalg.solve(Cg, dg)) * (n - 5) / (n - 1)
        l_, b_ = vec_to_lb(dg)
        RAT[(lab, a, b)] = (dg, Cg)
        OUT[f"ratio|{lab}|{a}/{b}"] = {"pairs": int(len(P)), "dip": dg.tolist(), "cov": Cg.tolist(), "amp": float(np.linalg.norm(dg)),
                                       "l": l_, "b": b_, "chi2": c2, "p": float(chi2d.sf(c2, 3)), "mono": float(mono)}
        L.append(f"| {a}/{b} | {len(P):,} | {1e3 * np.linalg.norm(dg):.1f}, ({l_:.0f}, {b_:.0f}) | {c2:.1f}, p = {chi2d.sf(c2, 3):.2g} |")
    d1, C1 = RAT[(lab, "RACS-mid1", "NVSS")]
    d2, C2 = RAT[(lab, "RACS-mid1", "RACS-low")]
    d3, C3 = RAT[(lab, "RACS-low", "NVSS")]
    cl = d1 - d2 - d3
    Ccl = C1 + C2 + C3
    c2 = float(cl @ np.linalg.solve(Ccl, cl))
    OUT[f"closure|{lab}"] = {"vec": cl.tolist(), "amp": float(np.linalg.norm(cl)), "chi2_indep": c2, "p": float(chi2d.sf(c2, 3))}
    L += ["", f"- Closure (mid/NVSS) - (mid/low) - (low/NVSS) = {1e3 * np.linalg.norm(cl):.1f}e-3; chi2 = {c2:.1f} (3 dof, errors "
          f"treated as independent, so conservative), p = {chi2d.sf(c2, 3):.2g}. Each ratio is measured on its own overlap sky.", ""]

# c) full-vector prediction on identical sky, RACS-mid1 - NVSS
art = fits.open(os.path.join(S22, "nvss", "reference", "nvss_artifacts.fits"))[1].data
M_N = hires_mask(30, list(zip(art["ra"], art["dec"], art["radius"])), dec_min=-40)
rms = hp.read_map(os.path.join(HERE, "..", "week9", "data", "racsmid", "RACS-mid1.iqr.hpx"))
good = (np.isfinite(rms) & (rms > 0) & (rms != hp.UNSEEN)).astype(np.float32)
M_M = hires_mask(30, dec_max=49) * good
Mc = M_N * M_M
cov = hp.ud_grade(Mc, NS)
off = np.log(np.where(cov > 0, cov, 1.0))
tla, tlb = SAMP["NVSS"]["tl"], SAMP["RACS-mid1"]["tl"]
keep = keep_of(cov, list(tla) + list(tlb))
items = []
for nm, tl in [("NVSS", tla), ("RACS-mid1", tlb)]:
    src = SAMP[nm]["src"]
    s = src[Mc[hp.ang2pix(1024, src.ra.values, src.dec.values, lonlat=True)] > 0]
    C = np.bincount(hp.ang2pix(NS, s.ra.values, s.dec.values, lonlat=True), minlength=NP).astype(float)
    items.append((C, make_X(tl, keep), keep, off))
d, reps, regs = single_joint_jk(items, nproc=10)
nr = len(regs)
meas = (d[1] - BETA * SAMP["RACS-mid1"]["K"] * CMB_VEC) - (d[0] - BETA * SAMP["NVSS"]["K"] * CMB_VEC)
mr = (reps[:, 1] - reps[:, 0])
Cm = (nr - 1) / nr * (mr - mr.mean(0)).T @ (mr - mr.mean(0))
dq, Cq = RAT[("isolated, >= 25 mJy (as P5)", "RACS-mid1", "NVSS")]
xa = XS["RACS-mid1"]
pred = xa * dq
res = meas - pred
c2 = float(res @ np.linalg.solve(Cm + xa ** 2 * Cq, res)) * (nr - 5) / (nr - 1)
lm, bm = vec_to_lb(meas)
lp, bp = vec_to_lb(pred)
OUT["fullvector"] = {"measured": meas.tolist(), "predicted": pred.tolist(), "chi2": c2, "p": float(chi2d.sf(c2, 3)),
                     "meas_amp": float(np.linalg.norm(meas)), "pred_amp": float(np.linalg.norm(pred))}
L += ["## Full-vector test, RACS-mid1 minus NVSS on identical sky", "",
      f"- Measured count-dipole difference {1e3 * np.linalg.norm(meas):.1f}e-3 towards ({lm:.0f}, {bm:.0f}); predicted from the "
      f"ratio dipole {1e3 * np.linalg.norm(pred):.1f}e-3 towards ({lp:.0f}, {bp:.0f}); residual chi2 = {c2:.1f} (3 dof), "
      f"p = {chi2d.sf(c2, 3):.2g}.", ""]

# e-h) four-survey joint fits
FOUR = ["NVSS", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"]
B = {n: restrict(SAMP[n]) for n in FOUR}
C_GAL = gaia_tracer()
Bc = {}
for n in FOUR:
    T = dict(B[n])
    T["X0"] = np.column_stack([B[n]["X0"], tracer_template(C_GAL, B[n]["keep"])])
    Bc[n] = T
conf = {"four raw": [B[n] for n in FOUR], "four corrected (Gaia template)": [Bc[n] for n in FOUR]}
for m in FOUR:
    conf[f"four raw without {m}"] = [B[n] for n in FOUR if n != m]
RUN = joint_run(conf, nproc=10)
L += ["## Four-survey joint fits (Poisson, profile likelihood)", "",
      "| set | J1 chi2/6, p | Hartlap-corrected p (sigma) | r = 0 p | dv = 0 p | M3 r | M2 speed |", "|---|---|---|---|---|---|---|"]
for k, v in RUN.items():
    s = joint_summary(*v)
    nreg = s["n_regions"]
    h6 = (nreg - 6 - 2) / (nreg - 1)
    ph = float(chi2d.sf(s["J1_chi2"] * h6, 6))
    s["J1_p_hartlap"] = ph
    s["J1_sigma_hartlap"] = float(norm.isf(ph / 2))
    OUT[f"joint|{k}"] = s
    L.append(f"| {k} | {s['J1_chi2']:.1f}, {s['J1_p']:.2g} | {ph:.2g} ({norm.isf(ph / 2):.1f}) | {s['J2_r_p']:.2g} | {s['J2_dv_p']:.2g} | "
             f"{1e3 * s['M3_r'][0]:.1f} +- {1e3 * s['M3_r_err_amp']:.1f} ({s['M3_r'][1]:.0f}, {s['M3_r'][2]:.0f}) | "
             f"{s['M2_speed']:.0f} +- {s['M2_speed_err']:.0f} |")
full, jk = RUN["four raw"]
v_eq = BETA * CMB_EQ + full["M2"]["s"][:3]
reps_v = np.array([BETA * CMB_EQ + jk[r]["M2"][:3] for r in sorted(jk)])
Cv = R_CG @ jkcov(reps_v) @ R_CG.T * C_KMS ** 2
vg = R_CG @ v_eq * C_KMS
OUT["M2_velocity_gal_kms"] = vg.tolist()
OUT["M2_velocity_cov_gal_kms2"] = Cv.tolist()
lv, bv = vec_to_lb(vg)
L += ["", f"- Four-survey K-scaled velocity: {np.linalg.norm(vg):.0f} km/s towards ({lv:.0f}, {bv:.0f}); jackknife per-component "
      f"errors " + ", ".join(f"{np.sqrt(Cv[i, i]):.0f}" for i in range(3)) + " km/s (Galactic x, y, z).", ""]
open(os.path.join(HERE, "results_week10_posthoc_referee.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week10_posthoc_referee.json"), "w"), indent=1)
print("\n".join(L))
