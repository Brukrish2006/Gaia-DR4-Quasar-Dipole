"""WEEK 9, part C - joint multi-Poisson fit of all surveys' count maps (PREREG_week9.md, tag prereg-week9).

Survey i: lambda_i = exp(a_i + X_i c_i [+ g_i t_i] + offset_i) (1 + d_i . n),  d_i = K_i (beta_CMB n_CMB + dv) + r.
Shared: dv (extra K-scaled velocity, v/c) and r (additive dipole). Each survey has its own monopole, cleaning
coefficients and, in the corrected fit, Gaia-template coefficient. The pre-registered kappa = 1.70 for Gaia enters as
a quasi-likelihood weight 1/kappa^2 on Gaia's log-likelihood. Inference: joint delete-one jackknife over NSIDE-4
regions (the same region removed from every map), Wald tests J1-J3 and the corrected-fit test J4.
Models: M5 (dv, r free), M2 (r = 0), M3 (dv = 0), M0 (both 0).
Run:  nohup ~/venvs/dipole/bin/python w9_02_joint.py > joint_run.log 2>&1 &
Out:  results_week9_joint.md / .json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import time
import multiprocessing as mp
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from w9_common import (NP, REG16, VEC16, BETA, C_KMS, CMB_EQ, R_CG, vec_to_lb, load_samples, gaia_tracer,  # noqa: E402
                       tracer_template, pfit)

T0 = time.time()
NPROC = int(os.environ.get("W9_NPROC", 10))


def say(s=""):
    print(f"[{time.time() - T0:6.0f}s] {s}", flush=True)


SETS = {"primary": ["NVSS", "RACS-mid1", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"],
        "variant (RACS-low for RACS-mid1)": ["NVSS", "RACS-low", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"]}
ALL = sorted(set(sum(SETS.values(), [])))
SAMP = load_samples(ALL)
C_GAL = gaia_tracer()
for nm, S in SAMP.items():
    S["Xc"] = np.column_stack([S["X0"], tracer_template(C_GAL, S["keep"])])
    S["w"] = 1.0 / S["kappa"] ** 2
    say(f"{nm}: {int(S['C'][S['keep']].sum()):,} sources in {int(S['keep'].sum())} cells; K = {S['K']:.2f}; weight {S['w']:.3f}")

MODELS = {"M5": np.ones(6, bool), "M2": np.r_[np.ones(3, bool), np.zeros(3, bool)],
          "M3": np.r_[np.zeros(3, bool), np.ones(3, bool)], "M0": np.zeros(6, bool)}


def build(names, corrected, drop=None):
    parts = []
    for nm in names:
        S = SAMP[nm]
        k = S["keep"] if drop is None else S["keep"] & (REG16 != drop)
        X = S["Xc"] if corrected else S["X0"]
        N = S["C"][k]
        Xa = np.column_stack([np.ones(int(k.sum())), X[k]])
        sat = float(np.sum(np.where(N > 0, N * np.log(np.where(N > 0, N, 1.0)) - N, 0.0)))
        parts.append(dict(N=N, Xa=Xa, n=VEC16[k], off=S["off"][k], K=S["K"], w=S["w"], nm=nm, sat=sat,
                          q=np.r_[np.log(max(N.mean(), 1e-3)) - np.mean(S["off"][k]), np.zeros(X.shape[1])]))
    return parts


# Implementation note (written after the first run failed, no analysis choice changed): the first version optimised all
# parameters at once with L-BFGS-B and stalled (M5 ended above M0, which is impossible for nested models). The fit is now
# a profile likelihood: for given shared (dv, r), each survey's monopole and cleaning coefficients are fitted by Newton's
# method (a Poisson GLM with log f as an offset); the outer BFGS over the 6 shared parameters (in units of 1e-3) uses the
# exact envelope gradient. Log-likelihoods are measured from each survey's saturated value to keep them small.
def inner(P, d):
    f = 1 + P["n"] @ d
    if np.any(f <= 0):
        return None
    off = P["off"] + np.log(f)
    q = P["q"].copy()
    N, Xa = P["N"], P["Xa"]

    def val(qq):
        eta = Xa @ qq + off
        return float(np.sum(np.exp(eta) - N * eta)), eta

    v, eta = val(q)
    for _ in range(100):
        mu = np.exp(eta)
        g = Xa.T @ (mu - N)
        H = Xa.T @ (Xa * mu[:, None])
        step = np.linalg.solve(H + 1e-12 * np.eye(len(q)), g)
        t = 1.0
        while True:
            v2, eta2 = val(q - t * step)
            if v2 <= v + 1e-12 or t < 1e-6:
                break
            t /= 2
        dec = v - v2
        q, v, eta = q - t * step, v2, eta2
        if abs(dec) < 1e-10 and np.max(np.abs(g)) < 1e-6 * max(1.0, N.sum()) ** 0.5:
            break
    P["q"] = q
    mu = np.exp(eta)                                         # = lambda
    nll = P["w"] * (np.sum(mu - N * np.log(mu)) + P["sat"])  # measured from the saturated value
    g_d = P["n"].T @ (P["w"] * (1 - N / mu) * (mu / f))      # envelope gradient wrt d
    return nll, g_d


def outer(u, parts, free):
    s = np.zeros(6)
    s[free] = 1e-3 * u
    tot, gs = 0.0, np.zeros(6)
    for P in parts:
        d = P["K"] * (BETA * CMB_EQ + s[:3]) + s[3:]
        res = inner(P, d)
        if res is None:
            return 1e30, np.zeros_like(u)
        nll, gd = res
        tot += nll
        gs[:3] += P["K"] * gd
        gs[3:] += gd
    return tot, 1e-3 * gs[free]


def fit(names, corrected, model, drop=None, warm=None):
    parts = build(names, corrected, drop)
    free = MODELS[model]
    nf = int(free.sum())
    if nf == 0:
        val, _ = outer(np.zeros(0), parts, free)
        return {"s": np.zeros(6), "nll": float(val), "p": np.zeros(0), "ok": True}
    u0 = np.zeros(nf) if warm is None else warm.copy()
    res = minimize(outer, u0, args=(parts, free), jac=True, method="BFGS", options={"gtol": 1e-6, "maxiter": 2000})
    s = np.zeros(6)
    s[free] = 1e-3 * res.x
    return {"s": s, "nll": float(res.fun), "p": res.x, "ok": bool(res.success)}


# -------------------------------- full fits ----------------------------------------------
FULL = {}
for sl, names in SETS.items():
    for corr in [False, True]:
        for m in ["M0", "M5", "M2", "M3"]:
            warm = None
            FULL[(sl, corr, m)] = fit(names, corr, m)
            say(f"{sl} {'corrected' if corr else 'raw':9s} {m}: nll {FULL[(sl, corr, m)]['nll']:.2f} ok {FULL[(sl, corr, m)]['ok']}")

REGIONS = {sl: sorted(set(np.unique(np.concatenate([REG16[SAMP[nm]["keep"]] for nm in names])).tolist())) for sl, names in SETS.items()}
JOBS = [(sl, corr, int(rr)) for sl in SETS for corr in [False, True] for rr in REGIONS[sl]]
say(f"jackknife: {len(JOBS)} region fits x 3 models, {NPROC} processes")


def jk_job(a):
    sl, corr, rr = a
    out = {}
    for m in ["M5", "M2", "M3"]:
        out[m] = fit(SETS[sl], corr, m, drop=rr, warm=FULL[(sl, corr, m)]["p"])["s"]
    return a, out


with mp.get_context("fork").Pool(NPROC) as pool:
    JK = {}
    for i, (a, o) in enumerate(pool.imap_unordered(jk_job, JOBS, chunksize=2)):
        JK[a] = o
        if (i + 1) % 50 == 0:
            say(f"  {i + 1}/{len(JOBS)} jackknife fits done")


def ssolve(A, b):
    return np.linalg.lstsq(A, b, rcond=None)[0]


def jkcov(arr):
    arr = np.asarray(arr)
    n = len(arr)
    m = arr - arr.mean(0)
    return (n - 1) / n * (m.T @ m)


def gal(v):
    return R_CG @ v


def dirstr(v):
    l, b = vec_to_lb(gal(v))
    return float(np.linalg.norm(v)), l, b


REPORT = {}
L = ["# Week 9 C: joint multi-Poisson fit", "",
     "Pre-registered in PREREG_week9.md (tag prereg-week9). NSIDE 16, |b| > 30. d_i = K_i (beta_CMB n_CMB + dv) + r with "
     "dv, r shared. Errors: joint delete-one jackknife over NSIDE-4 regions. Gaia weighted by 1/1.70^2.", ""]
for sl, names in SETS.items():
    for corr in [False, True]:
        tag = f"{sl}|{'corrected' if corr else 'raw'}"
        regs = REGIONS[sl]
        s5 = FULL[(sl, corr, "M5")]["s"]
        C5 = jkcov([JK[(sl, corr, rr)]["M5"] for rr in regs])
        j1 = float(s5 @ ssolve(C5, s5))
        r5, dv5 = s5[3:], s5[:3]
        j2r = float(r5 @ ssolve(C5[3:, 3:], r5))
        j2v = float(dv5 @ ssolve(C5[:3, :3], dv5))
        s2 = FULL[(sl, corr, "M2")]["s"]
        sp = np.linalg.norm(BETA * CMB_EQ + s2[:3]) * C_KMS
        spj = np.array([np.linalg.norm(BETA * CMB_EQ + JK[(sl, corr, rr)]["M2"][:3]) * C_KMS for rr in regs])
        ssp = float(np.sqrt(jkcov(spj[:, None])[0, 0]))
        j3 = float((sp - 300.0) / np.sqrt(ssp ** 2 + (111.0 if sp > 300 else 93.0) ** 2))
        s3 = FULL[(sl, corr, "M3")]["s"]
        C3 = jkcov([JK[(sl, corr, rr)]["M3"] for rr in regs])
        j_m3 = float(s3[3:] @ ssolve(C3[3:, 3:], s3[3:]))
        rec = {"J1_chi2": j1, "J1_p": float(chi2d.sf(j1, 6)), "J2_r_chi2": j2r, "J2_r_p": float(chi2d.sf(j2r, 3)),
               "J2_dv_chi2": j2v, "J2_dv_p": float(chi2d.sf(j2v, 3)), "M2_speed": float(sp), "M2_speed_err": ssp,
               "J3_sigma": j3, "M3_r_chi2": j_m3, "M3_r_p": float(chi2d.sf(j_m3, 3)),
               "M5_dv": dirstr(dv5), "M5_r": dirstr(r5), "M2_dir": dirstr(BETA * CMB_EQ + s2[:3]), "M3_r": dirstr(s3[3:]),
               "M3_r_err_amp": float(np.sqrt((s3[3:] / np.linalg.norm(s3[3:])) @ C3[3:, 3:] @ (s3[3:] / np.linalg.norm(s3[3:])))),
               "nll": {m: FULL[(sl, corr, m)]["nll"] for m in MODELS}, "n_regions": len(regs)}
        if sl == "primary":
            if not corr:
                rec["J1_verdict"] = "excess confirmed jointly" if rec["J1_p"] < 0.0027 else "not confirmed at 3 sigma"
                rec["J2_verdict"] = ("not distinguished" if (rec["J2_r_p"] >= 0.05 and rec["J2_dv_p"] >= 0.05) else
                                     ("additive part needed (R2b)" if rec["J2_r_p"] < 0.05 and rec["J2_dv_p"] >= 0.05 else
                                      ("K-scaled part needed (R2a/R1)" if rec["J2_dv_p"] < 0.05 and rec["J2_r_p"] >= 0.05 else
                                       "both parts needed")))
            else:
                rec["J4_verdict"] = "explained by local structure" if rec["J1_p"] > 0.05 else "NOT explained by local structure"
        REPORT[tag] = rec
        L += [f"## {tag}", "",
              f"- J1 any excess (dv, r) = 0: chi2 = {j1:.1f} (6 dof), p = {rec['J1_p']:.2g}",
              f"- J2 additive part r = 0: chi2 = {j2r:.1f} (3 dof), p = {rec['J2_r_p']:.2g}; "
              f"K-scaled part dv = 0: chi2 = {j2v:.1f} (3 dof), p = {rec['J2_dv_p']:.2g}",
              f"- M5: dv = {rec['M5_dv'][0] * C_KMS:.0f} km/s towards ({rec['M5_dv'][1]:.0f}, {rec['M5_dv'][2]:.0f}); "
              f"r = {1e3 * rec['M5_r'][0]:.1f}e-3 towards ({rec['M5_r'][1]:.0f}, {rec['M5_r'][2]:.0f})",
              f"- M2 (K-scaled only): speed {sp:.0f} +- {ssp:.0f} km/s towards ({rec['M2_dir'][1]:.0f}, {rec['M2_dir'][2]:.0f}); "
              f"J3 against Planck aberration 300 (+111/-93): {j3:+.1f} sigma",
              f"- M3 (additive only): r = {1e3 * rec['M3_r'][0]:.1f} +- {1e3 * rec['M3_r_err_amp']:.1f}e-3 towards "
              f"({rec['M3_r'][1]:.0f}, {rec['M3_r'][2]:.0f}); r = 0 rejected at chi2 = {j_m3:.1f} (3 dof), p = {rec['M3_r_p']:.2g}",
              f"- Poisson -lnL: " + ", ".join(f"{m} {v:.1f}" for m, v in rec["nll"].items()), ""]
        for k in ["J1_verdict", "J2_verdict", "J4_verdict"]:
            if k in rec:
                L.append(f"**{k.split('_')[0]} (pre-registered): {rec[k]}**")
        L.append("")
        say(" | ".join(L[-12:-1]))
with open(os.path.join(HERE, "results_week9_joint.md"), "w") as f:
    f.write("\n".join(L) + "\n")
json.dump(REPORT, open(os.path.join(HERE, "results_week9_joint.json"), "w"), indent=1)
say("Wrote results_week9_joint.md/.json")
