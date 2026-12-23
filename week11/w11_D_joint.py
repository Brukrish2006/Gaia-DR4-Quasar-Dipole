"""WEEK 11 D - joint fit of per-survey dipoles with calibration nuisance terms (PREREG_week11.md D; tag prereg-week11).
Per-survey dipoles: Poisson fits with raw cleaning and a joint jackknife (as week-10 C4). Nuisance: flux-scale dipoles of
NVSS, RACS-low, LoTSS-DR2 (fractional) and zero-point dipoles of W1, W2, G (mag), constrained by the week-11 B ratio and
colour dipoles and a Gaussian prior of width s. Linear-Gaussian GLS.
Run:  ~/venvs/dipole/bin/python w11_D_joint.py > D_run.log 2>&1
Out:  results_week11_D.md / .json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import numpy as np
from scipy.stats import chi2 as chi2d, norm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from w11_common import BETA, CMB_VEC, vec_to_lb, load_samples, restrict, single_joint_jk  # noqa: E402

B = json.load(open(os.path.join(HERE, "results_week11_B.json")))
Y = B["B3"]["y_per_mag"]
XCW = 1.7
SETS = {"primary (NVSS, RACS-low, LoTSS-DR2, CatWISE, Gaia)": ["NVSS", "RACS-low", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"],
        "variant (no RACS-low)": ["NVSS", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"]}
ALL = SETS["primary (NVSS, RACS-low, LoTSS-DR2, CatWISE, Gaia)"]
SAMP = load_samples(ALL)
S30 = {n: restrict(SAMP[n]) for n in ALL}
items = [(S30[n]["C"], S30[n]["X0"], S30[n]["keep"], S30[n]["off"]) for n in ALL]
dfull, reps, regs = single_joint_jk(items, nproc=10)
kap = np.array([S30[n]["kappa"] for n in ALL])
dev = (reps - reps.mean(0)) * kap[None, :, None]
nr = len(regs)
CF = (nr - 1) / nr * np.einsum("rij,rkl->ijkl", dev, dev).reshape(3 * len(ALL), 3 * len(ALL))
K = {n: S30[n]["K"] for n in ALL}
E = {n: dfull[i] - BETA * K[n] * CMB_VEC for i, n in enumerate(ALL)}
NUIS = ["c_NVSS", "c_RACS-low", "c_LoTSS", "d_W1", "d_W2", "d_G"]
EFFECT = {"NVSS": {"c_NVSS": 0.74}, "RACS-low": {"c_RACS-low": 0.72}, "LoTSS-DR2": {"c_LoTSS": 0.70},
          "CatWISE S21": {"d_W1": -0.921 * XCW + Y, "d_W2": -Y}, "Gaia DR4 clean": {"d_G": -0.921 * 1.44}}
MEAS = [("RACS-low/NVSS", B["ratio"]["RACS-low/NVSS"], {"c_RACS-low": 1, "c_NVSS": -1}),
        ("NVSS/LoTSS-DR2", B["ratio"]["NVSS/LoTSS-DR2"], {"c_NVSS": 1, "c_LoTSS": -1}),
        ("W1 - G", B["colour"]["W1 - G"], {"d_W1": 1, "d_G": -1}),
        ("W2 - G", B["colour"]["W2 - G"], {"d_W2": 1, "d_G": -1})]


def solve(names, theta, s, use_meas=True):
    idx = np.r_[[3 * ALL.index(n) + q for n in names for q in range(3)]]
    nE = len(idx)
    hE = (nr - nE - 2) / (nr - 1)
    ys, Fs, Ws = [], [], []
    nth = {"none": 0, "R2b": 3, "R2a": 3, "both": 6}[theta]
    npar = nth + 3 * len(NUIS)
    # survey excess vectors
    F = np.zeros((nE, npar))
    for j, n in enumerate(names):
        rows = slice(3 * j, 3 * j + 3)
        if theta in ("R2b", "both"):
            F[rows, (0 if theta == "R2b" else 3):(3 if theta == "R2b" else 6)] = np.eye(3)
        if theta in ("R2a", "both"):
            F[rows, 0:3] = K[n] * np.eye(3)
        for nu, coef in EFFECT[n].items():
            k = NUIS.index(nu)
            F[rows, nth + 3 * k: nth + 3 * k + 3] = coef * np.eye(3)
    ys.append(np.concatenate([E[n] for n in names]))
    Fs.append(F)
    Ws.append(hE * np.linalg.inv(CF[np.ix_(idx, idx)]))
    if use_meas:
        for lab, m, comb in MEAS:
            if not any(nu in sum([list(EFFECT[n]) for n in names], []) for nu in comb):
                continue
            Fm = np.zeros((3, npar))
            for nu, sg in comb.items():
                k = NUIS.index(nu)
                Fm[:, nth + 3 * k: nth + 3 * k + 3] = sg * np.eye(3)
            nreg = m["n_regions"]
            ys.append(np.array(m["dip"]))
            Fs.append(Fm)
            Ws.append((nreg - 5) / (nreg - 1) * np.linalg.inv(np.array(m["cov"])))
    # prior
    sig = np.array([s if nu.startswith("c_") else s / 0.921 for nu in NUIS for _ in range(3)])
    Fp = np.zeros((3 * len(NUIS), npar))
    Fp[:, nth:] = np.eye(3 * len(NUIS))
    ys.append(np.zeros(3 * len(NUIS)))
    Fs.append(Fp)
    Ws.append(np.diag(1 / sig ** 2))
    yv = np.concatenate(ys)
    Fv = np.vstack(Fs)
    W = np.zeros((len(yv), len(yv)))
    o = 0
    for w in Ws:
        k = w.shape[0]
        W[o:o + k, o:o + k] = w
        o += k
    Fi = Fv.T @ W @ Fv
    p = np.linalg.solve(Fi, Fv.T @ W @ yv)
    res = yv - Fv @ p
    cov = np.linalg.inv(Fi)
    return float(res @ W @ res), p[:nth], cov[:nth, :nth], p[nth:]


OUT = {"y": Y, "n_regions": nr}
L = ["# Week 11 D: joint fit with calibration nuisance terms", "",
     "Pre-registered in PREREG_week11.md (tag prereg-week11). Per-survey Poisson dipoles (raw cleaning, |b| > 30, joint "
     f"jackknife over {nr} regions, Gaia x 1.70, Hartlap). Nuisance flux-scale and zero-point dipoles constrained by the week-11 B "
     f"ratio and colour dipoles and a prior of width s per component. CatWISE: dN/N = ({-0.921 * XCW + Y:+.3f}) d_W1 + ({-Y:+.3f}) d_W2.", ""]
for sl, names in SETS.items():
    L += [f"## {sl}", "", "| s | chi2 none (dof) | R2b: r, (l, b); r = 0 p (sigma) | R2a: dv = 0 p (sigma) | both = 0 p (sigma) | chi2(R2b) - chi2(R2a) |",
          "|---|---|---|---|---|---|"]
    for s in [0.0025, 0.005, 0.01, 1e-6]:
        c0, _, _, _ = solve(names, "none", s)
        cb, rb, Cb, ub = solve(names, "R2b", s)
        ca, ra, Ca, _ = solve(names, "R2a", s)
        c2, _, _, _ = solve(names, "both", s)
        pb, pa, p2 = chi2d.sf(c0 - cb, 3), chi2d.sf(c0 - ca, 3), chi2d.sf(c0 - c2, 6)
        l_, b_ = vec_to_lb(rb)
        u = rb / np.linalg.norm(rb)
        rec = {"chi2_none": c0, "chi2_R2b": cb, "chi2_R2a": ca, "chi2_both": c2, "p_R2b": float(pb), "p_R2a": float(pa),
               "p_both": float(p2), "r": rb.tolist(), "r_amp": float(np.linalg.norm(rb)), "r_err": float(np.sqrt(u @ Cb @ u)),
               "r_l": l_, "r_b": b_, "dv": ra.tolist(), "nuis_R2b": ub.tolist()}
        OUT[f"{sl}|s={s}"] = rec
        sg = lambda p: norm.isf(p / 2)
        lab = "no calibration freedom" if s < 1e-5 else f"{100 * s:.2f}%"
        L.append(f"| {lab} | {c0:.1f} | {1e3 * rec['r_amp']:.1f} +- {1e3 * rec['r_err']:.1f}, ({l_:.0f}, {b_:.0f}); {pb:.2g} ({sg(pb):.1f}) | "
                 f"{pa:.2g} ({sg(pa):.1f}) | {p2:.2g} ({sg(p2):.1f}) | {cb - ca:+.1f} |")
        print(L[-1], flush=True)
    r5 = OUT[f"{sl}|s=0.005"]
    best = min(r5["p_R2a"], r5["p_R2b"])
    r25 = OUT[f"{sl}|s=0.0025"]
    best25 = min(r25["p_R2a"], r25["p_R2b"])
    verdict = ("excess survives calibration" if best < 0.0027 else
               ("depends on calibration assumptions" if best25 < 0.0027 else "does not survive calibration at 3 sigma"))
    dd = r5["chi2_R2b"] - r5["chi2_R2a"]
    v2 = "R2a favoured" if dd > 4 else ("R2b favoured" if dd < -4 else "not distinguished")
    OUT[f"{sl}|verdict"] = {"excess": verdict, "R2a_vs_R2b": v2}
    L += ["", f"- **D (pre-registered), {sl}: {verdict}; R2a vs R2b {v2}** (s = 0.5%: best p = {best:.2g}).", ""]
open(os.path.join(HERE, "results_week11_D.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week11_D.json"), "w"), indent=1, default=float)
print("Wrote results_week11_D.md/.json", flush=True)
