"""WEEK 10 C2-C6 - hunting the cause of the excess (PREREG_week10.md; tag prereg-week10).

C2 latitude cut |b| > 40; C3 Haslam 408 MHz template for the radio surveys; C4 one common excess or survey-dependent
(GLS on per-survey dipoles with a joint jackknife); C5 flux-cut dependence for NVSS, RACS-low, RACS-mid1;
C6 convergence of the week-9 M3 joint fit.
Run:  nohup ~/venvs/dipole/bin/python w10_03_cause.py > cause_run.log 2>&1 &
Out:  results_week10_cause.md / .json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import time
import numpy as np
import healpy as hp
from scipy.stats import chi2 as chi2d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from w10_lib import (NP, NS, REG16, GB16, BETA, C_KMS, CMB_VEC, CMB_EQ, R_CG, vec_to_lb, load_samples, restrict,  # noqa
                     joint_run, joint_summary, fmt_joint, jkcov, jfit, single_joint_jk, count_slope_flux, gal)

T0 = time.time()
RNG = np.random.default_rng(1223)


def say(s=""):
    print(f"[{time.time() - T0:6.0f}s] {s}", flush=True)


PRIMARY = ["NVSS", "RACS-mid1", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"]
VARIANT = ["NVSS", "RACS-low", "LoTSS-DR2", "CatWISE S21", "Gaia DR4 clean"]
RADIO = {"NVSS", "RACS-low", "RACS-mid1", "LoTSS-DR2"}
ALPHA = {"NVSS": 0.75, "RACS-low": 0.88, "RACS-mid1": 0.75, "LoTSS-DR2": 0.75}
SAMP = load_samples(sorted(set(PRIMARY + VARIANT)))
OUT = {}
L = ["# Week 10 C2-C6: hunting the cause of the excess", "", "Pre-registered in PREREG_week10.md (tag prereg-week10). "
     "Joint fits as week 9 (raw cleaning, NSIDE 16, joint jackknife over NSIDE-4 regions, Gaia weight 1/1.70^2).", ""]

# ---------------- Haslam template ----------------
hmap = hp.read_map(os.path.join(HERE, "data", "haslam408_dsds_Remazeilles2014.fits"))
th, ph = hp.pix2ang(128, np.arange(hp.nside2npix(128)))
tg, pg = hp.Rotator(coord=["C", "G"])(th, ph)
t128 = hp.get_interp_val(hmap, tg, pg)
T408 = np.log10(hp.ud_grade(t128, NS))
say(f"Haslam template: T408 over |b|>30 from {10 ** np.nanmin(T408[np.abs(GB16) > 30]):.1f} to "
    f"{10 ** np.nanmax(T408[np.abs(GB16) > 30]):.1f} K")

# ---------------- C2, C3: joint-fit variants ----------------
B30 = {nm: restrict(SAMP[nm], 30) for nm in SAMP}
B40 = {nm: restrict(SAMP[nm], 40) for nm in SAMP}
H30 = {nm: (restrict(SAMP[nm], 30, extra=[T408]) if nm in RADIO else B30[nm]) for nm in SAMP}
CONF = {"primary |b|>30": [B30[n] for n in PRIMARY], "primary |b|>40": [B40[n] for n in PRIMARY],
        "primary |b|>30 + Haslam": [H30[n] for n in PRIMARY],
        "variant |b|>30": [B30[n] for n in VARIANT], "variant |b|>30 + Haslam": [H30[n] for n in VARIANT]}
REGS30 = sorted(set(np.unique(np.concatenate([REG16[B30[n]["keep"]] for n in SAMP])).tolist()))
RUN = joint_run(CONF, nproc=10, regions=REGS30)
OUT["joint"] = {k: joint_summary(*v) for k, v in RUN.items()}
for k in CONF:
    say(" | ".join(fmt_joint(k, OUT["joint"][k])))


def r_rep(key):
    full, jk = RUN[key]
    return full["M3"]["s"][3:], np.array([jk[r]["M3"][3:] for r in REGS30])


def compare(k_new, k_old):
    rn, An = r_rep(k_new)
    ro, Ao = r_rep(k_old)
    dvec = rn - ro
    Cd = jkcov(An - Ao)
    amp_rep = np.linalg.norm(An, axis=1) - np.linalg.norm(Ao, axis=1)
    damp = float(np.linalg.norm(rn) - np.linalg.norm(ro))
    s_amp = float(np.sqrt(jkcov(amp_rep[:, None])[0, 0]))
    chi = float(dvec @ np.linalg.lstsq(Cd, dvec, rcond=None)[0])
    so = OUT["joint"][k_old]["M3_r_err_amp"]
    return {"d_amp": damp, "s_d_amp": s_amp, "shift_amp": float(np.linalg.norm(dvec)), "chi2_shift": chi,
            "p_shift": float(chi2d.sf(chi, 3)), "sigma_old_amp": so}


C2 = compare("primary |b|>40", "primary |b|>30")
C2["verdict"] = "Galactic residual indicated" if C2["d_amp"] < -2 * C2["s_d_amp"] else "no Galactic residual indicated"
C3 = {"primary": compare("primary |b|>30 + Haslam", "primary |b|>30"),
      "variant": compare("variant |b|>30 + Haslam", "variant |b|>30")}
for v in C3.values():
    v["verdict"] = "indicated" if v["shift_amp"] > v["sigma_old_amp"] else "not indicated"
OUT["C2"], OUT["C3"] = C2, C3
L += ["## C2 and C3: joint fits", ""]
for k in CONF:
    L += fmt_joint(k, OUT["joint"][k])
L += [f"- **C2 (pre-registered):** |r| change |b|>40 minus |b|>30 = {1e3 * C2['d_amp']:+.1f} +- {1e3 * C2['s_d_amp']:.1f} e-3; "
      f"shift chi2 = {C2['chi2_shift']:.1f} (3 dof), p = {C2['p_shift']:.2g}: **{C2['verdict']}**"]
for nm, v in C3.items():
    L.append(f"- **C3 (pre-registered), {nm} set:** r moves by {1e3 * v['shift_amp']:.1f}e-3 (sigma of r: "
             f"{1e3 * v['sigma_old_amp']:.1f}e-3); shift chi2 = {v['chi2_shift']:.1f}, p = {v['p_shift']:.2g}: **{v['verdict']}**")
L.append("")

# ---------------- C4: one common excess? ----------------
items = [(B30[n]["C"], B30[n]["X0"], B30[n]["keep"], B30[n]["off"]) for n in PRIMARY]
dfull, reps, regs = single_joint_jk(items, nproc=10)
kap = np.array([B30[n]["kappa"] for n in PRIMARY])
dev = (reps - reps.mean(0)) * kap[None, :, None]
nr, ns = len(regs), len(PRIMARY)
Cfull = (nr - 1) / nr * np.einsum("rij,rkl->ijkl", dev, dev).reshape(3 * ns, 3 * ns)
p = 3 * ns
hart = (nr - p - 2) / (nr - 1)
W = hart * np.linalg.inv(Cfull)
Ks = np.array([B30[n]["K"] for n in PRIMARY])
y = (dfull - BETA * Ks[:, None] * CMB_VEC[None, :]).ravel()


def gls(y, A, W):
    if A is None:
        return float(y @ W @ y), None, None
    F = A.T @ W @ A
    th = np.linalg.solve(F, A.T @ W @ y)
    r = y - A @ th
    return float(r @ W @ r), th, np.linalg.inv(F)


Aa = np.vstack([k * np.eye(3) for k in Ks])
Ab = np.vstack([np.eye(3) for _ in Ks])
C4 = {"hartlap": hart, "n_regions": nr, "per_survey": {}}
for n, dd, k in zip(PRIMARY, dfull, Ks):
    e = dd - BETA * k * CMB_VEC
    l_, b_ = vec_to_lb(e)
    i = PRIMARY.index(n)
    Ce = Cfull[3 * i:3 * i + 3, 3 * i:3 * i + 3]
    C4["per_survey"][n] = {"excess_amp": float(np.linalg.norm(e)), "l": l_, "b": b_,
                           "excess_par_cmb": float(e @ CMB_VEC), "s_par_cmb": float(np.sqrt(CMB_VEC @ Ce @ CMB_VEC))}
for m, A, npar in [("none", None, 0), ("R2a", Aa, 3), ("R2b", Ab, 3), ("both", np.hstack([Aa, Ab]), 6)]:
    c2, th, cv = gls(y, A, W)
    C4[m] = {"chi2": c2, "dof": p - npar, "p": float(chi2d.sf(c2, p - npar))}
    if th is not None:
        C4[m]["theta"] = th.tolist()
        if m == "R2b":
            l_, b_ = vec_to_lb(th)
            u = th / np.linalg.norm(th)
            C4[m]["r_amp"], C4[m]["r_l"], C4[m]["r_b"] = float(np.linalg.norm(th)), l_, b_
            C4[m]["r_err_amp"] = float(np.sqrt(u @ cv @ u))
best = max(["R2a", "R2b", "both"], key=lambda m: C4[m]["p"])
C4["best"] = best
C4["verdict"] = ("survey-dependent excess (points to systematics)" if C4[best]["p"] < 0.01
                 else "consistent with one common excess")
loo = {}
for j, n in enumerate(PRIMARY):
    keepi = np.r_[[3 * i + q for i in range(ns) if i != j for q in range(3)]]
    Cs = Cfull[np.ix_(keepi, keepi)]
    hs = (nr - len(keepi) - 2) / (nr - 1)
    Ws = hs * np.linalg.inv(Cs)
    c2, th, cv = gls(y[keepi], Ab[keepi], Ws)
    l_, b_ = vec_to_lb(th)
    u = th / np.linalg.norm(th)
    loo[n] = {"r_amp": float(np.linalg.norm(th)), "l": l_, "b": b_, "r_err_amp": float(np.sqrt(u @ cv @ u)),
              "chi2": c2, "dof": len(keepi) - 3, "p": float(chi2d.sf(c2, len(keepi) - 3))}
C4["leave_one_out_R2b"] = loo
OUT["C4"] = C4
L += ["## C4: one common excess or survey-dependent?", "",
      "Per-survey dipoles (raw cleaning) with a joint jackknife; GLS with Hartlap factor "
      f"{hart:.2f} ({nr} regions, 15 data).", "", "| survey | K | excess (D - K beta n_CMB): amp, (l, b) | on CMB dir |",
      "|---|---|---|---|"]
for n, k in zip(PRIMARY, Ks):
    s = C4["per_survey"][n]
    L.append(f"| {n} | {k:.2f} | {1e3 * s['excess_amp']:.1f}, ({s['l']:.0f}, {s['b']:.0f}) | {1e3 * s['excess_par_cmb']:+.1f} +- "
             f"{1e3 * s['s_par_cmb']:.1f} |")
L += ["", "| model | chi2 | dof | p |", "|---|---|---|---|"]
for m in ["none", "R2a", "R2b", "both"]:
    L.append(f"| {m} | {C4[m]['chi2']:.1f} | {C4[m]['dof']} | {C4[m]['p']:.2g} |")
L += ["", f"- R2b common r = {1e3 * C4['R2b']['r_amp']:.1f} +- {1e3 * C4['R2b']['r_err_amp']:.1f}e-3 towards "
      f"({C4['R2b']['r_l']:.0f}, {C4['R2b']['r_b']:.0f})",
      "- Leave one survey out (R2b): " + "; ".join(f"without {n}: {1e3 * v['r_amp']:.1f} +- {1e3 * v['r_err_amp']:.1f} "
                                                   f"towards ({v['l']:.0f}, {v['b']:.0f}), p = {v['p']:.2g}" for n, v in loo.items()),
      f"- **C4 (pre-registered): {C4['verdict']}** (best model {best}, p = {C4[best]['p']:.2g})", ""]
say(f"C4: none p {C4['none']['p']:.2g}, R2a p {C4['R2a']['p']:.2g}, R2b p {C4['R2b']['p']:.2g}, both p {C4['both']['p']:.2g}")

# ---------------- C5: flux-cut dependence ----------------
CUTS = [15.0, 20.0, 30.0, 50.0]
items, meta = [], []
for n in ["NVSS", "RACS-low", "RACS-mid1"]:
    S = B30[n]
    for c in CUTS:
        src = S["src"][S["src"].S >= c]
        Cc = np.bincount(hp.ang2pix(NS, src.ra.values, src.dec.values, lonlat=True), minlength=NP).astype(float)
        x = count_slope_flux(S["src"].S.values, c)
        items.append((Cc, S["X0"], S["keep"], S["off"]))
        meta.append((n, c, x, 2 + x * (1 + ALPHA[n]), int(Cc[S["keep"]].sum())))
dC5, rC5, regs5 = single_joint_jk(items, nproc=10)
e = dC5 @ CMB_VEC - BETA * np.array([m[3] for m in meta])
er = rC5 @ CMB_VEC - BETA * np.array([m[3] for m in meta])[None, :]
C5 = {}
L += ["## C5: flux-cut dependence", "", "| survey | cut (mJy) | sources | x | K | CMB comp | excess e(S) |", "|---|---|---|---|---|---|---|"]
for si, n in enumerate(["NVSS", "RACS-low", "RACS-mid1"]):
    ii = np.arange(4 * si, 4 * si + 4)
    Ce = jkcov(er[:, ii])
    Wi = np.linalg.inv(Ce)
    one = np.ones(4)
    mu = float(one @ Wi @ e[ii] / (one @ Wi @ one))
    c2 = float((e[ii] - mu) @ Wi @ (e[ii] - mu))
    A = np.column_stack([one, np.log10(np.array(CUTS) / 15.0)])
    F = A.T @ Wi @ A
    co = np.linalg.solve(F, A.T @ Wi @ e[ii])
    sco = np.sqrt(np.diag(np.linalg.inv(F)))
    pc = float(chi2d.sf(c2, 3))
    C5[n] = {"cuts": CUTS, "excess": e[ii].tolist(), "excess_err": np.sqrt(np.diag(Ce)).tolist(), "const_chi2": c2,
             "const_p": pc, "slope_per_dex": float(co[1]), "slope_err": float(sco[1]),
             "x": [meta[i][2] for i in ii], "K": [meta[i][3] for i in ii], "n": [meta[i][4] for i in ii],
             "verdict": "threshold systematic indicated" if (pc < 0.01 and co[1] < 0) else "not indicated"}
    for j, i in enumerate(ii):
        L.append(f"| {n} | {CUTS[j]:.0f} | {meta[i][4]:,} | {meta[i][2]:.2f} | {meta[i][3]:.2f} | {1e3 * dC5[i] @ CMB_VEC:.1f} | "
                 f"{1e3 * e[i]:+.1f} +- {1e3 * np.sqrt(Ce[j, j]):.1f} |")
    L.append(f"| {n} | constancy chi2 {c2:.1f} (3 dof), p = {pc:.2g}; slope {1e3 * co[1]:+.1f} +- {1e3 * sco[1]:.1f} e-3 per dex | "
             f"**{C5[n]['verdict']}** | | | | |")
L.append("")
OUT["C5"] = C5

# ---------------- C6: convergence of M3 ----------------
samples = CONF["primary |b|>30"]
base = RUN["primary |b|>30"][0]["M3"]
rs = []
for i in range(5):
    f = jfit(samples, "M3", warm=RNG.uniform(-20, 20, 3))
    rs.append({"nll": f["nll"], "r": f["s"][3:].tolist(), "ok": f["ok"], "amp": float(np.linalg.norm(f["s"][3:])),
               "lb": vec_to_lb(gal(f["s"][3:]))})
OUT["C6"] = {"base_nll": base["nll"], "base_amp": float(np.linalg.norm(base["s"][3:])), "restarts": rs,
             "nll_spread": float(max(r["nll"] for r in rs) - min(r["nll"] for r in rs + [{"nll": base["nll"]}])),
             "amp_spread": float(np.ptp([r["amp"] for r in rs] + [np.linalg.norm(base["s"][3:])]))}
L += ["## C6: convergence of the joint M3 fit", "",
      f"- Base: -lnL {base['nll']:.3f}, |r| = {1e3 * OUT['C6']['base_amp']:.2f}e-3.",
      "- Restarts: " + "; ".join(f"-lnL {r['nll']:.3f}, |r| {1e3 * r['amp']:.2f}e-3 towards ({r['lb'][0]:.0f}, {r['lb'][1]:.0f}), "
                                f"ok {r['ok']}" for r in rs),
      f"- Spread of -lnL {OUT['C6']['nll_spread']:.3g}; spread of |r| {1e3 * OUT['C6']['amp_spread']:.3g}e-3.", ""]
open(os.path.join(HERE, "results_week10_cause.md"), "w").write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week10_cause.json"), "w"), indent=1, default=float)
say("Wrote results_week10_cause.md/.json")
