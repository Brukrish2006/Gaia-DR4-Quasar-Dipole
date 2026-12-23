"""WEEK 2, STEP 3 - is our cleaning too rigid, and does a no-dipole selection function
absorb the dipole? Everything here follows amendment 2 of PREREG_week2_cleaning.md
(git tag prereg-week2-amend2), written before this script was run on real data.

Sections (and printout order):
  1  Quaia data: cleaning ladder L0-L4, published-selection-function weighting, pipeline A
     (no-dipole flexible selection function), pipeline J (joint flexible), log S as one
     free template
  2  DR4 data (directions blinded): ladder L0-L4, A, J
  3  Quaia fake skies (truth = published selection function, known dipole)
  4  DR4 fake skies (truth = flexible fit to the DR4 counts, known dipole)
  5  Decisions: absorption T_A, rigidity of L1, headline model per sample, new V1,
     DR4 reading
  6  Supporting tests: residual diagnostics, clean-sky subsets, magnitude limits,
     ecliptic template, dipole-modulated dust slope, north/south step (DR4)

Run (background; ~10-20 min on 20 cores):
    nohup ~/venvs/dipole/bin/python w2_03_tests.py > tests_run.log 2>&1 &
Out: results_week2_tests.md, results_week2_tests.json, fig_ladder.png, fig_mocks.png,
     fig_residuals.png
Set W2_FAST=1 for a quick code check with few fake skies.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import glob
import json
import multiprocessing as mp
import numpy as np
import healpy as hp
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from dipolefit import (NPIX, PIXVEC, GAL_B, ECL_LAT, CMB_VEC, CMB_VEC_EQ, BETA, geo_mask,
                       vec_to_lb, template_values, design, fit, features, gbm_rate,
                       pipeline_A, pipeline_J, residual_table, count_slope_x)

# ----------------------------- CONFIG (as pre-registered) ---------------------------
FAST = os.environ.get("W2_FAST") == "1"
BCUT = 40
LEVELS = ["L1", "L2", "L3", "L4"]
QUAIA_SPEC = [("dust", "log"), ("stars", "log"), ("m10", "lin"), ("unwise", "log"),
              ("unwisescan", "log")]
QUAIA_SPEC_A = QUAIA_SPEC + [("mcs", "lin")]
DR4_SPEC = [("dust", "log"), ("stars", "log"), ("scan_transits", "log")]
D_INS_Q = [0.0, 6e-3, 12e-3, 18e-3]
D_INS_J = [0.0, 12e-3]
D_INS_D = [0.0, 6e-3]
N_Q, N_J, N_D = (6, 3, 4) if FAST else (60, 20, 40)
NPROC = min(20, os.cpu_count() or 1)
GLIMS = [19.0, 19.5, 20.0]
ALPHAS = [0.5, 1.0, 1.5]
W1 = os.path.join("..", "week1")
QUAIA = os.path.join(W1, "data", "quaia", "quaia_G20.0.fits")
QUAIA_SF = os.path.join(W1, "data", "quaia", "selection_function_NSIDE64_G20.0.fits")
DR4_GLOB = os.path.join(W1, "data", "dr4", "chunk_*.csv.gz")
BLIND_KEY = os.path.join(W1, ".blind_key.npy")
TPL = dict(np.load(os.path.join("data", "templates_eq_nside64.npz")))
assert str(TPL.get("frame")) == "C"
# -------------------------------------------------------------------------------------

LINES, RES = [], {}


def say(s=""):
    print(s, flush=True)


def note(s=""):
    LINES.append(s)


def f3(x):
    return f"{1e3 * x:.1f}"


def pm(r):
    return f"{1e3 * r['D']:.1f} +- {1e3 * r['sD_phi']:.1f}"


# ================================ load data ==========================================
from astropy.io import fits
with fits.open(QUAIA, memmap=True) as h:
    t = h[1].data
    q_g = np.asarray(t["phot_g_mean_mag"], float)
    q_pix = hp.ang2pix(64, np.asarray(t["ra"], float), np.asarray(t["dec"], float), lonlat=True)
q_b = GAL_B[q_pix]
S_PUB = hp.read_map(QUAIA_SF)
S_OK = np.isfinite(S_PUB) & (S_PUB > 0)
LOG_S = np.log(np.where(S_OK, S_PUB, 1.0))

files = sorted(glob.glob(DR4_GLOB))
dd = pd.concat([pd.read_csv(f, usecols=["ra", "dec", "phot_g_mean_mag", "gaia_crf_source"])
                for f in files], ignore_index=True)
dd = dd[dd.gaia_crf_source.astype(str).str.lower().isin(["true", "1", "t"])]
d_g = dd.phot_g_mean_mag.values
d_pix = hp.ang2pix(64, dd.ra.values, dd.dec.values, lonlat=True)
d_b = GAL_B[d_pix]
R_BLIND = np.load(BLIND_KEY)


def counts_for(pix, g, glim):
    return np.bincount(pix[g < glim], minlength=NPIX).astype(float)


CQ = counts_for(q_pix, q_g, 20.0)
CD = counts_for(d_pix, d_g, 20.0)
x_q = count_slope_x(q_g[np.abs(q_b) > 30], 20.0)
x_d = count_slope_x(d_g[np.abs(d_b) > 30], 20.0)
DKIN_Q = {a: (2 + x_q * (1 + a)) * BETA for a in ALPHAS}
DKIN_D = {a: (2 + x_d * (1 + a)) * BETA for a in ALPHAS}
KEEP = geo_mask(BCUT)
F_QA = features(TPL, QUAIA_SPEC_A)
F_Q = features(TPL, QUAIA_SPEC)
F_D = features(TPL, DR4_SPEC)
DES_Q = {lv: design(TPL, QUAIA_SPEC, KEEP, lv) for lv in ["L0"] + LEVELS}
DES_D = {lv: design(TPL, DR4_SPEC, KEEP, lv) for lv in ["L0"] + LEVELS}
note("# Week 2 tests: is the cleaning too rigid, and does a no-dipole selection function absorb the dipole?")
note("")
note("Pre-registered as amendment 2 of PREREG_week2_cleaning.md (tag prereg-week2-amend2). "
     "D in 10^-3 at |b| > 40 unless stated; errors are quasi-Poisson (sigma x sqrt(phi)). "
     "DR4 directions are blinded.")
note("")
note(f"Quaia G<20: {int(CQ.sum()):,} quasars, x = {x_q:.2f}, D_kin = {f3(DKIN_Q[1.0])} "
     f"(alpha 0.5-1.5: {f3(DKIN_Q[0.5])}-{f3(DKIN_Q[1.5])}). "
     f"DR4 CRF G<20: {int(CD.sum()):,}, x = {x_d:.2f}, D_kin = {f3(DKIN_D[1.0])} "
     f"({f3(DKIN_D[0.5])}-{f3(DKIN_D[1.5])}).")

# ============================ 1. Quaia data ============================================
say("1  QUAIA data (|b|>40)")
qd = {}
for lv in ["L0"] + LEVELS:
    X, k = DES_Q[lv]
    qd[lv] = fit(CQ, k, X)
qd["SF"] = fit(CQ, KEEP & S_OK, offset=LOG_S)
qd["A"] = pipeline_A(CQ, F_QA, KEEP)
qd["J"] = pipeline_J(CQ, F_Q, KEEP)
k4 = KEEP & S_OK
X4, k4 = design(TPL, [], k4, "L0", extra=[LOG_S])
qd["logS_free"] = fit(CQ, k4, X4)
expo = float(qd["logS_free"]["coef"][0] / LOG_S[k4].std())
for key, r in qd.items():
    lb = vec_to_lb(r["d"])
    say(f"  {key:9s} D = {pm(r):14s} D_par = {f3(r['Dpar']):>6s} +- {f3(r['sDpar'])}  "
        f"dir ({lb[0]:5.1f},{lb[1]:5.1f})  phi {r['phi']:.2f}  params {r['K']}")
say(f"  log S as free template: exponent {expo:.2f} (1 = published selection fn exactly)")
note("")
note("## 1. Quaia data")
note("")
note("| model | D | component along CMB | direction (l, b) | phi |")
note("|---|---|---|---|---|")
names_q = {"L0": "no cleaning", "L1": "L1 linear", "L2": "L2 + squares", "L3": "L3 splines",
           "L4": "L4 splines + products", "SF": "published selection fn (weights)",
           "A": "A: our no-dipole flexible selection fn", "J": "J: joint flexible (GBM)",
           "logS_free": "log S as one free template"}
for key, r in qd.items():
    lb = vec_to_lb(r["d"])
    note(f"| {names_q[key]} | {pm(r)} | {f3(r['Dpar'])} +- {f3(r['sDpar'])} | {lb[0]:.0f}, {lb[1]:.0f} | {r['phi']:.2f} |")
note("")
note(f"Free exponent on the published selection function: {expo:.2f} (1 means used exactly as published).")

# ============================ 2. DR4 data ==============================================
say("\n2  DR4 CRF data (|b|>40, directions blinded)")
dr = {}
for lv in ["L0"] + LEVELS:
    X, k = DES_D[lv]
    dr[lv] = fit(CD, k, X)
dr["A"] = pipeline_A(CD, F_D, KEEP)
dr["J"] = pipeline_J(CD, F_D, KEEP)
names_d = {"L0": "no cleaning", "L1": "L1 linear", "L2": "L2 + squares", "L3": "L3 splines",
           "L4": "L4 splines + products", "A": "A: no-dipole flexible selection fn",
           "J": "J: joint flexible (GBM)"}
note("")
note("## 2. DR4 CRF data (directions blinded)")
note("")
note("| model | D | blinded direction (l, b) | phi |")
note("|---|---|---|---|")
for key, r in dr.items():
    lb = vec_to_lb(R_BLIND @ r["d"])
    say(f"  {key:3s} D = {pm(r):14s} blinded dir ({lb[0]:5.1f},{lb[1]:5.1f})  phi {r['phi']:.2f}  params {r['K']}")
    note(f"| {names_d[key]} | {pm(r)} | {lb[0]:.0f}, {lb[1]:.0f} | {r['phi']:.2f} |")

# ============================ 3-4. fake skies ==========================================
NBAR_Q = CQ[S_OK].sum() / S_PUB[S_OK].sum()
LAM_Q = np.where(S_OK, NBAR_Q * S_PUB, 0.0)
F_D_OK = np.all(np.isfinite(F_D), axis=1)
S_DR4 = gbm_rate(CD, (CD > 0) & F_D_OK, F_D)
LAM_D = np.where(np.isfinite(S_DR4), S_DR4, 0.0)


def _pack(r):
    return {"d": r["d"].tolist(), "Dpar": r["Dpar"], "sDpar": r["sDpar"], "D": r["D"]}


def worker_q(args):
    seed, D_in = args
    rng = np.random.default_rng(seed)
    N = rng.poisson(LAM_Q * (1 + D_in * PIXVEC @ CMB_VEC_EQ)).astype(float)
    out = {"P": _pack(fit(N, KEEP & S_OK, offset=LOG_S)), "A": _pack(pipeline_A(N, F_QA, KEEP))}
    for lv in LEVELS:
        X, k = DES_Q[lv]
        out[lv] = _pack(fit(N, k, X))
    return D_in, out


def worker_j(args):
    seed, D_in = args
    rng = np.random.default_rng(seed)
    N = rng.poisson(LAM_Q * (1 + D_in * PIXVEC @ CMB_VEC_EQ)).astype(float)
    return D_in, {"J": _pack(pipeline_J(N, F_Q, KEEP))}


def worker_d(args):
    seed, D_in = args
    rng = np.random.default_rng(seed)
    N = rng.poisson(LAM_D * (1 + D_in * PIXVEC @ CMB_VEC_EQ)).astype(float)
    out = {}
    for lv in LEVELS:
        X, k = DES_D[lv]
        out[lv] = _pack(fit(N, k, X))
    return D_in, out


def run_mocks(worker, d_ins, n, seed0):
    jobs = [(seed0 + 1000 * i + j, d) for i, d in enumerate(d_ins) for j in range(n)]
    with mp.get_context("fork").Pool(NPROC) as pool:
        res = pool.map(worker, jobs, chunksize=1)
    agg = {}
    for D_in, out in res:
        for key, v in out.items():
            agg.setdefault(key, {}).setdefault(D_in, []).append(v)
    return agg


def summarise(agg):
    s = {}
    for key, by in agg.items():
        s[key] = {}
        for D_in, lst in by.items():
            d = np.array([v["d"] for v in lst])
            par = np.array([v["Dpar"] for v in lst])
            spar = np.array([v["sDpar"] for v in lst])
            bias = d.mean(0) - D_in * CMB_VEC
            se = d.std(0, ddof=1) / np.sqrt(len(d))
            bmag = float(np.linalg.norm(bias))
            se_mag = float(np.sqrt(np.sum((se * bias / max(bmag, 1e-12)) ** 2)))
            pull = (par - D_in) / spar
            s[key][D_in] = {"n": len(d), "bias_vec": bias.tolist(), "bias_mag": bmag,
                            "bias_mag_se": se_mag, "mean_par": float(par.mean()),
                            "se_par": float(par.std(ddof=1) / np.sqrt(len(par))),
                            "mean_pull": float(pull.mean()), "pull_width": float(pull.std(ddof=1)),
                            "coverage": float(np.mean(np.abs(pull) < 1)),
                            "T": float(par.mean() / D_in) if D_in > 0 else None}
    return s


say(f"\n3  QUAIA fake skies: {N_Q} per D_in {[f3(x) for x in D_INS_Q]} (+ {N_J} joint-GBM)")
MQ = summarise(run_mocks(worker_q, D_INS_Q, N_Q, 1))
MQ.update(summarise(run_mocks(worker_j, D_INS_J, N_J, 500000)))
say(f"4  DR4 fake skies: {N_D} per D_in {[f3(x) for x in D_INS_D]}")
MD = summarise(run_mocks(worker_d, D_INS_D, N_D, 900000))


def mock_table(M, title, keys):
    note("")
    note(f"### {title}")
    note("")
    note("| pipeline | D_in | mean recovered (along injection) | bias vector size | mean pull | pull width | 68% coverage | transfer T |")
    note("|---|---|---|---|---|---|---|---|")
    for key in keys:
        if key not in M:
            continue
        for D_in, v in sorted(M[key].items()):
            T = "" if v["T"] is None else f"{v['T']:.2f}"
            note(f"| {key} | {f3(D_in)} | {f3(v['mean_par'])} +- {f3(v['se_par'])} | "
                 f"{f3(v['bias_mag'])} +- {f3(v['bias_mag_se'])} | {v['mean_pull']:+.2f} | "
                 f"{v['pull_width']:.2f} | {v['coverage']:.2f} | {T} |")
            say(f"  {key:3s} D_in {f3(D_in):>5s}: recovered {f3(v['mean_par']):>6s}, bias {f3(v['bias_mag'])}"
                f" +- {f3(v['bias_mag_se'])}, pull {v['mean_pull']:+.2f}, cover {v['coverage']:.2f}, T {T}")


note("")
note("## 3-4. Fake skies (known dipole)")
mock_table(MQ, "Quaia footprint, truth = published selection function", ["P", "A", "J"] + LEVELS)
mock_table(MD, "DR4 footprint, truth = flexible fit to DR4 counts", LEVELS)

# ============================== 5. decisions ===========================================
say("\n5  DECISIONS")
note("")
note("## 5. Decisions (pre-registered rules)")
note("")
Ts = [MQ["A"][d]["T"] for d in D_INS_Q if d > 0]
Tses = [MQ["A"][d]["se_par"] / d for d in D_INS_Q if d > 0]
T_A = float(np.mean(Ts))
T_A_se = float(np.sqrt(np.sum(np.square(Tses))) / len(Tses))
absorb = T_A < 0.80
say(f"  absorption: T_A = {T_A:.2f} +- {T_A_se:.2f} -> {'ABSORBS' if absorb else 'no meaningful absorption'}")
note(f"- Absorption: pipeline A keeps T_A = {T_A:.2f} +- {T_A_se:.2f} of an injected dipole "
     f"(rule: < 0.80 means absorption) -> **{'a no-dipole selection function absorbs part of the dipole' if absorb else 'no meaningful absorption'}**.")


def passes(M, lv):
    return all(abs(v["mean_pull"]) <= 0.3 and 0.60 <= v["coverage"] <= 0.76 for v in M[lv].values())


nb = MQ["L1"][0.0]
rigid = (nb["bias_mag"] > 3 * nb["bias_mag_se"] and nb["bias_mag"] > 2e-3) or not passes(MQ, "L1")
say(f"  rigidity: L1 null bias {f3(nb['bias_mag'])} +- {f3(nb['bias_mag_se'])}, passes pull/coverage: {passes(MQ, 'L1')} -> {'TOO RIGID' if rigid else 'not too rigid'}")
note(f"- Rigidity: on Quaia null skies L1 has a bias of {f3(nb['bias_mag'])} +- {f3(nb['bias_mag_se'])} "
     f"x 10^-3 and {'passes' if passes(MQ, 'L1') else 'fails'} the pull/coverage test -> "
     f"**{'L1 is too rigid' if rigid else 'L1 is not too rigid by this test'}**.")


def headline(data, M):
    for i, lv in enumerate(LEVELS):
        if not passes(M, lv):
            continue
        if i + 1 < len(LEVELS):
            nxt = data[LEVELS[i + 1]]
            if abs(nxt["D"] - data[lv]["D"]) < data[lv]["sD_phi"]:
                return lv, ""
        else:
            return lv, "no next level to check a plateau"
    return "L4", "FLAG: no level both passes the fake-sky test and plateaus"


hq, fq = headline(qd, MQ)
hd, fd = headline(dr, MD)
say(f"  headline: Quaia {hq} {fq}; DR4 {hd} {fd}")
note(f"- Headline model: Quaia **{hq}**{' (' + fq + ')' if fq else ''}; DR4 **{hd}**{' (' + fd + ')' if fd else ''}. "
     "Rule: lowest level that passes its fake-sky test and changes D by less than 1 sigma at the next level.")
for name, M, data in [("Quaia", MQ, qd), ("DR4", MD, dr)]:
    row = ", ".join(f"{lv} {'pass' if passes(M, lv) else 'fail'} (D {f3(data[lv]['D'])})" for lv in LEVELS)
    note(f"  - {name}: {row}")

D_cal = qd["SF"]["D"] / T_A
s_cal = qd["SF"]["sD_phi"] / T_A
zv1 = abs(qd[hq]["D"] - D_cal) / np.hypot(qd[hq]["sD_phi"], s_cal)
v1 = zv1 <= 1.5
say(f"  new V1: Quaia {hq} D = {pm(qd[hq])} vs D_SF/T_A = {f3(D_cal)} +- {f3(s_cal)} -> {zv1:.2f} sigma {'PASS' if v1 else 'FAIL'}")
note(f"- New V1: Quaia {hq} gives {pm(qd[hq])}; published selection function corrected for absorption "
     f"gives {f3(D_cal)} +- {f3(s_cal)}; difference {zv1:.2f} sigma (pass if <= 1.5) -> **{'PASS' if v1 else 'FAIL'}**.")

r = dr[hd]
D, s = r["D"], r["sD_phi"]
if D <= DKIN_D[1.5] + 2 * s:
    reading = "EXCESS REMOVED"
elif D >= 2 * DKIN_D[1.0] and D - 2 * DKIN_D[1.0] >= 3 * s:
    reading = "EXCESS PERSISTS"
else:
    reading = "INCONCLUSIVE"
say(f"  DR4 reading ({hd}): D = {pm(r)} vs D_kin {f3(DKIN_D[1.0])} -> {reading}"
    + ("" if v1 else "  (flagged: new V1 failed)"))
note(f"- **DR4 reading ({hd}, |b|>40): D = {pm(r)} x 10^-3 vs D_kin = {f3(DKIN_D[1.0])} "
     f"(band {f3(DKIN_D[0.5])}-{f3(DKIN_D[1.5])}) -> {reading}**" + ("" if v1 else " (flagged: new V1 failed)")
     + ". Provisional until clustered mocks (week 3).")
RES["decisions"] = {"T_A": T_A, "T_A_se": T_A_se, "absorb": bool(absorb), "rigid_L1": bool(rigid),
                    "headline_quaia": hq, "headline_dr4": hd, "flags": [fq, fd], "V1_new_z": float(zv1),
                    "V1_new_pass": bool(v1), "D_cal_quaia": D_cal, "dr4_reading": reading,
                    "dr4_D": D, "dr4_sD": s}

# ============================ 6. supporting tests ======================================
say("\n6  SUPPORTING TESTS")
note("")
note("## 6. Supporting tests (not used for the headline)")
note("")
note("### Clean-sky subsets (D x 10^3: no cleaning / L1 / headline)")
note("")
note("| subset | Quaia | DR4 |")
note("|---|---|---|")
dust = TPL["dust"]
subsets = {"|b|>50": geo_mask(50), "|b|>60": geo_mask(60),
           "|b|>40 and E(B-V)<0.025": KEEP & (dust < 0.025),
           "|b|>40, Magellanic discs x2": geo_mask(BCUT, mc_scale=2.0)}
RES["clean_sky"] = {}
for nm, m in subsets.items():
    cells = []
    for C, spec, h in [(CQ, QUAIA_SPEC, hq), (CD, DR4_SPEC, hd)]:
        vals = []
        for lv in ["L0", "L1", h]:
            X, k = design(TPL, spec, m, lv)
            vals.append(fit(C, k, X))
        cells.append(" / ".join(pm(v) for v in vals))
        RES["clean_sky"].setdefault(nm, []).append([[v["D"], v["sD_phi"]] for v in vals])
    say(f"  {nm:28s} Quaia {cells[0]}   DR4 {cells[1]}")
    note(f"| {nm} ({int(m.sum())} cells) | {cells[0]} | {cells[1]} |")

note("")
note("### Magnitude limits (D / D_kin(alpha=1): no cleaning / L1 / headline)")
note("")
note("| limit | Quaia x | Quaia | DR4 x | DR4 |")
note("|---|---|---|---|---|")
RES["mag"] = {}
for gl in GLIMS:
    row = []
    for pix, g, b, spec, h in [(q_pix, q_g, q_b, QUAIA_SPEC, hq), (d_pix, d_g, d_b, DR4_SPEC, hd)]:
        C = counts_for(pix, g, gl)
        x = count_slope_x(g[np.abs(b) > 30], gl)
        dk = (2 + x * 2.0) * BETA
        vals = []
        for lv in ["L0", "L1", h]:
            X, k = design(TPL, spec, KEEP, lv)
            vals.append(fit(C, k, X))
        row.append((x, " / ".join(f"{v['D'] / dk:.1f}" for v in vals)))
        RES["mag"].setdefault(str(gl), []).append({"x": x, "ratios": [v["D"] / dk for v in vals]})
    say(f"  G<{gl}: Quaia x {row[0][0]:.2f} ratios {row[0][1]};  DR4 x {row[1][0]:.2f} ratios {row[1][1]}")
    note(f"| G < {gl} | {row[0][0]:.2f} | {row[0][1]} | {row[1][0]:.2f} | {row[1][1]} |")

note("")
note("### Extra terms added to the headline model (D x 10^3)")
note("")
note("| added term | Quaia | DR4 |")
note("|---|---|---|")
_ld = template_values(TPL, "dust", "log")
_ok = KEEP & np.isfinite(_ld)
z_dust = (_ld - _ld[_ok].mean()) / _ld[_ok].std()       # centred, so dust x n is not ~ n itself
extras = {"|ecliptic latitude|": [np.abs(ECL_LAT)],
          "dust slope varying as a dipole (dust x n)": [z_dust * PIXVEC[:, i] for i in range(3)]}
RES["extras"] = {}
for nm, ex in extras.items():
    vals = []
    for C, spec, h in [(CQ, QUAIA_SPEC, hq), (CD, DR4_SPEC, hd)]:
        X, k = design(TPL, spec, KEEP, h, extra=ex)
        vals.append(fit(C, k, X))
    RES["extras"][nm] = [[v["D"], v["sD_phi"]] for v in vals]
    say(f"  + {nm:42s} Quaia {pm(vals[0])}   DR4 {pm(vals[1])}")
    note(f"| {nm} | {pm(vals[0])} | {pm(vals[1])} |")
X, k = design(TPL, DR4_SPEC, KEEP, hd, extra=[np.sign(GAL_B)])
ns = fit(CD, k, X)
say(f"  DR4 + north/south step (diagnostic only): {pm(ns)}")
note(f"| north/south step (DR4 diagnostic only) | - | {pm(ns)} |")

# residual diagnostics
fig, axes = plt.subplots(2, 5, figsize=(16, 6), sharey=True)
note("")
note("### Residual diagnostics (binned counts / model; chi^2 for 10 bins)")
note("")
RES["residuals"] = {}
for row, (C, spec, data, h, label) in enumerate([(CQ, QUAIA_SPEC, qd, hq, "Quaia"),
                                                 (CD, DR4_SPEC, dr, hd, "DR4")]):
    for lv, mk in [("L1", "o"), (h, "s")]:
        X, k = DES_Q[lv] if label == "Quaia" else DES_D[lv]
        rt = residual_table(TPL, spec, k, C, data[lv]["lam"])
        chis = ", ".join(f"{nm} {v['chi2']:.0f}" for nm, v in rt.items())
        note(f"- {label} {lv}: {chis}")
        RES["residuals"][f"{label}_{lv}"] = {nm: v["chi2"] for nm, v in rt.items()}
        for j, (nm, v) in enumerate(rt.items()):
            ax = axes[row, j]
            ax.errorbar(v["x"], v["ratio"], v["err"], fmt=mk, ms=4, capsize=2, label=lv)
            ax.axhline(1, color="0.5", lw=0.8)
            ax.set_title(f"{label}: {nm}", fontsize=9)
    axes[row, 0].legend(fontsize=8)
for ax in axes.flat:
    if not ax.has_data():
        ax.set_visible(False)
axes[0, 0].set_ylabel("counts / model")
axes[1, 0].set_ylabel("counts / model")
fig.tight_layout()
fig.savefig("fig_residuals.png", dpi=110)

# ================================== figures ============================================
fig, ax = plt.subplots(1, 2, figsize=(12, 4.3))
order = ["L0"] + LEVELS + ["J"]
for a, data, dk, title, extra in [(ax[0], qd, DKIN_Q, "Quaia (DR3)", ["SF", "A"]),
                                  (ax[1], dr, DKIN_D, "DR4 CRF (amplitude only)", ["A"])]:
    xs = np.arange(len(order))
    a.errorbar(xs, [1e3 * data[k]["D"] for k in order], [1e3 * data[k]["sD_phi"] for k in order],
               fmt="o", capsize=3, label="joint fits (cleaning ladder)")
    for j, k in enumerate(extra):
        a.errorbar([len(order) + j], [1e3 * data[k]["D"]], [1e3 * data[k]["sD_phi"]], fmt="s",
                   capsize=3, color="C1" if k == "SF" else "C3", label={"SF": "published selection fn",
                                                                         "A": "no-dipole flexible selection fn"}[k])
    a.set_xticks(list(range(len(order) + len(extra))))
    a.set_xticklabels(order + extra)
    a.axhspan(1e3 * dk[0.5], 1e3 * dk[1.5], color="0.85", label="expected from our motion")
    others = [1e3 * (data[k]["D"] + data[k]["sD_phi"]) for k in order[1:] + extra]
    top = max(others) * 1.6
    if 1e3 * data["L0"]["D"] > top:
        a.set_ylim(0, top)
        a.annotate(f"L0 = {1e3 * data['L0']['D']:.0f} (off scale)", (0, top * 0.93), ha="left", fontsize=8)
    a.set_ylabel("D x 10^3 (|b| > 40)")
    a.set_title(title)
    a.legend(fontsize=8)
fig.tight_layout()
fig.savefig("fig_ladder.png", dpi=120)

fig, ax = plt.subplots(figsize=(6, 4.3))
for key, mk in [("P", "o"), ("A", "s"), ("L1", "^"), ("L4", "v")]:
    xs = sorted(MQ[key])
    ax.errorbar(np.array(xs) * 1e3, [1e3 * MQ[key][x]["mean_par"] for x in xs],
                [1e3 * MQ[key][x]["se_par"] * np.sqrt(MQ[key][x]["n"]) for x in xs],
                fmt=mk, capsize=3, label={"P": "published selection fn (truth)", "A": "A: no-dipole flexible",
                                          "L1": "L1 linear joint", "L4": "L4 flexible joint"}[key])
lim = [0, 1e3 * max(D_INS_Q) * 1.15]
ax.plot(lim, lim, color="0.5", lw=0.8)
ax.set_xlabel("injected D x 10^3")
ax.set_ylabel("recovered component x 10^3 (mean, spread)")
ax.set_title("Quaia fake skies")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig("fig_mocks.png", dpi=120)


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating, np.integer, np.bool_)):
        return o.item()
    return o


RES["quaia_data"] = {k: {"D": v["D"], "sD_phi": v["sD_phi"], "Dpar": v["Dpar"], "phi": v["phi"]} for k, v in qd.items()}
RES["dr4_data"] = {k: {"D": v["D"], "sD_phi": v["sD_phi"], "phi": v["phi"],
                       "blinded_lb": vec_to_lb(R_BLIND @ v["d"])} for k, v in dr.items()}
RES["mocks_quaia"], RES["mocks_dr4"] = MQ, MD
RES["logS_exponent"] = expo
with open("results_week2_tests.json", "w") as f:
    json.dump(clean(RES), f, indent=1)
with open("results_week2_tests.md", "w") as f:
    f.write("\n".join(LINES) + "\n")
say("\nWrote results_week2_tests.md, results_week2_tests.json, fig_ladder.png, fig_mocks.png, fig_residuals.png")
