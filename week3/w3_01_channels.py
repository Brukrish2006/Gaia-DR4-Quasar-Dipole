"""WEEK 3 - where in the DR4 sample does the excess live?

Follows PREREG_week3_channels.md (git tag prereg-week3), written before this was run.
Splits the DR4 reference-frame (CRF) quasars, G < 20, two ways:
  by Gaia-internal confirmation: core (colour AND variability) / partial (one) / crf_only (neither)
  by overlap with Quaia (DR3):   in_quaia / not_in_quaia (0.5 arcsec match to Quaia G < 20.5)
Each subset gets the week-2 headline cleaning (L4) fitted jointly with the dipole, errors
from a delete-one jackknife over sky regions, and its own expected value D_kin.

Run (background, a few minutes on 20 cores):
    nohup ~/venvs/dipole/bin/python w3_01_channels.py > channels_run.log 2>&1 &
Out: results_week3.md, results_week3.json, fig_week3_subsets.png
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import glob
import json
import time
import urllib.request
import multiprocessing as mp
import numpy as np
import healpy as hp
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import chi2 as chi2dist
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join("..", "week2"))
from dipolefit import NPIX, GAL_B, BETA, geo_mask, vec_to_lb, design, fit, count_slope_x  # noqa: E402

# ----------------------------- CONFIG (as pre-registered) ---------------------------
W1 = os.path.join("..", "week1")
DR4_GLOB = os.path.join(W1, "data", "dr4", "chunk_*.csv.gz")
QUAIA205 = os.path.join(W1, "data", "quaia", "quaia_G20.5.fits")
QUAIA205_URL = "https://zenodo.org/records/10403370/files/quaia_G20.5.fits?download=1"
TPL = dict(np.load(os.path.join("..", "week2", "data", "templates_eq_nside64.npz")))
assert str(TPL.get("frame")) == "C"
BLIND = np.load(os.path.join(W1, ".blind_key.npy"))
SPEC = [("dust", "log"), ("stars", "log"), ("scan_transits", "log")]
LEVEL = "L4"
BCUTS = [40, 30]
GLIM = 20.0
GLIMS = [19.0, 19.5, 20.0]
MATCH_ARCSEC = 0.5
JK_NSIDE = int(os.environ.get("W3_JK_NSIDE", 4))      # 4 as pre-registered; smaller only for code tests
NPROC = min(20, os.cpu_count() or 1)
P_SPLIT = 0.01
MIN_N = 5000                # subsets smaller than this at |b|>40 are not fitted
# -------------------------------------------------------------------------------------
LINES, RES = [], {}


def say(s=""):
    print(s, flush=True)


def note(s=""):
    LINES.append(s)


def unitvec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


# ================================ data ================================================
if not os.path.exists(QUAIA205):
    say("downloading Quaia G < 20.5 ...")
    with urllib.request.urlopen(QUAIA205_URL, timeout=300) as r, open(QUAIA205 + ".part", "wb") as f:
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            f.write(b)
    os.replace(QUAIA205 + ".part", QUAIA205)

cols = ["ra", "dec", "b", "phot_g_mean_mag", "gaia_crf_source", "classlabel_dsc_joint", "vari_best_class_name"]
d = pd.concat([pd.read_csv(f, usecols=cols) for f in sorted(glob.glob(DR4_GLOB))], ignore_index=True)
d = d[d.gaia_crf_source.astype(str).str.lower().isin(["true", "1", "t"])].reset_index(drop=True)
g = d.phot_g_mean_mag.values
dsc = (d.classlabel_dsc_joint.astype(str) == "quasar").values
var = d.vari_best_class_name.astype(str).str.upper().isin(["AGN"]).values

from astropy.io import fits
with fits.open(QUAIA205, memmap=True) as h:
    t = h[1].data
    tree = cKDTree(unitvec(np.asarray(t["ra"], float), np.asarray(t["dec"], float)))
dist, _ = tree.query(unitvec(d.ra.values, d.dec.values), k=1, distance_upper_bound=np.radians(MATCH_ARCSEC / 3600) * 1.0001)
inq = np.isfinite(dist)

pix = hp.ang2pix(64, d.ra.values, d.dec.values, lonlat=True)
bgal = GAL_B[pix]
SUBSETS = {"all CRF": np.ones(len(d), bool),
           "core": dsc & var, "partial": dsc ^ var, "crf_only": ~dsc & ~var,
           "in_quaia": inq, "not_in_quaia": ~inq}
SPLITS = [("core", "crf_only"), ("core", "partial"), ("in_quaia", "not_in_quaia")]
say(f"DR4 CRF sources: {len(d):,}; matched to Quaia G<20.5: {int(inq.sum()):,}")

# jackknife regions (equatorial NSIDE 4) and designs per mask
REG = hp.ang2pix(JK_NSIDE, *hp.pix2ang(64, np.arange(NPIX)))
DES = {bc: design(TPL, SPEC, geo_mask(bc), LEVEL) for bc in BCUTS}


def counts_of(mask_src, glim):
    return np.bincount(pix[mask_src & (g < glim)], minlength=NPIX).astype(float)


COUNTS = {nm: counts_of(m, GLIM) for nm, m in SUBSETS.items()}
VALID = [nm for nm in SUBSETS if COUNTS[nm][DES[40][1]].sum() >= MIN_N]
for nm in SUBSETS:
    if nm not in VALID:
        say(f"  {nm}: fewer than {MIN_N} sources at |b|>40 -> not fitted")


def jk_worker(args):
    nm, bc, r = args
    X, k = DES[bc]
    kk = k & (REG != r)
    return nm, bc, r, fit(COUNTS[nm], kk, X)["d"]


def jackknife(names, bcuts):
    jobs = []
    for bc in bcuts:
        regs = np.unique(REG[DES[bc][1]])
        jobs += [(nm, bc, int(r)) for nm in names for r in regs]
    with mp.get_context("fork").Pool(NPROC) as pool:
        out = pool.map(jk_worker, jobs, chunksize=4)
    res = {}
    for nm, bc, r, dv in out:
        res.setdefault((nm, bc), {})[r] = np.asarray(dv)
    return res


def jk_cov(dvs):
    arr = np.array(list(dvs.values()))
    n = len(arr)
    m = arr.mean(0)
    return (n - 1) / n * (arr - m).T @ (arr - m), n


t0 = time.time()
say("fitting subsets and jackknife ...")
JK = jackknife(VALID, BCUTS)
say(f"  done in {time.time() - t0:.0f} s")

# ============================== subset dipoles ========================================
note("# Week 3: where in the DR4 sample does the excess live?")
note("")
note("Pre-registered in PREREG_week3_channels.md (tag prereg-week3). DR4 CRF, G < 20, L4 cleaning. "
     "D in 10^-3; sigma_jk from a delete-one jackknife over sky regions; sigma_P quasi-Poisson. "
     "Directions blinded.")
note("")
note(f"Matched to Quaia (G<20.5, {MATCH_ARCSEC}\"): {int(inq.sum()):,} of {len(d):,} DR4 CRF sources.")
note("")
note("| subset | mask | sources | x | D_kin | D | sigma_jk | sigma_P | D / D_kin | blinded (l, b) |")
note("|---|---|---|---|---|---|---|---|---|---|")
FIT = {}
for nm, m in SUBSETS.items():
    if nm not in VALID:
        note(f"| {nm} | - | {int(COUNTS[nm][DES[40][1]].sum()):,} at |b|>40 | - | - | too few to fit | | | | |")
        continue
    x = count_slope_x(g[m & (np.abs(bgal) > 30)], GLIM)
    dk = (2 + x * 2.0) * BETA
    for bc in BCUTS:
        X, k = DES[bc]
        r = fit(COUNTS[nm], k, X)
        C, nreg = jk_cov(JK[(nm, bc)])
        u = r["d"] / r["D"]
        s_jk = float(np.sqrt(u @ C @ u))
        lb = vec_to_lb(BLIND @ r["d"])
        FIT[(nm, bc)] = {"d": r["d"], "D": r["D"], "s_jk": s_jk, "s_P": r["sD_phi"], "C": C,
                         "x": x, "dkin": dk, "nsrc": r["nsrc"], "nreg": nreg}
        say(f"  {nm:13s} |b|>{bc}: N {r['nsrc']:8,d}  x {x:.2f}  D {1e3 * r['D']:5.1f} +- {1e3 * s_jk:.1f} (jk) "
            f"/ {1e3 * r['sD_phi']:.1f} (P)  D/D_kin {r['D'] / dk:4.1f}  blinded ({lb[0]:5.1f},{lb[1]:5.1f})")
        note(f"| {nm} | {bc} | {r['nsrc']:,} | {x:.2f} | {1e3 * dk:.1f} | {1e3 * r['D']:.1f} | {1e3 * s_jk:.1f} | "
             f"{1e3 * r['sD_phi']:.1f} | {r['D'] / dk:.1f} | {lb[0]:.0f}, {lb[1]:.0f} |")

# ============================== split tests ===========================================
note("")
note("## Do the two halves of each split agree? (chi^2, 3 dof, jackknife of the difference)")
note("")
note("| split | mask | |delta d| x 10^3 | chi^2 | p | verdict |")
note("|---|---|---|---|---|---|")
SPL = {}
for a, b in SPLITS:
    if a not in VALID or b not in VALID:
        note(f"| {a} vs {b} | - | - | - | - | not tested (a subset is too small) |")
        continue
    for bc in BCUTS:
        dd = FIT[(a, bc)]["d"] - FIT[(b, bc)]["d"]
        common = sorted(set(JK[(a, bc)]) & set(JK[(b, bc)]))
        diffs = {r: JK[(a, bc)][r] - JK[(b, bc)][r] for r in common}
        C, _ = jk_cov(diffs)
        c2 = float(dd @ np.linalg.solve(C, dd))
        p = float(chi2dist.sf(c2, 3))
        verdict = "differ" if p < P_SPLIT else "consistent"
        SPL[(a, b, bc)] = {"chi2": c2, "p": p, "dmag": float(np.linalg.norm(dd))}
        say(f"  {a} vs {b} |b|>{bc}: |dd| {1e3 * np.linalg.norm(dd):.1f}, chi2 {c2:.1f}, p {p:.3g} -> {verdict}")
        note(f"| {a} vs {b} | {bc} | {1e3 * np.linalg.norm(dd):.1f} | {c2:.1f} | {p:.3g} | {verdict} |")

# ============================== faint-end test ========================================
note("")
note("## Faint-end test: D / D_kin at |b| > 40 (own x at each limit)")
note("")
note("| limit | core | in_quaia | not_in_quaia |")
note("|---|---|---|---|")
FAINT = {}
X40, k40 = DES[40]
for gl in GLIMS:
    row = []
    for nm in ["core", "in_quaia", "not_in_quaia"]:
        if nm not in VALID:
            row.append("-")
            continue
        m = SUBSETS[nm]
        x = count_slope_x(g[m & (np.abs(bgal) > 30)], gl)
        dk = (2 + x * 2.0) * BETA
        r = fit(counts_of(m, gl), k40, X40)
        FAINT.setdefault(nm, []).append([gl, r["D"] / dk, r["sD_phi"] / dk])
        row.append(f"{r['D'] / dk:.1f} +- {r['sD_phi'] / dk:.1f}")
    say(f"  G<{gl}: core {row[0]}, in_quaia {row[1]}, not_in_quaia {row[2]}  (Poisson errors)")
    note(f"| G < {gl} | {row[0]} | {row[1]} | {row[2]} |")
note("")
note("(Faint-end errors are quasi-Poisson only.)")

# ============================== decision ==============================================
c = FIT[("core", 40)]
ratio = c["D"] / c["dkin"]
split_differs = any(SPL[(a, b, 40)]["p"] < P_SPLIT for a, b in [("core", "crf_only"), ("in_quaia", "not_in_quaia")]
                    if (a, b, 40) in SPL)
if ratio <= 2.5 and split_differs:
    verdict = "H_sel SUPPORTED: the Gaia-confirmed core is Quaia-like and the excess sits in another part of the sample"
elif c["D"] >= 4 * c["dkin"] and c["D"] - 2.5 * c["dkin"] >= 3 * c["s_jk"]:
    verdict = "EXCESS IN THE GAIA-CONFIRMED CORE: H_sel does not explain it"
else:
    verdict = "INCONCLUSIVE"
say(f"\nDECISION (|b|>40): core D/D_kin = {ratio:.1f} (D {1e3 * c['D']:.1f} +- {1e3 * c['s_jk']:.1f} jk); "
    f"a split differs: {split_differs} -> {verdict}")
note("")
note("## Decision (pre-registered rule, |b| > 40)")
note("")
note(f"Core: D = {1e3 * c['D']:.1f} +- {1e3 * c['s_jk']:.1f} (jackknife), D_kin = {1e3 * c['dkin']:.1f}, "
     f"D/D_kin = {ratio:.1f}. A split differs at p < {P_SPLIT}: {split_differs}.")
note("")
note(f"**{verdict}**")

# ================================ figure ===============================================
fig, ax = plt.subplots(1, 2, figsize=(12, 4.3))
names = list(VALID)
for j, bc in enumerate(BCUTS):
    xs = np.arange(len(names)) + (j - 0.5) * 0.25
    ax[0].errorbar(xs, [FIT[(n, bc)]["D"] / FIT[(n, bc)]["dkin"] for n in names],
                   [FIT[(n, bc)]["s_jk"] / FIT[(n, bc)]["dkin"] for n in names], fmt="o", capsize=3,
                   label=f"|b| > {bc}")
ax[0].axhline(1, color="0.5", lw=0.8)
ax[0].axhspan(0, 2.5, color="0.93", zorder=0)
ax[0].set_xticks(range(len(names)))
ax[0].set_xticklabels(names, rotation=20)
ax[0].set_ylabel("D / D_kin  (jackknife errors)")
ax[0].set_title("DR4 CRF subsets, L4 cleaning")
ax[0].legend(fontsize=8)
for nm, mk in [("core", "o"), ("in_quaia", "s"), ("not_in_quaia", "^")]:
    if nm not in FAINT:
        continue
    a = np.array(FAINT[nm])
    ax[1].errorbar(a[:, 0], a[:, 1], a[:, 2], fmt=mk + "-", capsize=3, label=nm)
ax[1].axhline(1, color="0.5", lw=0.8)
ax[1].set_xlabel("magnitude limit G <")
ax[1].set_ylabel("D / D_kin (|b| > 40, Poisson errors)")
ax[1].set_title("Faint-end test")
ax[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig("fig_week3_subsets.png", dpi=120)

RES = {"fits": {f"{k[0]}|{k[1]}": {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv)
                                   for kk, vv in v.items() if kk != "d"} for k, v in FIT.items()},
       "splits": {f"{a}|{b}|{bc}": v for (a, b, bc), v in SPL.items()},
       "faint": FAINT, "verdict": verdict, "core_ratio": ratio, "n_matched": int(inq.sum())}
with open("results_week3.json", "w") as f:
    json.dump(RES, f, indent=1, default=float)
with open("results_week3.md", "w") as f:
    f.write("\n".join(LINES) + "\n")
say("Wrote results_week3.md, results_week3.json, fig_week3_subsets.png")
