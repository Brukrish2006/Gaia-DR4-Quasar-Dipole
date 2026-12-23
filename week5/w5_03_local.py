"""WEEK 5, STEP 3 - do the not-in-Quaia sources trace nearby cosmic structure? (PREREG part C)

C1  redshifts from Gaia's galaxy classifier (redshift_ugc) for CRF sources that are also
    Gaia galaxy candidates: not-in-Quaia vs in-Quaia
C2  correlation between cleaned residual maps (counts / model - 1) of each sample and of a
    tracer of galaxies (Gaia DR4 galaxy candidates, prob > 0.9, CRF sources removed);
    null distribution from 200 rotations of the tracer about the Galactic pole
C3  strength of large-scale clustering (l = 2-40): not-in-Quaia / in-Quaia
All maps: equatorial NSIDE 16, the same cleaning (dust, stars, scan coverage: B-splines +
pairwise products, plus a dipole, Poisson), |b| > 30, Magellanic discs masked. (The
tracer is only available at NSIDE 16, so all three maps are cleaned at NSIDE 16.)
No dipole directions are computed or printed.

Run:  ~/venvs/dipole/bin/python w5_03_local.py
Out:  results_week5_local.md, results_week5_local.json, fig_week5_local.png
"""
import os
import sys
import json
import numpy as np
import healpy as hp
import pandas as pd
from scipy.optimize import minimize
from scipy.interpolate import BSpline
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join("..", "week2"))
from dipolefit import template_values, MC_DISCS, R_CG  # noqa: E402

NS = 16
NP = hp.nside2npix(NS)
TPL = dict(np.load(os.path.join("..", "week2", "data", "templates_eq_nside64.npz")))
SPEC = [("dust", "log"), ("stars", "log"), ("scan_transits", "log")]
BCUT = 30
PROB = 0.9
N_ROT = 200
rng = np.random.default_rng(2028)
VEC = np.array(hp.pix2vec(NS, np.arange(NP))).T
GB = np.degrees(np.arcsin(np.clip((VEC @ R_CG.T)[:, 2], -1, 1)))


def say(s=""):
    print(s, flush=True)


# ------------------------------ mask and templates at NSIDE 16 -------------------------
keep = np.abs(GB) > BCUT
for l0, b0, r in MC_DISCS:
    keep[hp.query_disc(NS, R_CG.T @ np.array(hp.ang2vec(l0, b0, lonlat=True)), np.radians(r))] = False
T16 = []
for nm, kd in SPEC:
    v = template_values(TPL, nm, kd)
    v16 = hp.ud_grade(np.where(np.isfinite(v), v, hp.UNSEEN), NS, order_in="RING")   # mean of the 16 sub-cells
    v16 = np.where(v16 == hp.UNSEEN, np.nan, v16)
    keep &= np.isfinite(v16)
    T16.append(v16)


def zs(v):
    return (v - v[keep].mean()) / v[keep].std()


def bcols(z):
    lo, hi = z[keep].min(), z[keep].max()
    inner = np.quantile(z[keep], [0.2, 0.4, 0.6, 0.8])
    t = np.r_[[lo] * 4, inner, [hi] * 4]
    zc = np.clip(np.where(np.isfinite(z), z, lo), lo, hi - 1e-9 * (hi - lo))
    B = BSpline.design_matrix(zc, t, 3).toarray()
    return [B[:, j] for j in range(1, B.shape[1])]


Z = [zs(v) for v in T16]
cols = []
for z in Z:
    cols += bcols(z)
for i in range(len(Z)):
    for j in range(i + 1, len(Z)):
        cols.append(Z[i] * Z[j])
X = np.column_stack([zs(c) for c in cols])


def model(counts):
    """Poisson fit: exp(a + X c) (1 + d . n); returns the fitted rate in every kept cell."""
    N = counts[keep]
    Xk, n = X[keep], VEC[keep]
    K = Xk.shape[1]

    def parts(p):
        return np.exp(p[0] + Xk @ p[1:1 + K]), 1 + n @ p[1 + K:]

    def nll(p):
        g, f = parts(p)
        if np.any(f <= 0):
            return 1e30
        lam = g * f
        return np.sum(lam - N * np.log(lam))

    def grad(p):
        g, f = parts(p)
        lam = g * f
        r = 1 - N / lam
        return np.concatenate([[np.sum(r * lam)], Xk.T @ (r * lam), n.T @ (r * g)])

    p0 = np.concatenate([[np.log(max(N.mean(), 1e-3))], np.zeros(K + 3)])
    p = minimize(nll, p0, jac=grad, method="BFGS", options={"gtol": 1e-7, "maxiter": 20000}).x
    g, f = parts(p)
    lam = np.zeros(NP)
    lam[keep] = g * f
    return lam


def residual(counts):
    lam = model(counts)
    r = np.zeros(NP)
    r[keep] = counts[keep] / lam[keep] - 1
    return r, lam


# ---------------------------------- samples -------------------------------------------
d = pd.read_csv(os.path.join("..", "week4", "data", "dr4_crf_matched.csv.gz"),
                usecols=["source_id", "ra", "dec", "b", "phot_g_mean_mag", "in_quaia"])
d = d[d.phot_g_mean_mag < 20.0]
inq = d.in_quaia.astype(bool).values
pix = hp.ang2pix(NS, d.ra.values, d.dec.values, lonlat=True)
C_in = np.bincount(pix[inq], minlength=NP).astype(float)
C_out = np.bincount(pix[~inq], minlength=NP).astype(float)

gal_nest = np.load(os.path.join("data", "galaxy_counts_nside16_nest.npy"))
ov = pd.read_csv(os.path.join("data", "crf_in_galaxy_candidates.csv.gz")).drop_duplicates("source_id")
ov_hi = ov[pd.to_numeric(ov.classprob_dsc_combmod_galaxy, errors="coerce") > PROB]
ov_nest = (ov_hi.source_id.astype(np.int64).values // (2 ** 35 * 4 ** 8)).astype(int)
gal_nest = gal_nest - np.bincount(ov_nest, minlength=NP)
C_gal = np.zeros(NP)
C_gal[hp.nest2ring(NS, np.arange(NP))] = gal_nest
say(f"cells kept: {int(keep.sum())}; sources in kept cells: in Quaia {int(C_in[keep].sum()):,}, "
    f"not in Quaia {int(C_out[keep].sum()):,}, galaxy tracer {int(C_gal[keep].sum()):,} "
    f"(after removing {len(ov_hi):,} CRF overlaps)")

# ---------------------------------- C1: redshifts --------------------------------------
ov["z"] = pd.to_numeric(ov.redshift_ugc, errors="coerce")
dd = d.merge(ov[["source_id", "z"]], on="source_id", how="left")
dd = dd[dd.b.abs() > BCUT]
c1 = {}
for nm, sel in [("in Quaia", dd.in_quaia.astype(bool)), ("not in Quaia", ~dd.in_quaia.astype(bool))]:
    s = dd[sel]
    z = s.z.dropna()
    c1[nm] = {"n": len(s), "in_galaxy_candidates_with_z": len(z), "share_with_z": len(z) / max(len(s), 1),
              "median_z": float(z.median()) if len(z) else float("nan"),
              "share_z_lt_0p3": float((z < 0.3).mean()) if len(z) else float("nan")}
    say(f"C1 {nm:13s}: {len(s):,} sources, {len(z):,} ({100 * len(z) / max(len(s), 1):.1f}%) have a galaxy redshift; "
        f"median z {c1[nm]['median_z']:.3f}; share z<0.3 {c1[nm]['share_z_lt_0p3']:.2f}")

# --------------------------------- C2: correlation -------------------------------------
r_in, lam_in = residual(C_in)
r_out, lam_out = residual(C_out)
r_gal, lam_gal = residual(C_gal)
Rg = hp.Rotator(coord=["C", "G"])
Rc = hp.Rotator(coord=["G", "C"])
gal_frame = Rg.rotate_map_pixel(r_gal)


def tracer_rotated(phi_deg):
    m = hp.Rotator(rot=[phi_deg, 0, 0]).rotate_map_pixel(gal_frame) if phi_deg else gal_frame
    return Rc.rotate_map_pixel(m)


def corr(a, b):
    return float(np.corrcoef(a[keep], b[keep])[0, 1])


base = tracer_rotated(0.0)                                  # same smoothing as the null
r_obs = {"in Quaia": corr(r_in, base), "not in Quaia": corr(r_out, base)}
null = {"in Quaia": [], "not in Quaia": []}
for phi in rng.uniform(30, 330, N_ROT):
    tr = tracer_rotated(phi)
    null["in Quaia"].append(corr(r_in, tr))
    null["not in Quaia"].append(corr(r_out, tr))
c2 = {}
for nm in r_obs:
    nl = np.array(null[nm])
    p = float((np.sum(np.abs(nl) >= abs(r_obs[nm])) + 1) / (len(nl) + 1))
    c2[nm] = {"r": r_obs[nm], "null_mean": float(nl.mean()), "null_sd": float(nl.std()), "p": p}
    say(f"C2 {nm:13s}: r = {r_obs[nm]:+.3f}; null {nl.mean():+.3f} +- {nl.std():.3f}; p = {p:.3f}")
diff_sd = (r_obs["not in Quaia"] - r_obs["in Quaia"]) / c2["not in Quaia"]["null_sd"]

# --------------------------------- C3: clustering --------------------------------------
fsky = keep.mean()
om = 4 * np.pi / NP


def cl_res(r, lam):
    cl = hp.anafast(r, lmax=3 * NS - 1) / fsky
    return cl - om * np.mean(1 / lam[keep])


cl_in, cl_out = cl_res(r_in, lam_in), cl_res(r_out, lam_out)
ratio = float(np.mean(cl_out[2:41]) / np.mean(cl_in[2:41]))
say(f"C3 large-scale power (l=2-40) not in Quaia / in Quaia = {ratio:.1f}")

# ---------------------------------- decision -------------------------------------------
supp = (c2["not in Quaia"]["p"] < 0.01 and diff_sd > 3 and c1["not in Quaia"]["median_z"] < 0.3)
rej = c2["not in Quaia"]["p"] > 0.1
verdict = "H_local SUPPORTED" if supp else ("H_local REJECTED" if rej else "INCONCLUSIVE")
say(f"DECISION: {verdict} (difference in r = {diff_sd:.1f} null standard deviations)")

L = ["# Week 5C: do the not-in-Quaia sources trace nearby structure?", "",
     "Pre-registered in PREREG_week5.md (tag prereg-week5). G < 20, |b| > 30, equatorial NSIDE 16; all maps "
     "cleaned the same way. No dipole directions computed.", "",
     "## C1 Redshifts from Gaia's galaxy classifier", "",
     "| sample | sources | with a galaxy redshift | median z | share z < 0.3 |", "|---|---|---|---|---|"]
for nm, v in c1.items():
    L.append(f"| {nm} | {v['n']:,} | {v['in_galaxy_candidates_with_z']:,} ({100 * v['share_with_z']:.1f}%) | "
             f"{v['median_z']:.3f} | {v['share_z_lt_0p3']:.2f} |")
L += ["", "## C2 Correlation with the galaxy tracer (residual maps)", "",
      "| sample | r | null mean +- sd (200 rotations) | p |", "|---|---|---|---|"]
for nm, v in c2.items():
    L.append(f"| {nm} | {v['r']:+.3f} | {v['null_mean']:+.3f} +- {v['null_sd']:.3f} | {v['p']:.3f} |")
L += ["", f"Difference (not in Quaia minus in Quaia) = {diff_sd:.1f} null standard deviations.", "",
      "## C3 Large-scale clustering", "", f"Power at l = 2-40, not in Quaia / in Quaia = {ratio:.1f}.", "",
      f"## Decision (pre-registered)", "", f"**{verdict}**", "",
      "Caveat: the tracer comes from the same telescope; shared scanning effects would correlate with both samples, "
      "which is why the in-Quaia sample is the control."]
with open("results_week5_local.md", "w") as f:
    f.write("\n".join(L) + "\n")
json.dump({"C1": c1, "C2": c2, "C2_diff_sd": diff_sd, "C3_ratio": ratio, "verdict": verdict},
          open("results_week5_local.json", "w"), indent=1)

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for nm, col in [("in Quaia", "C0"), ("not in Quaia", "C3")]:
    ax[0].hist(null[nm], bins=30, histtype="step", color=col, label=f"null, {nm}")
    ax[0].axvline(r_obs[nm], color=col, lw=2, label=f"observed, {nm}")
ax[0].set_xlabel("correlation with the galaxy tracer")
ax[0].legend(fontsize=7)
ells = np.arange(len(cl_in))
ax[1].plot(ells[2:41], cl_in[2:41], "o-", ms=3, label="in Quaia")
ax[1].plot(ells[2:41], cl_out[2:41], "s-", ms=3, label="not in Quaia")
ax[1].set_yscale("symlog", linthresh=1e-6)
ax[1].set_xlabel("multipole l")
ax[1].set_ylabel("residual C_l (shot noise removed)")
ax[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig("fig_week5_local.png", dpi=120)
say("Wrote results_week5_local.md, results_week5_local.json, fig_week5_local.png")
