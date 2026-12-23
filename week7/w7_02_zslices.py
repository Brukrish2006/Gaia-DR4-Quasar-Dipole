"""WEEK 7, PART B - the dipole in redshift slices (PREREG_week7.md section B; tag prereg-week7).

Quaia G < 20 (primary) and the clean DR4 sample with Quaia's redshift (0.5 arcsec match),
4 equal-count bins in redshift_quaia, masks |b| > 30 (primary) and |b| > 40, L4 cleaning,
joint jackknife over NSIDE-4 regions x kappa. Per-bin kinematic expectation
    D_kin,b = beta [2 + x_b (1 + alpha) + E_b],  E_b = [(1+z2) n(z2) - (1+z1) n(z1)] / N_b.

Run:  nohup ~/venvs/dipole/bin/python w7_02_zslices.py > zslices_run.log 2>&1 &
Out:  results_week7_zslices.md / .json, fig_week7_zslices.png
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
from astropy.io import fits
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "week2"))
sys.path.insert(0, HERE)
from dipolefit import NPIX, GAL_B, BETA, CMB_VEC, geo_mask, design, count_slope_x  # noqa: E402
from w7_lib import fit_multi, jk_cov, summarise  # noqa: E402
from w7_theory import clustering_dipole  # noqa: E402

TPL = dict(np.load(os.path.join(HERE, "..", "week2", "data", "templates_eq_nside64.npz")))
KAPPA = json.load(open(os.path.join(HERE, "..", "week5", "results_week5_errors.json")))["models"]["conservative"]["kappa"]
REG = hp.ang2pix(4, *hp.pix2ang(64, np.arange(NPIX)))
NPROC = min(22, os.cpu_count() or 1)
SPEC_DR4 = [("dust", "log"), ("stars", "log"), ("scan_transits", "log")]
SPEC_Q = [("dust", "log"), ("stars", "log"), ("m10", "lin"), ("unwise", "log"), ("unwisescan", "log")]
NBIN = 4
T0 = time.time()


def say(s=""):
    print(f"[{time.time() - T0:6.0f}s] {s}", flush=True)


def unitvec(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


with fits.open(os.path.join(HERE, "..", "week1", "data", "quaia", "quaia_G20.0.fits"), memmap=True) as h:
    t = h[1].data
    Q = pd.DataFrame({"ra": np.asarray(t["ra"], float), "dec": np.asarray(t["dec"], float),
                      "g": np.asarray(t["phot_g_mean_mag"], float), "z": np.asarray(t["redshift_quaia"], float),
                      "bp_rp": np.asarray(t["phot_bp_mean_mag"], float) - np.asarray(t["phot_rp_mean_mag"], float)})
Q = Q[(Q.g < 20.0) & np.isfinite(Q.z) & (Q.z > 0)].reset_index(drop=True)
d = pd.read_csv(os.path.join(HERE, "..", "week4", "data", "dr4_crf_matched.csv.gz"),
                usecols=["ra", "dec", "phot_g_mean_mag", "bp_rp", "in_quaia"])
d = d[(d.phot_g_mean_mag < 20.0) & d.in_quaia.astype(bool)].reset_index(drop=True)
tree = cKDTree(unitvec(Q.ra.values, Q.dec.values))
dist, idx = tree.query(unitvec(d.ra.values, d.dec.values), distance_upper_bound=np.radians(0.5 / 3600))
ok = np.isfinite(dist)
D4 = pd.DataFrame({"ra": d.ra.values[ok], "dec": d.dec.values[ok], "g": d.phot_g_mean_mag.values[ok],
                   "z": Q.z.values[idx[ok]], "bp_rp": d.bp_rp.values[ok]})
say(f"Quaia G<20 with z: {len(Q):,}; DR4 clean with a Quaia redshift: {len(D4):,} of {len(d):,}")

EDGES = np.quantile(Q.z.values, np.linspace(0, 1, NBIN + 1))
EDGES[0], EDGES[-1] = 0.0, max(EDGES[-1], D4.z.max()) + 1e-6
say("bin edges (Quaia equal-count): " + ", ".join(f"{e:.3f}" for e in EDGES))


def alpha_from_colour(bp_rp_vega):
    """F_nu ~ nu^-alpha from Gaia BP-RP (approximate Vega-to-AB offsets; pivot 5110 and 7769 A).
    Sensitivity check only (the pre-registered value is alpha = 1)."""
    return (bp_rp_vega - 0.3406) / (2.5 * np.log10(7769.0 / 5110.0))


def kin_terms(df, z1, z2, hi):
    s = df[hi]
    zall = s.z.values
    w = 0.05
    nb = (zall >= z1) & (zall < z2)
    Nb = nb.sum()

    def n_at(z0):
        if z0 <= 0 or z0 >= zall.max():
            return 0.0
        return ((zall >= z0 - w / 2) & (zall < z0 + w / 2)).sum() / w
    E = ((1 + z2) * n_at(z2) - (1 + z1) * n_at(z1)) / Nb
    x = count_slope_x(s.g.values[nb], 20.0)
    a = float(np.nanmedian(alpha_from_colour(s.bp_rp.values[nb])))
    return x, E, a, float(np.mean(zall[nb]))


SAMPLES = {"Quaia": (Q, SPEC_Q), "DR4 clean": (D4, SPEC_DR4)}
JOBS = []
for nm, (df, spec) in SAMPLES.items():
    pix = hp.ang2pix(64, df.ra.values, df.dec.values, lonlat=True)
    hi = np.abs(GAL_B[pix]) > 30
    for bc in [30, 40]:
        for b in range(NBIN):
            JOBS.append((nm, bc, b))


def job(a):
    nm, bc, b = a
    df, spec = SAMPLES[nm]
    sel = (df.z.values >= EDGES[b]) & (df.z.values < EDGES[b + 1])
    pix = hp.ang2pix(64, df.ra.values[sel], df.dec.values[sel], lonlat=True)
    C = np.bincount(pix, minlength=NPIX).astype(float)
    X, k = design(TPL, spec, geo_mask(bc), "L4")
    r = fit_multi(C, k, X)
    regs = np.unique(REG[geo_mask(30)])
    jk = {}
    for rr in regs:
        jk[int(rr)] = fit_multi(C, k & (REG != rr), X)["d"] if (k & (REG == rr)).any() else r["d"]
    return a, r["d"], jk, int(C[k].sum())


with mp.get_context("fork").Pool(NPROC) as pool:
    RES = {a: (dv, jk, n) for a, dv, jk, n in pool.map(job, JOBS)}
say("fits done")

OUT = {}
L = ["# Week 7B: the dipole in redshift slices", "",
     f"Pre-registered in PREREG_week7.md (tag prereg-week7). Quaia G < 20 equal-count bins; DR4 clean uses Quaia's "
     f"redshift. L4 cleaning; errors jackknife x {KAPPA:.2f}, joint over bins. D in 10^-3. "
     "R = component along the CMB / D_kin,b. E_b is the bin-edge (redshift Doppler) term.", ""]
for nm, (df, spec) in SAMPLES.items():
    pix = hp.ang2pix(64, df.ra.values, df.dec.values, lonlat=True)
    hi = np.abs(GAL_B[pix]) > 30
    terms = [kin_terms(df, EDGES[b], EDGES[b + 1], hi) for b in range(NBIN)]
    clus = []
    for b in range(NBIN):
        zz = df.z.values[(df.z.values >= EDGES[b]) & (df.z.values < EDGES[b + 1])]
        clus.append(clustering_dipole(z_samples=zz))
    for bc in [30, 40]:
        regs = sorted(RES[(nm, bc, 0)][1].keys())
        dk = np.array([BETA * (2 + x * 2 + E) for x, E, _, _ in terms])
        dk_alpha = np.array([BETA * (2 + x * (1 + a) + E) for x, E, a, _ in terms])
        R = np.array([RES[(nm, bc, b)][0] @ CMB_VEC / dk[b] for b in range(NBIN)])
        arr = np.array([[RES[(nm, bc, b)][1][r] @ CMB_VEC / dk[b] for b in range(NBIN)] for r in regs])
        cov = jk_cov(arr, KAPPA)
        sR = np.sqrt(np.diag(cov))
        Ci = np.linalg.inv(cov)
        one = np.ones(NBIN)
        Rbar = float(one @ Ci @ R / (one @ Ci @ one))
        chi2 = float((R - Rbar) @ Ci @ (R - Rbar))
        from scipy.stats import chi2 as chi2d
        p_flat = float(chi2d.sf(chi2, NBIN - 1))
        exc = np.array([RES[(nm, bc, b)][0] @ CMB_VEC - dk[b] for b in range(NBIN)])
        arr_e = np.array([[RES[(nm, bc, b)][1][r] @ CMB_VEC for b in range(NBIN)] for r in regs])
        cov_e = jk_cov(arr_e, KAPPA)
        zm = np.array([t[3] for t in terms])
        A = np.column_stack([np.ones(NBIN), zm - zm.mean()])
        Ce = np.linalg.inv(cov_e)
        Fm = A.T @ Ce @ A
        coef = np.linalg.solve(Fm, A.T @ Ce @ exc)
        scoef = np.sqrt(np.diag(np.linalg.inv(Fm)))
        rows = []
        for b in range(NBIN):
            dv = RES[(nm, bc, b)][0]
            own = np.array([RES[(nm, bc, b)][1][r] for r in regs])
            s = summarise(dv, jk_cov(own, KAPPA), dk[b])
            s.update({"z1": float(EDGES[b]), "z2": float(EDGES[b + 1]), "zmean": float(zm[b]), "x": terms[b][0],
                      "E": terms[b][1], "alpha_colour": terms[b][2], "dkin_alpha_colour": float(dk_alpha[b]),
                      "R_alpha_colour": float(dv @ CMB_VEC / dk_alpha[b]),
                      "n": RES[(nm, bc, b)][2], "clus_D_rms": clus[b]["D_rms"], "clus_sigma_par": clus[b]["sigma_component"]})
            rows.append(s)
        OUT[f"{nm}|{bc}"] = {"bins": rows, "R_mean": Rbar, "chi2_flat": chi2, "p_flat": p_flat,
                            "excess_slope": float(coef[1]), "excess_slope_err": float(scoef[1]),
                            "excess_mean": float(coef[0]), "excess_mean_err": float(scoef[0]),
                            "decisive": bool(np.any(sR < 1.0))}
        L += [f"## {nm}, |b| > {bc}", "", "| z bin | N | mean z | x | E_b | D_kin | D | angle to CMB | CMB comp | R | "
              "LCDM clustering sigma (one component) |", "|---|---|---|---|---|---|---|---|---|---|---|"]
        for s in rows:
            L.append(f"| {s['z1']:.2f}-{s['z2']:.2f} | {s['n']:,} | {s['zmean']:.2f} | {s['x']:.2f} | {s['E']:+.2f} | "
                     f"{1e3 * s['dkin']:.1f} | {1e3 * s['D']:.1f} +- {1e3 * s['sD']:.1f} | {s['angle_cmb']:.0f} | "
                     f"{1e3 * s['D_par']:.1f} +- {1e3 * s['sD_par']:.1f} | {s['R']:+.2f} +- {s['sR']:.2f} | "
                     f"{1e3 * s['clus_sigma_par']:.2f} |")
        L += ["", f"- B1 motion fingerprint: weighted mean R = {Rbar:+.2f}; chi2 for a constant R = {chi2:.1f} "
              f"(3 dof), p = {p_flat:.2f}.",
              f"- B2 clustering fingerprint: excess (CMB comp - D_kin) = {1e3 * coef[0]:+.1f} +- {1e3 * scoef[0]:.1f} "
              f"at the mean z, slope {1e3 * coef[1]:+.1f} +- {1e3 * scoef[1]:.1f} per unit z (clustering predicts < 0).",
              f"- Power: smallest error on R_b = {sR.min():.2f}; "
              + ("decisive in at least one bin." if np.any(sR < 1.0) else "**not decisive** (error on R above 1 in every bin)."),
              "- Sensitivity, alpha from BP-RP colour: R_b = "
              + ", ".join(f"{s['R_alpha_colour']:+.2f} (alpha {s['alpha_colour']:.2f})" for s in rows), ""]
        say(f"{nm} |b|>{bc}: R = " + ", ".join(f"{s['R']:+.2f}+-{s['sR']:.2f}" for s in rows)
            + f"; chi2 flat {chi2:.1f} p {p_flat:.2f}; slope {1e3 * coef[1]:+.1f}+-{1e3 * scoef[1]:.1f}")
with open(os.path.join(HERE, "results_week7_zslices.md"), "w") as f:
    f.write("\n".join(L) + "\n")
json.dump(OUT, open(os.path.join(HERE, "results_week7_zslices.json"), "w"), indent=1)

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for j, bc in enumerate([30, 40]):
    for nm, col, off in [("Quaia", "C1", -0.02), ("DR4 clean", "C0", 0.02)]:
        rows = OUT[f"{nm}|{bc}"]["bins"]
        ax[j].errorbar([s["zmean"] + off for s in rows], [s["R"] for s in rows], yerr=[s["sR"] for s in rows],
                       fmt="o", color=col, label=nm)
    ax[j].axhline(1, color="k", lw=0.8, label="motion only")
    ax[j].axhline(2, color="C3", lw=0.8, ls="--", label="2x")
    ax[j].set_xlabel("mean redshift of bin")
    ax[j].set_title(f"|b| > {bc}")
ax[0].set_ylabel("R = CMB component / D_kin")
ax[0].legend(fontsize=8)
plt.tight_layout()
plt.savefig(os.path.join(HERE, "fig_week7_zslices.png"), dpi=130)
say("Wrote results_week7_zslices.md/.json, fig_week7_zslices.png")
