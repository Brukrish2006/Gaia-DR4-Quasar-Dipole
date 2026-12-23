"""WEEK 7, PART A follow-up - EXPLORATORY, written after reading results_week7_battery.md.

Not pre-registered. Two things the battery pointed to:
  A11b  The colour halves gave large, roughly opposite dipoles near the Galactic plane. A split at a
        fixed OBSERVED colour moves reddened sources from the blue half to the red half, which makes
        opposite dust-shaped dipoles. Re-split on a colour corrected for reddening (empirical slope of
        source colour against the dust template), and compare the halves' R again.
  A14   The residual large-scale power of the clean DR4 map correlates with the unWISE depth templates
        and ecliptic latitude (A13). The clean sample is defined by a Quaia match, so it inherits
        unWISE's selection. Add unwise and unwisescan (and scan_transits) to the DR4 cleaning.
Run:  ~/venvs/dipole/bin/python w7_01b_followup.py > followup_run.log 2>&1
Out:  results_week7_followup.md / .json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import multiprocessing as mp
import numpy as np
import healpy as hp
import pandas as pd
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "week2"))
sys.path.insert(0, HERE)
from dipolefit import NPIX, GAL_B, BETA, CMB_VEC, geo_mask, design, count_slope_x, template_values  # noqa: E402
from w7_lib import fit_multi, jk_cov, summarise  # noqa: E402

TPL = dict(np.load(os.path.join(HERE, "..", "week2", "data", "templates_eq_nside64.npz")))
KAPPA = json.load(open(os.path.join(HERE, "..", "week5", "results_week5_errors.json")))["models"]["conservative"]["kappa"]
REG = hp.ang2pix(4, *hp.pix2ang(64, np.arange(NPIX)))
REGS = np.unique(REG[geo_mask(30)])
SPEC_DR4 = [("dust", "log"), ("stars", "log"), ("scan_transits", "log")]
SPEC_Q = [("dust", "log"), ("stars", "log"), ("m10", "lin"), ("unwise", "log"), ("unwisescan", "log")]
DUST = TPL["dust"].astype(float)

d = pd.read_csv(os.path.join(HERE, "..", "week4", "data", "dr4_crf_matched.csv.gz"),
                usecols=["ra", "dec", "phot_g_mean_mag", "bp_rp", "in_quaia"])
d = d[(d.phot_g_mean_mag < 20.0) & d.in_quaia.astype(bool)].reset_index(drop=True)
with fits.open(os.path.join(HERE, "..", "week1", "data", "quaia", "quaia_G20.0.fits"), memmap=True) as h:
    t = h[1].data
    qg = np.asarray(t["phot_g_mean_mag"], float)
    s = qg < 20
    q = pd.DataFrame({"ra": np.asarray(t["ra"], float)[s], "dec": np.asarray(t["dec"], float)[s], "phot_g_mean_mag": qg[s],
                      "bp_rp": (np.asarray(t["phot_bp_mean_mag"], float) - np.asarray(t["phot_rp_mean_mag"], float))[s]})
SAMPLES = {"DR4": (d, SPEC_DR4), "Quaia": (q, SPEC_Q)}
INFO = {}
for nm, (df, spec) in SAMPLES.items():
    pix = hp.ang2pix(64, df.ra.values, df.dec.values, lonlat=True)
    e = DUST[pix]
    hi = (np.abs(GAL_B[pix]) > 30) & np.isfinite(e) & np.isfinite(df.bp_rp.values)
    bins = np.quantile(e[hi], np.linspace(0, 0.95, 20))            # drop the dustiest 5% (huge lever arm)
    inb = [(e[hi] >= bins[i]) & (e[hi] < bins[i + 1]) for i in range(19)]
    mid = [np.median(e[hi][s]) for s in inb]                          # median dust in each bin, not edge midpoints
    med = [np.median(df.bp_rp.values[hi][s]) for s in inb]
    slope = float(np.polyfit(mid, med, 1)[0])
    col0 = df.bp_rp.values - slope * np.where(np.isfinite(e), e, 0)
    cut = float(np.nanmedian(col0))
    INFO[nm] = {"reddening_slope": slope, "median_dereddened_colour": cut, "pix": pix, "g": df.phot_g_mean_mag.values,
                "blue": col0 <= cut, "red": col0 > cut, "spec": spec}
    print(f"{nm}: median colour vs dust slope {slope:.3f}; dereddened split at {cut:.3f}", flush=True)

JOBS = []
for bc in [40, 30]:
    for nm in SAMPLES:
        JOBS += [(nm, bc, "baseline", None, INFO[nm]["spec"]), (nm, bc, "A11b blue (dereddened)", "blue", INFO[nm]["spec"]),
                 (nm, bc, "A11b red (dereddened)", "red", INFO[nm]["spec"])]
    JOBS += [("DR4", bc, "A14 + unwise, unwisescan", None, SPEC_DR4 + [("unwise", "log"), ("unwisescan", "log")]),
             ("DR4", bc, "A14b Quaia's templates + scan_transits", None, SPEC_Q + [("scan_transits", "log")])]


def job(a):
    nm, bc, lab, sub, spec = a
    I = INFO[nm]
    sel = np.ones(len(I["pix"]), bool) if sub is None else I[sub]
    C = np.bincount(I["pix"][sel], minlength=NPIX).astype(float)
    X, k = design(TPL, spec, geo_mask(bc), "L4")
    r = fit_multi(C, k, X)
    jk = {int(rr): (fit_multi(C, k & (REG != rr), X)["d"] if (k & (REG == rr)).any() else r["d"]) for rr in REGS}
    g, p = I["g"][sel], I["pix"][sel]
    x = count_slope_x(g[np.abs(GAL_B[p]) > 30], 20.0)
    return a[:3], r["d"], jk, (2 + 2 * x) * BETA, int(C[k].sum())


with mp.get_context("fork").Pool(min(22, len(JOBS))) as pool:
    OUT = {key: (dv, jk, dk, n) for key, dv, jk, dk, n in pool.map(job, JOBS)}

REC, L = {}, ["# Week 7A follow-up (EXPLORATORY, not pre-registered)", "",
              "Written after reading the battery. A11b re-splits on a reddening-corrected colour; A14 adds the unWISE "
              "depth templates to the DR4 cleaning. Errors jackknife x 1.70. D in 10^-3.", "",
              "| sample | mask | variant | N | D | (l, b) | angle to CMB | R | vs baseline |", "|---|---|---|---|---|---|---|---|---|"]
for (nm, bc, lab), (dv, jk, dk, n) in sorted(OUT.items()):
    own = np.array([jk[r] for r in REGS if not np.allclose(jk[r], dv)] or [dv])
    sm = summarise(dv, jk_cov(own, KAPPA), dk)
    cmp = ""
    if lab.startswith("A14"):
        b = OUT[(nm, bc, "baseline")]
        dd = dv - b[0]
        arr = np.array([jk[r] - b[1][r] for r in REGS])
        cd = jk_cov(arr, KAPPA)
        chi2 = float(dd @ np.linalg.solve(cd, dd))
        sig = float((dd @ CMB_VEC) / np.sqrt(CMB_VEC @ cd @ CMB_VEC))
        sm.update({"delta_chi2": chi2, "delta_par_sig": sig})
        cmp = f"chi2 {chi2:.1f}, CMB-comp shift {sig:+.1f} sigma"
    REC[f"{nm}|{bc}|{lab}"] = {**sm, "n": n}
    L.append(f"| {nm} | {bc} | {lab} | {n:,} | {1e3 * sm['D']:.1f} +- {1e3 * sm['sD']:.1f} | {sm['l']:.0f}, {sm['b']:.0f} | "
             f"{sm['angle_cmb']:.0f} | {sm['R']:+.2f} +- {sm['sR']:.2f} | {cmp} |")
L += ["", "## Dereddened colour halves (a kinematic dipole gives equal R)", ""]
PAIRS = {}
for nm in SAMPLES:
    for bc in [40, 30]:
        o1, o2 = OUT[(nm, bc, "A11b blue (dereddened)")], OUT[(nm, bc, "A11b red (dereddened)")]
        R1, R2 = o1[0] @ CMB_VEC / o1[2], o2[0] @ CMB_VEC / o2[2]
        arr = np.array([o1[1][r] @ CMB_VEC / o1[2] - o2[1][r] @ CMB_VEC / o2[2] for r in REGS])
        sd = float(np.sqrt(jk_cov(arr[:, None], KAPPA)[0, 0]))
        PAIRS[f"{nm}|{bc}"] = {"R_blue": float(R1), "R_red": float(R2), "sig": float((R1 - R2) / sd)}
        L.append(f"- {nm}, |b| > {bc}: R blue {R1:+.2f}, red {R2:+.2f}, difference {(R1 - R2) / sd:+.1f} sigma")
        print(L[-1], flush=True)
L += ["", "Reddening slopes (median BP-RP per unit dust template): "
      + ", ".join(f"{nm} {INFO[nm]['reddening_slope']:.3f}" for nm in SAMPLES)]
with open(os.path.join(HERE, "results_week7_followup.md"), "w") as f:
    f.write("\n".join(L) + "\n")
json.dump({"fits": REC, "pairs": PAIRS, "slopes": {nm: INFO[nm]["reddening_slope"] for nm in SAMPLES}},
          open(os.path.join(HERE, "results_week7_followup.json"), "w"), indent=1)
print("\n".join(L), flush=True)
