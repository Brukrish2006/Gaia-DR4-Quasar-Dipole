"""WEEK 9, parts A and B (PREREG_week9.md, tag prereg-week9).

A: radio positional test - NVSS, RACS-low, RACS-mid1, LoTSS-DR2 sources matched to Gaia DR4 galaxy candidates
   (p > 0.5) within 10 / 5 / 5 / 3 arcsec; chance rate from the catalogue shifted by +-3 arcmin in Dec; each
   survey's dipole with all matched sources removed, and the matched group's own dipole.
B: local-structure test on RACS-mid1 and LoTSS-DR2 (correlation with the Gaia galaxy map, 200 rotations, positive
   control, injection, dipole with and without the Gaia template).
Run:  nohup ~/venvs/dipole/bin/python w9_01_radio_tests.py > radio_tests_run.log 2>&1 &
Out:  results_week9_radio.md / .json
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
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from w9_common import (NP, NS, REG16, BETA, CMB_VEC, ROOT, load_samples, gaia_tracer, tracer_template, make_X,  # noqa: E402
                       T_D, T_S, T_SC, pfit, jk_dipole, unitvec)

T0 = time.time()


def say(s=""):
    print(f"[{time.time() - T0:6.0f}s] {s}", flush=True)


RADIO = ["NVSS", "RACS-low", "RACS-mid1", "LoTSS-DR2"]
SAMP = load_samples(RADIO)
for nm, S in SAMP.items():
    say(f"{nm}: {len(S['src']):,} sources after cuts; {int(S['keep'].sum())} cells kept; "
        f"{int(S['C'][S['keep']].sum()):,} sources in kept cells; K = {S['K']:.2f}" + (f" (x = {S['x']:.2f})" if "x" in S else ""))
gp = pd.read_csv(os.path.join(ROOT, "week7", "data", "galaxy_candidates_pos.csv.gz"))
gp = gp[gp.p_gal > 0.5]
GTREE = cKDTree(unitvec(gp.ra.values, gp.dec.values))
say(f"Gaia DR4 galaxy candidates (p > 0.5, |b| > 25): {len(gp):,}")
C_GAL = gaia_tracer()
C_OUT = None
d4 = pd.read_csv(os.path.join(ROOT, "week4", "data", "dr4_crf_matched.csv.gz"), usecols=["ra", "dec", "b", "phot_g_mean_mag", "in_quaia"])
d4 = d4[(d4.phot_g_mean_mag < 20.0) & ~d4.in_quaia.astype(bool) & (np.abs(d4.b) > 30)]
C_OUT = np.bincount(hp.ang2pix(NS, d4.ra.values, d4.dec.values, lonlat=True), minlength=NP).astype(float)
Rg, Rc = hp.Rotator(coord=["C", "G"]), hp.Rotator(coord=["G", "C"])
PHIS = np.random.default_rng(91).uniform(20, 340, 200)


def matched(ra, dec, radius_arcsec):
    rad = np.radians(radius_arcsec / 3600)
    dist, _ = GTREE.query(unitvec(ra, dec), distance_upper_bound=2 * np.sin(rad / 2))
    return np.isfinite(dist)


def part_a(nm):
    S = SAMP[nm]
    src = S["src"]
    m = matched(src.ra.values, src.dec.values, S["radius"])
    ch = [matched(src.ra.values, np.clip(src.dec.values + s / 60, -90, 90), S["radius"]).sum() for s in (3.0, -3.0)]
    chance = float(np.mean(ch))
    pix = hp.ang2pix(NS, src.ra.values, src.dec.values, lonlat=True)
    base = jk_dipole(S["C"], S["X0"], S["keep"], S["off"])
    Cr = np.bincount(pix[~m], minlength=NP).astype(float)
    rem = jk_dipole(Cr, S["X0"], S["keep"], S["off"])
    out = {"n": int(len(src)), "matched": int(m.sum()), "chance": chance, "net": float(m.sum() - chance),
           "net_share": float((m.sum() - chance) / len(src)), "base": base, "removed": rem,
           "shift_par": rem["D_par"] - base["D_par"], "shift_sig": (rem["D_par"] - base["D_par"]) / base["sD_par"],
           "matters": bool(abs(rem["D_par"] - base["D_par"]) > base["sD_par"])}
    Cm = np.bincount(pix[m], minlength=NP).astype(float)
    if Cm[S["keep"]].sum() > 2000:
        out["matched_group"] = jk_dipole(Cm, S["X0"], S["keep"], S["off"])
    return nm, out


def part_b(nm):
    S = SAMP[nm]
    keep, off, C, X0 = S["keep"], S["off"], S["C"], S["X0"]
    Xg = make_X([T_D, T_S, T_SC], keep)

    def residual(counts, X, o):
        lam = pfit(counts, X, keep, o)["lam"]
        r = np.zeros(NP)
        r[keep] = counts[keep] / lam[keep] - 1
        return r

    r_s = residual(C, X0, off)
    r_gal = residual(C_GAL, Xg, np.zeros(NP))
    r_out = residual(C_OUT, Xg, np.zeros(NP))
    gf = Rg.rotate_map_pixel(r_gal)
    base = Rc.rotate_map_pixel(gf)
    rots = [Rc.rotate_map_pixel(hp.Rotator(rot=[p, 0, 0]).rotate_map_pixel(gf)) for p in PHIS]

    def corr(a, b):
        return float(np.corrcoef(a[keep], b[keep])[0, 1])

    out = {}
    for lab, r in [("survey", r_s), ("positive control", r_out)]:
        nl = np.array([corr(r, tr) for tr in rots])
        nl = nl[np.isfinite(nl)]
        out[f"C1 {lab}"] = {"r": corr(r, base), "null_mean": float(nl.mean()), "null_sd": float(nl.std()),
                            "sig": float((corr(r, base) - nl.mean()) / nl.std())}
    out["injection"] = {}
    cov = S["cov"]
    for f in [0.01, 0.02, 0.05, 0.10]:
        s16 = f * C[keep].sum() / C_OUT[keep].sum()
        rm = residual(C + s16 * C_OUT * cov, X0, off)
        out["injection"][str(f)] = {"r": corr(rm, base),
                                    "sd": float((corr(rm, base) - out["C1 survey"]["null_mean"]) / out["C1 survey"]["null_sd"])}
    t = tracer_template(C_GAL, keep)
    out["raw"] = jk_dipole(C, X0, keep, off)
    Xc = np.column_stack([X0, t])
    out["corrected"] = jk_dipole(C, Xc, keep, off)
    regs = np.unique(REG16[keep])
    g = pfit(C, Xc, keep, off)["coef"][-1]
    gj = np.array([pfit(C, Xc, keep & (REG16 != rr), off)["coef"][-1] for rr in regs])
    out["g"], out["sg"] = float(g), float(np.sqrt((len(gj) - 1) / len(gj) * np.sum((gj - gj.mean()) ** 2)))
    out["replicated"] = bool(out["C1 survey"]["sig"] > 3 and abs(out["g"] / out["sg"]) > 3)
    out["K"] = S["K"]
    return nm, out


JOBS = [("A", nm) for nm in RADIO] + [("B", nm) for nm in ["RACS-mid1", "LoTSS-DR2"]]


def job(a):
    kind, nm = a
    return (kind,) + (part_a(nm) if kind == "A" else part_b(nm))


with mp.get_context("fork").Pool(len(JOBS)) as pool:
    RES = {}
    for kind, nm, o in pool.imap_unordered(job, JOBS):
        RES[f"{kind}|{nm}"] = o
        say(f"done {kind} {nm}")

L = ["# Week 9 A and B: radio positional test; local-structure test on RACS-mid1 and LoTSS-DR2", "",
     "Pre-registered in PREREG_week9.md (tag prereg-week9). NSIDE 16, |b| > 30, jackknife over NSIDE-4 regions. "
     "D in 10^-3; R = CMB component / D_kin.", "",
     "## A. Positional test (radio sources on Gaia DR4 galaxy candidates, p > 0.5)", "",
     "| survey | radius | sources | matched | chance | net share | CMB comp before | after removal | shift (sigma) | matched group: D, (l, b), angle to CMB | verdict |",
     "|---|---|---|---|---|---|---|---|---|---|---|"]
for nm in RADIO:
    o = RES[f"A|{nm}"]
    mg = o.get("matched_group")
    mgs = f"{1e3 * mg['D']:.0f} +- {1e3 * mg['sD']:.0f}, ({mg['l']:.0f}, {mg['b']:.0f}), {mg['angle_cmb']:.0f} deg" if mg else "too few"
    L.append(f"| {nm} | {SAMP[nm]['radius']:.0f}\" | {o['n']:,} | {o['matched']:,} | {o['chance']:,.0f} | {100 * o['net_share']:.2f}% | "
             f"{1e3 * o['base']['D_par']:.1f} +- {1e3 * o['base']['sD_par']:.1f} | {1e3 * o['removed']['D_par']:.1f} | "
             f"{o['shift_sig']:+.2f} | {mgs} | {'MATTERS' if o['matters'] else 'does not matter'} |")
    say(L[-1])
L += ["", "## B. Local-structure test", "",
      "| survey | K | C1 r (sd above null) | positive control | raw CMB comp (R) | corrected CMB comp (R) | template | verdict |",
      "|---|---|---|---|---|---|---|---|"]
for nm in ["RACS-mid1", "LoTSS-DR2"]:
    o = RES[f"B|{nm}"]
    dk = o["K"] * BETA
    L.append(f"| {nm} | {o['K']:.2f} | {o['C1 survey']['r']:+.3f} ({o['C1 survey']['sig']:+.1f}) | {o['C1 positive control']['r']:+.3f} | "
             f"{1e3 * o['raw']['D_par']:.1f} +- {1e3 * o['raw']['sD_par']:.1f} ({o['raw']['D_par'] / dk:+.2f}) | "
             f"{1e3 * o['corrected']['D_par']:.1f} +- {1e3 * o['corrected']['sD_par']:.1f} ({o['corrected']['D_par'] / dk:+.2f}) | "
             f"{o['g'] / o['sg']:+.1f} sigma | {'REPLICATED' if o['replicated'] else 'not replicated'} |")
    L.append("")
    L.append(f"Injection ({nm}): " + ", ".join(f"f = {f}: {v['r']:+.3f} ({v['sd']:+.1f} sd)" for f, v in o["injection"].items()))
    say(L[-3])
with open(os.path.join(HERE, "results_week9_radio.md"), "w") as f:
    f.write("\n".join(L) + "\n")
json.dump(RES, open(os.path.join(HERE, "results_week9_radio.json"), "w"), indent=1)
say("Wrote results_week9_radio.md/.json")
