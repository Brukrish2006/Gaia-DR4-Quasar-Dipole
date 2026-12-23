"""WEEK 10 A6b - NOT pre-registered (written after the A run, 23 Dec 2026 22:25 IST).

Why: the pre-registered A6 (Tile_centre_sep < 2 deg) kept only 56 NSIDE-16 cells, because the 80% footprint rule
rejects almost every cell once the sky is cut into 2-deg discs around tile centres. Its CMB component (16.0 +- 74.7)
then fell below the rule's threshold by noise alone, and its error is 12x that of A0, so the rule's "found/explained"
for A6 carries no information. A6b repeats A6 with cells kept down to 30% coverage (coverage enters as the offset, as
everywhere else). Nothing else changes. The pre-registered verdict is reported as it came out, with this note.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import json
import numpy as np
import healpy as hp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0]]
import importlib.util
src = open(os.path.join(HERE, "w10_01_racsmid.py")).read()
head = src.split("OUT = {\"A\": {}}")[0]           # data loading and helpers only
exec(compile(head, "w10_01_racsmid_head", "exec"))
from scipy.spatial import cKDTree  # noqa: E402
from w9_common import REG16, R_CG  # noqa: E402

base = sel()
K0 = 2 + X0_SLOPE * 1.75
cent_ra, cent_de = [], []
for tid, g in R.groupby("tile"):
    v = unitvec(g.ra.values, g.dec.values)
    s = np.radians(g.tcs.values)
    i0 = int(np.argmin(s))

    def res(p, v=v, s=s):
        c = unitvec(np.array([p[0]]), np.array([p[1]]))[0]
        return np.arccos(np.clip(v @ c, -1, 1)) - s
    sol = least_squares(res, [g.ra.values[i0], g.dec.values[i0]], x_scale=[0.1, 0.1])
    cent_ra.append(sol.x[0] % 360)
    cent_de.append(sol.x[1])
foot = np.zeros(hp.nside2npix(1024), np.float32)
for a, d in zip(cent_ra, cent_de):
    foot[hp.query_disc(1024, hp.ang2vec(a, d, lonlat=True), np.radians(2.0))] = 1
cov = hp.ud_grade(M_BASE * foot, NS)
cov_all = hp.ud_grade(M_BASE, NS)
OUT = {}
for thr in [0.3, 0.5]:
    tl = [T_D, T_rms]
    keep = (cov > thr) & (cov_all > 0.8) & (np.abs(GB16) > 30) & np.all([np.isfinite(t) for t in tl], axis=0)
    for l0, b0, rr in [(279.5, -36.5, 10.0), (302.80, -44.30, 3.0)]:
        keep[hp.query_disc(NS, R_CG.T @ np.array(hp.ang2vec(l0, b0, lonlat=True)), np.radians(rr))] = False
    off = np.log(np.where(cov > 0, cov, 1.0))
    df = sel(tcs_max=2.0)
    C = np.bincount(hp.ang2pix(NS, df.ra.values, df.dec.values, lonlat=True), minlength=NP).astype(float)
    X = make_X(tl, keep)
    r = jk_dipole(C, X, keep, off)
    dk = K0 * BETA
    OUT[f"A6b_cov{thr}"] = {"n_src": int(C[keep].sum()), "n_cells": int(keep.sum()), "mean_cov": float(cov[keep].mean()),
                            "D_par": r["D_par"], "sD_par": r["sD_par"], "R": r["D_par"] / dk, "sR": r["sD_par"] / dk,
                            "D": r["D"], "sD": r["sD"], "l": r["l"], "b": r["b"]}
    say(f"A6b coverage > {thr}: {OUT[f'A6b_cov{thr}']['n_src']:,} sources in {int(keep.sum())} cells (mean coverage "
        f"{cov[keep].mean():.2f}); CMB comp {1e3 * r['D_par']:.1f} +- {1e3 * r['sD_par']:.1f} (R = {r['D_par'] / dk:+.2f})")
J = json.load(open(os.path.join(HERE, "results_week10_racsmid.json")))
J["A6b_not_preregistered"] = OUT
J["A_verdict"]["note_after_run"] = ("A6 kept 56 cells and has 12x the error of A0; its trigger of the rule is noise. "
                                    "Read with A6b (not pre-registered).")
json.dump(J, open(os.path.join(HERE, "results_week10_racsmid.json"), "w"), indent=1)
with open(os.path.join(HERE, "results_week10_racsmid.md"), "a") as f:
    f.write("\n## Note added after the run (not pre-registered)\n\n"
            "A6 kept only 56 cells (the 80% footprint rule rejects nearly all cells once the sky is cut into 2-deg discs), "
            "so its error is 12x that of A0 and its trigger of the rule is noise, not a finding. A6b repeats it keeping "
            "cells down to 30% or 50% coverage:\n\n")
    for k, s in OUT.items():
        f.write(f"- {k}: {s['n_src']:,} sources in {s['n_cells']} cells (mean coverage {s['mean_cov']:.2f}); CMB component "
                f"{1e3 * s['D_par']:.1f} +- {1e3 * s['sD_par']:.1f} (R = {s['R']:+.2f} +- {s['sR']:.2f})\n")
say("appended A6b")
