"""Week 11 shared tools (PREREG_week11.md, tag prereg-week11). Builds on week9/w9_common and week10/w10_lib."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import numpy as np
import healpy as hp
import pandas as pd
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "week10"))
sys.path.insert(0, os.path.join(ROOT, "week9"))
from w10_lib import (NP, NS, REG16, GB16, BETA, C_KMS, CMB_VEC, CMB_EQ, VEC16, R_CG, vec_to_lb, load_samples,  # noqa
                     restrict, keep_of, make_X, hires_mask, single_joint_jk, count_slope_flux, T_D, T_S, unitvec, jkcov, pfit)
from w9_common import S22, jk_dipole  # noqa: E402,F401

D11 = os.path.join(HERE, "data")


def load_racs_csv(name):
    """name: 'racs_high_sources' or 'racs_mid_sources_scaled'. Cached as npz."""
    npz = os.path.join(D11, "racs", name + ".npz")
    if not os.path.exists(npz):
        df = pd.read_csv(os.path.join(D11, "racs", name + ".csv"), usecols=["ra", "dec", "total_flux", "noise"])
        np.savez(npz, ra=df.ra.values.astype(float), dec=df.dec.values.astype(float), S=df.total_flux.values.astype(float),
                 noise=df.noise.values.astype(float))
    z = np.load(npz)
    return pd.DataFrame({"ra": z["ra"], "dec": z["dec"], "S": z["S"], "noise": z["noise"]})


def new_radio_sample(df, dec_max, smin=15.0, smax=1000.0):
    """Footprint: NSIDE-256 pixels holding >= 1 source (all fluxes), Dec < dec_max, |b| > 30 (as LoTSS in week 9)."""
    occ = np.zeros(hp.nside2npix(256), np.float32)
    occ[np.unique(hp.ang2pix(256, df.ra.values, df.dec.values, lonlat=True))] = 1
    m256 = hires_mask(30, dec_max=dec_max, nside=256) * occ
    pix16 = hp.ang2pix(NS, df.ra.values, df.dec.values, lonlat=True)
    med = pd.Series(np.log10(np.clip(df.noise.values, 1e-6, None))).groupby(pix16).median()
    T_n = np.full(NP, np.nan)
    T_n[med.index.values] = med.values
    x = count_slope_flux(df.S.values[df.dec.values < dec_max], smin)
    src = df[(df.S >= smin) & (df.S <= smax) & (df.dec < dec_max)].reset_index(drop=True)
    S = dict(src=src, cov=hp.ud_grade(m256, NS), tl=[T_D, T_n], K=2 + x * 1.75, kappa=1.0, x=x, hires256=m256)
    S["keep"] = keep_of(S["cov"], S["tl"])
    S["off"] = np.log(np.where(S["cov"] > 0, S["cov"], 1.0))
    S["C"] = np.bincount(hp.ang2pix(NS, src.ra.values, src.dec.values, lonlat=True), minlength=NP).astype(float)
    S["X0"] = make_X(S["tl"], S["keep"])
    S["w"] = 1.0
    return S


def isolated(df, rad=45.0):
    t = cKDTree(unitvec(df.ra.values, df.dec.values))
    return t.query_ball_point(unitvec(df.ra.values, df.dec.values), np.radians(rad / 3600), return_length=True) == 1


def pairs(A, B, iso=True, smin=25.0, rad=10.0):
    if iso:
        A, B = A[isolated(A)].reset_index(drop=True), B[isolated(B)].reset_index(drop=True)
    t = cKDTree(unitvec(B.ra.values, B.dec.values))
    d, i = t.query(unitvec(A.ra.values, A.dec.values), distance_upper_bound=np.radians(rad / 3600))
    ok = np.isfinite(d)
    P = pd.DataFrame({"ra": A.ra.values[ok], "dec": A.dec.values[ok], "Sa": A.S.values[ok], "Sb": B.S.values[i[ok]]})
    P = P[(P.Sa > 0) & (P.Sb > 0) & (np.sqrt(P.Sa * P.Sb) >= smin)].reset_index(drop=True)
    P["q"] = np.log(P.Sa / P.Sb)
    return P


def map_dipole(ra, dec, val, keep, Xextra=None, minn=10):
    """Monopole (+ templates) + dipole fit to per-cell medians of val, weights = objects per cell; jackknife over
    NSIDE-4 regions. Returns dict with Galactic dipole, covariance, cells, objects."""
    pix = hp.ang2pix(NS, ra, dec, lonlat=True)
    g = pd.DataFrame({"pix": pix, "v": val}).groupby("pix")
    med, cnt = g.v.median(), g.v.size()
    m = np.full(NP, np.nan)
    w = np.zeros(NP)
    m[med.index.values], w[cnt.index.values] = med.values, cnt.values
    k = keep & np.isfinite(m) & (w >= minn)

    def fit(kk):
        cols = [np.ones(kk.sum())] + ([Xextra[kk]] if Xextra is not None else []) + [VEC16[kk]]
        A = np.column_stack(cols)
        co = np.linalg.solve(A.T @ (A * w[kk][:, None]), A.T @ (w[kk] * m[kk]))
        return co[0], co[-3:]
    mono, dip = fit(k)
    regs = np.unique(REG16[k])
    arr = np.array([fit(k & (REG16 != r))[1] for r in regs])
    n = len(arr)
    C = (n - 1) / n * (arr - arr.mean(0)).T @ (arr - arr.mean(0))
    dg, Cg = R_CG @ dip, R_CG @ C @ R_CG.T
    h = (n - 3 - 2) / (n - 1)
    chi = float(dg @ np.linalg.solve(Cg, dg)) * h
    l_, b_ = vec_to_lb(dg)
    return {"mono": float(mono), "dip": dg.tolist(), "cov": Cg.tolist(), "amp": float(np.linalg.norm(dg)), "l": l_, "b": b_,
            "par": float(dg @ CMB_VEC), "s_par": float(np.sqrt(CMB_VEC @ Cg @ CMB_VEC)), "chi2": chi, "n_regions": n,
            "cells": int(k.sum()), "objects": int(w[k].sum())}


def sky_mask_1024_from(S):
    """Hi-res (NSIDE 1024) footprint of a sample: its own hires mask if stored, else the NSIDE-256 one upgraded."""
    if "hires1024" in S:
        return S["hires1024"]
    return hp.ud_grade(S["hires256"], 1024)
