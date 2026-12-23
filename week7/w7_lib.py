"""Shared tools for week 7: the week-2 Poisson fit extended with free higher multipoles,
and jackknife helpers that work on differences between two fits.

Model per cell: lambda = exp(a + X c + offset) * (1 + d . n + M q), where M holds real
harmonic basis functions for l = 2 (5) and l = 3 (7) in equatorial coordinates. With M empty
this is exactly dipolefit.fit.
"""
import os
import sys
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "week2"))
from dipolefit import NPIX, PIXVEC, R_CG, CMB_VEC  # noqa: E402


def harm_basis(lmax_extra):
    x, y, z = PIXVEC.T
    cols = []
    if lmax_extra >= 2:
        cols += [x * y, y * z, z * x, x * x - y * y, 3 * z * z - 1]
    if lmax_extra >= 3:
        cols += [x * (x * x - 3 * y * y), y * (3 * x * x - y * y), z * (x * x - y * y), x * y * z,
                 x * (5 * z * z - 1), y * (5 * z * z - 1), z * (5 * z * z - 3)]
    return np.column_stack(cols) if cols else np.zeros((NPIX, 0))


def fit_multi(counts, keep, X=None, offset=None, M=None):
    N = counts[keep].astype(float)
    n = PIXVEC[keep]
    Xk = X[keep] if X is not None and X.shape[1] else np.zeros((N.size, 0))
    Mk = M[keep] if M is not None and M.shape[1] else np.zeros((N.size, 0))
    off = offset[keep] if offset is not None else np.zeros(N.size)
    K, Q = Xk.shape[1], Mk.shape[1]
    B = np.column_stack([n, Mk])                       # multiplicative basis: dipole then extras

    def parts(p):
        return np.exp(p[0] + Xk @ p[1:1 + K] + off), 1.0 + B @ p[1 + K:]

    def nll(p):
        g, f = parts(p)
        if np.any(f <= 0):
            return 1e30
        lam = g * f
        return np.sum(lam - N * np.log(lam))

    def grad(p):
        g, f = parts(p)
        lam = g * f
        r = 1.0 - N / lam
        return np.concatenate([[np.sum(r * lam)], Xk.T @ (r * lam), B.T @ (r * g)])

    p0 = np.concatenate([[np.log(max(N.mean(), 1e-3)) - np.log(np.exp(off).mean())],
                         np.zeros(K), np.zeros(3 + Q)])
    p = minimize(nll, p0, jac=grad, method="BFGS", options={"gtol": 1e-7, "maxiter": 40000}).x
    g, f = parts(p)
    lam = g * f
    J = np.column_stack([lam, lam[:, None] * Xk, g[:, None] * B])
    F = J.T @ (J / lam[:, None])
    cov = np.linalg.pinv(F)
    d_eq = p[1 + K:4 + K]
    d = R_CG @ d_eq
    cd = R_CG @ cov[1 + K:4 + K, 1 + K:4 + K] @ R_CG.T
    lam_full = np.zeros(NPIX)
    lam_full[keep] = lam
    return {"d": d, "cov_d": cd, "q": p[4 + K:], "lam": lam_full, "npix": int(keep.sum()), "nsrc": int(N.sum())}


def jk_cov(arr, kappa=1.0):
    arr = np.asarray(arr)
    n = len(arr)
    m = arr - arr.mean(0)
    return kappa ** 2 * (n - 1) / n * (m.T @ m)


def summarise(d, cov, dkin):
    from dipolefit import vec_to_lb
    D = float(np.linalg.norm(d))
    u = d / D
    l, b = vec_to_lb(d)
    par = float(d @ CMB_VEC)
    spar = float(np.sqrt(CMB_VEC @ cov @ CMB_VEC))
    return {"D": D, "sD": float(np.sqrt(u @ cov @ u)), "l": l, "b": b,
            "angle_cmb": float(np.degrees(np.arccos(np.clip(u @ CMB_VEC, -1, 1)))),
            "D_par": par, "sD_par": spar, "dkin": float(dkin), "R": par / dkin, "sR": spar / dkin}
