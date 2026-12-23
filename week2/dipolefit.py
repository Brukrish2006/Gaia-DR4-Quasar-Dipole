"""Shared tools for the week-2 tests: sky cells, masks, cleaning designs (L1-L4), the
joint Poisson template + dipole fit, and the gradient-boosted (GBM) flexible model.

Cells are EQUATORIAL HEALPix (NSIDE 64, RING); masks use each cell's galactic latitude;
fitted dipoles are returned in galactic coordinates (see PREREG amendment 1).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")      # many fits run in parallel processes

import numpy as np
import healpy as hp
from scipy.optimize import minimize
from scipy.interpolate import BSpline

NSIDE = 64
NPIX = hp.nside2npix(NSIDE)
PIXVEC = np.array(hp.pix2vec(NSIDE, np.arange(NPIX))).T            # equatorial unit vectors
R_CG = hp.Rotator(coord=["C", "G"]).mat
_gv = PIXVEC @ R_CG.T
GAL_B = np.degrees(np.arcsin(np.clip(_gv[:, 2], -1, 1)))
_th, _ph = hp.pix2ang(NSIDE, np.arange(NPIX))
_te, _pe = hp.Rotator(coord=["C", "E"])(_th, _ph)
ECL_LAT = 90.0 - np.degrees(_te)
CMB_VEC = np.array(hp.ang2vec(264.021, 48.253, lonlat=True))      # galactic
CMB_VEC_EQ = R_CG.T @ CMB_VEC
BETA = 369.82 / 299792.458
MC_DISCS = [(279.5, -36.5, 10.0), (302.80, -44.30, 3.0)]          # LMC, SMC


def geo_mask(bcut, mc_scale=1.0):
    keep = np.abs(GAL_B) > bcut
    for l0, b0, r in MC_DISCS:
        v = R_CG.T @ np.array(hp.ang2vec(l0, b0, lonlat=True))
        keep[hp.query_disc(NSIDE, v, np.radians(r * mc_scale))] = False
    return keep


def vec_to_lb(v):
    v = v / np.linalg.norm(v)
    return float(np.degrees(np.arctan2(v[1], v[0])) % 360.0), float(np.degrees(np.arcsin(v[2])))


def template_values(TPL, name, kind):
    m = TPL[name].astype(float)
    if kind == "log":
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(m > 0, np.log10(m), np.nan)
    return m


def _z(v, keep):
    return (v - v[keep].mean()) / v[keep].std()


def _bspline_cols(z, keep, n_knots=4, degree=3):
    lo, hi = z[keep].min(), z[keep].max()
    inner = np.quantile(z[keep], np.linspace(0, 1, n_knots + 2)[1:-1])
    t = np.r_[[lo] * (degree + 1), inner, [hi] * (degree + 1)]
    zc = np.clip(np.where(np.isfinite(z), z, lo), lo, hi - 1e-9 * (hi - lo))
    B = BSpline.design_matrix(zc, t, degree).toarray()
    return [B[:, j] for j in range(1, B.shape[1])]              # drop one: intercept is free


def design(TPL, spec, keep, level="L1", extra=None):
    """Cleaning design matrix (cells x columns), standardised over the kept cells, and the
    kept cells with every template defined. level: L0 (none), L1, L2, L3, L4."""
    keep = keep.copy()
    vals = []
    for name, kind in spec:
        v = template_values(TPL, name, kind)
        keep &= np.isfinite(v)
        vals.append(v)
    if extra is not None:
        for e in extra:
            keep &= np.isfinite(e)
    if level == "L0":
        cols = []
    else:
        zs = [_z(v, keep) for v in vals]
        cols = []
        for z in zs:
            if level in ("L1", "L2"):
                cols.append(z)
            if level == "L2":
                cols.append(z ** 2)
            if level in ("L3", "L4"):
                cols += _bspline_cols(z, keep)
        if level == "L4":
            for i in range(len(zs)):
                for j in range(i + 1, len(zs)):
                    cols.append(zs[i] * zs[j])
    if extra is not None:
        cols += list(extra)
    cols = [_z(c, keep) for c in cols]
    X = np.column_stack(cols) if cols else np.zeros((NPIX, 0))
    return X, keep


def fit(counts, keep, X=None, offset=None):
    """Joint Poisson fit: lambda = exp(a + X c + offset) * (1 + d . n). Returns the dipole in
    galactic coordinates (d, cov_d), its amplitude D with Fisher and quasi-Poisson errors,
    the component along the CMB direction, phi, and the fitted rates."""
    N = counts[keep].astype(float)
    n = PIXVEC[keep]
    Xk = X[keep] if X is not None and X.shape[1] else np.zeros((N.size, 0))
    off = offset[keep] if offset is not None else np.zeros(N.size)
    K = Xk.shape[1]

    def parts(p):
        return np.exp(p[0] + Xk @ p[1:1 + K] + off), 1.0 + n @ p[1 + K:]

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
        return np.concatenate([[np.sum(r * lam)], Xk.T @ (r * lam), n.T @ (r * g)])

    p0 = np.concatenate([[np.log(max(N.mean(), 1e-3)) - np.log(np.exp(off).mean())],
                         np.zeros(K), np.zeros(3)])
    p = minimize(nll, p0, jac=grad, method="BFGS", options={"gtol": 1e-7, "maxiter": 20000}).x
    g, f = parts(p)
    lam = g * f
    J = np.column_stack([lam, lam[:, None] * Xk, g[:, None] * n])
    F = J.T @ (J / lam[:, None])
    cov = np.linalg.pinv(F)
    d_eq = p[1 + K:]
    cov_eq = cov[1 + K:, 1 + K:]
    d, cd = R_CG @ d_eq, R_CG @ cov_eq @ R_CG.T
    D = float(np.linalg.norm(d))
    u = d / D if D > 0 else CMB_VEC
    phi = float(np.sum((N - lam) ** 2 / lam) / max(N.size - (K + 4), 1))
    sD = float(np.sqrt(u @ cd @ u))
    lam_full = np.zeros(NPIX)
    lam_full[keep] = lam
    g_full = np.zeros(NPIX)
    g_full[keep] = g
    return {"D": D, "sD": sD, "sD_phi": sD * np.sqrt(max(phi, 1.0)), "phi": phi,
            "d": d, "cov_d": cd, "d_eq": d_eq,
            "Dpar": float(d @ CMB_VEC), "sDpar": float(np.sqrt(CMB_VEC @ cd @ CMB_VEC)),
            "coef": p[1:1 + K], "lam": lam_full, "g": g_full,
            "npix": int(keep.sum()), "nsrc": int(N.sum()), "K": K}


# ------------------------------- flexible GBM model ---------------------------------
GBM_PARAMS = dict(loss="poisson", max_iter=300, learning_rate=0.05, max_leaf_nodes=15,
                  min_samples_leaf=200, early_stopping=False, random_state=0)


def features(TPL, spec):
    return np.column_stack([template_values(TPL, nm, kd) for nm, kd in spec])


def gbm_rate(counts, cells, F, w=None):
    """Flexible Poisson model of counts as a function of template values (no sky
    position). w multiplies the rate (used to hold a dipole fixed): fit y = N / w with
    sample weight w, which is the Poisson offset model. Returns the rate for all cells
    (without w)."""
    from sklearn.ensemble import HistGradientBoostingRegressor
    w = np.ones(NPIX) if w is None else w
    m = HistGradientBoostingRegressor(**GBM_PARAMS)
    m.fit(F[cells], counts[cells] / w[cells], sample_weight=w[cells])
    rate = m.predict(F)
    return np.where(np.isfinite(rate) & (rate > 0), rate, np.nan)


def pipeline_A(counts, F, keep):
    """Selection function fitted without a dipole on all cells with counts (as Quaia's
    was), then the dipole fitted with it as fixed weights inside the mask."""
    cells = (counts > 0) & np.all(np.isfinite(F), axis=1)
    S = gbm_rate(counts, cells, F)
    k = keep & np.isfinite(S) & (S > 0)
    return fit(counts, k, offset=np.log(np.where(np.isfinite(S) & (S > 0), S, 1.0)))


def pipeline_J(counts, F, keep, rounds=6):
    """Joint flexible fit: alternate GBM(given dipole) and dipole(given GBM)."""
    k = keep & np.all(np.isfinite(F), axis=1)
    d_eq = np.zeros(3)
    r = None
    for _ in range(rounds):
        w = 1.0 + PIXVEC @ d_eq
        S = gbm_rate(counts, k, F, w)
        kk = k & np.isfinite(S) & (S > 0)
        r = fit(counts, kk, offset=np.log(np.where(np.isfinite(S) & (S > 0), S, 1.0)))
        d_eq = r["d_eq"]
    return r


def residual_table(TPL, spec, keep, counts, lam, nbins=10):
    """Binned counts / model against each template; chi^2 and dof per template."""
    out = {}
    for name, kind in spec:
        v = template_values(TPL, name, kind)
        k = keep & np.isfinite(v) & (lam > 0)
        edges = np.quantile(v[k], np.linspace(0, 1, nbins + 1))
        idx = np.clip(np.searchsorted(edges, v[k], side="right") - 1, 0, nbins - 1)
        No = np.bincount(idx, weights=counts[k], minlength=nbins)
        Nm = np.bincount(idx, weights=lam[k], minlength=nbins)
        ratio = No / Nm
        err = np.sqrt(No) / Nm
        chi2 = float(np.sum(((ratio - 1) / err) ** 2))
        centers = 0.5 * (edges[1:] + edges[:-1])
        out[name] = {"x": centers, "ratio": ratio, "err": err, "chi2": chi2, "dof": nbins}
    return out


def count_slope_x(g, glim):
    edges = np.arange(glim - 0.5, glim + 1e-6, 0.05)
    cum = np.array([(g < e).sum() for e in edges])
    return float(np.polyfit(edges, np.log10(cum), 1)[0] / 0.4)
