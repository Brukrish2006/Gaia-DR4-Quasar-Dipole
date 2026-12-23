"""Week 10 shared tools (PREREG_week10.md, tag prereg-week10).

The week-9 samples and joint profile-likelihood fit (week9/w9_02_joint.py; inner/outer/fit unchanged in substance),
generalised to a latitude cut and extra cleaning templates, plus a joint jackknife of single-survey fits."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import multiprocessing as mp
import numpy as np
import healpy as hp
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2d

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "week9"))
from w9_common import (NP, NS, REG16, VEC16, GB16, BETA, C_KMS, CMB_EQ, CMB_VEC, R_CG, vec_to_lb,  # noqa: E402,F401
                       load_samples, make_X, pfit, keep_of, hires_mask, count_slope_flux, T_D, T_S, T_SC, unitvec)

MODELS = {"M5": np.ones(6, bool), "M2": np.r_[np.ones(3, bool), np.zeros(3, bool)],
          "M3": np.r_[np.zeros(3, bool), np.ones(3, bool)], "M0": np.zeros(6, bool)}


def restrict(S, bcut=30.0, extra=()):
    """Copy of a week-9 sample with |b| > bcut and optional extra raw-cleaning templates."""
    T = dict(S)
    tl = list(S["tl"]) + list(extra)
    T["tl"] = tl
    T["keep"] = keep_of(S["cov"], tl) & (np.abs(GB16) > bcut)
    T["X0"] = make_X(tl, T["keep"])
    T["w"] = 1.0 / S["kappa"] ** 2
    return T


def build(samples, drop=None):
    parts = []
    for S in samples:
        k = S["keep"] if drop is None else S["keep"] & (REG16 != drop)
        X = S["X0"]
        N = S["C"][k]
        Xa = np.column_stack([np.ones(int(k.sum())), X[k]])
        sat = float(np.sum(np.where(N > 0, N * np.log(np.where(N > 0, N, 1.0)) - N, 0.0)))
        parts.append(dict(N=N, Xa=Xa, n=VEC16[k], off=S["off"][k], K=S["K"], w=S["w"], sat=sat,
                          q=np.r_[np.log(max(N.mean(), 1e-3)) - np.mean(S["off"][k]), np.zeros(X.shape[1])]))
    return parts


def inner(P, d):
    f = 1 + P["n"] @ d
    if np.any(f <= 0):
        return None
    off = P["off"] + np.log(f)
    q = P["q"].copy()
    N, Xa = P["N"], P["Xa"]

    def val(qq):
        eta = Xa @ qq + off
        return float(np.sum(np.exp(eta) - N * eta)), eta

    v, eta = val(q)
    for _ in range(100):
        mu = np.exp(eta)
        g = Xa.T @ (mu - N)
        H = Xa.T @ (Xa * mu[:, None])
        step = np.linalg.solve(H + 1e-12 * np.eye(len(q)), g)
        t = 1.0
        while True:
            v2, eta2 = val(q - t * step)
            if v2 <= v + 1e-12 or t < 1e-6:
                break
            t /= 2
        dec = v - v2
        q, v, eta = q - t * step, v2, eta2
        if abs(dec) < 1e-10 and np.max(np.abs(g)) < 1e-6 * max(1.0, N.sum()) ** 0.5:
            break
    P["q"] = q
    mu = np.exp(eta)
    nll = P["w"] * (np.sum(mu - N * np.log(mu)) + P["sat"])
    g_d = P["n"].T @ (P["w"] * (1 - N / mu) * (mu / f))
    return nll, g_d


def outer(u, parts, free):
    s = np.zeros(6)
    s[free] = 1e-3 * u
    tot, gs = 0.0, np.zeros(6)
    for P in parts:
        d = P["K"] * (BETA * CMB_EQ + s[:3]) + s[3:]
        res = inner(P, d)
        if res is None:
            return 1e30, np.zeros_like(u)
        nll, gd = res
        tot += nll
        gs[:3] += P["K"] * gd
        gs[3:] += gd
    return tot, 1e-3 * gs[free]


def jfit(samples, model, drop=None, warm=None):
    parts = build(samples, drop)
    free = MODELS[model]
    nf = int(free.sum())
    if nf == 0:
        val, _ = outer(np.zeros(0), parts, free)
        return {"s": np.zeros(6), "nll": float(val), "p": np.zeros(0), "ok": True}
    u0 = np.zeros(nf) if warm is None else np.asarray(warm, float).copy()
    res = minimize(outer, u0, args=(parts, free), jac=True, method="BFGS", options={"gtol": 1e-6, "maxiter": 2000})
    s = np.zeros(6)
    s[free] = 1e-3 * res.x
    return {"s": s, "nll": float(res.fun), "p": res.x, "ok": bool(res.success)}


_CUR = {}


def _jk_job(a):
    key, rr = a
    samples, full = _CUR[key]
    return a, {m: jfit(samples, m, drop=rr, warm=full[m]["p"])["s"] for m in ["M5", "M2", "M3"]}


def regions_of(samples, bcut=30.0):
    k = np.zeros(NP, bool)
    for S in samples:
        k |= S["keep"]
    return sorted(set(np.unique(REG16[k | ((np.abs(GB16) > bcut) & False)]).tolist()))


def joint_run(configs, nproc=10, regions=None):
    """configs: {key: list of samples}. Returns {key: (full fits, {region: {model: s}})}; regions per key, or the
    given list (a region outside a config's footprint gives the full fit as its replicate)."""
    out = {}
    for key, samples in configs.items():
        full = {m: jfit(samples, m) for m in ["M0", "M5", "M2", "M3"]}
        _CUR[key] = (samples, full)
        out[key] = [full, {}]
    jobs = []
    for key, samples in configs.items():
        regs = regions if regions is not None else regions_of(samples)
        kk = np.zeros(NP, bool)
        for S in samples:
            kk |= S["keep"]
        for rr in regs:
            if (kk & (REG16 == rr)).any():
                jobs.append((key, int(rr)))
            else:
                out[key][1][int(rr)] = {m: out[key][0][m]["s"] for m in ["M5", "M2", "M3"]}
    with mp.get_context("fork").Pool(nproc) as pool:
        for a, o in pool.imap_unordered(_jk_job, jobs, chunksize=2):
            out[a[0]][1][a[1]] = o
    return out


def jkcov(arr):
    arr = np.asarray(arr, float)
    n = len(arr)
    m = arr - arr.mean(0)
    return (n - 1) / n * (m.T @ m)


def gal(v):
    return R_CG @ v


def dirstr(v):
    l, b = vec_to_lb(gal(v))
    return [float(np.linalg.norm(v)), float(l), float(b)]


def joint_summary(full, jk):
    regs = sorted(jk.keys())
    s5 = full["M5"]["s"]
    C5 = jkcov([jk[r]["M5"] for r in regs])
    j1 = float(s5 @ np.linalg.lstsq(C5, s5, rcond=None)[0])
    j2r = float(s5[3:] @ np.linalg.lstsq(C5[3:, 3:], s5[3:], rcond=None)[0])
    j2v = float(s5[:3] @ np.linalg.lstsq(C5[:3, :3], s5[:3], rcond=None)[0])
    s2 = full["M2"]["s"]
    sp = float(np.linalg.norm(BETA * CMB_EQ + s2[:3]) * C_KMS)
    spj = np.array([np.linalg.norm(BETA * CMB_EQ + jk[r]["M2"][:3]) * C_KMS for r in regs])
    ssp = float(np.sqrt(jkcov(spj[:, None])[0, 0]))
    s3 = full["M3"]["s"]
    C3 = jkcov([jk[r]["M3"] for r in regs])[3:, 3:]
    u = s3[3:] / np.linalg.norm(s3[3:])
    jm3 = float(s3[3:] @ np.linalg.lstsq(C3, s3[3:], rcond=None)[0])
    return {"J1_chi2": j1, "J1_p": float(chi2d.sf(j1, 6)), "J2_r_chi2": j2r, "J2_r_p": float(chi2d.sf(j2r, 3)),
            "J2_dv_chi2": j2v, "J2_dv_p": float(chi2d.sf(j2v, 3)), "M2_speed": sp, "M2_speed_err": ssp,
            "M2_dir": dirstr(BETA * CMB_EQ + s2[:3]), "M3_r": dirstr(s3[3:]), "M3_r_eq": s3[3:].tolist(),
            "M3_r_err_amp": float(np.sqrt(u @ C3 @ u)), "M3_r_chi2": jm3, "M3_r_p": float(chi2d.sf(jm3, 3)),
            "M3_cov_eq": C3.tolist(), "nll": {m: full[m]["nll"] for m in full}, "ok": {m: full[m]["ok"] for m in full},
            "n_regions": len(regs)}


def fmt_joint(tag, rec):
    return [f"### {tag}", "",
            f"- J1 any excess: chi2 = {rec['J1_chi2']:.1f} (6 dof), p = {rec['J1_p']:.2g}",
            f"- J2 r = 0: p = {rec['J2_r_p']:.2g}; dv = 0: p = {rec['J2_dv_p']:.2g}",
            f"- M2 speed {rec['M2_speed']:.0f} +- {rec['M2_speed_err']:.0f} km/s towards ({rec['M2_dir'][1]:.0f}, {rec['M2_dir'][2]:.0f})",
            f"- M3 r = {1e3 * rec['M3_r'][0]:.1f} +- {1e3 * rec['M3_r_err_amp']:.1f}e-3 towards ({rec['M3_r'][1]:.0f}, "
            f"{rec['M3_r'][2]:.0f}); r = 0: chi2 = {rec['M3_r_chi2']:.1f} (3 dof), p = {rec['M3_r_p']:.2g}", ""]


# ---------------- joint jackknife of single-survey fits (C4, C5) ----------------
_SJ = {}


def _sj_job(rr):
    out = []
    for (C, X, keep, off) in _SJ["items"]:
        k = keep & (REG16 != rr)
        out.append(pfit(C, X, k, off)["d"] if (keep & (REG16 == rr)).any() else _SJ["full"][len(out)])
    return rr, np.array(out)


def single_joint_jk(items, nproc=10):
    """items: list of (C, X, keep, off). Returns (full dipoles [n,3] Galactic, replicates [nreg, n, 3], regions)."""
    full = np.array([pfit(C, X, keep, off)["d"] for (C, X, keep, off) in items])
    k = np.zeros(NP, bool)
    for it in items:
        k |= it[2]
    regs = sorted(np.unique(REG16[k]).tolist())
    _SJ["items"], _SJ["full"] = items, full
    with mp.get_context("fork").Pool(nproc) as pool:
        res = dict(pool.imap_unordered(_sj_job, regs, chunksize=2))
    return full, np.array([res[r] for r in regs]), regs
