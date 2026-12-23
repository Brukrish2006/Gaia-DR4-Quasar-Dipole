"""WEEK 2, STEP 2 - does the DR4 lopsidedness survive cleaning?

Cells are EQUATORIAL HEALPix (NSIDE 64), the frame Quaia's maps are stored in, so no map
is re-gridded (amendment 1 in PREREG_week2_cleaning.md); masks use each cell's galactic
latitude, and every fitted dipole is rotated to galactic coordinates before it is reported.
Fits, for each sky cell p:   counts_p ~ Poisson( exp(a + sum_k c_k t_k,p) * (1 + d . n_p) )
i.e. the cleaning maps (templates t_k) and the dipole d are fitted TOGETHER, so the dipole
only gets what the templates cannot explain. Everything here follows
PREREG_week2_cleaning.md (git tag prereg-week2), written before this was run.

Order of work (and of the printout):
  V1  method check on Quaia: our template fit vs Quaia's own selection-function correction
  V2  injection check on the DR4 footprint with the templates in the model
  DR4 reference-frame quasars (G < 20.0): uncleaned vs cleaned, masks 10-40, blinded directions
  robustness variants, quality flags, and the pre-registered reading

Run:  ~/venvs/dipole/bin/python w2_02_clean_dipole.py      (a few minutes)
Out:  results_week2.md, results_week2.json, fig_week2_dipole_vs_mask.png
"""
import glob
import json
import os
import numpy as np
import healpy as hp
import pandas as pd
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------- CONFIG (as pre-registered) ---------------------------
NSIDE = 64
GLIM = 20.0
BCUTS = [10, 20, 30, 40]
PRIMARY_BCUT = 40
MC_DISCS = [(279.5, -36.5, 10.0), (302.80, -44.30, 3.0)]     # LMC, SMC
PRIMARY = [("dust", "log"), ("stars", "log"), ("scan_transits", "log")]
QUAIA_TPL = [("dust", "log"), ("stars", "log"), ("m10", "lin"), ("unwise", "log"),
             ("unwisescan", "log")]
VARIANTS = {
    "scan from phot_g_n_obs": [("dust", "log"), ("stars", "log"), ("scan_nobs", "log")],
    "primary + m10 (DR3 depth)": PRIMARY + [("m10", "lin")],
    "primary + squared terms": PRIMARY + [("dust", "log2"), ("stars", "log2"),
                                          ("scan_transits", "log2")],
    "dust + stars only (no scan)": [("dust", "log"), ("stars", "log")],
}
ALPHAS = [0.5, 1.0, 1.5]
V_CMB, L_CMB, B_CMB = 369.82, 264.021, 48.253
BETA = V_CMB / 299792.458
D_INJ, N_INJ = 8e-3, 200
W1 = os.path.join("..", "week1")
QUAIA = os.path.join(W1, "data", "quaia", "quaia_G20.0.fits")
QUAIA_SF = os.path.join(W1, "data", "quaia", "selection_function_NSIDE64_G20.0.fits")
DR4_GLOB = os.path.join(W1, "data", "dr4", "chunk_*.csv.gz")
BLIND_KEY = os.path.join(W1, ".blind_key.npy")
TPL_FILE = os.path.join("data", "templates_eq_nside64.npz")
# -------------------------------------------------------------------------------------

NPIX = hp.nside2npix(NSIDE)
PIXVEC = np.array(hp.pix2vec(NSIDE, np.arange(NPIX))).T        # equatorial cell vectors
R_CG = hp.Rotator(coord=["C", "G"]).mat                         # equatorial -> galactic vectors
_gv = PIXVEC @ R_CG.T
PIX_B = np.degrees(np.arcsin(np.clip(_gv[:, 2], -1, 1)))         # galactic b of each cell
CMB_VEC = np.array(hp.ang2vec(L_CMB, B_CMB, lonlat=True))       # galactic
CMB_VEC_EQ = R_CG.T @ CMB_VEC
TPL = dict(np.load(TPL_FILE))
assert str(TPL.get("frame")) == "C", "templates must be in equatorial cells (rerun w2_01)"
out_lines, results = [], {}


def say(s=""):
    print(s, flush=True)


def note(s=""):
    out_lines.append(s)


def geo_mask(bcut):
    keep = np.abs(PIX_B) > bcut
    for l0, b0, r in MC_DISCS:
        v_eq = R_CG.T @ np.array(hp.ang2vec(l0, b0, lonlat=True))
        keep[hp.query_disc(NSIDE, v_eq, np.radians(r))] = False
    return keep


def vec_to_lb(v):
    v = v / np.linalg.norm(v)
    return np.degrees(np.arctan2(v[1], v[0])) % 360.0, np.degrees(np.arcsin(v[2]))


def angle_deg(a, b):
    return float(np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1, 1))))


def template_matrix(spec, keep):
    """Standardised template columns over the kept cells; also drops cells where any
    template is undefined. 'log2' = square of the standardised log template."""
    keep = keep.copy()
    raw = []
    for name, kind in spec:
        m = TPL[name].astype(float)
        v = np.log10(m) if kind in ("log", "log2") else m
        raw.append((v, kind))
        keep &= np.isfinite(v)
    cols = []
    for v, kind in raw:
        z = (v - v[keep].mean()) / v[keep].std()
        if kind == "log2":
            z = z ** 2
            z = (z - z[keep].mean()) / z[keep].std()
        cols.append(z)
    T = np.column_stack(cols) if cols else np.zeros((NPIX, 0))
    return T, keep


def fit(counts, keep, T=None, offset=None):
    """Joint Poisson fit of lambda = exp(a + T c + offset) * (1 + d . n)."""
    N = counts[keep].astype(float)
    n = PIXVEC[keep]
    Tk = T[keep] if T is not None and T.shape[1] else np.zeros((N.size, 0))
    off = offset[keep] if offset is not None else np.zeros(N.size)
    K = Tk.shape[1]

    def parts(p):
        g = np.exp(p[0] + Tk @ p[1:1 + K] + off)
        f = 1.0 + n @ p[1 + K:]
        return g, f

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
        return np.concatenate([[np.sum(r * lam)], Tk.T @ (r * lam), n.T @ (r * g)])

    p0 = np.concatenate([[np.log(N.mean()) - np.log(np.exp(off).mean())], np.zeros(K), np.zeros(3)])
    p = minimize(nll, p0, jac=grad, method="BFGS", options={"gtol": 1e-7, "maxiter": 5000}).x
    g, f = parts(p)
    lam = g * f
    J = np.column_stack([lam, lam[:, None] * Tk, g[:, None] * n])
    cov = np.linalg.inv(J.T @ (J / lam[:, None]))
    d, cd = R_CG @ p[1 + K:], R_CG @ cov[1 + K:, 1 + K:] @ R_CG.T     # -> galactic
    D = float(np.linalg.norm(d))
    u = d / D
    l, b = vec_to_lb(d)
    g_full = np.zeros(NPIX)
    g_full[keep] = g
    return {"D": D, "sD": float(np.sqrt(u @ cd @ u)), "d": d, "cov_d": cd, "l": l, "b": b,
            "coef": p[1:1 + K], "coef_err": np.sqrt(np.diag(cov)[1:1 + K]), "g": g_full,
            "npix": int(keep.sum()), "nsrc": int(N.sum())}


def count_slope_x(g, glim):
    edges = np.arange(glim - 0.5, glim + 1e-6, 0.05)
    cum = np.array([(g < e).sum() for e in edges])
    return np.polyfit(edges, np.log10(cum), 1)[0] / 0.4


def fmt(r):
    return f"{1e3 * r['D']:6.1f} +- {1e3 * r['sD']:.1f}"


# =========================== V1: method check on Quaia ===============================
from astropy.io import fits
say("V1  QUAIA method check (G < 20.0)")
with fits.open(QUAIA, memmap=True) as h:
    t = h[1].data
    gq = np.asarray(t["phot_g_mean_mag"], float)
    ra, dec = np.asarray(t["ra"], float), np.asarray(t["dec"], float)
sel = gq < GLIM
qcounts = np.bincount(hp.ang2pix(NSIDE, ra[sel], dec[sel], lonlat=True), minlength=NPIX).astype(float)
sf = hp.read_map(QUAIA_SF)                       # stored in equatorial cells, like the counts
note("# Week 2: does the DR4 lopsidedness survive cleaning?")
note("")
note("Pre-registered in PREREG_week2_cleaning.md (git tag prereg-week2). D in units of 10^-3; "
     "errors are Poisson only (too small: quasars cluster).")
note("")
note("## V1: method check on Quaia")
note("")
note("| mask | selection-fn weighted | template fit (Quaia's templates) |")
note("|---|---|---|")
v1 = {}
for bc in BCUTS:
    keep_sf = geo_mask(bc) & (sf > 0)
    r_sf = fit(qcounts, keep_sf, offset=np.log(np.where(sf > 0, sf, 1.0)))
    T, keep_t = template_matrix(QUAIA_TPL, geo_mask(bc))
    r_t = fit(qcounts, keep_t, T)
    v1[bc] = (r_sf, r_t)
    say(f"  |b|>{bc}: SF-weighted D = {fmt(r_sf)};  template fit D = {fmt(r_t)}")
    note(f"| {bc} | {fmt(r_sf)} | {fmt(r_t)} |")
r_sf, r_t = v1[PRIMARY_BCUT]
v1_z = abs(r_t["D"] - r_sf["D"]) / np.hypot(r_t["sD"], r_sf["sD"])
v1_pass = bool(v1_z <= 1.5)
say(f"  V1 at |b|>{PRIMARY_BCUT}: difference {v1_z:.2f} sigma -> {'PASS' if v1_pass else 'FAIL'}")
note("")
note(f"V1 at |b|>{PRIMARY_BCUT}: difference {v1_z:.2f} sigma (pass if <= 1.5) -> **{'PASS' if v1_pass else 'FAIL'}**")
results["V1"] = {"z": v1_z, "pass": v1_pass,
                 "by_mask": {bc: {"sf": [a["D"], a["sD"]], "tpl": [b["D"], b["sD"]]} for bc, (a, b) in v1.items()}}

# =============================== DR4 counts ===========================================
say("\nDR4 reference-frame quasars (gaia_crf_source = true, G < 20.0)")
files = sorted(glob.glob(DR4_GLOB))
df = pd.concat([pd.read_csv(f, usecols=["ra", "dec", "b", "phot_g_mean_mag", "gaia_crf_source"]) for f in files],
               ignore_index=True)
crf = df.gaia_crf_source.astype(str).str.lower().isin(["true", "1", "t"]).values
df = df[crf]
x_dr4 = count_slope_x(df.phot_g_mean_mag.values[(np.abs(df.b.values) > 30)], GLIM)
df = df[df.phot_g_mean_mag < GLIM]
counts = np.bincount(hp.ang2pix(NSIDE, df.ra.values, df.dec.values, lonlat=True), minlength=NPIX).astype(float)
dkin = {a: (2.0 + x_dr4 * (1.0 + a)) * BETA for a in ALPHAS}
say(f"  {len(df):,} sources, {len(files)} pieces; count slope x = {x_dr4:.2f}; D_kin = "
    + ", ".join(f"{1e3 * v:.1f}e-3 (alpha {a})" for a, v in dkin.items()))
R = np.load(BLIND_KEY)

# ============================ V2: injection check =====================================
T_p, keep_p = template_matrix(PRIMARY, geo_mask(PRIMARY_BCUT))
base = fit(counts, keep_p, T_p)
rng = np.random.default_rng(20261223)
lam_inj = base["g"] * (1.0 + D_INJ * PIXVEC @ CMB_VEC_EQ)
pulls, cover = [], []
for _ in range(N_INJ):
    sim = np.zeros(NPIX)
    sim[keep_p] = rng.poisson(lam_inj[keep_p])
    r = fit(sim, keep_p, T_p)
    comp = r["d"] @ CMB_VEC
    sig = np.sqrt(CMB_VEC @ r["cov_d"] @ CMB_VEC)
    pulls.append((comp - D_INJ) / sig)
pulls = np.array(pulls)
v2_bias, v2_cov = float(pulls.mean()), float(np.mean(np.abs(pulls) < 1))
v2_pass = bool(abs(v2_bias) <= 0.3 and 0.60 <= v2_cov <= 0.76)
say(f"V2  injection (D = 8e-3, {N_INJ} skies, templates in model): mean pull {v2_bias:+.2f}, "
    f"pull width {pulls.std():.2f}, 68% coverage {v2_cov:.2f} -> {'PASS' if v2_pass else 'FAIL'}")
note("")
note("## V2: injection check (DR4 |b|>40 footprint, templates in the model)")
note("")
note(f"Mean pull {v2_bias:+.2f} (pass if within +-0.3), pull width {pulls.std():.2f}, "
     f"68% coverage {v2_cov:.2f} (pass if 0.60-0.76) -> **{'PASS' if v2_pass else 'FAIL'}**")
results["V2"] = {"bias": v2_bias, "width": float(pulls.std()), "coverage": v2_cov, "pass": v2_pass}

# ============================ DR4: uncleaned vs cleaned ===============================
note("")
note("## DR4 reference-frame quasars, G < 20.0 (DIRECTIONS BLINDED)")
note("")
note(f"{len(df):,} sources. Count slope x = {x_dr4:.2f}; expected D_kin = "
     + " / ".join(f"{1e3 * v:.1f}" for v in dkin.values()) + " (alpha 0.5 / 1.0 / 1.5).")
note("")
note("| mask | cells | uncleaned D | blinded (l, b) | cleaned D (primary) | blinded (l, b) |")
note("|---|---|---|---|---|---|")
dr4 = {}
for bc in BCUTS:
    keep = geo_mask(bc)
    T, keep_t = template_matrix(PRIMARY, keep)
    raw = fit(counts, keep_t)                 # same cells, no templates
    cln = fit(counts, keep_t, T)
    lr, lc = vec_to_lb(R @ raw["d"]), vec_to_lb(R @ cln["d"])
    dr4[bc] = (raw, cln)
    say(f"  |b|>{bc}: uncleaned D = {fmt(raw)}  ->  cleaned D = {fmt(cln)}   "
        f"blinded dir {lr[0]:5.1f},{lr[1]:5.1f} -> {lc[0]:5.1f},{lc[1]:5.1f}")
    note(f"| {bc} | {cln['npix']} | {fmt(raw)} | {lr[0]:.0f}, {lr[1]:.0f} | {fmt(cln)} | {lc[0]:.0f}, {lc[1]:.0f} |")
c40 = dr4[PRIMARY_BCUT][1]
note("")
note("Template coefficients at |b|>40 (change in log count rate per 1 standard deviation): "
     + "; ".join(f"{nm} {c:+.3f} +- {e:.3f}" for (nm, _), c, e in zip(PRIMARY, c40["coef"], c40["coef_err"])))
results["dr4"] = {bc: {"raw": [a["D"], a["sD"]], "clean": [b["D"], b["sD"]],
                       "clean_blinded_lb": vec_to_lb(R @ b["d"]), "npix": b["npix"], "nsrc": b["nsrc"]}
                  for bc, (a, b) in dr4.items()}
results["dkin"] = dkin
results["x_dr4"] = x_dr4

# ================================ robustness ==========================================
note("")
note("## Robustness (not used for the headline)")
note("")
note("| model | D at |b|>30 | D at |b|>40 |")
note("|---|---|---|")
rob = {}
say("robustness:")
for name, spec in VARIANTS.items():
    row = []
    for bc in (30, 40):
        T, keep_t = template_matrix(spec, geo_mask(bc))
        row.append(fit(counts, keep_t, T))
    rob[name] = row
    say(f"  {name:30s} |b|>30: {fmt(row[0])}   |b|>40: {fmt(row[1])}")
    note(f"| {name} | {fmt(row[0])} | {fmt(row[1])} |")
results["robustness"] = {k: [[r["D"], r["sD"]] for r in v] for k, v in rob.items()}

# ============================ quality flags and reading ===============================
c30 = dr4[30][1]
dD = (c40["D"] - c30["D"]) / np.hypot(c40["sD"], c30["sD"])
ddir = angle_deg(c30["d"], c40["d"])
D, s = c40["D"], c40["sD"]
if D <= dkin[1.5] + 2 * s:
    reading = "EXCESS REMOVED"
elif D >= 2 * dkin[1.0] and (D - 2 * dkin[1.0]) >= 3 * s:
    reading = "EXCESS PERSISTS"
else:
    reading = "INCONCLUSIVE"
results.update({"reading": reading, "flag_dD_30_40_sigma": dD, "flag_dir_30_40_deg": ddir})
say(f"\nquality flags: D change 30->40 = {dD:+.2f} sigma; direction change 30->40 = {ddir:.0f} deg")
say(f"PRE-REGISTERED READING at |b|>{PRIMARY_BCUT}: D_clean = {1e3 * D:.1f} +- {1e3 * s:.1f} e-3 "
    f"vs D_kin {1e3 * dkin[1.0]:.1f} (band {1e3 * dkin[0.5]:.1f}-{1e3 * dkin[1.5]:.1f}) -> {reading}")
if not (v1_pass and v2_pass):
    say("  (flagged UNRELIABLE: a pre-registered check failed)")
note("")
note("## Reading (pre-registered rule)")
note("")
note(f"Quality flags: D change between 30 and 40 deg masks {dD:+.2f} sigma; direction change {ddir:.0f} deg.")
note("")
note(f"D_clean(|b|>40) = {1e3 * D:.1f} +- {1e3 * s:.1f} x 10^-3; D_kin = {1e3 * dkin[1.0]:.1f} "
     f"(band {1e3 * dkin[0.5]:.1f}-{1e3 * dkin[1.5]:.1f}). Removed if <= {1e3 * (dkin[1.5] + 2 * s):.1f}; "
     f"persists if >= {1e3 * 2 * dkin[1.0]:.1f} and {1e3 * (2 * dkin[1.0] + 3 * s):.1f}.")
note("")
note(f"**{reading}**" + ("" if (v1_pass and v2_pass) else " (UNRELIABLE: a pre-registered check failed)"))

# ================================== figure ============================================
fig, ax = plt.subplots(figsize=(6.5, 4.2))
xs = np.array(BCUTS, float)
ax.errorbar(xs - 0.9, [1e3 * dr4[b][0]["D"] for b in BCUTS], [1e3 * dr4[b][0]["sD"] for b in BCUTS],
            fmt="o", mfc="none", color="C0", capsize=3, label="DR4 CRF, uncleaned")
ax.errorbar(xs - 0.3, [1e3 * dr4[b][1]["D"] for b in BCUTS], [1e3 * dr4[b][1]["sD"] for b in BCUTS],
            fmt="o", color="C0", capsize=3, label="DR4 CRF, cleaned (primary)")
ax.errorbar(xs + 0.3, [1e3 * v1[b][0]["D"] for b in BCUTS], [1e3 * v1[b][0]["sD"] for b in BCUTS],
            fmt="s", color="C1", capsize=3, label="Quaia, selection-fn weighted")
ax.errorbar(xs + 0.9, [1e3 * v1[b][1]["D"] for b in BCUTS], [1e3 * v1[b][1]["sD"] for b in BCUTS],
            fmt="s", mfc="none", color="C1", capsize=3, label="Quaia, template fit")
ax.axhspan(1e3 * dkin[0.5], 1e3 * dkin[1.5], color="0.85", label="expected from our motion")
ax.set_xlabel("galactic mask |b| > (deg)")
ax.set_ylabel("dipole amplitude D x 10^3")
ax.set_title("Does the lopsidedness survive cleaning?")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig("fig_week2_dipole_vs_mask.png", dpi=130)


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating, np.integer, np.bool_)):
        return o.item()
    return o


with open("results_week2.json", "w") as f:
    json.dump(clean(results), f, indent=1)
with open("results_week2.md", "w") as f:
    f.write("\n".join(out_lines) + "\n")
say("Wrote results_week2.md, results_week2.json, fig_week2_dipole_vs_mask.png")
