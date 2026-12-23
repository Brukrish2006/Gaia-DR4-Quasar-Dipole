"""WEEK 1, STEP 3 - first sky maps and a first, simple dipole measurement.

What it does, in plain words:
  1. Counts quasars in small equal-area sky cells (HEALPix, NSIDE 64, ~0.84 deg wide).
  2. Hides the strip around the Milky Way (|b| < 10, 20, 30, 40 deg) and the two
     Magellanic Clouds, where dust and stars spoil the counts.
  3. Fits "average count x (1 + D * cos(angle to some direction))" to the cells, i.e.
     how lopsided the sky is (D) and which way (l, b). Poisson likelihood.
  4. QUAIA (Gaia DR3, already published): reports D and direction for each mask, with and
     without Quaia's selection function, so you can see the two published answers appear
     (big D near the plane, ~CMB-sized at 40 deg; Mittal+2024 quote 11 (+6/-5) x 10^-3).
  5. Checks the code: fake skies with a known dipole hidden in them must give it back.
  6. DR4 (if data/dr4 exists): same fits, but the DIRECTION IS BLINDED - rotated by a
     secret random rotation stored in .blind_key.npy - as the plan requires until the
     validity gates pass. Amplitudes are shown. Do not open .blind_key.npy.

This is a QUICK LOOK: Poisson errors only (real errors are larger, because quasars
cluster), no dust/star templates yet (week 2), DR4 candidates not purified yet (week 4).

Run:  python3 w1_03_dipole_quicklook.py          (a few minutes)
Out:  results_week1.md, results_week1.json, fig_*.png
"""
import glob
import json
import os
import numpy as np
import healpy as hp
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------- CONFIG --------------------------------------
NSIDE = 64
GLIM = 20.0                       # primary magnitude limit (Quaia "low" sample)
BCUTS = [10, 20, 30, 40]          # galactic-plane masks, degrees
MC_DISCS = [(279.5, -36.5, 10.0),    # LMC (l, b, radius deg). Widened 23 Dec 2026 from
                                     # (280.47, -32.89, 6): DR4 Gaia-CRF leaves a blocky patch
                                     # around the LMC (l 270-286, b -27 to -44) out of the
                                     # selection, seen in the count map before any DR4 unblinding.
            (302.80, -44.30, 3.0)]   # SMC - approximate
SF_MIN = 0.0                      # with-SF fit drops cells where selection fn <= this
ALPHAS = [0.5, 1.0, 1.5]          # placeholder spectral indices until measured (week 2)
V_CMB, L_CMB, B_CMB = 369.82, 264.021, 48.253   # Planck 2018
BETA = V_CMB / 299792.458
N_INJ = 200                       # fake skies for the injection test
MITTAL_40 = (11e-3, 6e-3, 5e-3)   # Mittal, Oayda & Lewis 2024, Quaia low, |b|>40, M1
QUAIA = os.path.join("data", "quaia", "quaia_G20.0.fits")
QUAIA_SF = os.path.join("data", "quaia", "selection_function_NSIDE64_G20.0.fits")
DR4_GLOB = os.path.join("data", "dr4", "chunk_*.csv.gz")
N_EXPECTED = 192                  # sky pieces written by w1_02_fetch_dr4.py
# ---------------------------------------------------------------------------

NPIX = hp.nside2npix(NSIDE)
PIXVEC = np.array(hp.pix2vec(NSIDE, np.arange(NPIX))).T          # galactic unit vectors
PIX_L, PIX_B = hp.pix2ang(NSIDE, np.arange(NPIX), lonlat=True)
CMB_VEC = np.array(hp.ang2vec(L_CMB, B_CMB, lonlat=True))


def say(s=""):
    print(s, flush=True)


def to_gal(ra, dec):
    """RA/Dec (deg) -> galactic l, b (deg)."""
    rot = hp.Rotator(coord=["C", "G"])
    th, ph = rot(np.radians(90.0 - dec), np.radians(ra))
    return np.degrees(ph) % 360.0, 90.0 - np.degrees(th)


def count_map(l, b):
    return np.bincount(hp.ang2pix(NSIDE, l, b, lonlat=True), minlength=NPIX).astype(float)


def geo_mask(bcut):
    keep = np.abs(PIX_B) > bcut
    for l0, b0, r in MC_DISCS:
        keep[hp.query_disc(NSIDE, hp.ang2vec(l0, b0, lonlat=True), np.radians(r))] = False
    return keep


def vec_to_lb(v):
    v = v / np.linalg.norm(v)
    return np.degrees(np.arctan2(v[1], v[0])) % 360.0, np.degrees(np.arcsin(v[2]))


def fit_dipole(counts, keep, w=None):
    """Poisson fit of lambda_p = m * w_p * (1 + d . n_p). Returns dict with D, sigma_D,
    direction, the 3-vector d and its covariance (from the Fisher matrix)."""
    N = counts[keep]
    n = PIXVEC[keep]
    w = np.ones_like(N) if w is None else w[keep]
    A = np.column_stack([w, w * n[:, 0], w * n[:, 1], w * n[:, 2]])
    p0 = np.linalg.lstsq(A, N, rcond=None)[0]
    start = np.concatenate([[p0[0]], p0[1:] / p0[0]])

    def nll(p):
        lam = p[0] * w * (1.0 + n @ p[1:])
        if np.any(lam <= 0):
            return 1e30
        return np.sum(lam - N * np.log(lam))

    def grad(p):
        f = 1.0 + n @ p[1:]
        r = 1.0 - N / (p[0] * w * f)
        return np.concatenate([[np.sum(r * w * f)], (r * p[0] * w) @ n])

    p = minimize(nll, start, jac=grad, method="BFGS", options={"gtol": 1e-8}).x
    f = 1.0 + n @ p[1:]
    lam = p[0] * w * f
    J = np.column_stack([w * f, p[0] * w[:, None] * n])            # d lambda / d params
    cov = np.linalg.inv(J.T @ (J / lam[:, None]))
    d, cd = p[1:], cov[1:, 1:]
    D = np.linalg.norm(d)
    u = d / D
    l, b = vec_to_lb(d)
    return {"D": D, "sD": float(np.sqrt(u @ cd @ u)), "l": l, "b": b, "d": d, "cov_d": cd,
            "m": p[0], "npix": int(keep.sum()), "nsrc": int(N.sum())}


def count_slope_x(g, glim):
    """x = d ln N(>S) / d ln S at the flux limit, from cumulative counts in magnitude."""
    edges = np.arange(glim - 0.5, glim + 1e-6, 0.05)
    cum = np.array([(g < e).sum() for e in edges])
    slope = np.polyfit(edges, np.log10(cum), 1)[0]
    return slope / 0.4


def dkin(x, alpha):
    return (2.0 + x * (1.0 + alpha)) * BETA


def blind_rotation():
    """Secret random rotation for DR4 directions, created once and kept on disk."""
    key = ".blind_key.npy"
    if not os.path.exists(key):
        q = np.random.default_rng(int.from_bytes(os.urandom(8), "little")).normal(size=4)
        q /= np.linalg.norm(q)
        a, bq, c, d = q
        R = np.array([[a*a+bq*bq-c*c-d*d, 2*(bq*c-a*d), 2*(bq*d+a*c)],
                      [2*(bq*c+a*d), a*a-bq*bq+c*c-d*d, 2*(c*d-a*bq)],
                      [2*(bq*d-a*c), 2*(c*d+a*bq), a*a-bq*bq-c*c+d*d]])
        np.save(key, R)
    return np.load(key)


def injection_test(keep, w, m, D_true, rng):
    """Hide a dipole of size D_true toward the CMB in Poisson fake skies; refit."""
    w = np.ones(NPIX) if w is None else w
    lam = m * w * (1.0 + D_true * PIXVEC @ CMB_VEC)
    comp, sig, Ds = [], [], []
    for _ in range(N_INJ):
        sim = np.zeros(NPIX)
        sim[keep] = rng.poisson(lam[keep])
        r = fit_dipole(sim, keep, w)
        comp.append(r["d"] @ CMB_VEC)
        sig.append(np.sqrt(CMB_VEC @ r["cov_d"] @ CMB_VEC))
        Ds.append(r["D"])
    comp, sig = np.array(comp), np.array(sig)
    pull = (comp - D_true) / sig
    return {"D_true": D_true, "mean_component": float(comp.mean()),
            "bias_in_sigma": float(pull.mean()), "pull_std": float(pull.std()),
            "coverage_68": float(np.mean(np.abs(pull) < 1)), "mean_amplitude": float(np.mean(Ds))}


def angle_deg(v1, v2):
    return float(np.degrees(np.arccos(np.clip(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2), -1, 1))))


def sf_in_galactic(sf, counts):
    """Quaia's map may be stored in equatorial or galactic pixels: keep the version that
    correlates better with the counts away from the plane, and say which."""
    good = geo_mask(30)
    as_is = sf
    rotated = hp.Rotator(coord=["C", "G"]).rotate_map_pixel(sf)
    c1 = np.corrcoef(as_is[good], counts[good])[0, 1]
    c2 = np.corrcoef(rotated[good], counts[good])[0, 1]
    say(f"  selection-function map: corr with counts as stored {c1:.3f}, rotated C->G {c2:.3f}")
    return (rotated, "equatorial (rotated to galactic)") if c2 > c1 else (as_is, "galactic")


def save_map(counts, title, path, keep=None):
    m = counts.copy()
    if keep is not None:
        m[~keep] = hp.UNSEEN
    vals = m[m != hp.UNSEEN]
    hp.mollview(m, title=title, unit="quasars per cell", min=np.percentile(vals, 2),
                max=np.percentile(vals, 98), cmap="viridis")
    hp.graticule(dpar=30, dmer=60, alpha=0.4)
    plt.savefig(path, dpi=130, bbox_inches="tight")
    plt.close("all")


results = {"config": {"nside": NSIDE, "glim": GLIM, "bcuts": BCUTS, "beta": BETA}}
lines = ["# Week 1 quick look", "",
         "Poisson errors only (true errors are larger). No dust/star templates yet.", ""]
rng = np.random.default_rng(2026)

# =============================== QUAIA ======================================
if os.path.exists(QUAIA):
    from astropy.io import fits
    say("QUAIA (Gaia DR3, G < 20.0)")
    with fits.open(QUAIA, memmap=True) as h:
        t = h[1].data
        cols = [c.lower() for c in t.columns.names]
        g = np.asarray(t["phot_g_mean_mag"], float)
        if "l" in cols and "b" in cols:
            l, b = np.asarray(t["l"], float), np.asarray(t["b"], float)
        else:
            l, b = to_gal(np.asarray(t["ra"], float), np.asarray(t["dec"], float))
    sel = g < GLIM
    l, b, g = l[sel], b[sel], g[sel]
    say(f"  {sel.sum():,} quasars")
    counts = count_map(l, b)
    save_map(counts, "Quaia G<20.0 counts (galactic)", "fig_quaia_counts.png")

    sf = None
    if os.path.exists(QUAIA_SF):
        sf_raw = hp.ud_grade(hp.read_map(QUAIA_SF), NSIDE)
        sf, sf_frame = sf_in_galactic(sf_raw, counts)
        results["quaia_sf_frame"] = sf_frame

    x = count_slope_x(g[np.abs(b) > 30], GLIM)
    dk = {a: dkin(x, a) for a in ALPHAS}
    say(f"  count slope x = {x:.2f};  expected D_kin = " +
        ", ".join(f"{1e3 * v:.1f}e-3 (alpha {a})" for a, v in dk.items()))
    lines += ["## Quaia G < 20.0 (Gaia DR3)", "",
              f"Count slope x = {x:.2f}. Expected kinematic D for alpha = 0.5 / 1.0 / 1.5: "
              + " / ".join(f"{1e3 * v:.1f}" for v in dk.values())
              + " x 10^-3 (Mittal+2024 computed 8.0 x 10^-3 with measured alpha).", "",
              "| mask | selection fn | cells | quasars | D x 10^3 | l | b | angle to CMB |",
              "|---|---|---|---|---|---|---|---|"]
    qres = []
    for bc in BCUTS:
        for use_sf in ([False, True] if sf is not None else [False]):
            keep = geo_mask(bc)
            if use_sf:
                keep &= sf > SF_MIN
            r = fit_dipole(counts, keep, sf if use_sf else None)
            ang = angle_deg(r["d"], CMB_VEC)
            tag = "yes" if use_sf else "no"
            say(f"  |b|>{bc:2d} SF={tag:3s}: D = {1e3 * r['D']:5.1f} +- {1e3 * r['sD']:.1f} e-3, "
                f"(l,b) = ({r['l']:5.1f}, {r['b']:5.1f}), {ang:5.1f} deg from CMB")
            lines.append(f"| {bc} | {tag} | {r['npix']} | {r['nsrc']:,} | "
                         f"{1e3 * r['D']:.1f} +- {1e3 * r['sD']:.1f} | {r['l']:.0f} | {r['b']:.0f} | {ang:.0f} deg |")
            qres.append({"bcut": bc, "sf": use_sf, "D": r["D"], "sD": r["sD"], "l": r["l"],
                         "b": r["b"], "angle_cmb": ang, "npix": r["npix"], "nsrc": r["nsrc"]})
    results["quaia"] = {"x": x, "dkin": dk, "fits": qres}
    g1 = []
    for q in [q for q in qres if q["bcut"] == 40]:
        inside = MITTAL_40[0] - MITTAL_40[2] <= q["D"] <= MITTAL_40[0] + MITTAL_40[1]
        g1.append(f"{'with' if q['sf'] else 'without'} selection fn D = {1e3 * q['D']:.1f} "
                  f"({'inside' if inside else 'OUTSIDE'})")
    lines += ["", "Gate G1 preview (|b|>40, no templates yet) vs Mittal+2024 11 (+6/-5) x 10^-3: "
              + "; ".join(g1) + ".", ""]

    # injection-recovery on the real Quaia footprint, |b| > 40, no SF
    keep40 = geo_mask(40)
    m40 = fit_dipole(counts, keep40)["m"]
    inj = injection_test(keep40, None, m40, 0.008, rng)
    results["quaia_injection"] = inj
    say(f"  injection (D=8e-3 toward CMB, {N_INJ} fake skies): bias {inj['bias_in_sigma']:+.2f} sigma, "
        f"pull width {inj['pull_std']:.2f}, 68% coverage {inj['coverage_68']:.2f}")
    lines += ["### Code check: fake skies with a hidden dipole", "",
              f"{N_INJ} Poisson skies on the Quaia |b|>40 footprint, D = 8 x 10^-3 toward the CMB. "
              f"Recovered component along the CMB: bias {inj['bias_in_sigma']:+.2f} sigma, "
              f"pull width {inj['pull_std']:.2f} (should be ~1), 68% coverage {inj['coverage_68']:.2f} "
              f"(should be ~0.68). Mean recovered amplitude {1e3 * inj['mean_amplitude']:.1f} x 10^-3 "
              "(amplitudes are biased high at low signal-to-noise; components are not).", ""]

    fig, ax = plt.subplots(figsize=(6, 4))
    for use_sf, mk in [(False, "o"), (True, "s")]:
        pts = [q for q in qres if q["sf"] == use_sf]
        if pts:
            ax.errorbar([q["bcut"] + (0.6 if use_sf else -0.6) for q in pts],
                        [1e3 * q["D"] for q in pts], [1e3 * q["sD"] for q in pts], fmt=mk,
                        label=f"this code, {'with' if use_sf else 'no'} selection fn", capsize=3)
    ax.errorbar([41.5], [11], yerr=[[5], [6]], fmt="D", color="k", capsize=3,
                label="Mittal+2024 (|b|>40)")
    ax.axhspan(1e3 * min(dk.values()), 1e3 * max(dk.values()), color="0.85",
               label="expected from our motion")
    ax.set_xlabel("galactic mask |b| > (deg)")
    ax.set_ylabel("dipole amplitude D x 10^3")
    ax.set_title("Quaia G<20.0: dipole vs mask")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("fig_quaia_dipole_vs_mask.png", dpi=130)
    plt.close(fig)
else:
    say("Quaia not found - run w1_01_get_quaia.py first. Skipping.")

# ================================ DR4 =======================================
files = sorted(glob.glob(DR4_GLOB))
if files and len(files) < N_EXPECTED:
    say(f"\nDR4 download incomplete ({len(files)}/{N_EXPECTED} pieces): skipping DR4 until it "
        "finishes - a dipole fitted to part of the sky is meaningless.")
    lines += ["## Gaia DR4", "", f"Download incomplete ({len(files)}/{N_EXPECTED}); not analysed yet.", ""]
    files = []
if files:
    import pandas as pd
    say(f"\nDR4 quasar candidates ({len(files)} of {N_EXPECTED} chunks on disk)")
    head = pd.read_csv(files[0], nrows=5)
    crf_col = next((c for c in head.columns if "crf" in c.lower()), None)
    use = ["l", "b", "phot_g_mean_mag"] + ([crf_col] if crf_col else [])
    if not {"l", "b"} <= set(head.columns):
        use = ["ra", "dec", "phot_g_mean_mag"] + ([crf_col] if crf_col else [])
    df = pd.concat([pd.read_csv(f, usecols=use) for f in files], ignore_index=True)
    if "l" not in df:
        df["l"], df["b"] = to_gal(df.ra.values, df.dec.values)
    df = df[df.phot_g_mean_mag < GLIM]
    samples = {"all candidates": np.ones(len(df), bool)}
    if crf_col:
        flag = df[crf_col].astype(str).str.lower().isin(["true", "1", "t"])
        samples[f"{crf_col} = true"] = flag.values
    R = blind_rotation()
    lines += ["## Gaia DR4 quasar candidates, G < 20.0 (DIRECTION BLINDED)", "",
              f"{len(files)} of {N_EXPECTED} sky chunks loaded. Directions are rotated by a secret "
              "random rotation, so they can be compared with each other but not with the CMB. "
              "'All candidates' includes many stars; purification is week 4.", "",
              "| sample | mask | cells | sources | D x 10^3 | blinded l | blinded b |",
              "|---|---|---|---|---|---|---|"]
    dres = []
    for name, s in samples.items():
        counts = count_map(df.l.values[s], df.b.values[s])
        tag = "all" if name == "all candidates" else "crf"
        save_map(counts, f"DR4 {name}, G<20.0 (counts, unsmoothed)", f"fig_dr4_counts_{tag}.png")
        for bc in BCUTS:
            r = fit_dipole(counts, geo_mask(bc))
            lb = vec_to_lb(R @ r["d"])
            say(f"  {name:25s} |b|>{bc:2d}: D = {1e3 * r['D']:5.1f} +- {1e3 * r['sD']:.1f} e-3, "
                f"blinded (l,b) = ({lb[0]:5.1f}, {lb[1]:5.1f})")
            lines.append(f"| {name} | {bc} | {r['npix']} | {r['nsrc']:,} | "
                         f"{1e3 * r['D']:.1f} +- {1e3 * r['sD']:.1f} | {lb[0]:.0f} | {lb[1]:.0f} |")
            dres.append({"sample": name, "bcut": bc, "D": r["D"], "sD": r["sD"],
                         "blinded_l": lb[0], "blinded_b": lb[1], "nsrc": r["nsrc"]})
    results["dr4_blinded"] = dres
    if len(files) < N_EXPECTED:
        lines += ["", f"WARNING: only {len(files)}/{N_EXPECTED} chunks - the sky is incomplete, so these "
                  "numbers are meaningless until the download finishes."]
elif not glob.glob(DR4_GLOB):
    say("\nNo DR4 chunks yet (run w1_02_fetch_dr4.py). Skipping DR4.")


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o


with open("results_week1.json", "w") as f:
    json.dump(clean(results), f, indent=1)
with open("results_week1.md", "w") as f:
    f.write("\n".join(lines) + "\n")
say("\nWrote results_week1.md, results_week1.json and fig_*.png")
